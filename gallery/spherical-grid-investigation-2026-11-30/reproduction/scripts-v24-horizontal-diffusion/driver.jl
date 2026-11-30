using Breeze, Oceananigans, CUDA, JLD2, TOML, Test
using Oceananigans: prognostic_fields
using Oceananigans.Utils: getregion
using Oceananigans.Grids: λnode, φnode
using Oceananigans.MultiRegion: remapped_field
using Oceananigans.OrthogonalSphericalShellGrids: rotated_basis_angle
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Breeze.AtmosphereModels: ConservationFixer

# Local compatibility support for pinned Breeze PR 1103. The fixer retains
# references to the current model's fields; only its iteration marker is state.
Oceananigans.prognostic_state(fixer::ConservationFixer) =
    (; corrected_iteration = fixer.corrected_iteration[])
function Oceananigans.restore_prognostic_state!(fixer::ConservationFixer, state::NamedTuple)
    fixer.corrected_iteration[] = state.corrected_iteration
    return fixer
end

# Oceananigans' generic Simulation initialization calls update_state! without
# model callbacks. Breeze SSPRK3 reuses these tendencies for its first stage,
# so restarts/continued runs must refresh them with the conservation callback.
# Keep the upstream initialization (writers, schedules, halos) intact.
function Oceananigans.initialize!(sim::Simulation{<:AtmosphereModel})
    invoke(Oceananigans.initialize!, Tuple{Simulation}, sim)
    if sim.model.clock.iteration > 0
        callbacks=Tuple(cb for cb in values(sim.callbacks)
                        if cb.callsite isa Oceananigans.Simulations.ModelCallsite)
        trace=sim.model.architecture isa CPU
        before=trace ? snapshot_fields(prognostic_fields(sim.model)) : nothing
        tendencies=trace ? snapshot_fields(sim.model.timestepper.Gⁿ) : nothing
        Oceananigans.TimeSteppers.update_state!(sim.model,callbacks)
        if trace
            println("RESTART_REFRESH_STATE_CHANGE ",snapshot_errors(before,prognostic_fields(sim.model)))
            println("RESTART_REFRESH_TENDENCY_CHANGE ",snapshot_errors(tendencies,sim.model.timestepper.Gⁿ))
            flush(stdout)
        end
    end
    return nothing
end

snapshot_fields(fields)=Dict(k=>[Array(interior(getregion(fields[k],r))) for r in 1:2] for k in keys(fields))
function snapshot_errors(before,fields)
    Dict(string(k)=>maximum(maximum(abs, before[k][r].-Array(interior(getregion(fields[k],r))))/
                           max(1.,maximum(abs,before[k][r])) for r in 1:2) for k in keys(fields))
end

const RADIUS = 1.0e6
const DEPTH = 1.0e4
const SPEED = 10.0
const TURNOVER = RADIUS / SPEED
include(joinpath(@__DIR__,"harmonics.jl"))
const MIXED_INITIAL = TOML.parsefile(joinpath(@__DIR__,"..","initial","mixed456.toml"))
const MIXED_WEIGHTS = streamfunction_weights(Tuple(MIXED_INITIAL["vorticity_coefficients"]))
const ENTHALPY_WEIGHTS = scalar_weights(Tuple(MIXED_INITIAL["surface_enthalpy_coefficients"]))

# Subtract the mass-weighted mean of the vertical modulation. Midpoint weights
# use the neutral analytic hydrostatic profile at the velocity's column.
function vertical_modulation(z, Ts, cp, Rd, g, Nz)
    total,weighted=0.,0.
    for k in 1:Nz
        zk=(k-.5)*DEPTH/Nz
        rho=(1-g*zk/(cp*Ts))^(cp/Rd-1)
        total+=rho;weighted+=rho*cospi(zk/DEPTH)
    end
    return cospi(z/DEPTH)-weighted/total
end

degree2_velocity(λ,φ)=(2SPEED/sqrt(1.6)*sind(φ)*cosd(φ)*sind(2λ),
                         2SPEED/sqrt(1.6)*cosd(φ)*cosd(2λ))

function check_degree2_identity()
    h=1e-4
    for λ in (-117.,23.,81.),φ in (-61.,-15.,37.)
        dλu=(degree2_velocity(λ+h,φ)[1]-degree2_velocity(λ-h,φ)[1])/(2h*π/180)
        dφvc=(degree2_velocity(λ,φ+h)[2]*cosd(φ+h)-degree2_velocity(λ,φ-h)[2]*cosd(φ-h))/(2h*π/180)
        @test abs((dλu+dφvc)/cosd(φ))/SPEED<1e-8
        dλv=(degree2_velocity(λ+h,φ)[2]-degree2_velocity(λ-h,φ)[2])/(2h*π/180)
        dφuc=(degree2_velocity(λ,φ+h)[1]*cosd(φ+h)-degree2_velocity(λ,φ-h)[1]*cosd(φ-h))/(2h*π/180)
        exact=-6SPEED/sqrt(1.6)*cosd(φ)^2*sind(2λ)
        @test abs((dλv-dφuc)/cosd(φ)-exact)/SPEED<1e-8
    end
end

# Native diagnostics use each panel's own fields and owned-cell integral.
# No geographic remapping is involved in these integral checks.
@inline function moment(i,j,k,grid,u,v,w,ρ,kind,rotation)
    @inbounds begin
        ui,vi,wi,rho=u[i,j,k],v[i,j,k],w[i,j,k],ρ[i,j,k]
        kind == 1 && return rho*(ui*ui+vi*vi+wi*wi)/2
        kind == 2 && return rho*wi*wi/2
        λ=λnode(i,j,k,grid,Center(),Center(),Center())
        φ=φnode(i,j,k,grid,Center(),Center(),Center())
        pole=grid.conformal_mapping.north_pole
        angle=rotated_basis_angle(λ,φ,pole...)
        ug=ui*cos(angle)+vi*sin(angle)
        vg=-ui*sin(angle)+vi*cos(angle)
        kind == 3 && return rho*RADIUS*(-ug*sind(φ)*cosd(λ)-vg*sind(λ))
        kind == 4 && return rho*RADIUS*(-ug*sind(φ)*sind(λ)+vg*cosd(λ))
        return rho*RADIUS*ug*cosd(φ)+rho*rotation*RADIUS^2*cosd(φ)^2
    end
end

function build_model(;N=16,Nz=8,kind="solid",arch=CPU(),viscosity=1.0e4,rotation=0.,perturbation=0.)
    grid=YinYangGrid(arch,Float64;size=(3N,N,Nz),z=(0.,DEPTH),radius=RADIUS,halo=(5,5,5),overlap=6)
    constants=ThermodynamicConstants(Float64)
    td=SplitExplicitTimeDiscretization(Float64; acoustic_cfl=0.5, forward_weight=0.65,
        damping=Breeze.CompressibleEquations.ThermalDivergenceDamping(coefficient=0.1))
    dynamics=CompressibleDynamics(td; base_pressure=1e5,reference_temperature=300.)
    # Traditional Coriolis is the first surface-limit control. Nontraditional
    # terms are a separately identified subsequent comparison.
    coriolis=HydrostaticSphericalCoriolis(rotation_rate=rotation)
    closure=viscosity==0 ? nothing : HorizontalScalarDiffusivity(ν=viscosity,κ=viscosity)
    model=AtmosphereModel(grid;dynamics,coriolis,closure,tracers=:c,
                          advection=WENO(order=5),thermodynamic_constants=constants)
    g=constants.gravitational_acceleration
    Rd=dry_air_gas_constant(constants)
    κ=Rd/constants.dry_air.heat_capacity
    α=π/4; ω=SPEED/RADIUS
    if kind=="solid"
        @assert rotation==0
        sinlat(λ,φ)=cos(α)*sind(φ)-sin(α)*cosd(φ)*cosd(λ)
        Φ(λ,φ,z)=g*z-ω^2*RADIUS^2*(1-sinlat(λ,φ)^2)/2
        ps=Field{Center,Center,Nothing}(grid)
        set!(ps,(λ,φ)->1e5*exp(-Φ(λ,φ,0)/(Rd*300.)));fill_halo_regions!(ps)
        set!(model;θ=(λ,φ,z)->300*exp(κ*Φ(λ,φ,z)/(Rd*300.)),
              u=(λ,φ,z)->SPEED*(cosd(φ)*cos(α)+sind(φ)*cosd(λ)*sin(α)),
              v=(λ,φ,z)->-SPEED*sind(λ)*sin(α),
              ρ=HydrostaticallyBalancedDensity(surface_pressure=ps))
    elseif kind=="degree2"
        # A pure degree-two velocity is an exact surface-Euler solution, but
        # only a low-Mach comparison state in this compressible model.
        A=SPEED/sqrt(1.6)
        u(λ,φ,z)=degree2_velocity(λ,φ)[1]
        v(λ,φ,z)=degree2_velocity(λ,φ)[2]
        ψ(λ,φ)=A*RADIUS*cosd(φ)^2*sind(2λ)
        B(λ,φ)=(u(λ,φ,0)^2+v(λ,φ,0)^2)/2+3ψ(λ,φ)^2/RADIUS^2
        ps=Field{Center,Center,Nothing}(grid)
        set!(ps,(λ,φ)->1e5*exp(-B(λ,φ)/(Rd*300.)));fill_halo_regions!(ps)
        set!(model;θ=(λ,φ,z)->300*exp(κ*(g*z+B(λ,φ))/(Rd*300.)),u,v,
              ρ=HydrostaticallyBalancedDensity(surface_pressure=ps))
    elseif kind=="mixed"
        @assert rotation==SPEED/RADIUS
        cp=constants.dry_air.heat_capacity
        h(λ,φ)=SPEED^2*harmonic_flow(λ,φ,ENTHALPY_WEIGHTS)[1]
        Ts(λ,φ)=300+h(λ,φ)/cp
        scale(λ,φ,z)=1+perturbation*vertical_modulation(z,Ts(λ,φ),cp,Rd,g,Nz)
        ps=Field{Center,Center,Nothing}(grid)
        set!(ps,(λ,φ)->1e5*(Ts(λ,φ)/300)^(cp/Rd));fill_halo_regions!(ps)
        set!(model;θ=300.,
              u=(λ,φ,z)->SPEED*harmonic_flow(λ,φ,MIXED_WEIGHTS)[2]*scale(λ,φ,z),
              v=(λ,φ,z)->SPEED*harmonic_flow(λ,φ,MIXED_WEIGHTS)[3]*scale(λ,φ,z),
              ρ=HydrostaticallyBalancedDensity(surface_pressure=ps))
    else
        error("Unsupported validation state: $kind")
    end
    set!(model;c=(λ,φ,z)->exp(8*(cosd(φ)*cosd(λ)-1)))
    return model
end

Base.@nospecializeinfer function attach!(@nospecialize(model),out;dt=1.,stop=100.,fixer=true,interval=50.,checkpoint_interval=stop/2)
    mkpath(out)
    sim=Simulation(model;Δt=dt,stop_time=stop,verbose=false)
    fixer && add_conservation_fixer!(sim)
    u,v,w=model.velocities
    ρ=total_density(model.dynamics)
    uc=Field(@at (Center,Center,Center) u)
    vc=Field(@at (Center,Center,Center) v)
    wc=Field(@at (Center,Center,Center) w)
    rotation=model.coriolis.rotation_rate
    integrals=map(1:5) do kind
        Field(Integral(KernelFunctionOperation{Center,Center,Center}(moment,model.grid,uc,vc,wc,ρ,kind,rotation)))
    end
    native=Dict{Symbol,Any}(:mass=>Field(Integral(ρ)),:energy=>integrals[1],:vertical_energy=>integrals[2],
            :Lx=>integrals[3],:Ly=>integrals[4],:Lz=>integrals[5])
    sim.output_writers[:native]=JLD2Writer(model,native;filename=joinpath(out,"native.jld2"),
        schedule=TimeInterval(interval),array_type=Array{Float64},overwrite_files=false)
    ug,vg=remapped_field((u,v))
    # Remapping is for maps and modal analysis only; native integrals above
    # remain the conservation diagnostics.
    wg=remapped_field(w);cg=remapped_field(model.tracers.c);rg=remapped_field(ρ)
    tg=remapped_field(model.formulation.potential_temperature)
    maps=Dict{Symbol,Any}(:u=>ug,:v=>vg,:w=>wg,:c=>cg,:rho=>rg,:theta=>tg)
    sim.output_writers[:maps]=JLD2Writer(model,maps;
        filename=joinpath(out,"maps.jld2"),schedule=TimeInterval(interval),array_type=Array{Float64},overwrite_files=false)
    sim.output_writers[:checkpoint]=Checkpointer(model;schedule=TimeInterval(checkpoint_interval),
        prefix=joinpath(out,"checkpoint"),overwrite_files=false)
    sim.callbacks[:progress]=Callback(s->begin
        err=thermal_error(s.model)
        println("PROGRESS iteration=",s.model.clock.iteration," time=",s.model.clock.time," theta_error_K=",err," wall_ns=",time_ns());flush(stdout)
        @assert err<1e-6 "Uniform potential temperature was not preserved"
    end,IterationInterval(1000))
        energy_op=integrals[1]
        foreach(compute!, (uc,vc,wc));compute!(energy_op)
        initial_energy=Array(interior(energy_op))[1]
        sim.callbacks[:energy_guard]=Callback(s->begin
            foreach(compute!, (uc,vc,wc));compute!(energy_op)
            ratio=Array(interior(energy_op))[1]/initial_energy
            println("ENERGY_GUARD t=",s.model.clock.time," K_ratio=",ratio);flush(stdout)
            @assert isfinite(ratio) && ratio < 1.2 "Artificial kinetic-energy growth: reject validation"
        end,TimeInterval(interval))
    return sim
end

function read_native(out)
    jldopen(joinpath(out,"native.jld2"),"r") do f
        ids=sort(parse.(Int,keys(f["timeseries/t"])));
        vals=Dict(name=>[only(f["timeseries/$name/$id"]) for id in ids] for name in ("mass","energy","vertical_energy","Lx","Ly","Lz"))
        vals["time"]=[f["timeseries/t/$id"] for id in ids]
        vals
    end
end

function readback(out;min_samples=2)
    d=read_native(out)
    @assert all(all(isfinite,v) for v in values(d))
    @assert length(d["time"])>=min_samples
    jldopen(joinpath(out,"maps.jld2"),"r") do f
        ids=keys(f["timeseries/t"])
        @assert length(ids)>=min_samples
        for id in ids, name in ("u","v","w","c","rho","theta")
            a=f["timeseries/$name/$id"]
            @assert size(a,3)>=3
            @assert all(isfinite,a)
        end
    end
    d
end

function state_error(a,b)
    pa,pb=prognostic_fields(a),prognostic_fields(b)
    maximum(maximum(abs,Array(interior(getregion(pa[k],r))).-Array(interior(getregion(pb[k],r))))/
       max(1.,maximum(abs,Array(interior(getregion(pa[k],r))))) for k in keys(pa),r in 1:2)
end

function run_case(out;N=16,Nz=8,kind="solid",arch=CPU(),stop=100.,dt=1.,fixer=true,
                  perturbation=0.,rotation=kind=="mixed" ? SPEED/RADIUS : 0.,
                  interval=stop/2,checkpoint_interval=stop/2)
    m=build_model(;N,Nz,kind,arch,rotation,perturbation)
    println("MODEL_BUILT ",kind," N=",N);flush(stdout)
    sim=Base.invokelatest(attach!,m,out;dt,stop,fixer,interval,checkpoint_interval)
    println("OUTPUTS_ATTACHED ",kind," N=",N);flush(stdout)
    elapsed=@elapsed run!(sim)
    d=readback(out)
    mass_error=maximum(abs,d["mass"]./d["mass"][1].-1)
    energy_change=d["energy"][end]/d["energy"][1]-1
    L0=[d[n][1] for n in ("Lx","Ly","Lz")]
    Le=[d[n][end] for n in ("Lx","Ly","Lz")]
    momentum_scale=d["mass"][1]*RADIUS*SPEED
    Lerror=(rotation==0 ? sqrt(sum(abs2,Le.-L0)) : abs(Le[3]-L0[3]))/momentum_scale
    result=Dict("kind"=>kind,"rotation_rate"=>rotation,"perturbation"=>perturbation,"N"=>N,"Nz"=>Nz,"fixer"=>fixer,"final_time"=>m.clock.time,
       "duration_a_over_U"=>stop/TURNOVER,"mass_relative_error"=>mass_error,"energy_relative_change"=>energy_change,
       "angular_momentum_error_scaled_MaU"=>Lerror,"vertical_energy_fraction"=>d["vertical_energy"][end]/d["energy"][end],
       "wall_seconds_including_compilation"=>elapsed)
    open(joinpath(out,"result.toml"),"w") do io;TOML.print(io,result);end
    println("CASE_RESULT ",result);flush(stdout)
    return sim,result
end

function restore_error(model, checkpoint)
    fields=prognostic_fields(model)
    jldopen(checkpoint,"r") do f
        for name in keys(fields), r in 1:2
            field=getregion(fields[name],r)
            actual=Array(parent(field))
            saved=f["simulation/model/fields/$name/data"].regional_objects[r]
            # Unused thermal/moisture padding can contain NaN sentinels.
            # isequal checks exact restoration, including their locations;
            # subtraction would turn matching NaNs into a spurious failure.
            @assert isequal(actual,saved) "Checkpoint mismatch in $name region $r"
            @assert all(isfinite,Array(interior(field))) "Nonfinite physical state in $name region $r"
            println("RESTORED_FIELD ",name," region=",r," exact=true physical_finite=true padding_nonfinite=",count(!isfinite,actual))
        end
    end
    flush(stdout)
    return 0.0
end

# Explicit boundary snapshots make short continuation tests readable without
# altering the restored production output/checkpoint schedules.
function ensure_outputs!(sim,out)
    id=string(sim.model.clock.iteration)
    for name in (:native,:maps)
        path=joinpath(out,string(name)*".jld2")
        present=isfile(path) && jldopen(f->haskey(f,"timeseries/t/$id"),path,"r")
        present || Oceananigans.write_output!(sim.output_writers[name],sim)
    end
    cp=joinpath(out,"checkpoint_iteration$(id).jld2")
    isfile(cp) || Oceananigans.write_output!(sim.output_writers[:checkpoint],sim)
    return cp
end


function thermal_error(model)
    state=prognostic_fields(model)
    maximum(maximum(abs, interior(getregion(state.ρθ,r))./interior(getregion(state.ρᵈ,r)).-300) for r in 1:2)
end

function validate_driver(out,arch)
    mkpath(out)
    receipt=Dict{String,Any}("status"=>"PASS")
    @testset "Corrected transport driver and restart" begin
        a,result=Base.invokelatest(run_case,joinpath(out,"continuous");N=64,Nz=8,kind="mixed",arch,
                                  stop=200.,dt=20.,perturbation=.01,interval=100.,checkpoint_interval=100.)
        @test a.model.closure isa HorizontalScalarDiffusivity
        @test a.model.closure.ν == 1.0e4
        diffusivities=a.model.closure.κ
        @test all(==(1.0e4), diffusivities isa Number ? (diffusivities,) : values(diffusivities))
        println("AUTHORIZED_CLOSURE ",a.model.closure);flush(stdout)
        @test thermal_error(a.model)<1e-10
        @test maximum(maximum(abs, Array(interior(getregion(total_density(a.model.dynamics),r))) .-
            Array(interior(getregion(a.model.dynamics.dry_density,r)))) for r in 1:2) < 1e-14
        # The first update already has to leave a consistent diagnostic state.
        before=snapshot_fields(a.model.timestepper.Gⁿ)
        callbacks=Tuple(cb for cb in values(a.callbacks) if cb.callsite isa Oceananigans.Simulations.ModelCallsite)
        Oceananigans.TimeSteppers.update_state!(a.model,callbacks)
        @test maximum(values(snapshot_errors(before,a.model.timestepper.Gⁿ))) < 1e-12
        @test result["mass_relative_error"]<1e-10
        checkpoint=joinpath(out,"continuous","checkpoint_iteration5.jld2")
        @test isfile(checkpoint)
        m=build_model(;N=64,Nz=8,kind="mixed",arch,rotation=SPEED/RADIUS,perturbation=.01)
        b=Base.invokelatest(attach!,m,joinpath(out,"resumed");dt=20.,stop=200.,interval=100.,checkpoint_interval=100.)
        set!(b;checkpoint)
        @test restore_error(m,checkpoint)==0.
        Oceananigans.initialize!(b)
        ensure_outputs!(b,joinpath(out,"resumed"))
        run!(b)
        ensure_outputs!(b,joinpath(out,"resumed"))
        readback(joinpath(out,"resumed"))
        err=state_error(a.model,b.model)
        @test err<1e-10
        @test thermal_error(b.model)<1e-10
        @test b.model.clock.time==a.model.clock.time==200.
        receipt["restart_relative_error"]=err
        receipt["theta_max_error_K"]=max(thermal_error(a.model),thermal_error(b.model))
        println("CORRECTED_DRIVER_VALIDATION ",receipt);flush(stdout)
    end
    open(joinpath(out,"PASS.toml"),"w") do io;TOML.print(io,receipt);end
end

function main(mode,out)
    @assert !ispath(out)
    if mode=="preflight"
        validate_driver(out,CPU())
    elseif mode=="gpu"
        @assert CUDA.functional()
        CUDA.versioninfo()
        validate_driver(joinpath(out,"gpu-validation"),GPU())
        GC.gc();CUDA.reclaim()
        target=3TURNOVER
        model=build_model(;N=64,Nz=8,kind="mixed",arch=GPU(),rotation=SPEED/RADIUS,perturbation=.01)
        production=joinpath(out,"decay")
        sim=Base.invokelatest(attach!,model,production;dt=20.,stop=target,interval=.02TURNOVER,checkpoint_interval=.1TURNOVER)
        @assert thermal_error(model)<1e-10
        sim.wall_time_limit=2700.
        elapsed=@elapsed run!(sim)
        checkpoint=ensure_outputs!(sim,production)
        d=readback(production)
        mass_error=maximum(abs,d["mass"]./d["mass"][1].-1)
        theta_error=thermal_error(model)
        @assert mass_error<1e-10
        @assert theta_error<1e-6
        completed=model.clock.time==target
        result=Dict("status"=>completed ? "COMPLETE" : "PAUSED",
                    "initial_time_a_over_U"=>0.,"final_time_a_over_U"=>model.clock.time/TURNOVER,
                    "mass_relative_error"=>mass_error,"theta_max_error_K"=>theta_error,
                    "kinetic_energy_relative_change"=>d["energy"][end]/d["energy"][1]-1,
                    "axial_momentum_error_scaled_MaU"=>maximum(abs,d["Lz"].-d["Lz"][1])/(d["mass"][1]*RADIUS*SPEED),
                    "latest_checkpoint"=>checkpoint,"wall_seconds"=>elapsed,
                    "scope"=>"USER-AUTHORIZED DIAGNOSTIC: horizontal viscosity and scalar diffusivity 1e4 m2/s; no vertical diffusion; otherwise same N64 H5 O6 perturbed initialization, rotation and repaired solver; target3a/U. This changes the inviscid physical model and is a diagnostic, not production.")
        open(joinpath(out,"RESULT.toml"),"w") do io;TOML.print(io,result);end
        if completed
            open(joinpath(production,"DECAY_COMPLETE.toml"),"w") do io;TOML.print(io,result);end
        end
        println("ACOUSTIC_REPAIR_VALIDATION_RESULT ",result);flush(stdout)
    else
        error("Unknown phase $mode")
    end
end
main(ARGS[1],ARGS[2])
