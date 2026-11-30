using TOML
const frozen_driver=joinpath(@__DIR__, "..", "scripts-v17-acoustic-overlap", "driver.jl")
source=read(frozen_driver,String)
@assert endswith(source,"main(ARGS[1],ARGS[2])\n")
include_string(Main,source[1:end-length("main(ARGS[1],ARGS[2])\n")],frozen_driver)

function solid_model(arch)
    model=build_model(;N=64,Nz=8,kind="solid",arch,rotation=0.,perturbation=0.)
    # Exact isentropic cyclostrophic equilibrium: cp*T + gz - U^2*cos(lat_tilt)^2/2 = cp*300.
    # This retains the neutral theta=300 background of the turbulent experiment.
    constants=model.thermodynamic_constants;cp=constants.dry_air.heat_capacity
    Rd=dry_air_gas_constant(constants);alpha=pi/4
    tilted_sinlat(lon,lat)=cos(alpha)*sind(lat)-sin(alpha)*cosd(lat)*cosd(lon)
    Ts(lon,lat)=300+SPEED^2*(1-tilted_sinlat(lon,lat)^2)/(2cp)
    ps=Field{Center,Center,Nothing}(model.grid)
    set!(ps,(lon,lat)->1e5*(Ts(lon,lat)/300)^(cp/Rd));fill_halo_regions!(ps)
    set!(model;θ=300.,ρ=HydrostaticallyBalancedDensity(surface_pressure=ps),
        u=(lon,lat,z)->SPEED*(cosd(lat)*cos(alpha)+sind(lat)*cosd(lon)*sin(alpha)),
        v=(lon,lat,z)->-SPEED*sind(lon)*sin(alpha))
    set!(model;c=(lon,lat,z)->exp(8*(cosd(lat)*cosd(lon)-1)))
    return model
end
function solid_reference(model)
    snapshot_fields((;u=model.velocities.u,v=model.velocities.v,w=model.velocities.w,
        rho=total_density(model.dynamics),theta=model.formulation.potential_temperature))
end
function solid_error(model,reference)
    now=solid_reference(model)
    velocity_num=sum(sum(abs2,now[k][r].-reference[k][r]) for k in (:u,:v),r in 1:2)
    velocity_den=sum(sum(abs2,reference[k][r]) for k in (:u,:v),r in 1:2)
    Dict("time_aU"=>model.clock.time/TURNOVER,
         "velocity_relative_point_L2"=>sqrt(velocity_num/velocity_den),
         "velocity_max_error_m_s"=>maximum(maximum(abs,now[k][r].-reference[k][r]) for k in (:u,:v),r in 1:2),
         "theta_max_error_K"=>maximum(maximum(abs,now[:theta][r].-reference[:theta][r]) for r in 1:2),
         "rho_relative_max_error"=>maximum(maximum(abs,now[:rho][r]./reference[:rho][r].-1) for r in 1:2),
         "max_abs_w_m_s"=>maximum(maximum(abs,now[:w][r]) for r in 1:2),
         "density_min"=>minimum(minimum(now[:rho][r]) for r in 1:2))
end
function solid_sim(model,out;stop=400.,interval=200.,checkpoint_interval=200.)
    sim=Base.invokelatest(attach!,model,out;dt=20.,stop,interval,checkpoint_interval)
    # Reference errors and the strict uniform-theta requirement are recorded below.
    delete!(sim.callbacks,:progress)
    sim
end
function solid_preflight(out,arch)
    mkpath(out)
    a=solid_model(arch);ref=solid_reference(a)
    sa=Base.invokelatest(solid_sim,a,joinpath(out,"continuous"))
    run!(sa);d=readback(joinpath(out,"continuous"));err=solid_error(a,ref)
    @testset "Fully coupled solid rotation actual driver and restart" begin
        @test maximum(abs,d["mass"]./d["mass"][1].-1)<1e-10
        @test err["velocity_relative_point_L2"]<.01
        @test err["density_min"]>0
        @test thermal_error(a)<1e-10
        cp=joinpath(out,"continuous/checkpoint_iteration10.jld2")
        @test isfile(cp)
        b=solid_model(arch);sb=Base.invokelatest(solid_sim,b,joinpath(out,"resumed"))
        set!(sb;checkpoint=cp)
        @test restore_error(b,cp)==0.
        Oceananigans.initialize!(sb);ensure_outputs!(sb,joinpath(out,"resumed"));run!(sb)
        ensure_outputs!(sb,joinpath(out,"resumed"));readback(joinpath(out,"resumed"))
        @test state_error(a,b)<1e-10
        @test a.clock.time==b.clock.time==400.
    end
    open(io->TOML.print(io,Dict("status"=>"PASS","short_reference_error"=>err)),joinpath(out,"PASS.toml"),"w")
end
function solid_main(mode,out)
    @assert !ispath(out)
    if mode=="preflight"
        solid_preflight(out,CPU())
    elseif mode=="gpu"
        @assert CUDA.functional();CUDA.versioninfo()
        solid_preflight(joinpath(out,"gpu-validation"),GPU());GC.gc();CUDA.reclaim()
        model=solid_model(GPU());reference=solid_reference(model)
        sim=Base.invokelatest(solid_sim,model,joinpath(out,"solid");stop=3TURNOVER,interval=.02TURNOVER,checkpoint_interval=.1TURNOVER)
        records=Dict{String,Float64}[]
        sim.callbacks[:reference_error]=Callback(s->begin
            e=solid_error(s.model,reference);push!(records,e)
            println("SOLID_REFERENCE_ERROR ",e);flush(stdout)
            @assert all(isfinite,values(e))&&e["density_min"]>0
            @assert thermal_error(s.model)<1e-6
            open(io->TOML.print(io,Dict("records"=>records)),joinpath(out,"reference-errors.toml"),"w")
        end,TimeInterval(.1TURNOVER))
        sim.wall_time_limit=2700.
        elapsed=@elapsed run!(sim);ensure_outputs!(sim,joinpath(out,"solid"))
        native=readback(joinpath(out,"solid"));e=solid_error(model,reference)
        mass=maximum(abs,native["mass"]./native["mass"][1].-1)
        completed=model.clock.time==3TURNOVER
        # These fidelity limits are fixed before inspecting the long result.
        checks=Dict("completed_3TU"=>completed,"mass"=>mass<1e-10,
                    "velocity_L2_under_1percent"=>e["velocity_relative_point_L2"]<.01,
                    "velocity_max_under_0p5m_s"=>e["velocity_max_error_m_s"]<.5,
                    "theta_under_1e6K"=>e["theta_max_error_K"]<1e-6,
                    "energy_change_under_1percent"=>abs(native["energy"][end]/native["energy"][1]-1)<.01)
        result=Dict("status"=>completed ? "COMPLETE" : "PAUSED","checks"=>checks,"final_error"=>e,
                    "mass_relative_error"=>mass,"wall_seconds"=>elapsed,
                    "scope"=>"Fully coupled exact steady solid rotation: N64 H5 O6, R1e6m depth1e4m U10m/s tilted45deg, nonrotating planet, isentropic pressure balance with uniformtheta300K, no forcing or physical diffusion; same repaired solver and dt20. Native point-L2 retains redundant overlap; not an owned-volume norm. No extension of the turbulent research run.")
        open(io->TOML.print(io,result),joinpath(out,"RESULT.toml"),"w")
        println("SOLID_RESULT ",result)
    else
        error("Unknown mode")
    end
end
solid_main(ARGS[1],ARGS[2])
