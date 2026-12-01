using Oceananigans
using Oceananigans.Models: ShallowWaterModel
using Oceananigans.Models.ShallowWaterModels: ConservativeFormulation, VectorInvariantFormulation
using Oceananigans.TimeSteppers: time_step!, update_state!
using CUDA, JLD2, TOML, Statistics, LinearAlgebra, SHA, Dates

function build(arch, form, n, kind; f=1.0, a=0.1)
    L = kind == "vortex" ? 12.0 : 2π
    grid = RectilinearGrid(arch, Float64; size=(n,n), x=(-L/2,L/2), y=(-L/2,L/2),
                           topology=(Periodic,Periodic,Flat), halo=(3,3))
    formulation = form == "conservative" ? ConservativeFormulation() : VectorInvariantFormulation()
    momentum = form == "conservative" ? UpwindBiased(order=5) : VectorInvariant()
    model = ShallowWaterModel(grid; gravitational_acceleration=1.0, coriolis=FPlane(;f),
                             formulation, momentum_advection=momentum, mass_advection=WENO(order=5))
    if kind == "rest"
        h=(x,y)->1.0; u=(x,y)->0.0; v=(x,y)->0.0
    elseif kind == "inertial"
        h=(x,y)->1.0; u=(x,y)->0.01; v=(x,y)->0.0
    elseif kind == "wave"
        h=(x,y)->1+1e-6*cos(x)
        u=(x,y)->1e-6*sqrt(2)*cos(x)
        v=(x,y)->1e-6*sin(x)
    elseif kind == "jet"
        h=(x,y)->1-0.05*sin(y)
        u=(x,y)->0.05*cos(y); v=(x,y)->0.0
    elseif kind == "vortex"
        h=(x,y)->1-f*a*exp(-(x*x+y*y)/2)-a*a/2*exp(-(x*x+y*y))
        u=(x,y)->-a*y*exp(-(x*x+y*y)/2)
        v=(x,y)-> a*x*exp(-(x*x+y*y)/2)
    else
        error("unknown fixture")
    end
    if form == "conservative"
        set!(model; h, uh=(x,y)->h(x,y)*u(x,y), vh=(x,y)->h(x,y)*v(x,y))
    else
        set!(model; h, u, v)
    end
    return model,L
end

function arrays(m)
    update_state!(m)
    return [Array(interior(q))[:,:,1] for q in (m.velocities.u,m.velocities.v,m.solution.h)]
end

function savefields(path, fs)
    mkpath(path)
    for (name,a) in zip(("u","v","h"),fs)
        open(joinpath(path,name*".bin"),"w") do io
            write(io,a)
        end
    end
end

function diagnose(fs,L)
    u,v,h=fs; n=size(h,1); dx=L/n
    uc=(u+circshift(u,(-1,0)))/2; vc=(v+circshift(v,(0,-1)))/2
    z=(v-circshift(v,(1,0)))/dx-(u-circshift(u,(0,1)))/dx
    e=mean(h.*(uc.^2+vc.^2)/2+(h.-1).^2/2)
    return Dict("mass"=>mean(h),"energy_centered_estimate"=>e,"hmin"=>minimum(h),
                "hmax"=>maximum(h),"zeta_rms"=>sqrt(mean(z.^2)),
                "finite"=>all(x->all(isfinite,x),fs))
end

function reference_error(m,kind,L)
    u,v,h=arrays(m); n=size(h,1); dx=L/n; t=m.clock.time
    xc=reshape(-L/2 .+ ((1:n).-0.5).*dx,:,1); xf=reshape(-L/2 .+ ((1:n).-1).*dx,:,1)
    yc=reshape(-L/2 .+ ((1:n).-0.5).*dx,1,:)
    if kind=="wave"
        ue=1e-6*sqrt(2).*cos.(xf.-sqrt(2)*t); ve=1e-6*sin.(xc.-sqrt(2)*t)
        he=1 .+1e-6*cos.(xc.-sqrt(2)*t)
        return sqrt(mean((u.-ue).^2)+mean((v.-ve).^2)+mean((h.-he).^2))/(1e-6*sqrt(2))
    elseif kind=="inertial"
        return sqrt(mean((u.-0.01*cos(t)).^2)+mean((v.+0.01*sin(t)).^2))/0.01
    elseif kind=="jet"
        return sqrt(mean((u.-0.05*cos.(yc)).^2)+mean(v.^2))/sqrt(mean((0.05*cos.(yc)).^2))
    elseif kind=="rest"
        return max(maximum(abs,u),maximum(abs,v),maximum(abs,h.-1))
    end
    return NaN
end

function integrate(m,T,L; frames=nothing)
    n=size(m.grid,1); steps=ceil(Int,T/min(0.02,0.15*(L/n)/1.3)); dt=T/steps
    t0=time_ns()
    for k in 1:steps
        time_step!(m,dt)
        if frames !== nothing && (k%max(1,steps÷50)==0 || k==steps)
            fs=arrays(m); @assert all(x->all(isfinite,x),fs) && minimum(fs[3])>0
            savefields(joinpath(frames,lpad(string(k),7,'0')),fs)
            open(joinpath(frames,"times.csv"),"a") do io
                println(io,"$k,$(m.clock.time)")
            end
        end
    end
    CUDA.functional() && CUDA.synchronize()
    return dt,steps,(time_ns()-t0)/1e9
end

function fixture(out,arch,form,n,kind; f=1.0,a=0.1,T=10.0,movie=false)
    id="$(form)_$(kind)_n$(n)_f$(f)_a$(a)"; path=joinpath(out,id); mkpath(path)
    println("START ",id); flush(stdout)
    m,L=build(arch,form,n,kind;f,a); fs0=arrays(m); savefields(joinpath(path,"initial"),fs0)
    dt,steps,wall=integrate(m,T,L;frames=movie ? joinpath(path,"frames") : nothing)
    fs=arrays(m); savefields(joinpath(path,"final"),fs)
    d0=diagnose(fs0,L); d1=diagnose(fs,L)
    d=Dict("id"=>id,"formulation"=>form,"kind"=>kind,"n"=>n,"L"=>L,"f"=>f,"a"=>a,
           "time"=>m.clock.time,"dt"=>dt,"steps"=>steps,"integration_seconds"=>wall,
           "initial"=>d0,"final"=>d1,"reference_relative_error"=>reference_error(m,kind,L),
           "mass_relative_drift"=>abs(d1["mass"]-d0["mass"])/d0["mass"])
    open(joinpath(path,"result.toml"),"w") do io; TOML.print(io,d); end
    println("DONE ",id," err=",d["reference_relative_error"]," mass=",d["mass_relative_drift"]," seconds=",wall);flush(stdout)
    return d
end

function restart_test(out,arch,form)
    m,L=build(arch,form,32,"vortex"); dt=0.01
    for k in 1:10; time_step!(m,dt); end
    file=joinpath(out,"restart_$(form).jld2")
    jldsave(file;state=Oceananigans.prognostic_state(m))
    b,_=build(arch,form,32,"vortex")
    Oceananigans.restore_prognostic_state!(b,JLD2.load(file,"state")); update_state!(b)
    for k in 1:10; time_step!(m,dt); time_step!(b,dt); end
    err=maximum(maximum(abs,x-y) for (x,y) in zip(arrays(m),arrays(b)))
    @assert m.clock.time==b.clock.time && m.clock.iteration==b.clock.iteration
    return Dict("formulation"=>form,"max_absolute_error"=>err,"pass"=>err<1e-12)
end

function main()
    mode,out=ARGS; mkpath(out)
    arch=mode=="gpu" ? GPU() : CPU()
    mode=="gpu" && (@assert CUDA.functional(); CUDA.allowscalar(false))
    receipt=Dict("mode"=>mode,"julia"=>string(VERSION),"oceananigans"=>string(pkgversion(Oceananigans)),
                 "utc"=>string(now(UTC)),"source_sha256"=>bytes2hex(sha256(read(@__FILE__))),
                 "slurm_job_id"=>get(ENV,"SLURM_JOB_ID","none"))
    open(joinpath(out,"environment.toml"),"w") do io; TOML.print(io,receipt); end
    results=Any[]; restarts=Any[]; failures=String[]
    for form in ("conservative","vector_invariant")
        cases=mode=="gpu" ? [("rest",32,1.0),("wave",64,2π/sqrt(2)),("jet",32,2.0),("vortex",64,10.0)] :
              [("rest",32,10.0),("inertial",32,2π),("wave",32,2π/sqrt(2)),("wave",64,2π/sqrt(2)),
               ("wave",128,2π/sqrt(2)),("jet",32,10.0),("jet",64,10.0),("vortex",64,10.0),("vortex",128,10.0)]
        for (kind,n,T) in cases
            try
                push!(results,fixture(out,arch,form,n,kind;T,movie=(mode=="cpu" && kind=="vortex" && n==128)))
            catch e
                push!(failures,"$form/$kind/$n: "*sprint(showerror,e,catch_backtrace())); println(last(failures)); flush(stdout)
            end
        end
        if mode=="cpu"
            for (f,a) in ((1.0,-0.1),(-1.0,-0.1))
                try
                    push!(results,fixture(out,arch,form,64,"vortex";f,a,T=10.0))
                catch e
                    push!(failures,"$form/mirror: "*sprint(showerror,e,catch_backtrace()))
                end
            end
        end
        try; push!(restarts,restart_test(out,arch,form))
        catch e; push!(failures,"$form/restart: "*sprint(showerror,e,catch_backtrace())); end
    end
    open(joinpath(out,"summary.toml"),"w") do io
        TOML.print(io,Dict("runs"=>results,"restart"=>restarts,"failures"=>failures,"complete"=>true))
    end
    println("SUITE_COMPLETE failures=",length(failures)); flush(stdout)
    isempty(failures) || exit(2)
end

main()
