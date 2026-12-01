using Oceananigans, CUDA, JLD2, TOML, Statistics, SHA, Dates
using Oceananigans.Models: ShallowWaterModel
using Oceananigans.Models.ShallowWaterModels: VectorInvariantFormulation
using Oceananigans.TimeSteppers: time_step!, update_state!
using Oceananigans.Architectures: architecture, on_architecture

const N=200
const L=28π
const DX=L/N
# One-turnover damping time at the axial two-thirds cutoff, on this FD grid.
const NU8=1/(4sin(π/3)^2/DX^2)^4

function stencil8()
    a=Dict((0,0)=>1)
    for _ in 1:4
        b=Dict{Tuple{Int,Int},Int}()
        for ((i,j),v) in a, (di,dj,w) in ((0,0,-4),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1))
            key=(i+di,j+dj); b[key]=get(b,key,0)+v*w
        end
        a=b
    end
    return Tuple((i,j,w) for ((i,j),w) in sort(collect(a)))
end
const STENCIL=stencil8()
@inline function hyper8(i,j,k,a,p)
    total=zero(eltype(a))
    for (di,dj,w) in p.stencil
        @inbounds total += w*a[i+di,j+dj,k]
    end
    return -p.coefficient*total
end
@inline forceu(i,j,k,grid,clock,fields,p)=hyper8(i,j,k,fields.u,p)
@inline forcev(i,j,k,grid,clock,fields,p)=hyper8(i,j,k,fields.v,p)

function build(arch,n,L,F; f=1.,nu=NU8)
    grid=RectilinearGrid(arch,Float64;size=(n,n),x=(0,L),y=(0,L),topology=(Periodic,Periodic,Flat),halo=(4,4))
    p=(coefficient=nu/(L/n)^8,stencil=STENCIL)
    forcing=(u=Forcing(forceu;discrete_form=true,parameters=p),v=Forcing(forcev;discrete_form=true,parameters=p))
    return ShallowWaterModel(grid;gravitational_acceleration=1/F^2,coriolis=FPlane(;f),
        formulation=VectorInvariantFormulation(),momentum_advection=VectorInvariant(),
        mass_advection=WENO(order=5),forcing)
end

function arrays(m)
    update_state!(m)
    return [Array(interior(q))[:,:,1] for q in (m.solution.u,m.solution.v,m.solution.h)]
end
function initialize!(m,dir,n=N)
    # Materialize the byte reinterpretation, then explicitly transfer to the model architecture.
    # Passing a host-backed ReinterpretArray into GPU broadcast is invalid.
    host=[reshape(copy(reinterpret(Float64,read(joinpath(dir,s*".bin")))),n,n,1) for s in ("u","v","h")]
    a=[on_architecture(architecture(m.grid),h) for h in host]
    set!(m;u=a[1],v=a[2],h=a[3]); update_state!(m)
    for (field,expected) in zip((m.solution.u,m.solution.v,m.solution.h),host)
        @assert Array(interior(field))==expected "initial-field transfer changed values"
    end
end
function savefields(dir,m)
    mkpath(dir)
    for (s,a) in zip(("u","v","h"),arrays(m))
        open(joinpath(dir,s*".bin"),"w") do io; write(io,a); end
    end
end
function checkpoint(file,m)
    temporary=file*".tmp"
    jldsave(temporary,IOStream;state=Oceananigans.prognostic_state(m))
    mv(temporary,file;force=true)
end
function advance!(m,target,F;factor=1.)
    dt=min(.30*DX/(8+2sqrt(2)/F),.5/(NU8*(8/DX^2)^4))*factor
    while m.clock.time<target-1e-10
        time_step!(m,min(dt,target-m.clock.time))
    end
    CUDA.functional() && CUDA.synchronize()
end
function checkstate(m,F)
    u,v,h=arrays(m)
    @assert all(x->all(isfinite,x),(u,v,h)) "non-finite state"
    @assert minimum(h)>.05 "depth gate failed"
    @assert maximum(h)<2. "fixed gravity CFL bound exceeded"
    @assert max(maximum(abs,u),maximum(abs,v))<4. "fixed velocity CFL bound exceeded"
    return minimum(h),maximum(h)
end
function checks(out,arch,init)
    println("CHECKS_START ",typeof(arch));flush(stdout)
    results=Dict{String,Any}()
    # Transverse shear is an exact nonlinear solution with f=0: only hyperdiffusion acts.
    n=32; box=2π; mode=7; rate=.1
    eig=(4sin(mode*π/n)^2/(box/n)^2)^4; nu=rate/eig
    m=build(arch,n,box,1.;f=0.,nu)
    set!(m;u=(x,y)->.01*cos(mode*y),v=0.,h=1.)
    a0=arrays(m)[1]
    dt=min(.005,.3/(nu*(8/(box/n)^2)^4)); steps=ceil(Int,1/dt)
    for _ in 1:steps; time_step!(m,1/steps); end
    a=arrays(m); err=maximum(abs,a[1]-a0*exp(-rate))/.01
    @assert err<1e-6
    @assert maximum(abs,a[3].-1)<1e-12
    results["hyper8_shear_relative_error"]=err
    println("DAMPING_CHECK_PASS error=",err);flush(stdout)
    # Constant velocity is in the nullspace of the eighth derivative.
    set!(m;u=.1,v=.2,h=1.); time_step!(m,.001)
    a=arrays(m); zeroerr=max(maximum(abs,a[1].-.1),maximum(abs,a[2].-.2))
    @assert zeroerr<1e-12
    results["constant_nullspace_error"]=zeroerr
    # Native restart and a short CPU/GPU comparison on actual turbulent fields.
    m=build(arch,N,L,.3); initialize!(m,joinpath(init,"G"))
    for _ in 1:10; time_step!(m,.001); end
    file=joinpath(out,"restart-check.jld2")
    println("RESTART_SAVE_START stream");flush(stdout)
    checkpoint(file,m)
    println("RESTART_SAVE_COMPLETE");flush(stdout)
    b=build(arch,N,L,.3)
    Oceananigans.restore_prognostic_state!(b,JLD2.load(file,"state")); update_state!(b)
    for _ in 1:10; time_step!(m,.001); time_step!(b,.001); end
    err=maximum(maximum(abs,x-y) for (x,y) in zip(arrays(m),arrays(b)))
    @assert err<1e-12
    results["restart_max_error"]=err
    println("RESTART_CHECK_PASS error=",err);flush(stdout)
    savefields(joinpath(out,"comparison"),m)
    open(joinpath(out,"checks.toml"),"w") do io; TOML.print(io,results); end
    println("CHECKS ",results); flush(stdout)
end

function run(out,arch,init,label,F)
    dir=joinpath(out,label); mkpath(dir)
    m=build(arch,N,L,F); initialize!(m,joinpath(init,label))
    savefields(joinpath(dir,"frames","0000"),m)
    open(joinpath(dir,"times.csv"),"w") do io; println(io,"frame,time");println(io,"0,0.0"); end
    println("TURBULENCE_START ",label);flush(stdout)
    start=time()
    for frame in 1:200
        advance!(m,frame*.5,F)
        hmin,hmax=checkstate(m,F)
        savefields(joinpath(dir,"frames",lpad(string(frame),4,'0')),m)
        open(joinpath(dir,"times.csv"),"a") do io;println(io,"$frame,$(m.clock.time)");end
        if frame%20==0
            checkpoint(joinpath(dir,"checkpoint.jld2"),m)
            println("PROGRESS $label t=$(m.clock.time) steps=$(m.clock.iteration) hmin=$hmin wall=$(time()-start)");flush(stdout)
        end
    end
    d=Dict("label"=>label,"F"=>F,"R"=>1.,"n"=>N,"L"=>L,"nu8"=>NU8,"tau_axial_two_thirds"=>1.,
        "t_final"=>m.clock.time,"steps"=>m.clock.iteration,"integration_seconds"=>time()-start,
        "source_sha256"=>bytes2hex(sha256(read(@__FILE__))),"julia"=>string(VERSION),
        "oceananigans"=>string(pkgversion(Oceananigans)),"job_id"=>get(ENV,"SLURM_JOB_ID","none"))
    open(joinpath(dir,"run.toml"),"w") do io;TOML.print(io,d);end
end

mode,init,out=ARGS[1:3]; mkpath(out)
arch=mode=="cpu" ? CPU() : GPU()
mode!="cpu" && (@assert CUDA.functional(); CUDA.allowscalar(false))
checks(out,arch,init)
if mode=="gpu"
    # Reuse the validated CPU reference; require field-level agreement before turbulence.
    cpu_dir=ARGS[4]
    err=maximum(maximum(abs,reinterpret(Float64,read(joinpath(out,"comparison",s*".bin"))) .-
                            reinterpret(Float64,read(joinpath(cpu_dir,"comparison",s*".bin")))) for s in ("u","v","h"))
    @assert err<1e-10 "CPU/GPU turbulent-state comparison failed"
    open(joinpath(out,"cpu_gpu_gate.toml"),"w") do io
        TOML.print(io,Dict("max_absolute_difference"=>err,"passed"=>true,"initial_transfer_exact"=>true))
    end
    println("CPU_GPU_GATE_PASS error=",err);flush(stdout)
    for (label,F) in (("F",.05),("G",.3)); run(out,arch,init,label,F); end
end
println("COMPLETE ",mode); flush(stdout)
