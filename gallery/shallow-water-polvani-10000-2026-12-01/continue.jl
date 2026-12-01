println("LOADING_MODEL");flush(stdout)
include("core.jl")
println("MODEL_LOADED");flush(stdout)

function restore_case(parent,label,F,arch)
    meta=TOML.parsefile(joinpath(parent,label,"run.toml"))
    @assert meta["n"]==N && meta["L"]==L && meta["F"]==F && meta["nu8"]==NU8
    @assert meta["t_final"]==1000.
    m=build(arch,N,L,F)
    Oceananigans.restore_prognostic_state!(m,JLD2.load(joinpath(parent,label,"checkpoint.jld2"),"state"))
    update_state!(m)
    @assert m.clock.time==1000. && m.clock.iteration==meta["steps"]
    for (s,a) in zip(("u","v","h"),arrays(m))
        expected=reshape(reinterpret(Float64,read(joinpath(parent,label,"frames","0180",s*".bin"))),N,N)
        @assert a==expected "checkpoint differs from saved t1000 field"
    end
    checkstate(m,F)
    return m
end

function continuation_checks(parent,out,arch,cpu)
    result=Dict{String,Any}()
    for (label,F) in (("F",.05),("G",.3))
        println("CHECK_START $label");flush(stdout)
        m=restore_case(parent,label,F,arch)
        file=joinpath(out,"check-$label.jld2")
        checkpoint(file,m)
        b=build(arch,N,L,F)
        Oceananigans.restore_prognostic_state!(b,JLD2.load(file,"state"));update_state!(b)
        # Exercise the actual continuation stepping function across one original output interval.
        advance!(m,1000.5,F);advance!(b,1000.5,F)
        err=maximum(maximum(abs,x-y) for (x,y) in zip(arrays(m),arrays(b)))
        @assert err<1e-12 "serialized restart changed continuation"
        checkstate(m,F)
        savefields(joinpath(out,"comparison",label),m)
        result[label*"_restart_max_error"]=err
        if cpu!==nothing
            difference=maximum(maximum(abs,reinterpret(Float64,read(joinpath(out,"comparison",label,s*".bin"))) .-
                reinterpret(Float64,read(joinpath(cpu,"comparison",label,s*".bin")))) for s in ("u","v","h"))
            @assert difference<1e-10 "CPU/GPU continuation mismatch"
            result[label*"_cpu_gpu_max_error"]=difference
        end
        println("CONTINUATION_CHECK_PASS $label ",result);flush(stdout)
    end
    result["checkpoint_fields_exact"]=true
    result["parent_time"]=1000.
    result["source_sha256"]=bytes2hex(sha256(read(@__FILE__)))
    result["core_sha256"]=bytes2hex(sha256(read(joinpath(@__DIR__,"core.jl"))))
    open(joinpath(out,"checks.toml"),"w") do io;TOML.print(io,result);end
end

function continue_case(parent,out,arch,label,F)
    m=restore_case(parent,label,F,arch)
    dir=joinpath(out,label);mkpath(dir)
    savefields(joinpath(dir,"frames","0000"),m)
    open(joinpath(dir,"times.csv"),"w") do io;println(io,"frame,time");println(io,"0,1000.0");end
    start=time()
    # Preserve every original 0.5-time integration boundary; only file cadence changes.
    for interval in 1:18000
        advance!(m,1000+interval*.5,F)
        hmin,hmax=checkstate(m,F)
        if interval%10==0
            frame=div(interval,10)
            savefields(joinpath(dir,"frames",lpad(string(frame),4,'0')),m)
            open(joinpath(dir,"times.csv"),"a") do io;println(io,"$frame,$(m.clock.time)");end
        end
        if interval%100==0
            checkpoint(joinpath(dir,"checkpoint.jld2"),m)
            open(joinpath(dir,"checkpoint-meta.toml"),"w") do io
                TOML.print(io,Dict("time"=>m.clock.time,"steps"=>m.clock.iteration,
                    "frame"=>div(interval,10),"label"=>label,"F"=>F,
                    "source_sha256"=>bytes2hex(sha256(read(@__FILE__)))))
            end
            println("PROGRESS $label t=$(m.clock.time) steps=$(m.clock.iteration) hmin=$hmin wall=$(time()-start)");flush(stdout)
        end
    end
    meta=Dict("label"=>label,"F"=>F,"R"=>1.,"n"=>N,"L"=>L,"nu8"=>NU8,
        "t_start"=>1000.,"t_final"=>m.clock.time,"steps"=>m.clock.iteration,
        "integration_seconds"=>time()-start,"frame_interval"=>5.,"state_check_interval"=>.5,
        "checkpoint_interval"=>50.,"parent_job"=>"2518947",
        "parent_checkpoint_sha256"=>bytes2hex(sha256(read(joinpath(parent,label,"checkpoint.jld2")))),
        "source_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "core_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"core.jl")))),
        "julia"=>string(VERSION),"oceananigans"=>string(pkgversion(Oceananigans)),
        "job_id"=>get(ENV,"SLURM_JOB_ID","none"))
    open(joinpath(dir,"run.toml"),"w") do io;TOML.print(io,meta);end
end

function main(args)
    println("CONTINUATION_MAIN_START");flush(stdout)
    mode,parent,out=args[1:3]
    @assert mode in ("cpu","gpu")
    mkpath(out)
    arch=mode=="cpu" ? CPU() : GPU()
    if mode=="gpu";@assert CUDA.functional();CUDA.allowscalar(false);end
    cpu=mode=="gpu" ? args[4] : nothing
    if cpu!==nothing
        receipt=TOML.parsefile(joinpath(cpu,"checks.toml"))
        @assert receipt["checkpoint_fields_exact"]
        @assert receipt["source_sha256"]==bytes2hex(sha256(read(@__FILE__)))
        @assert receipt["core_sha256"]==bytes2hex(sha256(read(joinpath(@__DIR__,"core.jl"))))
    end
    continuation_checks(parent,out,arch,cpu)
    if mode=="gpu"
        selection=length(args)>=5 ? args[5] : "both"
        @assert selection in ("F","G","both")
        for (label,F) in (("F",.05),("G",.3))
            if selection=="both" || selection==label;continue_case(parent,out,arch,label,F);end
        end
    end
    println("COMPLETE ",mode);flush(stdout)
end
main(ARGS)
