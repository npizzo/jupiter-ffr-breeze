include("model.jl")
include("remap.jl")
include("run.jl")
function config()
    TOML.parsefile(joinpath(@__DIR__,"B0.toml"))
end
function readback(out)
    lines=readlines(joinpath(out,"diagnostics.csv"));@assert length(lines)>2
    @assert all(all(isfinite,parse.(Float64,split(l,','))) for l in lines[2:end])
    for f in filter(f->startswith(f,"frame_"),readdir(out))
        a=load(joinpath(out,f));@assert size(a["vorticity_slices"],3)==3
        @assert all(isfinite,a["vorticity_slices"]) && all(isfinite,a["tracer_slices"])
    end
    @assert !isempty(filter(f->startswith(f,"full_"),readdir(out)))
end
function validate(out,arch)
    c=merge(config(),Dict("nx"=>24,"ny"=>24,"nz"=>12,"stop_time"=>.02,"initial_dt"=>.001,"max_dt"=>.001,"diagnostic_interval"=>.01,"movie_interval"=>.01,"field_interval"=>.01,"checkpoint_interval"=>.02,"wall_seconds"=>1200.,"smooth_velocity"=>true,"budget_gate_start"=>.01))
    s,_=run_case(c,joinpath(out,"seed");arch)
    cp=only(readdir(joinpath(out,"seed/checkpoints");join=true));readback(joinpath(out,"seed"));s=nothing;GC.gc();arch isa GPU && CUDA.reclaim()
    coarse=merge(c,Dict("nx"=>12,"ny"=>12,"stop_time"=>.06,"remap_file"=>cp,"source_nx"=>24,"source_nz"=>12,"source_time"=>.02,"skip_initialization"=>true))
    a,_=run_case(merge(coarse,Dict("stop_time"=>.04)),joinpath(out,"coarse_first");arch)
    cp2=only(readdir(joinpath(out,"coarse_first/checkpoints");join=true))
    resumed=copy(coarse);delete!(resumed,"remap_file");resumed["restart_time"]=.04
    b,_=run_case(resumed,joinpath(out,"coarse_restart");arch,pickup=cp2)
    direct,_=run_case(coarse,joinpath(out,"coarse_direct");arch)
    fa=Oceananigans.prognostic_fields(direct.model);fb=Oceananigans.prognostic_fields(b.model)
    err=maximum(maximum(abs,Array(interior(fa[k])).-Array(interior(fb[k]))) for k in keys(fa));@assert err<1e-7
    for part in ("coarse_first","coarse_restart","coarse_direct");readback(joinpath(out,part));end
    # High-resolution production route (native pickup) also advances and writes all output types.
    fine=merge(c,Dict("stop_time"=>.04,"restart_time"=>.02,"skip_initialization"=>true))
    run_case(fine,joinpath(out,"fine_restart");arch,pickup=cp);readback(joinpath(out,"fine_restart"))
    # Restriction preserves constants, scalar means and each component of mean momentum.
    checks=Dict{String,Any}("restart_error"=>err)
    rng=MersenneTwister(22)
    for k in (:ρᵈ,:ρE,:ρu,:ρv,:ρw,:dye)
        a=rand(rng,24,24,12);b=restrict_xy(a,k);@assert abs(mean(a)-mean(b))<1e-14
        @assert maximum(abs,restrict_xy(ones(24,24,12),k).-1)<1e-14
    end
    checks["status"]="PASS";write_toml(joinpath(out,"DRIVER_PASS.toml"),checks)
end
function recover(c,path,out,arch)
    cfg=copy(c);clock=jldopen(h->h["simulation/model/clock"],path,"r")
    cfg["restart_time"]=Float64(clock.time);cfg["restart_iteration"]=clock.iteration;cfg["skip_initialization"]=true
    @assert cfg["restart_time"]<cfg["stop_time"]
    run_case(cfg,out;arch,pickup=path)
end
function recovery_check(out,arch)
    validate(joinpath(out,"base"),arch)
    cp=only(readdir(joinpath(out,"base/coarse_first/checkpoints");join=true))
    c=merge(config(),Dict("nx"=>12,"ny"=>12,"nz"=>12,"stop_time"=>.06,"initial_dt"=>.001,"max_dt"=>.001,"diagnostic_interval"=>.01,"movie_interval"=>.01,"field_interval"=>.01,"checkpoint_interval"=>.02,"wall_seconds"=>1200.,"budget_gate_start"=>.01))
    sim,meta=recover(c,cp,joinpath(out,"recovered"),arch);@assert meta["status"]=="COMPLETE";readback(joinpath(out,"recovered"))
    f=load(joinpath(out,"recovered/full_000000060.jld2"));ref=load(joinpath(out,"base/coarse_direct/full_000000060.jld2"))
    err=maximum(maximum(abs,f[k].-ref[k]) for k in ("u_face","v_face","w_face","temperature","density"));@assert err<1e-7
    write_toml(joinpath(out,"DRIVER_PASS.toml"),Dict("status"=>"PASS","recovery_restart_error"=>err))
end
function main()
    mode,out=ARGS[1:2];@assert !ispath(out);mkpath(out)
    if mode=="preflight"
        recovery_check(out,CPU())
    elseif mode=="production"
        @assert CUDA.functional();recovery_check(joinpath(out,"gpu_checks"),GPU());GC.gc();CUDA.reclaim()
        branch=ARGS[3];@assert branch in ("fine","coarse-fixed-length")
        c=config();c["stop_time"]=464.;c["diagnostic_interval"]=2.;c["movie_interval"]=2.;c["field_interval"]=4.;c["checkpoint_interval"]=4.;c["branch"]=branch
        # Same equations and time target. More frequent checkpoints protect the recovery.
        parent=joinpath(pwd(),"runs/cai-b0-resolution-v1",branch,"parent/checkpoints")
        path=joinpath(parent,branch=="fine" ? "checkpoint_iteration193138.jld2" : "checkpoint_iteration11235.jld2")
        if branch!="fine";c["nx"]=c["ny"]=256;c["deardorff_coefficient"]/=sqrt(2);end
        deadline=parse(Float64,strip(read(`python $(joinpath(@__DIR__,"allocation.py")) deadline`,String)))
        c["wall_seconds"]=deadline-time()-600;@assert c["wall_seconds"]>60
        sim,meta=recover(c,path,joinpath(out,"parent"),GPU())
        write_toml(joinpath(out,"OUTCOME.toml"),Dict("status"=>meta["status"],"branch"=>branch,"final_time"=>meta["final_time"],"checkpoint_source"=>path))
        @assert meta["status"]=="COMPLETE"
    else;error("Unknown mode");end
end
main()
