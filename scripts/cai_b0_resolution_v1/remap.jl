# Conservative horizontal restriction of cell volumes and momentum dual volumes.
function restrict_xy(a,name)
    nx,ny,nz=size(a);@assert iseven(nx)&&iseven(ny)
    if name in (:ρu,:ρv)
        # Coarse face dual volume overlaps 1/4,1/2,1/4 fine dual volumes along its normal.
        axis=name==:ρu ? 1 : 2
        delta=axis==1 ? (1,0,0) : (0,1,0)
        aa = 0.25 .* circshift(a,delta) .+ 0.5 .* a .+ 0.25 .* circshift(a,map(-,delta))
        return axis==1 ? 0.5 .*(aa[1:2:end,1:2:end,:].+aa[1:2:end,2:2:end,:]) : 0.5 .*(aa[1:2:end,1:2:end,:].+aa[2:2:end,1:2:end,:])
    end
    0.25 .*(a[1:2:end,1:2:end,:].+a[2:2:end,1:2:end,:].+a[1:2:end,2:2:end,:].+a[2:2:end,2:2:end,:])
end
function remap_into!(m,path,ns,nz,t)
    f=Oceananigans.prognostic_fields(m);conservation=Dict{String,Float64}()
    jldopen(path,"r") do h
        @assert abs(h["simulation/model/clock"].time-t)<1e-9
        for key in keys(f)
            raw=h["simulation/model/fields/$(key)/data"]
            zz=key==:ρw ? nz+1 : nz
            a=raw[7:6+ns,7:6+ns,7:6+zz];b=restrict_xy(a,key)
            @assert size(b)==size(interior(f[key]))
            err=abs(mean(b)-mean(a))/max(maximum(abs,a),1.);@assert err<1e-12
            conservation[string(key)]=err;set!(f[key],b)
        end
    end
    m.clock.time=t;m.clock.iteration=0
    Oceananigans.TimeSteppers.update_state!(m)
    @assert minimum(interior(density_field(m)))>0 && minimum(interior(m.temperature))>0
    conservation
end
