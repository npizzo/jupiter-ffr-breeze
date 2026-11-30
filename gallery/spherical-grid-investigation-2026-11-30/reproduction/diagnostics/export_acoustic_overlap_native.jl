using JLD2,TOML,Oceananigans
function main()
 source,dest=ARGS;H=5;O=6;np=joinpath(dirname(dest),"native-panels");mkpath(np);records=Dict{String,Any}[];dims=Int[]
 for path in sort(filter(p->occursin(r"checkpoint_iteration\d+\.jld2$",p),readdir(source;join=true));by=p->parse(Int,match(r"iteration(\d+)",p).captures[1]))
  it=parse(Int,match(r"iteration(\d+)",path).captures[1]);t=it*20.
  jldopen(path,"r") do f
   arrays=Dict(n=>f["simulation/model/fields/$n/data"].regional_objects for n in ("ρᵈ","ρqᵛ","ρu","ρv","ρw","ρθ","c"))
   for r in 1:2
    fullrho=arrays["ρᵈ"][r].+arrays["ρqᵛ"][r];Nx,Ny,Nz=size(fullrho).-2H;ix=H+1:H+Nx;iy=H+1:H+Ny;iz=H+1:H+Nz
    rho=fullrho[ix,iy,iz];theta=arrays["ρθ"][r][ix,iy,iz]./rho;c=arrays["c"][r][ix,iy,iz]
    pu=arrays["ρu"][r];pv=arrays["ρv"][r];pw=arrays["ρw"][r]
    u=(pu[ix,iy,iz].+pu[ix.+1,iy,iz])./(2rho);v=(pv[ix,iy,iz].+pv[ix,iy.+1,iz])./(2rho);w=(pw[ix,iy,iz].+pw[ix,iy,iz.+1])./(2rho)
    finite=all(all(isfinite,a) for a in (rho,theta,c,u,v,w));isempty(dims)&&append!(dims,[Nx,Ny,3])
    rec=Dict{String,Any}("time_aU"=>t/1e5,"panel"=>r,"finite"=>finite,"nonfinite_density_cells"=>count(!isfinite,rho),"nonpositive_density_cells"=>count(x->x<=0,rho))
    if finite
     speed=hypot.(u,v)
     merge!(rec,Dict("rho_min"=>minimum(rho),"rho_max"=>maximum(rho),"theta_error_K"=>maximum(abs,theta.-300),"max_horizontal_speed"=>maximum(speed),"max_abs_w"=>maximum(abs,w),"max_vertical_advective_CFL_proxy"=>maximum(abs,w)*20/1250,"speed_max_core"=>maximum(speed[O+1:end-O,O+1:end-O,:]),"w_max_core"=>maximum(abs,w[O+1:end-O,O+1:end-O,:])))
     for (name,a) in (("rho",rho),("theta",theta),("u_proxy",u),("v_proxy",v),("w_proxy",w));open(io->write(io,Float64.(a[:,:,[1,4,8]])),joinpath(np,"$(name)_$(it)_$(r).bin"),"w");end
    end
    push!(records,rec)
   end
  end
 end
 open(io->TOML.print(io,Dict("records"=>records,"shape"=>dims,"halo"=>H,"overlap"=>O,"heights_m"=>[625.,4375.,9375.],"proxy_note"=>"Native cell-centered momentum/density speed proxy; all overlap cells retained.")),joinpath(np,"audit.toml"),"w")
 println("NATIVE_OVERLAP_VALIDATION_AUDIT_COMPLETE");flush(stdout)
end
main()
