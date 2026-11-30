using Oceananigans,JLD2,TOML
const MR=Oceananigans.MultiRegion
function make_stencil(lon,lat,frame,loc)
 ij=MR.panel_fractional_indices(lon,lat,frame,loc);start=MR.interior_stencil_start(ij...,4,(204,76))
 isnothing(start) && return nothing
 i,j=start;wx=[MR.lagrange_weight(ij[1],i,4,a) for a=1:4];wy=[MR.lagrange_weight(ij[2],j,4,a) for a=1:4]
 (i,j,wx,wy)
end
function sample(A,st,k)
 isnothing(st) && return NaN
 i,j,wx,wy=st
 sum(wx[a]*wy[b]*A[i+a+4,j+b+4,k+5] for a=1:4,b=1:4)
end
function main()
 src,out=ARGS[1:2];mkpath(out);nx=length(ARGS)>2 ? parse(Int,ARGS[3]) : 256;ny=nx÷2;levels=[1,4,8]
 frame=MR.panel_frame(MR.yin_yang_panel_face_coordinates((192,64),6)...)
 lon=[-180+(i-.5)*360/nx for i=1:nx];lat=[-90+(j-.5)*180/ny for j=1:ny]
 owner=[MR.yin_yang_owned(x,y) ? 1. : 2. for x in lon,y in lat]
 write(joinpath(out,"owner.bin"),owner)
 coords=[(r==1 ? (x,y) : MR.yin_yang_transform(x,y)) for x in lon,y in lat,r in 1:2]
 stc=[make_stencil(coords[i,j,r]...,frame,(Center(),Center())) for i=1:nx,j=1:ny,r=1:2]
 stu=[make_stencil(coords[i,j,r]...,frame,(Face(),Center())) for i=1:nx,j=1:ny,r=1:2]
 stv=[make_stencil(coords[i,j,r]...,frame,(Center(),Face())) for i=1:nx,j=1:ny,r=1:2]
 available=sort([parse(Int,match(r"checkpoint_iteration(\d+)\.jld2$",p).captures[1])/5000 for p in readdir(src) if occursin(r"checkpoint_iteration\d+\.jld2$",p)])
 tests=sort(unique([available[argmin(abs.(available.-t))] for t in [0.,1.,2.,3.]]));reports=Dict{String,Any}[]
 for t in tests
  it=round(Int,t*5000);path=joinpath(src,"checkpoint_iteration$(it).jld2")
  jldopen(path,"r") do f
   ar=Dict(name=>f["simulation/model/fields/$name/data"].regional_objects for name in ("ρᵈ","ρqᵛ","ρθ","c","ρu","ρv"))
   values=Dict(name=>fill(NaN,nx,ny,3,2) for name in ("rho","c","theta","u","v"))
   for r in 1:2
    rho=ar["ρᵈ"][r].+ar["ρqᵛ"][r];c=ar["c"][r];theta=ar["ρθ"][r]./rho
    u=copy(ar["ρu"][r]);v=copy(ar["ρv"][r]);u[2:end,:,:]./=0.5.*(rho[1:end-1,:,:].+rho[2:end,:,:]);v[:,2:end,:]./=0.5.*(rho[:,1:end-1,:].+rho[:,2:end,:])
    for l=1:3,j=1:ny,i=1:nx
     k=levels[l];values["rho"][i,j,l,r]=sample(rho,stc[i,j,r],k);values["c"][i,j,l,r]=sample(c,stc[i,j,r],k);values["theta"][i,j,l,r]=sample(theta,stc[i,j,r],k)
     up=sample(u,stu[i,j,r],k);vp=sample(v,stv[i,j,r],k);psi=r==1 ? 0. : -MR.yin_yang_rotation_angle(lon[i],lat[j])
     values["u"][i,j,l,r]=MR.rotated_component(Val(1),up,vp,cos(psi),sin(psi));values["v"][i,j,l,r]=MR.rotated_component(Val(2),up,vp,cos(psi),sin(psi))
    end
   end
   for (name,A) in values;write(joinpath(out,"$(name)_$(it).bin"),A);end
   println("EXPORTED_DUAL_PANEL ",t);flush(stdout)
  end
 end
 open(io->TOML.print(io,Dict("shape"=>[nx,ny,3,2],"times_aU"=>tests,"heights_m"=>[625.,4375.,9375.],"source"=>src,"method"=>"Each panel independently interpolated at identical geographic points using production 4x4 stencil and rotation; NaN marks unavailable donor stencil, not failed source values.")),joinpath(out,"metadata.toml"),"w")
end
main()
