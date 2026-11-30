using Oceananigans, SparseArrays, LinearAlgebra, TOML
using Oceananigans.Utils: getregion
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Operators: ∂xᶠᶜᶜ, ∂yᶜᶠᶜ, div_xyᶜᶜᶜ

# Diagnostic-only alternative: interpolate both physical normal boundary faces.
import Oceananigans.MultiRegion as MR
const SYMMETRIC_EXCHANGE = Ref(false)
@eval MR begin
function YinYangInterpolation(arch, FT, (λᶠ, φᶠ), halo, s)
    frame = panel_frame(λᶠ, φᶠ)
    interior_size = (length(λᶠ)-1,length(φᶠ)-1)
    function table(receiver_location, donor_location)
        receivers = halo_nodes(interior_size, halo)
        if Main.SYMMETRIC_EXCHANGE[]
            nx,ny=interior_size
            receiver_location[1] isa Face && append!(receivers,[(1,j) for j in 1:ny])
            receiver_location[2] isa Face && append!(receivers,[(i,1) for i in 1:nx])
            unique!(receivers)
        end
        donors=[donor_fractional_indices(i,j,frame,receiver_location,donor_location) for (i,j) in receivers]
        fractional_indices=[(i,j) for (i,j,_,_) in donors]
        ψ=[yin_yang_rotation_angle(λ,φ) for (_,_,λ,φ) in donors]
        return YinYangInterpolationTable(arch,FT,s,receivers,fractional_indices,ψ,interior_size)
    end
    F,C=Face(),Center()
    return YinYangInterpolation(table((C,C),(C,C)),table((F,C),(F,C)),table((C,F),(C,F)),
                                table((F,F),(F,F)),table((F,C),(C,F)),table((C,F),(F,C)))
end
end

function audit(N,s,out)
    grid=YinYangGrid(CPU(),Float64;size=(3N,N,1),z=(0,1),radius=1e6,halo=(3,3,3),stencil_width=s,overlap=3)
    p=CenterField(grid); u=XFaceField(grid); v=YFaceField(grid)
    ps=[getregion(p,r) for r in 1:2]; us=[getregion(u,r) for r in 1:2]; vs=[getregion(v,r) for r in 1:2]
    gs=[getregion(grid,r) for r in 1:2]; nx,ny,_=size(gs[1]); n=nx*ny; D=2n
    rows=Int[]; cols=Int[]; vals=Float64[]
    # Compose precisely the pressure-gradient, paired-vector exchange, and continuity operators.
    for col in 1:D
        foreach(x->fill!(parent(x),0),ps)
        r=div(col-1,n)+1; ij=mod(col-1,n); i=mod(ij,nx)+1; j=div(ij,nx)+1
        ps[r][i,j,1]=1
        fill_halo_regions!(p)
        for q in 1:2, j in 1:ny, i in 1:nx
            us[q][i,j,1]=∂xᶠᶜᶜ(i,j,1,gs[q],ps[q])
            vs[q][i,j,1]=∂yᶜᶠᶜ(i,j,1,gs[q],ps[q])
        end
        fill_halo_regions!((u,v))
        for q in 1:2, j in 1:ny, i in 1:nx
            a=div_xyᶜᶜᶜ(i,j,1,gs[q],us[q],vs[q])
            if a!=0
                push!(rows,(q-1)*n+(j-1)*nx+i);push!(cols,col);push!(vals,a)
            end
        end
    end
    L=sparse(rows,cols,vals,D,D)
    println("ASSEMBLED N=$N width=$s D=$D nnz=$(nnz(L))");flush(stdout)
    # For p_tt=c² Lp, sqrt(lambda) is the continuous-time growth rate / sound speed.
    open(joinpath(out,"matrix-N$(N)-s$(s)-symmetric$(SYMMETRIC_EXCHANGE[]).txt"),"w") do io
        println(io,D," ",D," ",nnz(L))
        for (i,j,v) in zip(findnz(L)...);println(io,i," ",j," ",v);end
    end

end
mkpath(ARGS[1]); BLAS.set_num_threads(4)
for sym in (false,true)
    SYMMETRIC_EXCHANGE[]=sym
    audit(32,4,ARGS[1])
end
