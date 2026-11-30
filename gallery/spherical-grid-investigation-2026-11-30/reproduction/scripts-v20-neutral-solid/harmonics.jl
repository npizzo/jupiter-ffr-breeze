# Candidate initializer for the next stage. Not used by the active validation.
# Real orthonormal Condon--Shortley harmonics: n*n+1 is m0, followed by cos/sin pairs.
function scalar_weights(coefficients)
    ntuple(length(coefficients)) do i
        n=isqrt(i-1)
        offset=i-n*n-1
        m=(offset+1)÷2
        ratio=1.
        for j in n-m+1:n+m;ratio/=j;end
        norm=sqrt((2n+1)/(4π)*ratio)*(m==0 ? 1. : sqrt(2.))
        coefficients[i]*norm
    end
end
function streamfunction_weights(coefficients)
    weights=scalar_weights(coefficients)
    ntuple(length(weights)) do i
        n=isqrt(i-1)
        n==0 ? 0. : -weights[i]/(n*(n+1))
    end
end

function harmonic_flow(λ,φ,weights::NTuple{K,Float64}) where K
    nmax=isqrt(K)-1
    # Geographic bases are undefined at a pole; the regular physical vector
    # is obtained from the limiting geographic components before panel rotation.
    latitude=clamp(φ,-90+1e-7,90-1e-7)
    s,c=sind(latitude),cosd(latitude)
    ψ,u,v=0.,0.,0.
    for m in 0:nmax
        P=1.;D=0.
        for j in 1:m
            D=-(2j-1)*(-s*P+c*D)
            P=-(2j-1)*c*P
        end
        previousP,previousD=0.,0.
        for n in m:nmax
            if n>m
                nextP=((2n-1)*s*P-(n+m-1)*previousP)/(n-m)
                nextD=((2n-1)*(c*P+s*D)-(n+m-1)*previousD)/(n-m)
                previousP,previousD=P,D
                P,D=nextP,nextD
            end
            n==0 && continue
            if m==0
                q=weights[n*n+1]
                ψ+=q*P;u-=q*D
            else
                qc,qs=weights[n*n+2m],weights[n*n+2m+1]
                cm,sm=cosd(m*λ),sind(m*λ)
                q=qc*cm+qs*sm
                ψ+=q*P;u-=q*D;v+=m*P*(-qc*sm+qs*cm)/c
            end
        end
    end
    return ψ,u,v
end
