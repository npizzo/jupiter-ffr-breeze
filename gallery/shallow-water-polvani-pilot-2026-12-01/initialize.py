"""Run on Unity. Nonlinear-balance initialization for a Polvani-style pilot.

Convention: u=(-psi_y+chi_x, psi_x+chi_y), J(a,b)=a_x*b_y-a_y*b_x.
We derive the omega solve from the physical vorticity and continuity equations,
rather than transcribing the ambiguous signs/symbols in printed equation 2.5.
psi_t = lap^-1[-J(psi,zeta)-delta/R-div(zeta grad chi)].
h = psi + 2 R lap^-1 J(psi_x,psi_y), where total depth is 1+F^2/R*h.
The fixed-point equation enforces lap(h_t+J(psi,h)+div(h grad chi)+B/R*delta)=0.
No claim of identical unpublished seed, dissipation coefficient or author code.
"""
import numpy as np
import json, pathlib, sys, hashlib

out=pathlib.Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
n=200; L=28*np.pi; dx=L/n; seed=20261201
ki=np.fft.fftfreq(n)*n
kx=ki[:,None]/14; ky=ki[None,:]/14; k2=kx*kx+ky*ky
mask=(abs(ki[:,None])<n/3)&(abs(ki[None,:])<n/3)
inv=np.zeros_like(k2); np.divide(-1,k2,out=inv,where=k2!=0)
def ft(a): return np.fft.fft2(a)
def real(a): return np.fft.ifft2(a).real
def filt(a): return real(ft(a)*mask)
def D(a,axis): return real(1j*(kx if axis==0 else ky)*ft(a))
def lap(a): return real(-k2*ft(a))
def ilap(a): return real(inv*ft(a))
def J(a,b): return filt(D(a,0)*D(b,1)-D(a,1)*D(b,0))
def div(a,b): return D(filt(a),0)+D(filt(b),1)
def rms(a): return float(np.sqrt(np.mean(a*a)))
def norm(a): return float(np.max(abs(a)))
def shift(a,x,y): return real(ft(a)*np.exp(1j*(kx*x+ky*y)))

# Hermitian random phases, deterministic seed; exact per-mode Eq. 2.6 shape.
rng=np.random.default_rng(seed); noise=ft(rng.normal(size=(n,n)))
phases=noise/np.maximum(abs(noise),1e-100)
kr=np.sqrt(k2)*14
shape=np.zeros_like(kr); nz=kr>0
shape[nz]=np.exp(12.5*np.log(kr[nz])-25*np.log(kr[nz]+14))
amp=np.zeros_like(kr); amp[nz]=np.sqrt(2*shape[nz]/k2[nz])
psi0=real(phases*amp*mask)
psi0/=np.sqrt(np.mean(D(psi0,0)**2+D(psi0,1)**2))

def balance(psi,F):
    R=1.; B=1/F**2; z=lap(psi)
    h=psi+2*R*ilap(J(D(psi,0),D(psi,1)))
    chi=np.zeros_like(psi)
    omega_inv=np.zeros_like(k2)
    np.divide(-R,k2*(1+B*k2),out=omega_inv,where=k2!=0)
    def rhs(c):
        divz=div(z*D(c,0),z*D(c,1))
        psit=ilap(-J(psi,z)-lap(c)/R-divz)
        jt=J(D(psit,0),D(psi,1))+J(D(psi,0),D(psit,1))
        return -J(psi,z)+2*R*jt-divz+lap(J(psi,h))+lap(div(h*D(c,0),h*D(c,1))),psit,jt
    for it in range(1,401):
        target=real(omega_inv*ft(rhs(chi)[0]))
        err=norm(target-chi)/max(norm(target),1e-30)
        chi=.5*chi+.5*target
        if err<1e-10: break
    assert err<1e-8,(F,err)
    _,psit,jt=rhs(chi)
    ht=psit+2*R*ilap(jt)
    cont=ht+J(psi,h)+div(h*D(chi,0),h*D(chi,1))+B/R*lap(chi)
    residual=rms(cont)/max(rms(ht),1e-30)
    assert residual<1e-7,(F,residual)
    u=-D(psi,1)+D(chi,0); v=D(psi,0)+D(chi,1)
    return u,v,1+F*F*h,dict(iterations=it,relative_iteration_error=err,
        continuity_balance_relative_residual=residual,chi_psi_rms=rms(chi)/rms(psi),
        nonlinear_balance_relative_residual=rms(lap(h)-lap(psi)-2*J(D(psi,0),D(psi,1)))/rms(lap(psi)),
        divergent_kinetic_fraction=float(np.mean(D(chi,0)**2+D(chi,1)**2)/np.mean(u*u+v*v)))

for label,F in [('F',.05),('G',.30)]:
    psi=psi0.copy()
    for outer in range(6):
        u,v,h,info=balance(psi,F)
        speed=np.sqrt(np.mean(u*u+v*v))
        if abs(speed-1)<1e-10: break
        psi/=speed
    assert abs(speed-1)<1e-8
    dest=out/label; dest.mkdir(exist_ok=True)
    for name,a in [('u',shift(u,0,dx/2)),('v',shift(v,dx/2,0)),('h',shift(h,dx/2,dx/2))]:
        np.asarray(a,dtype='<f8').flatten(order='F').tofile(dest/(name+'.bin'))
    z=D(v,0)-D(u,1)
    info.update(label=label,R=1.,F=F,B=1/F**2,n=n,L=L,seed=seed,speed_rms=float(speed),
        u_rms=rms(u),v_rms=rms(v),hmin=float(h.min()),hmax=float(h.max()),
        zeta_skewness=float(np.mean(z**3)/np.mean(z*z)**1.5),
        spectral_mode_peak=14,spectrum='per-mode k^(25/2)/(k+14)^25',
        source_sha256=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    assert h.min()>.2
    (dest/'initialization.json').write_text(json.dumps(info,indent=2))
    print(json.dumps(info),flush=True)
