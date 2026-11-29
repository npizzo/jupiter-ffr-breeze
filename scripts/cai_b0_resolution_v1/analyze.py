"""On-Unity spectral and coarse-grained transfer comparison; no claim of an exact discrete budget."""
from pathlib import Path
import numpy as np,h5py,json,csv,sys,tomllib

def transfer(r,u,p,kc=4):
    nz,n,_=r.shape;k=np.fft.fftfreq(n)*n;K2=k[:,None]**2+k[None,:]**2;G=np.exp(-.5*K2/kc**2)
    def filt(a):return np.fft.ifft2(np.fft.fft2(a,axes=(-2,-1))*G,axes=(-2,-1)).real
    def grad(a,j):
        if j==2:return np.gradient(a,1/nz,axis=0,edge_order=2)
        wave=(k[None,:] if j==0 else k[:,None])*(2*np.pi/4)
        return np.fft.ifft2(np.fft.fft2(a,axes=(-2,-1))*(1j*wave),axes=(-2,-1)).real
    rb=filt(r);assert rb.min()>0;ut=[filt(r*a)/rb for a in u];ub=[filt(a) for a in u];pb=filt(p)
    pi=np.zeros_like(r);lam=np.zeros_like(r)
    for j in range(3):
        lam+=grad(pb,j)*(filt(r*u[j])-rb*ub[j])/rb
        for i in range(3):pi-=rb*grad(ut[i],j)*(filt(r*u[i]*u[j])/rb-ut[i]*ut[j])
    return float(pi.mean()),float(lam.mean()),float(np.mean(.5*rb*sum(a*a for a in ut)))

def selftest():
    n=16;nz=8;x=(np.arange(n)+.5)*4/n;y=x;z=(np.arange(nz)+.5)/nz
    Z,Y,X=np.meshgrid(z,y,x,indexing='ij');r=1+.1*np.cos(2*np.pi*X/4);p=2+.1*np.sin(2*np.pi*Y/4)
    u=[np.sin(2*np.pi*Y/4)+.3*np.cos(4*np.pi*X/4),np.cos(2*np.pi*X/4)+.2*np.sin(4*np.pi*Y/4),.1*np.sin(np.pi*Z)*np.cos(2*np.pi*X/4)]
    a=transfer(r,u,p);b=transfer(r,[-v for v in u],p);c=transfer(r,[u[0]+.7,u[1]-.3,u[2]],p)
    assert np.allclose(a[:2],-np.array(b[:2]),atol=1e-12)
    assert np.allclose(a[:2],c[:2],atol=1e-12)
    d=transfer(r,[np.ones_like(r),2*np.ones_like(r),np.zeros_like(r)],p);assert max(abs(d[0]),abs(d[1]))<1e-12
    print('TRANSFER_SELFTEST_PASS',flush=True)

def analyze(src):
    rows=[];specs=[]
    for file in sorted(src.glob('full_*.jld2')):
        with h5py.File(file) as h:
            t=float(h['t'][()]);r=h['density'][:].astype(float);T=h['temperature'][:].astype(float)
            uf=h['u_face'][:].astype(float);vf=h['v_face'][:].astype(float);wf=h['w_face'][:].astype(float)
        nz,n,_=r.shape;d=4/n;u=.5*(uf+np.roll(uf,-1,axis=2));v=.5*(vf+np.roll(vf,-1,axis=1));w=.5*(wf[:-1]+wf[1:]);p=r*T
        q=(vf-np.roll(vf,1,axis=2))/d-(uf-np.roll(uf,1,axis=1))/d
        k=np.fft.fftfreq(n)*n;K=np.sqrt(k[:,None]**2+k[None,:]**2);bins=np.rint(K).astype(int);shell=np.arange(bins.max()+1)
        def spec(a):
            f=np.fft.fft2(a-a.mean(axis=(-2,-1),keepdims=True),axes=(-2,-1))/(n*n)
            return np.bincount(bins.ravel(),weights=np.mean(abs(f)**2,axis=0).ravel(),minlength=len(shell))
        S={'velocity':spec(u)+spec(v)+spec(w),'w':spec(w),'zeta':spec(q)}
        row={'time':t,'wrms':float(np.std(w)),'urms':float(np.sqrt(np.mean(u*u+v*v+w*w))),'enthalpy_mid':float(np.mean(2.5*r[nz//2]*w[nz//2]*T[nz//2])),'peak_w_k':int(np.argmax(S['w'][1:])+1),'median_w_k':int(np.searchsorted(np.cumsum(S['w']),.5*S['w'].sum()))}
        for key,s in S.items():
            row[key+'_cutoff_fraction']=float(s[shell>=n/4].sum()/s.sum());row[key+'_common_variance']=float(s[(shell>0)&(shell<=32)].sum())
            row[key+'_last_octave_fraction']=float(s[shell>=n/2].sum()/s.sum())
        for kc in (2,4):
            pi,lam,ke=transfer(r,[u,v,w],p,kc);row.update({f'Pi{kc}':pi,f'Lambda{kc}':lam,f'transfer{kc}':pi+lam,f'filtered_ke{kc}':ke})
        rows.append(row);specs.append({'time':t,**{k:s.tolist() for k,s in S.items()}})
        print(src.parent.name,t,'analyzed',flush=True)
    assert len(rows)>=3
    path=src.parent/'resolution-diagnostics.csv'
    with path.open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    (src.parent/'spectra.json').write_text(json.dumps(specs))
    (src.parent/'analysis.json').write_text(json.dumps({'status':'ANALYZED','frames':len(rows),'time_end':rows[-1]['time'],'transfer_definition':'Positive Pi+Lambda denotes forward transfer across horizontal Gaussian filter. Full 3D velocity and gradients; horizontal smoothing kc=2,4. Offline continuum coarse-graining estimate, not closed native discrete budget.','spectra':'Horizontal radial shell variances, plane means removed; native corner zeta.','branch':tomllib.loads((src/'metadata.toml').read_text()).get('branch','validation')},indent=2))

if __name__=='__main__':
    if sys.argv[1]=='selftest':selftest()
    else:analyze(Path(sys.argv[1]))
