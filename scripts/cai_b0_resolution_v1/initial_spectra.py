from pathlib import Path
import json,h5py,numpy as np
root=Path.cwd();out=root/'runs/cai-b0-resolution-v1';cp=out/'source_t400.jld2'
n=512;nz=101;d=4/n;halo=6
k=np.fft.fftfreq(n)*n;K=np.sqrt(k[:,None]**2+k[None,:]**2);bins=np.rint(K).astype(int);shell=np.arange(bins.max()+1)
def spec(a):
 a=a-a.mean();f=np.fft.fft2(a)/(n*n);return np.bincount(bins.ravel(),weights=abs(f).ravel()**2,minlength=len(shell))
with h5py.File(cp) as h:
 f=h['simulation/model/fields'];read=lambda key,z:f[key+'/data'][z+halo,halo:halo+n,halo:halo+n]
 profiles=[];means={key:np.zeros(len(shell)) for key in ('velocity','w','zeta')}
 for iz in range(nz):
  r=read('ρᵈ',iz);uf=read('ρu',iz)/(.5*(r+np.roll(r,1,axis=1)));vf=read('ρv',iz)/(.5*(r+np.roll(r,1,axis=0)))
  rlo=r if iz==0 else .5*(r+read('ρᵈ',iz-1));rhi=r if iz==nz-1 else .5*(r+read('ρᵈ',iz+1))
  wf=.5*(read('ρw',iz)/rlo+read('ρw',iz+1)/rhi)
  u=.5*(uf+np.roll(uf,-1,axis=1));v=.5*(vf+np.roll(vf,-1,axis=0))
  zeta=(vf-np.roll(vf,1,axis=1))/d-(uf-np.roll(uf,1,axis=0))/d
  spectra={'velocity':spec(u)+spec(v)+spec(wf),'w':spec(wf),'zeta':spec(zeta)}
  for key,s in spectra.items():means[key]+=s/nz
  profiles.append({'z':(iz+.5)/nz,'wrms':float(np.std(wf)),'w_peak_k':int(np.argmax(spectra['w'][1:])+1),'zeta_fraction_lambda_le_4dx':float(spectra['zeta'][shell>=128].sum()/spectra['zeta'].sum())})
peak=int(np.argmax(means['w'][1:])+1);ell=4/peak;wrms=float(np.sqrt(means['w'].sum()));turnover=ell/wrms
report={'checkpoint':str(cp),'time':400,'grid':[512,512,101],'horizontal_spectrum':'radial shells, per-plane means removed; zeta at native horizontal corners','w_peak_k':peak,'convective_wavelength':ell,'cells_per_convective_wavelength_512':512/peak,'cells_per_convective_wavelength_256':256/peak,'wrms':wrms,'turnover_wavelength_over_wrms':turnover,'duration_proposal':float(np.ceil(5*turnover)), 'spectra':{key:s.tolist() for key,s in means.items()},'profiles':profiles,'cutoff_fractions':{key:{'fine_lambda_le_4dx':float(s[shell>=128].sum()/s.sum()),'coarse_lambda_le_4dx':float(s[shell>=64].sum()/s.sum())} for key,s in means.items()}}
(out/'initial-spectra.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ('spectra','profiles')},indent=2),flush=True)
