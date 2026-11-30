from pathlib import Path
import sys,tomllib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
p=Path(sys.argv[1]);m=tomllib.loads((p/'metadata.toml').read_text());shape=m['shape'];nx,ny,nz,nr=shape;owner=np.fromfile(p/'owner.bin',dtype='<f8').reshape((nx,ny),order='F').astype(int)
old=p.parent/'fields';oldm=tomllib.loads((old/'metadata.toml').read_text());oldshape=oldm['shape']
lon=-180+(np.arange(nx)+.5)*360/nx;lat=-90+(np.arange(ny)+.5)*180/ny;area=np.broadcast_to(np.cos(np.deg2rad(lat))[None,:,None],(nx,ny,nz))
records=[];cache={}
for t in m['times_aU']:
 it=round(t*5000);f={name:np.fromfile(p/f'{name}_{it}.bin',dtype='<f8').reshape(shape,order='F') for name in ['rho','c','theta','u','v']}
 masks={k:np.isfinite(a[:,:,:,0])&np.isfinite(a[:,:,:,1]) for k,a in f.items()};r={'time_aU':t};merged={}
 for key,a in f.items():
  mask=masks[key];diff=a[:,:,:,0]-a[:,:,:,1];weight=area[mask];r[key+'_dual_panel_rms_difference']=float(np.sqrt(np.average(diff[mask]**2,weights=weight)));r[key+'_dual_panel_max_difference']=float(abs(diff[mask]).max());r[key+'_overlap_samples']=int(mask.sum())
  merged[key]=np.where(owner[:,:,None]==1,a[:,:,:,0],a[:,:,:,1]);assert np.isfinite(merged[key]).all()
  saved=np.fromfile(old/f'{key}_{it}.bin',dtype='<f8').reshape(oldshape,order='F')[:,:,[0,3,7]]
  r[key+'_owner_reconstruction_max_error']=float(abs(saved-merged[key]).max())
 # Production scalar interpolation must reproduce the saved map; this distinguishes diagnostics from remapping changes.
 assert r['rho_owner_reconstruction_max_error']<1e-10 and r['c_owner_reconstruction_max_error']<1e-10,r
 cache[t]=(f,merged);records.append(r)
 # Diagonal mask is generated from the actual library ownership function, never traced from the picture.
print(json.dumps(records,indent=2),flush=True)
fig,axs=plt.subplots(2,3,figsize=(15,8),layout='constrained')
difference_cmap=plt.get_cmap('RdBu_r').copy();difference_cmap.set_bad('#dddddd')
for j,t in enumerate([m['times_aU'][0],m['times_aU'][len(m['times_aU'])//2],m['times_aU'][-1]]):
 f,merged=cache[t];a=merged['c'][:,:,1];diff=f['c'][:,:,1,0]-f['c'][:,:,1,1]
 im=axs[0,j].imshow(a.T,origin='lower',extent=(-180,180,-90,90),aspect='auto',cmap='viridis',norm=AsinhNorm(linear_width=.01,vmin=0,vmax=1.25))
 axs[0,j].contour(lon,lat,owner.T,levels=[1.5],colors='white',linewidths=1.2);axs[0,j].set_title(f'Saved tracer with ownership seam · t={t:g}')
 dm=axs[1,j].imshow(diff.T,origin='lower',extent=(-180,180,-90,90),aspect='auto',cmap=difference_cmap,norm=AsinhNorm(linear_width=.001,vmin=-.5,vmax=.5))
 axs[1,j].contour(lon,lat,owner.T,levels=[1.5],colors='black',linewidths=.8);axs[1,j].set_title('Yin minus Yang at the SAME locations')
 for ax in axs[:,j]:ax.set(xlabel='Longitude (degrees)',ylabel='Latitude (degrees)',ylim=(-85,85))
fig.colorbar(im,ax=axs[0,:],label='Saved tracer c; fixed asinh scale',ticks=[0,.01,.1,1]);fig.colorbar(dm,ax=axs[1,:],label='Tracer difference; gray outside dual coverage',ticks=[-.5,-.1,-.01,0,.01,.1,.5])
fig.suptitle('N64 Horizontal diffusion validation: independent native-panel comparison\nMid-height z=4.375 km; identical sampling method to the failed-run audit',fontsize=13)
fig.savefig(p/'overlap_comparison.png',dpi=130);plt.close(fig)
report={'status':'DUAL_PANEL_AUDIT_COMPLETE','method':m['method'],'source':m['source'],'records':records,'limits':['Disagreement includes interpolation truncation error; initial-state baseline measures its scale.','This establishes panel mismatch, not the causal source term or stability mechanism.','The owner reconstruction check uses the production interpolation and is a consistency check, not independent validation of that algorithm.']}
(p/'report.json').write_text(json.dumps(report,indent=2)+'\n')
