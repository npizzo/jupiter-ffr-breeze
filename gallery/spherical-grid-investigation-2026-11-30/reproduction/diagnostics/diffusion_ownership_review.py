from pathlib import Path
import json,tomllib,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
new=Path(sys.argv[1]);old=new.parent/'sphere-acoustic-overlap-review-2445121';out=new/'ownership-review';out.mkdir()
fig,axes=plt.subplots(2,3,figsize=(16,8),layout='constrained');records=[]
for ci,(label,root) in enumerate([('Inviscid WENO5',old),('Horizontal diffusion',new)]):
 p=root/'fields';m=tomllib.loads((p/'metadata.toml').read_text());shape=m['shape'];nx,ny,nz=shape
 op=root/'overlap';om=tomllib.loads((op/'metadata.toml').read_text());assert om['shape'][:2]==shape[:2]
 owner=np.fromfile(op/'owner.bin',dtype='<f8').reshape((nx,ny),order='F');seam=np.zeros((nx,ny),dtype=bool)
 for axis in [0,1]:
  for shift in [-1,1]:seam|=owner!=np.roll(owner,shift,axis=axis)
 seam[:,0]=False;seam[:,-1]=False
 lon=-180+(np.arange(nx)+.5)*360/nx;lat=-90+(np.arange(ny)+.5)*180/ny;phi=np.deg2rad(lat);cp=np.cos(phi)[None,:,None]
 it=15000;u,v=[np.fromfile(p/f'{k}_{it}.bin',dtype='<f8').reshape(shape,order='F') for k in ['u','v']]
 z=((np.roll(v,-1,axis=0)-np.roll(v,1,axis=0))/(4*np.pi/nx)-np.gradient(u*cp,phi,axis=1,edge_order=2))/(1e6*cp)*1e5
 for j,k in enumerate([0,3,7]):
  ax=axes[ci,j];im=ax.imshow(z[:,:,k].T,origin='lower',extent=(-180,180,-90,90),aspect='auto',cmap='RdBu_r',norm=AsinhNorm(linear_width=.1,vmin=-75,vmax=75),interpolation='nearest')
  ax.contour(lon,lat,owner.T,levels=[1.5],colors='black',linewidths=.8,linestyles='dashed');ax.set(ylim=(-85,85),title=f'{label}: z={(k+.5)*10000/nz/1000:.3f} km',xlabel='Longitude',ylabel='Latitude')
 for t in [0.,1.,2.,3.]:
  r={'case':label,'time_aU':t};ident=round(t*5000)
  for name in ['u','v','c']:
   a=np.fromfile(op/f'{name}_{ident}.bin',dtype='<f8').reshape(om['shape'],order='F');diff=a[:,:,:,0]-a[:,:,:,1];mask=np.isfinite(diff)&seam[:,:,None];weights=np.broadcast_to(cp,diff.shape)
   r[name]={'seam_adjacent_rms':float(np.sqrt(np.average(diff[mask]**2,weights=weights[mask]))),'seam_adjacent_max':float(abs(diff[mask]).max()),'samples':int(mask.sum())}
  records.append(r)
fig.colorbar(im,ax=axes,label='Vorticity × a/U; common fixed scale');fig.suptitle('t=3 a/U: actual ownership boundary overlaid (dashed black)\nBoundary from library ownership mask; not traced from the image')
fig.savefig(out/'vorticity_ownership_overlay.png',dpi=120);plt.close(fig)
r={'method':'Cells adjacent to an actual ownership-mask switch, both panel interpolants valid; all three saved depths. No new acceptance thresholds.','records':records,'limitation':'Panel disagreement is not exact physical error. This analysis checks spatial alignment; it does not establish the causal mechanism.'}
(out/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
