from pathlib import Path
import sys,json,csv,tomllib,shutil,time,hashlib,subprocess
import numpy as np,h5py,imageio_ffmpeg
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm,FuncNorm
from matplotlib.animation import FFMpegWriter
root=Path.cwd();scratch=Path('/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127')
case=sys.argv[1];assert case in ('anelastic','compressible-b0')
def chain_sources(path):
    s=json.loads(path.read_text());a=[Path(j['output_directory'])/'parent' for j in s['jobs'] if 'output_directory' in j]
    if 'output_directory' in s:a.append(Path(s['output_directory'])/'parent')
    return a
if case=='anelastic':
    sources=[scratch/'anelastic-B7-2342242/parent']+chain_sources(root/'runs/cai-anelastic-continue-v1/chain-state.json')+chain_sources(root/'runs/cai-anelastic-continue-v2/chain-state.json')
    title='Cai B7 · rotating anelastic · Ω=2.56';target=5000
else:
    sources=[scratch/'run-B0-2329052/parent']+chain_sources(root/'runs/cai-compressible-continue-v1-B0/chain-state.json')
    title='Cai B0 · nonrotating compressible · total energy';target=3000
sources=list(dict.fromkeys(sources));name='cai-nov29-'+case;out=root/'rendered'/name;out.mkdir(parents=True,exist_ok=False)
# Freeze only fully written, regular ten-unit snapshots; do not follow growing files.
cutoff=time.time()-15;frames={}
for src in sources:
    for p in sorted(src.glob('frame_*.jld2')):
        if p.stat().st_mtime>cutoff:continue
        with h5py.File(p) as h:
            t=float(h['t'][()]);assert all(k in h for k in ('vorticity_slices','tracer_slices','video_heights','f','lx','ly'))
        if abs(t/10-round(t/10))<1e-7:frames[round(t,7)]=p
T=np.array(sorted(frames));assert T[0]==0 and np.array_equal(T,np.arange(0,T[-1]+1,10));end=float(T[-1])
Q=[];C=[];provenance=[]
for t in T:
    p=frames[t]
    with h5py.File(p) as h:
        f=float(h['f'][()]);q=h['vorticity_slices'][:];c=h['tracer_slices'][:];heights=h['video_heights'][:];lx=float(h['lx'][()]);ly=float(h['ly'][()])
    assert q.shape==c.shape and q.shape[0]==3 and np.isfinite(q).all() and np.isfinite(c).all()
    if case=='anelastic':assert f>0;q=q/f
    else:assert f==0
    Q.append(q);C.append(c)
    provenance.append({'time':float(t),'segment':p.parent.parent.name,'file':p.name})
Q=np.asarray(Q);C=np.asarray(C)
means=C.mean(axis=(2,3),dtype=float);rms=C.std(axis=(2,3),dtype=float)
qmax=np.maximum(abs(Q).max(axis=(0,2,3)),1e-12)
# One fixed absolute-concentration mapping per movie; no clipping or per-frame normalization.
center=.1;width=float(max(2e-8,np.min(np.median(rms[-5:],axis=0))/3));cmin=float(C.min());cmax=float(C.max());assert cmax>cmin
native=[];included=[]
for i,src in enumerate(sources):
    if src not in {p.parent for p in frames.values()}:continue
    with (src/'diagnostics.csv').open() as fp:
        reader=csv.DictReader(fp);fields=reader.fieldnames;rows=[r for r in reader if len(r)==len(fields) and None not in r.values() and float(r['time'])<=end+1e-7]
    if not rows:continue
    with (out/f'diagnostics_segment{i:02d}.csv').open('w') as fp:w=csv.DictWriter(fp,fieldnames=fields);w.writeheader();w.writerows(rows)
    native.extend({k:float(v) for k,v in r.items()} for r in rows);included.append(src)
latest=max(native,key=lambda r:r['time']);meta=tomllib.loads((included[-1]/'metadata.toml').read_text())
summary={'status':'PARTIAL_CONTINUING','case':case,'title':title,'start_time':0,'movie_time_end':end,'target_time':target,'grid':[512,512,101],
 'heights':heights.tolist(),'time_units':'nondimensional H / top isothermal sound speed','vorticity_quantity':'zeta/f0' if case=='anelastic' else 'zeta H/c_top; f=0',
 'native_last':latest,'last_plane_tracer_mean':means[-1].tolist(),'last_plane_tracer_rms':rms[-1].tolist(),
 'snapshot_provenance':provenance,'notes':['These are different rotation cases, not a matched compressible/anelastic sign-selection comparison.',
 'The B0 run is the nonrotating compressible calibration; the rotating compressible B7 run has not started.',
 'The v1 anelastic segment-relative profile and energy-proxy baselines predate derived-field refresh and must not be interpreted as physical budgets.',
 'The anelastic energy proxy is not a conserved compressible total-energy budget. Later segment source ledgers and profile drifts reset on pickup.',
 'Raw saved vorticity, without spatial filtering; absolute tracer with fixed contrast mapping and mean/RMS printed per frame.']}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');shutil.copy2(included[-1]/'metadata.toml',out/'metadata.toml')
plt.rcParams.update({'animation.ffmpeg_path':imageio_ffmpeg.get_ffmpeg_exe(),'font.size':10})
fig,axs=plt.subplots(2,3,figsize=(16,9),dpi=110);fig.subplots_adjust(left=.045,right=.90,bottom=.065,top=.86,wspace=.65,hspace=.35)
ims=[];labels=[]
for row in range(2):
    for j in range(3):
        norm=AsinhNorm(linear_width=qmax[j]/30,vmin=-qmax[j],vmax=qmax[j]) if row==0 else FuncNorm((lambda x:np.arcsinh((x-center)/width),lambda x:center+width*np.sinh(x)),vmin=cmin,vmax=cmax)
        im=axs[row,j].imshow(np.zeros(Q.shape[-2:]),origin='lower',extent=(0,lx,0,ly),norm=norm,cmap='RdBu_r' if row==0 else 'BrBG',interpolation='nearest')
        ims.append(im);labels.append(axs[row,j].set_title(''));axs[row,j].set(xlabel='x/H',ylabel='y/H',xticks=[0,1,2,3,4])
        label=('ζ/f₀; negative = anticyclonic' if case=='anelastic' else 'Vertical vorticity ζ H/c_top (f=0)') if row==0 else 'Absolute tracer concentration C'
        cb=fig.colorbar(im,ax=axs[row,j],fraction=.045,pad=.04,label=label)
        if row==0:
            ticks=qmax[j]*np.array([-1,-.1,0,.1,1]);cb.set_ticks(ticks,labels=[f'{v:.2g}' for v in ticks])
        else:
            ticks=center+width*np.sinh(np.linspace(np.arcsinh((cmin-center)/width),np.arcsinh((cmax-center)/width),5));cb.set_ticks(ticks,labels=[f'{v:.7g}' for v in ticks])
heading=fig.suptitle('',fontsize=13,y=.98)
def update(i):
    heading.set_text(title+f' · t={T[i]:g} (nondimensional)\nPartial output through t={end:g}; target {target} · saved fields every Δt=10\nFixed color mappings: vorticity limits differ by depth; absolute tracer, no framewise normalization')
    for j in range(3):
        labels[j].set_text(f'z/H={heights[j]:.4f}');ims[j].set_data(Q[i,j]);ims[j+3].set_data(C[i,j]);labels[j+3].set_text(f'z/H={heights[j]:.4f}\nmean C={means[i,j]:.7f}; RMS={rms[i,j]:.2g}')
update(len(T)-1);fig.savefig(out/'final.jpg',dpi=110,pil_kwargs={'quality':92})
writer=FFMpegWriter(fps=10,codec='libx264',bitrate=2600,extra_args=['-threads','2','-pix_fmt','yuv420p','-movflags','+faststart']);fn=out/'vorticity_tracer.mp4'
with writer.saving(fig,str(fn),dpi=110):
    for i in range(len(T)):
        update(i)
        for _ in range(3):writer.grab_frame()
plt.close(fig)
num,dur=imageio_ffmpeg.count_frames_and_secs(str(fn));assert num==3*len(T)
subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-xerror','-i',str(fn),'-f','null','-'],check=True)
media={'status':'MEDIA_VERIFIED','full_decode_pass':True,'frames':num,'duration':dur,'saved_time_interval':10,'repeat_each_frame':3,'vorticity_limits_per_depth':qmax.tolist(),'tracer':{'center':center,'asinh_width':width,'minimum':cmin,'maximum':cmax,'scale':'fixed absolute concentration, asinh'},'heights':heights.tolist(),'assets':{p.name:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in out.iterdir() if p.is_file()}}
(out/'media.json').write_text(json.dumps(media,indent=2)+'\n')
print(json.dumps({'status':'MEDIA_VERIFIED','name':name,'end':end,'duration':dur,'late_tracer_rms':rms[-1].tolist()}),flush=True)
