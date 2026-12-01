"""Run on Unity only; writes sanitized publication assets, never raw fields."""
from pathlib import Path
import sys, json, tomllib, math, hashlib, subprocess, shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
import imageio_ffmpeg
ffmpeg=imageio_ffmpeg.get_ffmpeg_exe()
plt.rcParams['animation.ffmpeg_path']=ffmpeg

cpu=Path(sys.argv[1]); gpu=Path(sys.argv[2]) if sys.argv[2]!='none' else None; out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
data=tomllib.loads((cpu/'summary.toml').read_text());runs=data['runs']; checks=[]
assert len(runs)==22
def check(name,value,limit):
    checks.append(dict(name=name,value=float(value),limit=float(limit),pass_test=bool(np.isfinite(value) and value<=limit)))
def fields(base,r,phase='final'):
    return [np.fromfile(base/r['id']/phase/(k+'.bin'),dtype='<f8').reshape((r['n'],r['n']),order='F') for k in ('u','v','h')]
def select(form,kind,n=64,f=1.,a=.1):
    return next(r for r in runs if r['formulation']==form and r['kind']==kind and r['n']==n and r['f']==f and r['a']==a)
for r in runs:
    check(r['id']+' mass',r['mass_relative_drift'],1e-10)
    check(r['id']+' positive finite state',0 if r['final']['finite'] and r['final']['hmin']>0 else 1,0)
    if r['kind']=='vortex':
        u0,v0,h0=fields(cpu,r,'initial');u,v,h=fields(cpu,r)
        r['velocity_relative_change']=float(np.sqrt(np.mean((u-u0)**2+(v-v0)**2)/np.mean(u0*u0+v0*v0)))
for form in ('conservative','vector_invariant'):
    for kind,limit in [('rest',1e-12),('inertial',1e-5),('jet',.02)]:
        check(form+' '+kind,select(form,kind,32)['reference_relative_error'],limit)
    e=[select(form,'wave',n)['reference_relative_error'] for n in (32,64,128)]
    check(form+' wave128',e[-1],.02)
    check(form+' wave refinement64/32',e[1]/e[0],.6)
    check(form+' wave refinement128/64',e[2]/e[1],.6)
    r=select(form,'vortex'); rr=select(form,'vortex',f=-1.,a=-.1)
    u,v,h=fields(cpu,r); ur,vr,hr=fields(cpu,rr); ids=np.r_[0,np.arange(r['n']-1,0,-1)]
    mismatch=max(np.max(abs(ur-u[:,::-1])),np.max(abs(vr+v[:,ids])),np.max(abs(hr-h[:,::-1])))
    check(form+' hemispheric reflection',mismatch,1e-10)
for r in data['restart']: check(r['formulation']+' CPU serialized restart',r['max_absolute_error'],1e-12)
gpu_data=None
cpu_o0=None
if gpu:
    gpu_data=tomllib.loads((gpu/'summary.toml').read_text())
    assert len(gpu_data['runs'])==8
    for r in gpu_data['runs']:
        matches=[c for c in runs if c['id']==r['id'] and abs(c['time']-r['time'])<1e-10]
        if matches:
            mismatch=max(np.max(abs(x-y)) for x,y in zip(fields(cpu,matches[0]),fields(gpu,r)))
            check(r['id']+' CPU/GPU',mismatch,1e-10)
    for r in gpu_data['restart']: check(r['formulation']+' GPU serialized restart',r['max_absolute_error'],1e-12)
    if (gpu/'cpu-preflight/summary.toml').is_file():
        cpu_o0=tomllib.loads((gpu/'cpu-preflight/summary.toml').read_text())
        assert len(cpu_o0['runs'])==22 and not cpu_o0['failures']
        for r in cpu_o0['runs']:
            baseline=next(c for c in runs if c['id']==r['id'])
            mismatch=max(np.max(abs(x-y)) for x,y in zip(fields(cpu,baseline),fields(gpu/'cpu-preflight',r)))
            check(r['id']+' host O0/O2 equivalence',mismatch,1e-10)
        for r in cpu_o0['restart']: check(r['formulation']+' O0 CPU restart',r['max_absolute_error'],1e-12)

fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for form in ('conservative','vector_invariant'):
    ee=[select(form,'wave',n)['reference_relative_error'] for n in (32,64,128)]
    ax[0].loglog([32,64,128],ee,'o-',label=form.replace('_',' '))
    xx=[64,128]; d=[select(form,'vortex',n) for n in xx]
    ax[1].plot(xx,[100*(r['final']['energy_centered_estimate']/r['initial']['energy_centered_estimate']-1) for r in d],'o-',label=form.replace('_',' '))
ax[0].set(xlabel='Grid size N (N × N)',ylabel='Relative wave error',title='One gravity-wave period');ax[0].legend(fontsize=8);ax[0].grid(alpha=.3)
ax[1].set(xlabel='Grid size N (N × N)',ylabel='Energy estimate change (%)',title='Balanced cyclone, t = 10/f');ax[1].axhline(0,color='gray',lw=.5);ax[1].grid(alpha=.3)
fig.suptitle('Preliminary shallow-water numerical checks — not turbulence validation')
fig.savefig(out/'checks.png',dpi=150);plt.close(fig)

def zeta(fs,L):
    u,v,h=fs;dx=L/len(h)
    return (v-np.roll(v,1,axis=0))/dx-(u-np.roll(u,1,axis=1))/dx
movie_records=[]
for form in ('conservative','vector_invariant'):
    r=select(form,'vortex',128);p=cpu/r['id'];seq=[(0.,p/'initial')]
    for line in (p/'frames/times.csv').read_text().splitlines():
        k,t=line.split(',');seq.append((float(t),p/'frames'/k.zfill(7)))
    fig,axes=plt.subplots(1,2,figsize=(8,3.9),layout='constrained');ims=[]
    for ax,title,lim in zip(axes,('Relative vorticity ζ/f','Thickness anomaly (h−H)/H'),(.2,.11)):
        ims.append(ax.imshow(np.zeros((128,128)),origin='lower',extent=(-6,6,-6,6),vmin=-lim,vmax=lim,cmap='RdBu_r'))
        ax.set(xlabel='x/Ld',ylabel='y/Ld',title=title);fig.colorbar(ims[-1],ax=ax,shrink=.8)
    title=fig.suptitle('')
    writer=FFMpegWriter(fps=10,codec='libx264',extra_args=['-pix_fmt','yuv420p','-crf','24','-movflags','+faststart'])
    target=out/(form+'-vortex.mp4')
    with writer.saving(fig,str(target),dpi=100):
        for t,folder in seq:
            fs=[np.fromfile(folder/(k+'.bin'),dtype='<f8').reshape((128,128),order='F') for k in ('u','v','h')]
            ims[0].set_data(zeta(fs,12).T);ims[1].set_data((fs[2]-1).T)
            title.set_text(f'{form.replace("_"," ")} · N=128 · tf={t:.2f}\nOne active layer; no vertical levels or passive tracer')
            writer.grab_frame()
    fig.savefig(out/(form+'-final.png'),dpi=120)
    plt.close(fig)
    subprocess.run([ffmpeg,'-v','error','-xerror','-i',str(target),'-f','null','-'],check=True)
    frame_count,duration=imageio_ffmpeg.count_frames_and_secs(str(target))
    assert frame_count==len(seq)
    movie_records.append(dict(file=target.name,frames=frame_count,duration=duration,bytes=target.stat().st_size,decode='PASS'))

report=dict(status='PASS_PRELIMINARY' if all(c['pass_test'] for c in checks) and not data['failures'] and gpu_data and not gpu_data['failures'] else 'REVIEW_REQUIRED',
            checks=checks,cpu_runs=runs,cpu_restart=data['restart'],cpu_failures=data['failures'],
            gpu=None if gpu_data is None else gpu_data,media=movie_records,
            limitations=['No forced turbulence, beta, imposed strain, positivity stress test or Polvani reproduction yet.',
                         'Energy is a cell-centered diagnostic estimate, not a closed native discrete energy budget.',
                         'Short gradient-wind vortex test ends at tf=10 (two inverse peak-vorticity times).',
                         'Gaussian velocity has exponentially small but nonzero periodic-boundary mismatch.',
                         'Numerical advection differs between formulations; effects cannot be attributed solely to variable choice.'])
report['environment']=tomllib.loads((cpu/'environment.toml').read_text())
report['cpu_o0_preflight']=cpu_o0
report['operational_notes']=['First GPU allocation 2501154 was stopped after 13m44s during startup, without producing a test state.',
                           'The replacement allocation uses Julia host optimization -O0 with the identical frozen scientific driver and a complete CPU preflight.']
if gpu:
    report['gpu_environment']=tomllib.loads((gpu/'environment.toml').read_text())
    report['gpu_hardware']=(gpu/'hardware.csv').read_text()
def clean(x):
    if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list): return [clean(v) for v in x]
    if isinstance(x,float) and not math.isfinite(x): return None
    return x
(out/'results.json').write_text(json.dumps(clean(report),indent=2,allow_nan=False))
print(json.dumps({'status':report['status'],'failed_checks':[c for c in checks if not c['pass_test']], 'cpu_failures':data['failures'],'media':movie_records}))
