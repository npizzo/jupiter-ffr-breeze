"""Analyze and render on Unity; publish only this script and finished artifacts."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
import imageio_ffmpeg, pathlib, json, sys, tomllib, subprocess, shutil, hashlib
base=pathlib.Path(sys.argv[1]); run=pathlib.Path(sys.argv[2]); out=pathlib.Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'font.size':11,'figure.facecolor':'#f5f3ed','axes.facecolor':'#fffefa'})
matplotlib.rcParams['animation.ffmpeg_path']=imageio_ffmpeg.get_ffmpeg_exe()
n=200; L=28*np.pi; dx=L/n
ki=np.fft.fftfreq(n)*n; q=(4*np.sin(np.pi*ki[:,None]/n)**2+4*np.sin(np.pi*ki[None,:]/n)**2)/dx**2
nu=1/(4*np.sin(np.pi/3)**2/dx**2)**4

def fields(folder):
    return [np.fromfile(folder/(s+'.bin'),dtype='<f8').reshape((n,n),order='F') for s in ('u','v','h')]
def diagnose(a,F):
    u,v,h=a
    hf=(h+np.roll(h,1,0))/2; hg=(h+np.roll(h,1,1))/2
    z=(v-np.roll(v,1,0))/dx-(u-np.roll(u,1,1))/dx
    hc=(h+np.roll(h,1,0)+np.roll(h,1,1)+np.roll(np.roll(h,1,0),1,1))/4
    Fu=np.fft.ifft2(-nu*q**4*np.fft.fft2(u)).real
    Fv=np.fft.ifft2(-nu*q**4*np.fft.fft2(v)).real
    ke=np.mean((hf*u*u+hg*v*v)/2); pe=np.mean((h-1)**2)/(2*F*F)
    rms=np.sqrt(np.mean(z*z)); skew=np.mean(z**3)/rms**3
    return dict(mass=float(h.mean()),energy=float(ke+pe),ke=float(ke),pe=float(pe),
        explicit_hyper8_power=float(np.mean(hf*u*Fu+hg*v*Fv)),hmin=float(h.min()),hmax=float(h.max()),
        zeta_rms=float(rms),skewness=float(skew),divergence_rms=float(np.sqrt(np.mean(((np.roll(u,-1,0)-u+np.roll(v,-1,1)-v)/dx)**2))),
        cyclone_tail_area=float(np.mean(z>2*rms)),anticyclone_tail_area=float(np.mean(z<-2*rms)),
        potential_enstrophy=float(np.mean((1+z)**2/hc)/2)),z,h-1

records={}; frames={}; zlim=0.; hlim=0.
for label,F in [('F',.05),('G',.3)]:
    meta=tomllib.loads((run/label/'run.toml').read_text())
    init=json.loads((base/'initial'/label/'initialization.json').read_text())
    times=np.loadtxt(run/label/'times.csv',delimiter=',',skiprows=1)
    ds=[]; fr=[]
    for frame,t in times:
        a=fields(run/label/'frames'/f'{int(frame):04d}')
        d,z,h=diagnose(a,F);d['time']=float(t);ds.append(d);fr.append((z,h))
        zlim=max(zlim,float(abs(z).max()));hlim=max(hlim,float(abs(h).max()))
    E=np.array([d['energy'] for d in ds]);P=np.array([d['explicit_hyper8_power'] for d in ds]);t=times[:,1]
    power_integral=float(np.sum((P[:-1]+P[1:])*np.diff(t)/2))
    summary=dict(initial_energy=float(E[0]),final_energy=float(E[-1]),relative_energy_change=float(E[-1]/E[0]-1),
        max_relative_mass_error=float(max(abs(d['mass']/ds[0]['mass']-1) for d in ds)),
        initial_skewness=ds[0]['skewness'],final_skewness=ds[-1]['skewness'],
        min_depth=float(min(d['hmin'] for d in ds)),explicit_damping_integral=power_integral,
        sampled_budget_residual_fraction=float((E[-1]-E[0]-power_integral)/E[0]))
    records[label]=dict(run=meta,initialization=init,summary=summary,series=ds);frames[label]=fr

cpu_dir=pathlib.Path((run/'cpu-check-location.txt').read_text().strip())
cpu=tomllib.loads((cpu_dir/'checks.toml').read_text());gpu=tomllib.loads((run/'checks.toml').read_text())
a=fields(cpu_dir/'comparison'); b=fields(run/'comparison')
agreement=float(max(abs(x-y).max() for x,y in zip(a,b)))
gate=tomllib.loads((run/'cpu_gpu_gate.toml').read_text())
assert gate['passed'] and gate['initial_transfer_exact']
assert agreement<1e-10
assert all(r['summary']['max_relative_mass_error']<1e-10 for r in records.values())
assert all(r['run']['t_final']>=100-1e-8 for r in records.values())

fig,axs=plt.subplots(2,2,figsize=(11,7),layout='constrained')
for label,color in [('F','#237a9b'),('G','#bd4939')]:
    ds=records[label]['series'];t=[d['time'] for d in ds];s=records[label]['summary']
    legend=f"{label}: Fr={records[label]['run']['F']:.2f}"
    axs[0,0].plot(t,[d['skewness'] for d in ds],label=legend,color=color)
    axs[0,1].plot(t,[d['energy']/s['initial_energy'] for d in ds],color=color)
    axs[1,0].plot(t,[d['hmin'] for d in ds],color=color)
    axs[1,1].plot(t,[d['divergence_rms']/d['zeta_rms'] for d in ds],color=color)
axs[0,0].axhline(0,color='gray',lw=.7);axs[0,0].legend()
for ax,title in zip(axs.flat,['Vorticity skewness (negative: anticyclonic tail)','Energy / initial energy (discrete estimate)','Minimum total depth / H','RMS divergence / RMS vorticity']):
    ax.set(title=title,xlabel='Time / initial turnover time');ax.grid(alpha=.2)
fig.suptitle('Polvani-style F/G pilot · R=1 · 200² · one shared random seed',fontsize=16)
fig.savefig(out/'diagnostics.png',dpi=150);plt.close(fig)

fig,axs=plt.subplots(2,2,figsize=(11,9),layout='constrained')
ims=[]
for j,(label,F) in enumerate([('F',.05),('G',.3)]):
    z,h=frames[label][0]
    iz=axs[0,j].imshow(z.T,origin='lower',extent=[0,L,0,L],cmap='RdBu_r',vmin=-zlim,vmax=zlim)
    ih=axs[1,j].imshow(h.T,origin='lower',extent=[0,L,0,L],cmap='BrBG',vmin=-hlim,vmax=hlim)
    axs[0,j].set_title(f'{label}: Fr={F:.2f}, Ro=1');ims.append((iz,ih))
    fig.colorbar(iz,ax=axs[0,j],label='Relative vorticity ζ/f')
    fig.colorbar(ih,ax=axs[1,j],label='Thickness anomaly (h−H)/H')
for ax in axs.flat:ax.set(xlabel='x / initial eddy scale',ylabel='y / initial eddy scale')
title=fig.suptitle('Single active layer · no vertical levels or tracer',fontsize=15)
movie=out/'fg-evolution.mp4'
writer=FFMpegWriter(fps=12,codec='libx264',extra_args=['-crf','22','-pix_fmt','yuv420p','-movflags','+faststart'])
with writer.saving(fig,str(movie),100):
    for i in range(len(frames['F'])):
        for j,label in enumerate(['F','G']):
            for im,arr in zip(ims[j],frames[label][i]):im.set_data(arr.T)
        title.set_text(f'Single shallow-water layer · t={i*.5:.1f} initial turnover times')
        writer.grab_frame()
fig.savefig(out/'final.png',dpi=130);plt.close(fig)
count,seconds=imageio_ffmpeg.count_frames_and_secs(str(movie));assert count==201
subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-i',str(movie),'-f','null','-'],check=True)
results=dict(status='COMPLETED_PILOT_NOT_REPRODUCTION',cases=records,cpu_checks=cpu,gpu_checks=gpu,
    cpu_gpu_release_gate=gate,
    cpu_reference_driver_sha256='57520716e11fd7ce0f22f54dd6ded981b5c60e6b5df9ea0d46d9ac9b53a3c8cc',
    checkpoint_writer='JLD2 IOStream with temporary file replacement',
    cpu_gpu_max_absolute_difference=agreement,hardware=(run/'hardware.csv').read_text().strip(),
    movie=dict(frames=count,seconds=seconds,full_decode_pass=True,fixed_zeta_limit=zlim,fixed_depth_anomaly_limit=hlim),
    limitations=['One random seed; no ensemble significance or converged asymmetry established.',
        '100 turnover times, versus 1000 in the paper.',
        'Finite-volume vector-invariant momentum, WENO5 mass and RK3 differ from dealiased pseudospectral/leapfrog.',
        'Chosen hyperviscosity coefficient; published numerical value not located.',
        'Balance derived from physical vorticity and continuity with explicit sign convention; no identical author initialization claimed.',
        'Energy is a staggered-grid estimate. Integrated damping uses 0.5-time sampling; the residual includes numerical and quadrature errors, not an exact native budget.',
        'Single-layer f-plane mechanism experiment; no beta, sphere, jets, convection or observational Jupiter calibration.'])
(out/'results.json').write_text(json.dumps(results,indent=2))
for name in ['initialize.py','driver.jl']:shutil.copyfile(pathlib.Path(__file__).parent/name,out/name)
shutil.copyfile(__file__,out/'analyze.py')
print(json.dumps({label:r['summary'] for label,r in records.items()},indent=2));print('CPU/GPU',agreement,'MEDIA',count,seconds,flush=True)
