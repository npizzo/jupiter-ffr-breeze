"""Analyze and render on Unity; publish only this script and finished artifacts."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import AsinhNorm
import imageio_ffmpeg, pathlib, json, sys, tomllib, subprocess, shutil, hashlib
base=pathlib.Path(sys.argv[1]); pilot=pathlib.Path(sys.argv[2]); parent=pathlib.Path(sys.argv[3]); runs={'F':pathlib.Path(sys.argv[4]),'G':pathlib.Path(sys.argv[5])}; out=pathlib.Path(sys.argv[6]);out.mkdir(exist_ok=False,parents=True)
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

mode_radius=np.sqrt(ki[:,None]**2+ki[None,:]**2)
kx=2*np.sin(np.pi*ki[:,None]/n)/dx; ky=2*np.sin(np.pi*ki[None,:]/n)/dx
ksq=kx*kx+ky*ky; safe=np.where(ksq==0,1,ksq)
def spectrum(a):
    u,v,h=a
    # Phase-align staggered components, then project using the centered-difference wavevector.
    U=np.fft.fft2(u)*np.exp(-1j*np.pi*ki[None,:]/n)
    V=np.fft.fft2(v)*np.exp(-1j*np.pi*ki[:,None]/n)
    er=abs(kx*V-ky*U)**2/safe/(2*n**4)
    ed=abs(kx*U+ky*V)**2/safe/(2*n**4)
    e0=(abs(U[0,0])**2+abs(V[0,0])**2)/(2*n**4)
    assert np.isclose(er.sum()+ed.sum()+e0,np.mean(u*u+v*v)/2,rtol=1e-12,atol=1e-14)
    ring=np.floor(mode_radius+.5).astype(int)
    shell=np.bincount(ring.ravel(),weights=er.ravel(),minlength=143)
    return dict(rotational_ke=float(er.sum()),divergent_ke=float(ed.sum()),
        rotational_ke_k1=float(er[(mode_radius>0)&(mode_radius<=1.01)].sum()),
        rotational_ke_kle2=float(er[(mode_radius>0)&(mode_radius<=2.01)].sum()),
        rotational_integral_scale=float((er/np.where(mode_radius==0,np.inf,mode_radius/14)).sum()/er.sum())),shell.tolist()
records={}; frames={}; movie_times=None; zlim=0.; hlim=0.
for label,F in [('F',.05),('G',.3)]:
    run=runs[label]
    meta=tomllib.loads((run/label/'run.toml').read_text())
    init=json.loads((base/'initial'/label/'initialization.json').read_text())
    initial=np.loadtxt(pilot/label/'times.csv',delimiter=',',skiprows=1)
    old=np.loadtxt(parent/label/'times.csv',delimiter=',',skiprows=1)
    new=np.loadtxt(run/label/'times.csv',delimiter=',',skiprows=1)
    assert np.array_equal(new[:,1],np.arange(1000,10001,5))
    assert initial[-1,1]==100 and old[0,1]==100 and old[-1,1]==1000
    assert all(np.array_equal(x,y) for x,y in zip(fields(pilot/label/'frames'/'0200'),fields(parent/label/'frames'/'0000')))
    assert all(np.array_equal(x,y) for x,y in zip(fields(parent/label/'frames'/'0180'),fields(run/label/'frames'/'0000')))
    paths=[(pilot/label/'frames'/f'{int(i):04d}',t) for i,t in initial]
    paths += [(parent/label/'frames'/f'{int(i):04d}',t) for i,t in old[1:]]
    paths += [(run/label/'frames'/f'{int(i):04d}',t) for i,t in new[1:]]
    times=np.array([[i,t] for i,(_,t) in enumerate(paths)])
    ds=[];fr=[];mts=[];spectra={}
    for folder,t in paths:
        a=fields(folder)
        d,z,h=diagnose(a,F); d.update(spectrum(a)[0]);d['time']=float(t);ds.append(d)
        if t in (0.,1000.,10000.):spectra[str(int(t))]=spectrum(a)[1]
        if abs(t/25-round(t/25))<1e-8:fr.append((z,h));mts.append(float(t))
        zlim=max(zlim,float(abs(z).max()));hlim=max(hlim,float(abs(h).max()))
    if movie_times is None:movie_times=mts
    assert movie_times==mts and len(fr)==401
    E=np.array([d['energy'] for d in ds]);P=np.array([d['explicit_hyper8_power'] for d in ds]);t=times[:,1]
    power_integral=float(np.sum((P[:-1]+P[1:])*np.diff(t)/2))
    summary=dict(initial_energy=float(E[0]),final_energy=float(E[-1]),relative_energy_change=float(E[-1]/E[0]-1),
        max_relative_mass_error=float(max(abs(d['mass']/ds[0]['mass']-1) for d in ds)),
        initial_skewness=ds[0]['skewness'],final_skewness=ds[-1]['skewness'],
        min_depth=float(min(d['hmin'] for d in ds)),explicit_damping_integral=power_integral,
        sampled_budget_residual_fraction=float((E[-1]-E[0]-power_integral)/E[0]))
    records[label]=dict(run=meta,initialization=init,summary=summary,series=ds,rotational_ke_spectra=spectra);frames[label]=fr

cpu_checks={};gpu_checks={};hardware={};agreement=0.
for label,run in runs.items():
    cpu_dir=pathlib.Path((run/'cpu-check-location.txt').read_text().strip())
    cpu=tomllib.loads((cpu_dir/'checks.toml').read_text());gpu=tomllib.loads((run/'checks.toml').read_text())
    assert cpu['checkpoint_fields_exact'] and gpu['checkpoint_fields_exact']
    agreement=max(agreement,gpu[label+'_cpu_gpu_max_error'])
    cpu_checks[label]=cpu;gpu_checks[label]=gpu;hardware[label]=(run/'hardware.csv').read_text().strip()
assert agreement<1e-10
assert all(r['summary']['max_relative_mass_error']<1e-10 for r in records.values())
assert all(r['run']['t_final']==10000 for r in records.values())
gate=dict(passed=True,checkpoint_fields_exact=True,max_absolute_difference=agreement)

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
fig.suptitle('Polvani-style decay to t=10000 · R=1 · 200² · one shared seed',fontsize=16)
fig.savefig(out/'diagnostics.png',dpi=150);plt.close(fig)

fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
for label,color in [('F','#237a9b'),('G','#bd4939')]:
    ds=records[label]['series'];t=[d['time'] for d in ds]
    for ax,key in zip(axs.flat[:3],['rotational_ke_k1','rotational_ke_kle2','rotational_integral_scale']):
        ax.plot(t,[d[key] for d in ds],color=color,label=f"Fr={records[label]['run']['F']:.2f}")
    for epoch,style in [('0',':'),('1000','--'),('10000','-')]:
        e=records[label]['rotational_ke_spectra'][epoch]
        axs[1,1].loglog(np.arange(1,len(e)),np.maximum(e[1:],1e-30),style,color=color,label=f'{label}, t={epoch}')
for ax,title in zip(axs.flat[:3],['Absolute rotational KE: fundamental modes |m|=1','Absolute rotational KE: 0<|m|≤2','Rotational integral scale (inverse wavenumber)']):
    ax.set(xlabel='Time / initial turnover time',title=title);ax.grid(alpha=.2)
axs[0,0].legend();axs[1,1].set(xlabel='Integer shell wavenumber |m|',ylabel='Rotational KE per shell',title='Rotational velocity spectrum');axs[1,1].legend(fontsize=8)
fig.suptitle('Large-scale accumulation diagnostics · unweighted velocity Helmholtz decomposition')
fig.savefig(out/'large-scales.png',dpi=150);plt.close(fig)

fig,axs=plt.subplots(2,2,figsize=(11,9),layout='constrained')
ims=[]
for j,(label,F) in enumerate([('F',.05),('G',.3)]):
    z,h=frames[label][0]
    iz=axs[0,j].imshow(z.T,origin='lower',extent=[0,L,0,L],cmap='RdBu_r',norm=AsinhNorm(linear_width=.1,vmin=-zlim,vmax=zlim,clip=False))
    ih=axs[1,j].imshow(h.T,origin='lower',extent=[0,L,0,L],cmap='BrBG',norm=AsinhNorm(linear_width=.01,vmin=-hlim,vmax=hlim,clip=False))
    axs[0,j].set_title(f'{label}: Fr={F:.2f}, Ro=1');ims.append((iz,ih))
    fig.colorbar(iz,ax=axs[0,j],label='ζ/f · fixed asinh, width 0.1',ticks=[v for v in [-5,-1,-.1,0,.1,1,5] if abs(v)<=zlim])
    fig.colorbar(ih,ax=axs[1,j],label='(h−H)/H · fixed asinh, width 0.01',ticks=[v for v in [-.5,-.1,-.01,0,.01,.1,.5] if abs(v)<=hlim])
for ax in axs.flat:ax.set(xlabel='x / initial eddy scale',ylabel='y / initial eddy scale')
title=fig.suptitle('Single active layer · no vertical levels or tracer',fontsize=15)
movie=out/'fg-evolution.mp4'
writer=FFMpegWriter(fps=12,codec='libx264',extra_args=['-crf','22','-pix_fmt','yuv420p','-movflags','+faststart'])
with writer.saving(fig,str(movie),100):
    for i in range(len(frames['F'])):
        for j,label in enumerate(['F','G']):
            for im,arr in zip(ims[j],frames[label][i]):im.set_data(arr.T)
        title.set_text(f'Single shallow-water layer · t={movie_times[i]:.1f} initial turnover times')
        writer.grab_frame()
fig.savefig(out/'final.png',dpi=130);plt.close(fig)
count,seconds=imageio_ffmpeg.count_frames_and_secs(str(movie));assert count==401
subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-i',str(movie),'-f','null','-'],check=True)
results=dict(status='COMPLETED_T10000_CONTINUATION_NOT_REPRODUCTION',cases=records,cpu_checks=cpu_checks,gpu_checks=gpu_checks,
    cpu_gpu_release_gate=gate,
    original_pilot_cpu_reference_driver_sha256='57520716e11fd7ce0f22f54dd6ded981b5c60e6b5df9ea0d46d9ac9b53a3c8cc',
    checkpoint_writer='JLD2 IOStream with temporary file replacement',
    cpu_gpu_max_absolute_difference=agreement,hardware=hardware,
    movie=dict(frame_times=movie_times,frames=count,seconds=seconds,full_decode_pass=True,fixed_zeta_limit=zlim,fixed_depth_anomaly_limit=hlim,mapping="asinh",zeta_linear_width=.1,depth_linear_width=.01,clipping=False),
    limitations=['One random seed; no ensemble significance or converged asymmetry established.',
        'Duration10000 exceeds the paper; source and dissipation differ.',
        'Low-mode energies use an unweighted staggered-velocity Helmholtz decomposition, not a native shallow-water energy transfer budget.',
        'Finite-volume vector-invariant momentum, WENO5 mass and RK3 differ from dealiased pseudospectral/leapfrog.',
        'Chosen hyperviscosity coefficient; published numerical value not located.',
        'Balance derived from physical vorticity and continuity with explicit sign convention; no identical author initialization claimed.',
        'Energy is a staggered-grid estimate. Damping power sampling is 0.5 through t100 and 5 thereafter; residual includes numerical and quadrature errors, not an exact native budget.',
        'Single-layer f-plane mechanism experiment; no beta, sphere, jets, convection or observational Jupiter calibration.'])
(out/'results.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
for name in ['continue.jl','core.jl']:shutil.copyfile(pathlib.Path(__file__).parent/name,out/name)
shutil.copyfile(__file__,out/'analyze.py')
print(json.dumps({label:r['summary'] for label,r in records.items()},indent=2));print('CPU/GPU',agreement,'MEDIA',count,seconds,flush=True)
