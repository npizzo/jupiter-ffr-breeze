from pathlib import Path
import sys,json,csv,tomllib,hashlib,subprocess
import numpy as np,h5py,imageio_ffmpeg
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm,FuncNorm
from matplotlib.animation import FFMpegWriter

src=Path(sys.argv[1]);out=src/'review_v5';out.mkdir(exist_ok=False)
complete=tomllib.loads((src/'PERFORMANCE_COMPLETE.toml').read_text());assert complete['status']=='COMPLETE'
for label in ['gpu_equivalence_seed','gpu_equivalence_evolved']:
    assert tomllib.loads((src/label/'DIAGNOSTIC_EQUIVALENCE.toml').read_text())['status']=='PASS'
cases={};films={}
for dt in [4,8,16]:
    folder=src/f'dt{dt}';meta=tomllib.loads((folder/'metadata.toml').read_text());c=meta['parameters']
    assert meta['status']=='COMPLETE' and meta['start_time']==1800 and meta['final_time']==3600
    endpoint=tomllib.loads((folder/'TEMPORAL_SCREEN.toml').read_text())
    restart=tomllib.loads((folder/'RESTART_PASS.toml').read_text());assert restart['status']=='PASS'
    with (folder/'timing.csv').open() as f:timing=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    hot=[r for r in timing if r['time']-r['model_seconds']>=1800+40*dt and r['model_seconds']>0]
    assert hot
    hotrate=sum(r['wall_seconds'] for r in hot)/sum(r['model_seconds'] for r in hot)
    with (folder/'diagnostics.csv').open() as f:diag=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    assert all(np.isfinite(list(r.values())).all() for r in diag)
    assert max(r['max_w'] for r in diag)<.5 and max(r['mass_flux_divergence_relative'] for r in diag)<1e-8
    assert min(r['min_temperature'] for r in diag)>0 and max(r['max_mach'] for r in diag)<.8
    Q=[];C=[];times=[];errors=[];primitive_series_pass=True
    required_times=list(range(1800,3601,120))
    required_files=[folder/f'frame_{t:012d}.jld2' for t in required_times]
    actual_files=set(folder.glob('frame_*.jld2'))
    assert set(required_files)<=actual_files, 'Missing required common physical time'
    extra_files=sorted(actual_files-set(required_files))
    assert [p.name for p in extra_files]==[f'frame_{1800+dt:012d}.jld2'], 'Unexpected output cadence'
    extra_times=[]
    for file in extra_files:
        with h5py.File(file) as h:
            t=float(h['t'][()]);assert t==1800+dt
            for key in ['vorticity_slices','tracer_slices','u_slices','v_slices','theta_slices','temperature_slices','vertical_velocity_slices']:
                assert np.isfinite(h[key][:]).all(), (file,key)
            extra_times.append(t)
    print('FRAME_INVENTORY',dt,'common',required_times,'extra_restart_callback',extra_times,flush=True)
    for file in required_files:
        with h5py.File(file) as h,h5py.File(src/'dt4'/file.name) as b:
            t=float(h['t'][()]);assert t==float(b['t'][()]);heights=h['video_heights'][:]
            f=abs(float(h['f'][()]));lx=float(h['lx'][()]);ly=float(h['ly'][()])
            q=h['vorticity_slices'][:]/f;tr=h['tracer_slices'][:]
            ny,nx=q.shape[-2:];x=-lx/2+(np.arange(nx)+.5)*lx/nx;y=-ly/2+(np.arange(ny)+.5)*ly/ny
            ix=np.where(abs(x)<=18e6)[0];iy=np.where(abs(y)<=12e6)[0]
            q=q[:,iy][:,:,ix];tr=tr[:,iy][:,:,ix]
            qb=(b['vorticity_slices'][:]/f)[:,iy][:,:,ix];cb=b['tracer_slices'][:][:,iy][:,:,ix]
            assert np.isfinite(q).all() and np.isfinite(tr).all()
            zerr=[];cerr=[]
            for j in range(3):
                zerr.append(float(np.linalg.norm(q[j]-qb[j])/max(np.linalg.norm(qb[j]-qb[j].mean()),1e-20)))
                cerr.append(float(np.linalg.norm(tr[j]-cb[j])/max(np.linalg.norm(cb[j]-.5),1e-20)))
            primitive_errors={}
            for key in ['u_slices','v_slices','theta_slices','temperature_slices','vertical_velocity_slices']:
                a=h[key][:][:,iy][:,:,ix].astype(np.float64);base=b[key][:][:,iy][:,:,ix].astype(np.float64)
                per_depth=[]
                for j in range(3):
                    delta=a[j]-base[j];rms=float(np.sqrt(np.mean(delta**2)));maximum=float(np.max(abs(delta)))
                    anomaly=base[j]-base[j].mean() if key in ['theta_slices','temperature_slices'] else base[j]
                    rel=float(np.linalg.norm(delta)/max(np.linalg.norm(anomaly),1e-20))
                    passed=(rms<=max(1e-5,.01*float(np.sqrt(np.mean(base[j]**2)))) and maximum<=.005) if key=='vertical_velocity_slices' else rel<=1e-3
                    primitive_series_pass &= passed
                    per_depth.append({'relative_l2':rel,'rms_absolute':rms,'max_absolute':maximum,'pass':bool(passed)})
                primitive_errors[key]=per_depth
            errors.append({'primitive_fields_by_depth':primitive_errors,'time':t,'vorticity_relative_l2_by_depth':zerr,'tracer_anomaly_relative_l2_by_depth':cerr})
            Q.append(q);C.append(tr);times.append(t)
    assert times==required_times
    qerr=max(max(r['vorticity_relative_l2_by_depth']) for r in errors);cerr=max(max(r['tracer_anomaly_relative_l2_by_depth']) for r in errors)
    passed=endpoint['status']=='PASS' and qerr<=1e-3 and cerr<=1e-3 and primitive_series_pass
    cases[str(dt)]={'status':'PASS_SHORT_TEST' if passed else 'FAIL_ACCURACY_SCREEN','endpoint':endpoint,'restart':restart,
        'extra_restart_callback_times':extra_times,'common_comparison_times':times,'primitive_time_series_pass':bool(primitive_series_pass),'maximum_vorticity_relative_l2':qerr,'maximum_tracer_anomaly_relative_l2':cerr,'time_series':errors,
        'warmed_wall_seconds_per_model_second':hotrate,'conditional_12_day_gpu_hours':hotrate*12*86400/3600,
        'full_integration_wall_seconds':meta['elapsed_integration_seconds'],
        'warmed_model_seconds':sum(r['model_seconds'] for r in hot),'warmed_wall_seconds':sum(r['wall_seconds'] for r in hot),
        'timing_sample_dt_min':min(r['dt'] for r in timing),'timing_sample_dt_max':max(r['dt'] for r in timing),
        'maximum_recorded_w':max(r['max_w'] for r in diag),
        'maximum_recorded_mass_constraint':max(r['mass_flux_divergence_relative'] for r in diag)}
    films[dt]=(np.asarray(Q),np.asarray(C),np.asarray(times))

qlim=float(np.ceil(max(np.max(abs(v[0])) for v in films.values())/.05)*.05)
extent=[(x[ix[0]]-lx/nx/2)/1000,(x[ix[-1]]+lx/nx/2)/1000,(y[iy[0]]-ly/ny/2)/1000,(y[iy[-1]]+ly/ny/2)/1000]
plt.rcParams.update({'animation.ffmpeg_path':imageio_ffmpeg.get_ffmpeg_exe(),'font.size':9})
qn=AsinhNorm(linear_width=.1,vmin=-qlim,vmax=qlim)
cn=FuncNorm((lambda a:np.arcsinh((a-.5)/.01),lambda a:.5+.01*np.sinh(a)),vmin=0,vmax=1)
media=[]
for dt,(Q,C,times) in films.items():
    fig,axs=plt.subplots(2,3,figsize=(18,9),dpi=100);fig.subplots_adjust(top=.82,wspace=.65,hspace=.36)
    ims=[]
    for row in range(2):
        for j in range(3):
            im=axs[row,j].imshow(Q[0,j] if row==0 else C[0,j],origin='lower',extent=extent,interpolation='nearest',cmap='RdBu_r' if row==0 else 'BrBG',norm=qn if row==0 else cn)
            ims.append(im);axs[row,j].set(xlabel='x (km)',ylabel='y (km)',title=f'z={heights[j]/1000:.2f} km relative to 1 bar',xticks=[-10000,0,10000],yticks=[-10000,0,10000])
            cb=fig.colorbar(im,ax=axs[row,j],fraction=.045,pad=.025,label='ζ/|f|; positive anticyclonic' if row==0 else 'Absolute tracer C')
            ticks=[-qlim,-.1,0,.1,qlim] if row==0 else [0,.5,1];cb.set_ticks(ticks);cb.set_ticklabels([f'{t:.2g}' for t in ticks])
    title=fig.suptitle('')
    def update(i):
        title.set_text(f'Marcus performance test · maximum Δt={dt}s · 768²×256 · total t={times[i]/60:.0f} min\n{cases[str(dt)]["status"]} · common corrected checkpoint at t=30min; not a long-run release\nSame fixed scales across all three cases; absolute tracer asinh center0.5, width0.01')
        for j in range(3):ims[j].set_data(Q[i,j]);ims[j+3].set_data(C[i,j])
    update(0);fig.savefig(out/f'dt{dt}-initial.png');update(len(times)-1);fig.savefig(out/f'dt{dt}-final.png')
    movie=out/f'dt{dt}-vorticity-tracer.mp4';writer=FFMpegWriter(fps=12,codec='libx264',bitrate=2400,extra_args=['-threads','2','-pix_fmt','yuv420p','-movflags','+faststart'])
    with writer.saving(fig,str(movie),dpi=100):
        for i in range(len(times)):
            update(i)
            for _ in range(12):writer.grab_frame()
    plt.close(fig);nf,duration=imageio_ffmpeg.count_frames_and_secs(str(movie));assert nf==192
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-xerror','-i',str(movie),'-f','null','-'],check=True)
    media.append({'dt':dt,'file':movie.name,'frames':nf,'duration':duration,'sha256':hashlib.sha256(movie.read_bytes()).hexdigest()})

result={'status':'REVIEW_COMPLETE','gpu':complete['gpu'],'simulation_output':str(src),'renderer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'review_version':'v5_common_physical_times','source_version':'marcus_cv1_performance_v4','cpu_job':2486431,
    'reference_sha256':'a1e3c75967dcee06a4a1c3edc4eb9902a1ad7c42276d827186027186a0d8efb5','cases':cases,'media':media,'long_run_released':False,
    'baseline_legacy_validation_rate':.6664436638523321,'heights_m':heights.tolist(),
    'timing_method':'Weighted timing blocks starting at least40 nominal timesteps after branch start. Includes device diagnostics and checkpoint/output events in those blocks. Excludes model construction, full-field comparisons and restart-repeat branches.',
    'time_series_definition':'Three saved planes, fixed movie window; vorticity norm uses baseline minus its spatial mean; tracer norm uses baseline minus0.5. Both limits1e-3. Saved u/v use baseline norms; theta and temperature use baseline spatial anomalies, limit1e-3. Saved w uses RMS error<=max(1e-5m/s,1% baseline RMS) and max error<=0.005m/s. Full-domain primitive endpoint checks and restart tests are separate.',
    'limits':['Only30 additional physical minutes, from the same corrected t1800 checkpoint.','Not exact author atmosphere; no long-term persistence or new timestep guarantee for later evolution.','12-day estimates exclude queue/startup; maintain CFL and stability checks.']}
(out/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ['cases','media']},indent=2))
for dt,r in cases.items():print('DT',dt,r['status'],'12day_hours',r['conditional_12_day_gpu_hours'],'zeta_error',r['maximum_vorticity_relative_l2'])
print('MEDIA_VERIFIED',flush=True)
