"""Scientific release criteria; run on Unity after B0, never on local fields."""
from pathlib import Path
import csv,json,sys,tomllib,hashlib
import numpy as np,h5py
root=Path.cwd();src=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
meta=tomllib.loads((src/'metadata.toml').read_text());rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((src/'diagnostics.csv').open())]
assert meta['case']=='B0' and meta['omega']==0 and meta['bottom_flux']==.001
assert [meta[x] for x in ['nx','ny','nz']]==[512,512,101]
late=[r for r in rows if r['time']>=2000];result={'status':'NOT_READY','source':str(src),'time_end':rows[-1]['time'],'case':'B0','diagnostics_sha256':hashlib.sha256((src/'diagnostics.csv').read_bytes()).hexdigest(),'metadata_sha256':hashlib.sha256((src/'metadata.toml').read_bytes()).hexdigest(),'criteria_definition':'Proposed benchmark acceptance tolerances, not published error bars.'}
if meta['status']!='COMPLETE' or rows[-1]['time']<3000 or len(late)<50:
 result['reason']='B0 thermal-calibration integration incomplete; no B7 production release.'
else:
 t=np.array([r['time'] for r in late]);u=np.array([r['urms_conv'] for r in late]);q=np.array([r['top_flux'] for r in late]);pr=np.array([r['Pr_mean'] for r in late]);re=np.array([r['Re_mean'] for r in late])
 trend=float(np.polyfit(t,u,1)[0]*1000/u.mean());flux_ratio=float(q.mean()/meta['bottom_flux']);flux=[];conductive=[]
 for file in sorted(src.glob('frame_*.jld2')):
  if int(file.stem.split('_')[1])/1000<2000:continue
  with h5py.File(file) as h:
   z=h['z'][:];mid=np.argmin(abs(z-.5));flux.append(float(h['enthalpy_flux_profile'][:][mid]));conductive.append(float(-meta['conductivity']*np.gradient(h['mean_temperature'][:],z)[mid]))
 enthalpy_ratio=float(np.mean(flux)/meta['bottom_flux']);conv_ratio=float(1-np.mean(conductive)/meta['bottom_flux'])
 checks={'rms_within_25pct_of_0.066':.0495<=u.mean()<=.0825,'top_bottom_flux_balance_10pct':.9<=flux_ratio<=1.1,'rms_trend_less_10pct_per_thermal_time':abs(trend)<.1,'steady_mid_layer_nonconductive_fraction_between_0.1_and_0.3':.1<=conv_ratio<=.3,'Pr_within_factor_1.5_of_0.396':.396/1.5<=pr.mean()<=.396*1.5,'Re_within_factor_1.5_of_4703':4703/1.5<=re.mean()<=4703*1.5,'energy_residual_below_0.1pct':max(abs(r['defect_over_bottom_heat']) for r in late)<.001}
 result.update(status='PASS' if all(checks.values()) else 'FAIL',checks=checks,mean_rms=float(u.mean()),rms_trend_per_thermal_time=trend,mean_top_flux_over_bottom=flux_ratio,mean_mid_enthalpy_over_bottom=enthalpy_ratio,inferred_steady_mid_nonconductive_over_bottom=conv_ratio,heat_flux_note='Nonconductive flux inferred as imposed total flux minus measured conduction; interpreted only with late-time heat-flux balance. Enthalpy flux is separately reported and is not equated with total convective transport.',mean_Pr=float(pr.mean()),mean_Re=float(re.mean()))
(out/'B0_calibration_assessment.json').write_text(json.dumps(result,indent=2)+'\n')
if result['status']=='PASS':(out/'B0_CALIBRATION_PASS.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
