from pathlib import Path
import json,csv,sys,tomllib,numpy as np
root=Path(sys.argv[1]);cases={}
for name in ('fine','coarse-native','coarse-fixed-length'):
 d=root/name;a=json.loads((d/'analysis.json').read_text());assert a['time_end']>=464
 assert tomllib.loads((d/'OUTCOME.toml').read_text())['status']=='COMPLETE'
 r=[{k:float(v) for k,v in x.items()} for x in csv.DictReader((d/'resolution-diagnostics.csv').open()) if float(x['time'])>=416]
 native=[{k:float(v) for k,v in x.items()} for x in csv.DictReader((d/'parent/diagnostics.csv').open()) if float(x['time'])>=416]
 cases[name]={'stats':{k:float(np.mean([x[k] for x in r])) for k in r[0]},'native':{k:float(np.mean([x[k] for x in native])) for k in ('top_flux','Pr_mean','Re_mean','nu_mean')},'series':r}
f=cases['fine'];checks={};detail={}
checks['fine_not_cutoff_dominated']=f['stats']['velocity_cutoff_fraction']<.01 and f['stats']['w_cutoff_fraction']<.02 and f['stats']['zeta_cutoff_fraction']<.10
for name in ('coarse-native','coarse-fixed-length'):
 c=cases[name];q={}
 for key in ('wrms','urms','median_w_k','velocity_common_variance','w_common_variance','zeta_common_variance'):
  q[key]=abs(c['stats'][key]/f['stats'][key]-1)<=.2
 q['top_flux']=abs(c['native']['top_flux']-f['native']['top_flux'])<=.1*max(abs(f['native']['top_flux']),.001)
 q['mid_enthalpy_flux']=abs(c['stats']['enthalpy_mid']-f['stats']['enthalpy_mid'])<=.2*max(abs(f['stats']['enthalpy_mid']),.0002)
 q['coarse_cutoff']=c['stats']['velocity_cutoff_fraction']<.05 and c['stats']['w_cutoff_fraction']<.05 and c['stats']['zeta_cutoff_fraction']<.20
 # Require resolved signed transfer in two independent halves, not merely overlapping noisy means.
 for kc in (2,4):
  key=f'transfer{kc}';fa=np.array([x[key] for x in f['series']]);ca=np.array([x[key] for x in c['series']]);fh=[x.mean() for x in np.array_split(fa,2)];ch=[x.mean() for x in np.array_split(ca,2)]
  resolved=abs(fa.mean())>max(abs(fh[0]-fh[1])*.5,1e-12) and abs(ca.mean())>max(abs(ch[0]-ch[1])*.5,1e-12)
  q[key]=bool(resolved and all(np.sign(x)==np.sign(fa.mean()) for x in fh+ch) and abs(ca.mean()/fa.mean()-1)<=.3)
 detail[name]=q;checks[name]=all(q.values())
result={'status':'PASS' if all(checks.values()) else 'HOLD','checks':checks,'details':detail,'cases':cases,'threshold_status':'Predeclared exploratory tolerances, not literature error bars. Failure or unresolved transfer is HOLD, not proof of numerical pathology.','B7_release':'Requires manual scientific review of these statistics and three-depth movies plus coarse rotating startup checks; this file alone does not submit B7.'}
(root/'assessment.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
