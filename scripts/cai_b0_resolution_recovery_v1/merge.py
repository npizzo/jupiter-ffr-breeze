from pathlib import Path
import json,csv,sys,tomllib,os
root=Path.cwd();scratch=Path('/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127');branch=sys.argv[1]
old=root/'runs/cai-b0-resolution-v1'/branch;new=scratch/'b0-resolution-recovery-v1'/branch
assert tomllib.loads((new/'OUTCOME.toml').read_text())['status']=='COMPLETE'
merged=scratch/'b0-resolution-comparison-v1'/branch;out=merged/'parent';out.mkdir(parents=True,exist_ok=False)
meta=tomllib.loads((new/'parent/metadata.toml').read_text());start=meta['start_time']
frames={}
for source in (old/'parent',new/'parent'):
 for p in source.glob('*.jld2'):
  if not p.name.startswith(('full_','frame_')):continue
  t=int(p.stem.split('_')[1])/1000
  if source==old/'parent' and t>start+1e-6:continue
  # Keep regular diagnostic times and the genuine initial fine frame near400.
  if abs(t/2-round(t/2))>1e-6 and not (branch=='fine' and 400<=t<400.01):continue
  if branch=='fine' and 400<=t<400.01:
   if any(q.startswith(p.name.split('_')[0]+'_000400') for q in frames):continue
  frames[p.name]=p
for name,p in frames.items():(out/name).symlink_to(p.resolve())
for name in ('diagnostics.csv','performance.csv'):
 rows={};fields=None
 for source in (old/'parent',new/'parent'):
  with (source/name).open() as f:
   rd=csv.DictReader(f);fields=rd.fieldnames
   for r in rd:
    if None in r.values() or None in r:continue
    try:t=float(r['time'])
    except (ValueError,TypeError):continue
    if source==old/'parent' and t>start+1e-6:continue
    if abs(t/2-round(t/2))<1e-6:rows[t]=r
 with (out/name).open('w') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows[k] for k in sorted(rows))
(out/'metadata.toml').write_text((new/'parent/metadata.toml').read_text())
(merged/'OUTCOME.toml').write_text((new/'OUTCOME.toml').read_text())
(merged/'recovery-provenance.json').write_text(json.dumps({'original':str(old),'recovery':str(new),'restart_time':start,'note':'Frames before restart retained from original attempt; post-restart frames from recovery. Energy and drift ledgers reset at restart; these concatenated columns are segment-local.'},indent=2))
print(str(out),flush=True)
