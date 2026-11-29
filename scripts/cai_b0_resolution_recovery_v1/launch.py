import fcntl,json,sys,subprocess
from pathlib import Path
root=Path.cwd();here=Path(__file__).resolve().parent;scratch=Path('/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127');out=scratch/'b0-resolution-recovery-v1';out.mkdir(exist_ok=True);state=out/'submission.json';receipt=str(Path(sys.argv[1]).resolve())
with (out/'launch.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 if state.exists():raise SystemExit('Already submitted')
 subprocess.run([sys.executable,str(here/'gate.py'),'verify',receipt],check=True)
 compare=scratch/'b0-resolution-comparison-v1';compare.mkdir(exist_ok=True)
 if not (compare/'coarse-native').exists():(compare/'coarse-native').symlink_to(root/'runs/cai-b0-resolution-v1/coarse-native')
 r={'status':'SUBMITTING','receipt':receipt,'jobs':{}};state.write_text(json.dumps(r,indent=2))
 def submit(args):return subprocess.check_output(['sbatch','--parsable',*args],text=True).strip().split(';')[0]
 for branch in ('fine','coarse-fixed-length'):
  opts=[] if branch=='fine' else ['--time=02:00:00']
  job=submit([*opts,'--job-name=B0-recover-'+branch,str(here/'gpu.sbatch'),receipt,branch]);post=submit(['--dependency=afterok:'+job,str(here/'post.sbatch'),branch]);r['jobs'][branch]={'job':job,'analysis':post};state.write_text(json.dumps(r,indent=2))
 r['assessment']=submit(['--dependency=afterok:2404978:'+':'.join(j['analysis'] for j in r['jobs'].values()),str(here/'assess.sbatch')]);r['status']='SUBMITTED';state.write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
