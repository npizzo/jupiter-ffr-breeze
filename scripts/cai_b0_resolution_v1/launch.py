import fcntl,json,sys,subprocess,os
from pathlib import Path
root=Path.cwd();here=Path(__file__).resolve().parent;out=root/'runs/cai-b0-resolution-v1';state=out/'submission.json'
receipt=str(Path(sys.argv[1]).resolve())
with (out/'launch.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 if state.exists():raise SystemExit('Already submitted: '+state.read_text())
 subprocess.run([sys.executable,str(here/'gate.py'),'verify',receipt],check=True)
 r={'status':'SUBMITTING','receipt':receipt,'jobs':{}};state.write_text(json.dumps(r,indent=2))
 def submit(args):return subprocess.check_output(['sbatch','--parsable',*args],text=True).strip().split(';')[0]
 for branch in ('fine','coarse-native','coarse-fixed-length'):
  args=[] if branch=='fine' else ['--time=03:00:00']
  job=submit([*args,'--job-name=cai-B0-'+branch,str(here/'gpu.sbatch'),receipt,branch]);post=submit(['--dependency=afterok:'+job,str(here/'post.sbatch'),branch])
  r['jobs'][branch]={'job':job,'analysis':post};state.write_text(json.dumps(r,indent=2))
 r['assessment']=submit(['--dependency=afterok:'+':'.join(j['analysis'] for j in r['jobs'].values()),str(here/'assess.sbatch')]);r['status']='SUBMITTED';state.write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2),flush=True)
