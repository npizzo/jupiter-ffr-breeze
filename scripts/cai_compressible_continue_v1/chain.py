"""Sequential checkpoint continuation: B0 to3000, then B7 to5000 only after calibration PASS."""
import contextlib, fcntl, hashlib, json, os, subprocess, sys, tempfile, tomllib
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
CASE=os.environ.get('CAI_CASE','B0')
assert CASE in ('B0','B7')
CONTROL=ROOT/('runs/cai-compressible-continue-v1-'+CASE)
STATE=CONTROL/'chain-state.json'
TARGET=3000.0 if CASE=='B0' else 5000.0

def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n');os.replace(tmp,path)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()

@contextlib.contextmanager
def locked():
    CONTROL.mkdir(parents=True,exist_ok=True)
    with (CONTROL/'chain.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX);yield

def verify_receipt(receipt):
    subprocess.run([sys.executable,str(HERE/'gate.py'),'verify',str(receipt)],cwd=ROOT,check=True)

def request(checkpoint,time,iteration,number):
    fresh=checkpoint=='FRESH'
    if fresh:
        assert CASE=='B7' and time==0 and iteration==0
        cal=json.loads((ROOT/'runs/cai-compressible-continue-v1-B0/calibration/B0_calibration_assessment.json').read_text());assert cal['status']=='PASS'
    else:
        checkpoint=Path(checkpoint).resolve();assert checkpoint.is_file()
        assert 0<=time<TARGET and iteration>0
    data={'case':CASE,'fresh':fresh,'checkpoint':'' if fresh else str(checkpoint),'restart_time':float(time),'restart_iteration':int(iteration),
          'target_time':TARGET,'checkpoint_sha256':'' if fresh else sha(checkpoint),'segment':number}
    p=CONTROL/f'request-{number:04d}.toml';assert not p.exists()
    p.write_text('\n'.join(f'{k} = {json.dumps(v)}' for k,v in data.items())+'\n')
    return p

def submit(state,req,receipt,parent=None):
    # Record before RPC: an ambiguous sbatch timeout must not silently duplicate a job.
    state.update(status='SUBMITTING',request=str(req),receipt=str(receipt))
    write(STATE,state)
    cmd=['sbatch','--parsable','--job-name=cai-'+CASE+'-continue','--export=ALL,CAI_CASE='+CASE]
    if parent:cmd+=['--dependency=afterok:'+str(parent)]
    cmd += [str(HERE/'run.sbatch'),str(receipt),str(req)]
    result=subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True,timeout=45)
    if result.returncode:
        state.update(status='SUBMISSION_FAILED',error=result.stderr[-2000:]);write(STATE,state)
        raise RuntimeError(result.stderr)
    job=result.stdout.strip().split(';')[0];assert job.isdigit()
    state.setdefault('jobs',[]).append({'job':job,'request':str(req),'dependency':parent})
    state.update(status='QUEUED',current_job=job);write(STATE,state)
    print('CONTINUATION_SUBMITTED',job,'request',req,flush=True)

def outcome_decision(r):
    assert r['target_time']==TARGET
    assert r['status'] in ('COMPLETE','WALL_LIMIT'), 'Numerical failure: no continuation'
    assert r['final_time']>r['start_time'], 'No progress: no continuation'
    assert r['final_iteration']>0 and Path(r['checkpoint']).is_file()
    if r['final_time']>=TARGET-1e-8:
        assert r['status']=='COMPLETE';return 'COMPLETE'
    assert r['status']=='WALL_LIMIT';return 'CONTINUE'

def selftest():
    with tempfile.TemporaryDirectory() as d:
        cp=Path(d)/'checkpoint';cp.write_bytes(b'test')
        r={'target_time':TARGET,'start_time':46.,'final_time':100.,'final_iteration':1000,'checkpoint':str(cp),'status':'WALL_LIMIT'}
        assert outcome_decision(r)=='CONTINUE'
        assert outcome_decision(dict(r,final_time=TARGET,status='COMPLETE'))=='COMPLETE'
        for changes in ({'status':'FAILED'},{'final_time':46.},{'checkpoint':str(cp)+'missing'},{'target_time':TARGET+1}):
            try:outcome_decision(dict(r,**changes))
            except AssertionError:pass
            else:raise AssertionError('Invalid continuation was accepted')
    print('CONTINUATION_CONTROLLER_SELFTEST_PASS',flush=True)

def main():
    mode=sys.argv[1]
    if mode=='selftest':selftest();return
    if mode=='verify-request':
        r=tomllib.loads(Path(sys.argv[2]).read_text());assert r['target_time']==TARGET
        assert r['case']==CASE
        if r['fresh']:
            assert CASE=='B7' and r['restart_time']==0
            assert json.loads((ROOT/'runs/cai-compressible-continue-v1-B0/calibration/B0_calibration_assessment.json').read_text())['status']=='PASS'
        else:assert sha(r['checkpoint'])==r['checkpoint_sha256']
        print('CHECKPOINT_REQUEST_VERIFIED',r['restart_time'],r['restart_iteration'],flush=True);return
    with locked():
        if mode=='start':
            if STATE.exists():
                print('EXISTING_CHAIN_NO_DUPLICATE',STATE.read_text());return
            receipt=Path(sys.argv[2]).resolve();verify_receipt(receipt)
            req=request(sys.argv[3],float(sys.argv[4]),int(sys.argv[5]),1)
            submit({'target_time':TARGET,'jobs':[],'last_completed_time':float(sys.argv[4]),'initial_source':'/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127/run-B0-2329052/parent' if CASE=='B0' else None},req,receipt)
        elif mode=='running':
            state=json.loads(STATE.read_text());assert state['current_job']==sys.argv[3]
            state.update(status='STARTING',output_directory=sys.argv[2]);write(STATE,state)
        elif mode=='finish':
            out=Path(sys.argv[2]);receipt=Path(sys.argv[3]);job=os.environ['SLURM_JOB_ID']
            state=json.loads(STATE.read_text());assert state['current_job']==job
            verify_receipt(receipt)
            r=tomllib.loads((out/'OUTCOME.toml').read_text());decision=outcome_decision(r)
            assert not (out/'parent/GUARD_STOP.toml').exists()
            assert Path(r['checkpoint']).resolve().parent==out.resolve()/'parent/checkpoints'
            state['jobs'][-1].update(outcome=r['status'],final_time=r['final_time'],output_directory=str(out))
            state.update(last_completed_time=r['final_time'],checkpoint=r['checkpoint'])
            if decision=='COMPLETE':
                state.update(status='COMPLETE');write(STATE,state);print('AUTHORIZED_TARGET_COMPLETE',flush=True)
                if CASE=='B0':
                    subprocess.run(['tools/point4-analysis-env/bin/python',str(HERE/'aggregate.py'),str(STATE)],cwd=ROOT,check=True)
                    assessment=CONTROL/'calibration/B0_calibration_assessment.json'
                    result=json.loads(assessment.read_text());state['calibration_status']=result['status'];write(STATE,state)
                    if result['status']=='PASS':
                        env=dict(os.environ,CAI_CASE='B7')
                        subprocess.run([sys.executable,str(HERE/'chain.py'),'start',str(receipt),'FRESH','0','0'],cwd=ROOT,env=env,check=True)
                    else:print('B7_NOT_RELEASED_CALIBRATION_'+result['status'],flush=True)
            else:
                req=request(r['checkpoint'],r['final_time'],r['final_iteration'],len(state['jobs'])+1)
                submit(state,req,receipt,parent=job)
        elif mode=='failed':
            state=json.loads(STATE.read_text())
            if state['current_job']==sys.argv[3]:
                state.update(status='FAILED_NO_AUTOMATIC_RETRY',output_directory=sys.argv[2],exit_code=sys.argv[4]);write(STATE,state)
        else:raise ValueError(mode)

if __name__=='__main__':main()
