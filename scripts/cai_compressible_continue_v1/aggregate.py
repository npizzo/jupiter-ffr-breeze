"""Assemble completed B0 segments for the unchanged calibration assessment, on Unity."""
from pathlib import Path
import sys,json,csv,tomllib,subprocess,tempfile,shutil
HERE=Path(__file__).resolve().parent

def assemble(sources,out,expected):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    rows={};frames={};headers=None;provenance=[]
    for src in map(Path,sources):
        meta=tomllib.loads((src/'metadata.toml').read_text())
        assert meta['status'] in ('COMPLETE','WALL_LIMIT')
        for key,value in expected.items():
            if key!='wall_seconds':assert meta[key]==value,(src,key,meta.get(key),value)
        with (src/'diagnostics.csv').open() as fp:
            reader=csv.DictReader(fp)
            if headers is None:headers=reader.fieldnames
            assert headers==reader.fieldnames
            for row in reader:
                t=float(row['time']);assert t<=expected['stop_time']+1e-8
                rows[t]=row
        for f in src.glob('frame_*.jld2'):
            t=int(f.stem.split('_')[1])/1000
            if 2000<=t<=expected['stop_time']+1e-8:frames[t]=f.resolve()
        provenance.append(str(src.resolve()))
    assert meta['status']=='COMPLETE' and meta['final_time']>=expected['stop_time']
    assert max(rows)==expected['stop_time']
    with (out/'diagnostics.csv').open('w') as fp:
        writer=csv.DictWriter(fp,fieldnames=headers);writer.writeheader();writer.writerows(rows[t] for t in sorted(rows))
    # The final metadata includes unchanged physics and completed target time.
    shutil.copy2(Path(sources[-1])/'metadata.toml',out/'metadata.toml')
    for t,f in frames.items():(out/f.name).symlink_to(f)
    (out/'segments.json').write_text(json.dumps({'sources':provenance,'rows':len(rows),'late_frames':len(frames),'budget_scope':'Each native segment resets its own energy/source ledger; no global-budget interpretation is implied.'},indent=2)+'\n')

def selftest():
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp);sources=[]
        for i,(ts,status) in enumerate([([0,2000,2500],'WALL_LIMIT'),([2500,2750,3000],'COMPLETE')]):
            p=d/str(i);p.mkdir();sources.append(p)
            (p/'metadata.toml').write_text(f'case="B0"\nomega=0.0\nstop_time=3000.0\nstatus="{status}"\nfinal_time={ts[-1]}.0\n')
            (p/'diagnostics.csv').write_text('time,marker\n'+''.join(f'{t},{i}\n' for t in ts))
            for t in ts:(p/f'frame_{t*1000:09d}.jld2').write_text('fixture')
        expected={'case':'B0','omega':0.,'stop_time':3000.}
        assemble(sources,d/'out',expected)
        rows=list(csv.DictReader((d/'out/diagnostics.csv').open()))
        assert [float(r['time']) for r in rows]==[0,2000,2500,2750,3000]
        assert next(r for r in rows if r['time']=='2500')['marker']=='1'
        assert len(list((d/'out').glob('frame*')))==4
        for changes in ({'omega':1.},{'stop_time':4000.}):
            try:assemble(sources,d/('bad'+str(len(list(d.iterdir())))),dict(expected,**changes))
            except AssertionError:pass
            else:raise AssertionError('Inconsistent aggregate accepted')
    print('CALIBRATION_ASSEMBLY_SELFTEST_PASS',flush=True)

if __name__=='__main__':
    if sys.argv[1]=='selftest':selftest()
    else:
        statepath=Path(sys.argv[1]);s=json.loads(statepath.read_text());assert s['status']=='COMPLETE' and s['last_completed_time']==3000
        sources=[Path(s['initial_source'])]+[Path(j['output_directory'])/'parent' for j in s['jobs'] if j.get('outcome') in ('WALL_LIMIT','COMPLETE')]
        out=statepath.parent/'calibration';out.mkdir(exist_ok=False)
        expected=tomllib.loads((HERE/'B0.toml').read_text())
        assemble(sources,out/'assembled',expected)
        subprocess.run([sys.executable,str(HERE/'assess.py'),str(out/'assembled'),str(out)],check=True)
