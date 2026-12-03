"""Linux process-group supervisor; no shell and no MD modules."""
import os,sys,json,time,signal,subprocess,pathlib,re,hashlib,shutil,tempfile
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from ampdock.docking.engines.haddock_common import normalize_model
work=pathlib.Path(sys.argv[1]).resolve();request=json.loads((work/'request.json').read_text());start=time.monotonic()
def save(value):
    value['seconds']=round(time.monotonic()-start,1);temp=work/'progress.tmp';temp.write_text(json.dumps(value));temp.replace(work/'progress.json')
child=None
scratch=tempfile.TemporaryDirectory(prefix='ampdock-haddock-')
compute=pathlib.Path(scratch.name)
command=[str(pathlib.Path(sys.executable).parent/'haddock3'),str(compute/'workflow.cfg')]

def export_native():
    original=compute/'native'
    if not original.is_dir():
        return
    destination=work/'native'
    destination.mkdir()
    for source in original.rglob('*'):
        if not source.resolve().is_relative_to(compute):
            continue
        target=destination/source.relative_to(original)
        if source.is_dir() and not source.is_symlink():
            target.mkdir(exist_ok=True)
        elif source.is_file():
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,target)

try:
    # HADDOCK sets POSIX permissions on staged inputs. Windows-mounted
    # directories may reject those operations, so run on the Linux filesystem.
    for name in ('workflow.cfg','staged_receptor.pdb','staged_candidate.pdb'):
        shutil.copyfile(work/name,compute/name)
    env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
    with (work/'native.log').open('wb') as log:
        child=subprocess.Popen(command,cwd=compute,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,env=env)
        (work/'process.json').write_text(json.dumps({'pid':child.pid,'pgid':child.pid,'argv':command,'started_at':time.time()}))
        while child.poll() is None:
            cancelled=(work/'cancel.requested').exists();timeout=time.monotonic()-start>request['parameters']['timeout_seconds']
            if cancelled or timeout:
                os.killpg(child.pid,signal.SIGTERM)
                try:child.wait(timeout=10)
                except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL);child.wait()
                save({'stage':'CANCELLED' if cancelled else 'TIMED_OUT','error':'User cancellation' if cancelled else '24h/task time budget reached'});sys.exit(2)
            stages=sorted(x.name for x in (compute/'native').glob('[0-9]*_*') if x.is_dir())
            save({'stage':'RUNNING','native_stage':stages[-1] if stages else 'initialization','pid':child.pid});time.sleep(.5)
    export_native()
    if child.returncode:raise RuntimeError('HADDOCK exited '+str(child.returncode)+'; see native.log')
    staged={role:(work/('staged_'+role+'.pdb')).read_bytes() for role in ('receptor','candidate')}
    records=[];errors=[];counts={}
    for stage,label in [('1_rigidbody','rigidbody'),('3_emref','emref')]:
        files=sorted((work/'native'/stage).glob('*.pdb'));counts[label]=len(files)
        for source in files:
            try:
                text=source.read_text();match=re.search(r'^REMARK\s+HADDOCK(?:-| )score\s*[:=]\s*([-+\deE.]+)',text,re.M)
                if not match:raise ValueError('Missing native HADDOCK score')
                score=float(match.group(1))
                if not __import__('math').isfinite(score):raise ValueError('Non-finite score')
                raw=normalize_model(text.encode('ascii'),staged);dest=work/'models'/label/source.name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(raw)
                records.append({'stage':label,'native_file':source.relative_to(work).as_posix(),'native_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                    'file':dest.relative_to(work).as_posix(),'sha256':hashlib.sha256(raw).hexdigest(),'native_score':score,'native_id':source.stem})
            except Exception as error:errors.append({'file':source.relative_to(work).as_posix(),'error':str(error)})
    (work/'native_models.json').write_text(json.dumps({'models':records,'failures':errors,'counts':counts},indent=2))
    expected=request['parameters']
    if counts.get('rigidbody')!=expected['sampling'] or counts.get('emref')!=expected['select'] or errors:raise ValueError('Missing, partial or invalid native models; see native_models.json')
    save({'stage':'EXPORTED','counts':counts,'validated_models':len(records)})
except Exception as error:
    save({'stage':'FAIL','error':str(error)});raise
finally:
    if child is not None:
        try:os.killpg(child.pid,signal.SIGTERM)
        except ProcessLookupError:pass
    scratch.cleanup()
