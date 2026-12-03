"""Bounded, append-only mature validation bound to exact docking coordinates."""
import json,math,os,re,signal,subprocess,time,zipfile
from pathlib import Path
from .service import checked_analysis
from ..utils.core import digest,uid,now,write_new,atomic_view

VERSION='ampdock-model-qc-v1'
QC_PYTHON='/home/ampdock/.venvs/amp-qc_20261029/bin/python'
METRICS=('clashscore','ramachandran_outliers_percent','ramachandran_favored_percent','rotamer_outliers_percent','molprobity_score','rms_bonds_angstrom','rms_angles_degrees','cbeta_outliers')
STATUSES={'COMPLETED','PARTIAL','FAILED','TIMED_OUT','CANCELLED','NOT_ASSESSED'}

def identity(report):
 if not isinstance(report,dict):raise ValueError('Invalid analysis snapshot object')
 return digest({'analysis_id':report['analysis_id'],'run_id':report['run_id'],'input_sha256':report.get('input_sha256'),'source_files':report.get('source_files'),
  'models':[{k:m.get(k) for k in ('pose_id','rank','file','sha256','native_score','dfire_score','cluster_id')} for m in report.get('models',[])]})

def normalized(row,result):
 result=dict(result) if isinstance(result,dict) else {'status':'FAILED','reason':'Invalid worker output'}
 status=result.get('status','FAILED');metrics=result.get('metrics') or {}
 if not isinstance(metrics,dict):metrics={};status='FAILED';result['reason']='Invalid metric object'
 if status not in STATUSES:status='FAILED';result['reason']='Unknown worker status'
 if result.get('input_sha256')!=row['sha256'] or result.get('input_unchanged') is False:
  status='FAILED';metrics={};result['reason']='Validation coordinate hash mismatch or modified input'
 if status in ('COMPLETED','PARTIAL'):
  valid=result.get('input_unchanged') is True and all(type(metrics.get(k)) in (int,float) and math.isfinite(metrics[k]) and metrics[k]>=0 for k in METRICS)
  valid=valid and all(metrics[k]<=100 for k in METRICS if k.endswith('_percent'))
  if not valid:status='FAILED';metrics={};result['reason']='Required native metrics missing or non-finite'
 if status not in ('COMPLETED','PARTIAL'):metrics={}
 # Existing project continuation gate, unchanged; it is not a binding/accuracy test.
 eligible=status=='COMPLETED' and row['geometry_candidate'] is True and metrics['cbeta_outliers']==0 and metrics['ramachandran_outliers_percent']==0 and metrics['rotamer_outliers_percent']<=1.5
 return {**row,'molprobity':{**result,'status':status,'metrics':metrics},'gate_eligible':eligible}

def aggregate(rows):
 statuses=[r['molprobity']['status'] for r in rows];complete=statuses.count('COMPLETED')
 status='COMPLETED' if rows and complete==len(rows) else 'PARTIAL' if any(s in ('COMPLETED','PARTIAL') for s in statuses) else 'CANCELLED' if 'CANCELLED' in statuses else 'TIMED_OUT' if 'TIMED_OUT' in statuses else 'FAILED'
 return {'status':status,'complete':complete,'total':len(rows),'eligible':sum(r['gate_eligible'] for r in rows),'models':rows,'rule_version':VERSION,
  'scope':'Mature tool completion and the unchanged project continuation gate are separate. Neither proves binding or docking accuracy.'}

def stop_process(process,grace=5):
 if process.poll() is not None:return
 try:
  if os.name!='nt':os.killpg(process.pid,signal.SIGTERM)
  else:process.terminate()
 except ProcessLookupError:return
 try:process.wait(timeout=grace)
 except subprocess.TimeoutExpired:
  try:
   if os.name!='nt':os.killpg(process.pid,signal.SIGKILL)
   else:process.kill()
  except ProcessLookupError:pass
  process.wait(timeout=grace)

def canonical_complex(raw,receptor_atoms):
 """Metadata-only A/B chain mapping for ordered native two-partner exports."""
 lines=[line for line in raw.decode('ascii').splitlines() if line.startswith('ATOM  ')]
 if not 0<receptor_atoms<len(lines):raise ValueError('Invalid native partner boundary')
 output=[];mapping=[]
 for role,chain,part in [('receptor','A',lines[:receptor_atoms]),('candidate','B',lines[receptor_atoms:])]:
  seen=set();chains=set()
  for line in part:
   key=(line[21:27],line[17:20],line[12:16])
   if key in seen:raise ValueError('Duplicate atom within partner')
   seen.add(key);chains.add(line[21])
   output.append(line[:21]+chain+line[22:])
  if len(chains)!=1:raise ValueError('Multi-chain partner requires explicit assembly mapping')
  mapping.append({'role':role,'original_chain':next(iter(chains)),'prepared_chain':chain})
  output.append('TER')
 return ('\n'.join(output)+'\nEND\n').encode('ascii'),{'receptor_atoms':receptor_atoms,'candidate_atoms':len(lines)-receptor_atoms,'chains':mapping,'scope':'Only chain labels and TER records changed; atom order, identities, coordinates unchanged'}

def validate_one(work,row,runtime_root,python=QC_PYTHON,timeout=300):
 folder=work/'mature_qc'/row['pose_id'];folder.mkdir(parents=True,exist_ok=True);dest=folder/'molprobity.json';source=(work/row['qc_file']).resolve()
 try:
  if not source.is_relative_to(work.resolve()) or digest(source.read_bytes())!=row.get('qc_input_sha256',row['sha256']):raise ValueError('Input coordinate hash mismatch')
  command=[python,'-B',str(runtime_root/'scripts/haddock_molprobity.py'),'--file',str(source),'--output',str(dest)]
  with (folder/'worker.log').open('wb') as log:
   process=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,start_new_session=os.name!='nt',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0));start=time.monotonic()
   while process.poll() is None:
    cancelled=(work/'cancel.requested').exists()
    if cancelled or time.monotonic()-start>timeout:
     stop_process(process);result={'status':'CANCELLED' if cancelled else 'TIMED_OUT','input_sha256':row['sha256'],'metrics':{}};break
    time.sleep(.1)
   else:
    result=json.loads(dest.read_text(encoding="utf-8")) if dest.is_file() else {'status':'FAILED','input_sha256':row['sha256'],'metrics':{},'reason':'No mature output','returncode':process.returncode}
    if process.returncode not in (0,None) and result.get('status')=='COMPLETED':result.update(status='FAILED',reason='Worker exit code disagrees with success',metrics={})
  if digest(source.read_bytes())!=row.get('qc_input_sha256',row['sha256']):result.update(status='FAILED',input_unchanged=False)
 except (OSError,ValueError,KeyError,TypeError,subprocess.SubprocessError) as error:
  result={'status':'FAILED','input_sha256':row['sha256'],'metrics':{},'reason':str(error)}
 if row.get('qc_input_sha256'):
  result['qc_input_sha256']=result.get('input_sha256')
  if result.get('input_sha256')==row['qc_input_sha256'] and result.get('input_unchanged') is True:
   result['input_sha256']=row['sha256'];result['chain_preparation']=row['chain_preparation']
 value=normalized(row,result);atomic_view(dest,json.dumps(value['molprobity'],ensure_ascii=False,indent=2));return value

def worker(work,runtime_root,python=QC_PYTHON,timeout=300):
 from concurrent.futures import ThreadPoolExecutor,as_completed
 work=Path(work).resolve();runtime_root=Path(runtime_root).resolve();request=json.loads((work/'qc_request.json').read_text(encoding="utf-8"));rows=[]
 with ThreadPoolExecutor(max_workers=2) as pool:
  futures={pool.submit(validate_one,work,r,runtime_root,python,timeout):r for r in request['models']}
  for future in as_completed(futures):
   row=futures[future]
   try:value=future.result()
   except Exception as error:value=normalized(row,{'status':'FAILED','input_sha256':row['sha256'],'reason':str(error),'metrics':{}})
   rows.append(value);atomic_view(work/'qc_progress.json',json.dumps({'completed':len(rows),'total':len(futures),'stage':'MATURE_QC'}))
   atomic_view(work/'mature_qc_summary.json',json.dumps(aggregate(sorted(rows,key=lambda r:r['rank'])),indent=2))
 return aggregate(sorted(rows,key=lambda r:r['rank']))

def runtime_command(runtime_root):
 from ..docking.engines.haddock_wsl import PYTHON,DISTRO,linux_path
 script=Path(runtime_root)/'tools/haddock_qc_runner.py'
 if not script.is_file() or not (Path(runtime_root)/'scripts/haddock_molprobity.py').is_file():raise ValueError('Mature QC scripts missing from project runtime root')
 return [PYTHON,str(script)] if os.name!='nt' else ['C:/Windows/System32/wsl.exe','-d',DISTRO,'-u','ampdock','--exec',PYTHON,linux_path(script)]

def run_models(root,analysis_id,runtime_root=None,pose_ids=None,cancel=None,progress=None):
 root=Path(root).resolve();runtime_root=Path(runtime_root).resolve() if runtime_root else Path(__file__).resolve().parents[3]
 directory,report=checked_analysis(root,analysis_id)
 if report.get('status')!='COMPLETED':raise ValueError('Only completed analyses can receive independent mature QC')
 from .interpretation import interpret_report
 verdict=interpret_report(report)
 if pose_ids is not None:
  if not isinstance(pose_ids,list) or not 1<=len(pose_ids)<=8 or len(set(pose_ids))!=len(pose_ids) or any(not isinstance(p,str) for p in pose_ids):raise ValueError('Choose 1–8 unique pose IDs')
  selected=[next((m for m in report['models'] if m['pose_id']==p),None) for p in pose_ids]
  if any(m is None for m in selected):raise ValueError('Requested pose missing')
 else:
  ids={c['inspection_representative'] for c in report['clusters']};selected=[m for m in report['models'] if m['pose_id'] in ids]
  selected.sort(key=lambda m:(verdict['poses'][m['pose_id']]['code']!='CANDIDATE',m['interface']['severe_pairs_below_2_angstrom']>0,m['interface']['vdw_overlap_pairs'],m['rank']));selected=selected[:8]
 if not selected:raise ValueError('No representative coordinates available')
 work=root/'results/model_validation'/uid('qc');work.mkdir(parents=True)
 source_raw=(directory/'analysis.json').read_bytes();write_new(work/'source_analysis.json',source_raw)
 request={'version':VERSION,'qc_id':work.name,'analysis_id':analysis_id,'created_at':now(),'analysis_identity_sha256':identity(report),'source_analysis_sha256':digest(source_raw),'input_sha256':report.get('input_sha256'),'models':[]}
 for m in selected:
  if not re.fullmatch('[A-Za-z0-9_.-]{1,80}',m['pose_id']):raise ValueError('Invalid pose ID')
  file=(root/m['file']).resolve();raw=file.read_bytes()
  if not file.is_relative_to(directory) or digest(raw)!=m['sha256']:raise ValueError('Selected pose coordinate hash mismatch')
  name='models/'+m['pose_id']+'.pdb';write_new(work/name,raw)
  request['models'].append({'pose_id':m['pose_id'],'rank':m['rank'],'sha256':m['sha256'],'source_file':m['file'],'qc_file':name,'geometry_candidate':verdict['poses'][m['pose_id']]['code']=='CANDIDATE'})
 if report.get('engine_id','lightdock_wsl')=='lightdock_wsl':
  from .quality import atoms,split_model
  bases=report.get('prepared_files',{'receptor':'lightdock_receptor.pdb','candidate':'lightdock_ligand.pdb'})
  receptor=atoms((directory/bases['receptor']).read_bytes());candidate=atoms((directory/bases['candidate']).read_bytes())
  for row in request['models']:
   raw=(work/row['qc_file']).read_bytes();split_model(raw,receptor,candidate)
   canonical,mapping=canonical_complex(raw,len(receptor));name='prepared_models/'+row['pose_id']+'.pdb';write_new(work/name,canonical)
   row.update(qc_file=name,qc_input_sha256=digest(canonical),chain_preparation=mapping)
 write_new(work/'qc_request.json',json.dumps(request,ensure_ascii=False,indent=2));result=None;process=None;failure=None
 try:
  if cancel and cancel.is_set():raise InterruptedError('Cancelled before launch')
  command=runtime_command(runtime_root)
  # Check the selected interpreter and scientific environment before launching work.
  prefix=command[:-1];check='import os,sys,subprocess; assert os.path.isfile(sys.argv[1]); subprocess.run([sys.argv[2],"-c","import mmtbx,iotbx"],check=True,timeout=12)'
  probe=subprocess.run([*prefix,'-c',check,command[-1],QC_PYTHON],capture_output=True,timeout=20)
  write_new(work/'preflight.log',probe.stdout+probe.stderr)
  if probe.returncode:raise ValueError('Mature QC preflight failed; see preflight.log')
  arg=str(work) if os.name!='nt' else __import__('ampdock.docking.engines.haddock_wsl',fromlist=['linux_path']).linux_path(work)
  argv=[*command,arg];write_new(work/'launch.json',json.dumps({'argv':argv,'max_models':8,'model_timeout_seconds':300,'supervisor_timeout_seconds':1800,'workers':2},indent=2))
  with (work/'supervisor.log').open('wb') as log:
   process=subprocess.Popen(argv,stdout=log,stderr=subprocess.STDOUT,start_new_session=os.name!='nt',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0));start=time.monotonic();stop_at=None
   while process.poll() is None:
    stopping=bool(cancel and cancel.is_set()) or time.monotonic()-start>1800
    if stopping:
     (work/'cancel.requested').touch(exist_ok=True)
     if stop_at is None:stop_at=time.monotonic()
     if time.monotonic()-stop_at>12:
      if os.name=='nt':
       try:subprocess.run([*command,'--stop',arg],timeout=10,capture_output=True)
       except (OSError,subprocess.SubprocessError):pass
      stop_process(process);break
    if int(time.monotonic()-start)%2==0:atomic_view(work/'supervisor_progress.json',json.dumps({'stage':'MATURE_QC','elapsed_seconds':round(time.monotonic()-start,1)}))
    if progress:
     try:value=json.loads((work/'qc_progress.json').read_text(encoding="utf-8"))
     except (OSError,ValueError):value={}
     progress({'stage':'MATURE_QC','message':f"成熟质控 {value.get('completed',0)}/{len(selected)}",'seconds':round(time.monotonic()-start,1)})
    time.sleep(.2)
  if cancel and cancel.is_set():failure=('CANCELLED','User cancelled mature validation')
  elif time.monotonic()-start>1800:failure=('TIMED_OUT','Mature validation supervisor deadline reached')
  elif process.returncode:failure=('FAILED','Mature worker exited with code '+str(process.returncode))
 except InterruptedError as error:failure=('CANCELLED',str(error))
 except (OSError,ValueError,subprocess.SubprocessError) as error:failure=('FAILED',str(error))
 rows=[]
 for row in request['models']:
  file=work/'mature_qc'/row['pose_id']/'molprobity.json'
  try:value=json.loads(file.read_text(encoding="utf-8"));rows.append(normalized(row,value))
  except (OSError,ValueError,TypeError):rows.append(normalized(row,{'status':failure[0] if failure else 'FAILED','input_sha256':row['sha256'],'metrics':{},'reason':failure[1] if failure else 'Missing mature output'}))
 result={**request,**aggregate(rows),'ended_at':now(),'execution_failure':{'status':failure[0],'reason':failure[1]} if failure else None,'file_hashes':{}}
 for file in sorted(work.rglob('*')):
  if file.is_file() and file.name not in ('report.json','bundle.zip'):result['file_hashes'][file.relative_to(work).as_posix()]=digest(file.read_bytes())
 result['report_file']=(work/'report.json').relative_to(root).as_posix();write_new(work/'report.json',json.dumps(result,ensure_ascii=False,indent=2))
 with zipfile.ZipFile(work/'bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for file in sorted(work.rglob('*')):
   if file.is_file() and file.name!='bundle.zip':z.write(file,file.relative_to(work).as_posix())
 return result

def latest_qc(root,report):
 root=Path(root).resolve();fingerprint=identity(report);found=[];errors=[]
 # A newer unfinished attempt must not silently reuse an older success.
 for request_file in sorted((root/'results/model_validation').glob('qc_*/qc_request.json'),reverse=True)[:200]:
  request={}
  try:
   if request_file.stat().st_size>4*1024*1024:continue
   request=json.loads(request_file.read_text(encoding='utf-8'))
   if not isinstance(request,dict):raise ValueError('Invalid QC request object')
   if request.get('analysis_id')!=report['analysis_id']:continue
   if (request_file.parent/'report.json').is_file():break
   if request.get('analysis_identity_sha256')!=fingerprint:raise ValueError('Unfinished QC input binding mismatch')
   snapshot=(request_file.parent/'source_analysis.json').read_bytes()
   if digest(snapshot)!=request['source_analysis_sha256'] or identity(json.loads(snapshot))!=fingerprint:raise ValueError('Unfinished QC source snapshot mismatch')
   heartbeat=request_file.parent/'supervisor_progress.json'
   fresh=(heartbeat.is_file() and time.time()-heartbeat.stat().st_mtime<120) or time.time()-request_file.stat().st_mtime<30
   return {'status':'RUNNING' if fresh else 'FAILED','reason':'独立成熟质控正在运行，尚无最终结果。' if fresh else '独立成熟质控未留下最终报告，需核查中断原因。','qc_id':request_file.parent.name,'models':[],'complete':None,'eligible':None,'total':len(request.get('models',[])) or None}
  except (OSError,ValueError,KeyError,TypeError) as error:
   if isinstance(request,dict) and request.get('analysis_id')==report['analysis_id']:
    return {'status':'FAILED','reason':str(error),'models':[],'complete':None,'eligible':None,'total':None}
 for file in sorted((root/'results/model_validation').glob('qc_*/report.json'),reverse=True)[:200]:
  belongs=False
  try:
   if file.stat().st_size>4*1024*1024:raise ValueError('QC report too large')
   value=json.loads(file.read_text(encoding="utf-8"));
   if not isinstance(value,dict) or not value.get("analysis_id"):raise ValueError("Invalid QC report object or missing analysis binding")
   if value.get('analysis_id')!=report['analysis_id']:continue
   belongs=True
   if value.get('analysis_identity_sha256')!=fingerprint:raise ValueError('QC analysis identity mismatch')
   if not isinstance(value['file_hashes'],dict):raise ValueError('Invalid QC file hash ledger')
   for name,sha in value['file_hashes'].items():
    p=(file.parent/name).resolve()
    if not p.is_relative_to(file.parent.resolve()) or digest(p.read_bytes())!=sha:raise ValueError('QC evidence file hash mismatch')
   snapshot=(file.parent/'source_analysis.json').read_bytes()
   if digest(snapshot)!=value['source_analysis_sha256'] or identity(json.loads(snapshot))!=fingerprint:raise ValueError('QC source snapshot mismatch')
   originals={m['pose_id']:m for m in report['models']};ids=[]
   from .interpretation import interpret_report
   verdicts=interpret_report(report)['poses']
   for row in value['models']:
    m=originals[row['pose_id']];p=(root/m['file']).resolve()
    if row['rank']!=m['rank'] or row['geometry_candidate']!=(verdicts[row['pose_id']]['code']=='CANDIDATE'):raise ValueError('QC selection verdict mismatch')
    if not p.is_relative_to(root/'results/ppi_analysis'/report['analysis_id']) or row['sha256']!=m['sha256'] or digest(p.read_bytes())!=m['sha256']:raise ValueError('QC pose changed')
    if row.get('qc_input_sha256'):
     canonical,mapping=canonical_complex(p.read_bytes(),row['chain_preparation']['receptor_atoms'])
     if digest(canonical)!=row['qc_input_sha256'] or mapping!=row['chain_preparation']:raise ValueError('QC canonical chain mapping mismatch')
    clean=normalized(row,row['molprobity'])
    if clean['molprobity']['status']!=row['molprobity']['status'] or clean['gate_eligible']!=row['gate_eligible']:raise ValueError('Invalid QC verdict')
    ids.append(row['pose_id'])
   if not 1<=len(ids)<=8 or len(ids)!=len(set(ids)):raise ValueError('Invalid QC representative ledger')
   actual=aggregate(value['models'])
   if any(actual[k]!=value[k] for k in ('status','total','complete','eligible')):raise ValueError('QC summary counts disagree with native records')
   found.append(value)
  except (OSError,ValueError,KeyError,TypeError) as error:
   if not belongs:
    try:belongs=json.loads((file.parent/'qc_request.json').read_text(encoding='utf-8')).get('analysis_id')==report['analysis_id']
    except (OSError,ValueError,AttributeError):pass
   if belongs:errors.append({'file':file.relative_to(root).as_posix(),'reason':str(error)})
 if errors and (not found or errors[0]['file']>found[0]['report_file']):return {'status':'FAILED','reason':'Latest mature QC record could not be verified','errors':errors,'models':[],'total':None,'complete':None,'eligible':None}
 return max(found,key=lambda x:(x['created_at'],x['qc_id'])) if found else None


def unbound_qc_issues(root):
 root=Path(root);issues=[]
 for folder in sorted((root/'results/model_validation').glob('qc_*'),reverse=True)[:200]:
  if not folder.is_dir():continue
  file=folder/'report.json' if (folder/'report.json').is_file() else folder/'qc_request.json'
  try:
   if file.stat().st_size>4*1024*1024:raise ValueError('QC metadata too large')
   value=json.loads(file.read_text(encoding='utf-8'))
   if not isinstance(value,dict) or not value.get('analysis_id'):raise ValueError('QC analysis binding missing')
  except (OSError,ValueError):
   try:
    request=json.loads((folder/'qc_request.json').read_text(encoding='utf-8'))
    if isinstance(request,dict) and request.get('analysis_id'):continue
   except (OSError,ValueError):pass
   issues.append({'id':folder.name,'compute_status':'UNAVAILABLE','input_sha256':None,'counts':None,'binding':'NOT_ASSESSED','reason':'独立成熟质控记录损坏，且无法核实其输入归属。'})
 return issues
