"""Web and CLI coordination; no fixed research candidate/target identifiers."""
from pathlib import Path
from .inventory import matrix,scan
from .store import BatchStore
from .methods import registry,budget
from .runner import execute
from .properties import properties
from .pairing import load as load_pairing
from .exploratory import list_runs as exploratory_runs
from ..docking.ppi import reference_rows
from ..docking.engines.registry import engine_for

def view(root,runtime):
 pairing=load_pairing(root)
 queue=BatchStore(root);queue.recover();data=queue.snapshot();data['pairs']=matrix(root,pairing);data['engines']=registry();data['properties']=[{'candidate_id':r['candidate_id'],**properties(r.get('sequence_normalized',''))} for r in reference_rows(root,'candidate')];
 data['pairing']={'name':pairing['name'],'total':len(pairing['rows']),'unavailable':len(pairing['rows'])-len(data['pairs'])} if pairing is not None else None
 data['exploratory_runs']=exploratory_runs(root)
 from .reporting import summarize
 from ..utils.core import digest
 candidates={r['candidate_id']:digest(r.get('sequence_normalized','')) for r in reference_rows(root,'candidate')}
 discoveries={d.get('sequence_sha256'):d for d in data['discovery'] if d.get('sequence_sha256')}
 for row in data['pairs']:
  found=discoveries.get(candidates.get(row['candidate_id']))
  if found and found.get('reason') and row['preparation_status']=='MISSING':row['reason']+='；'+found['reason']
 data['summary']=summarize(root,runtime,data);data['pairs']=data['summary']['pairs'];return data

def submit(root,runtime,payload):
 action=payload.get('operation');queue=BatchStore(root)
 if action=='cancel':queue.cancel(payload.get('batch_id'));return {'status':'CANCELLED','snapshot':queue.snapshot()}
 if action not in {'start','resume','retry','sync'}:raise ValueError('批量操作无效')
 rows=matrix(root,load_pairing(root));queue.sync(rows)
 if action=='sync':return {'status':'SAVED','snapshot':queue.snapshot()}
 if payload.get('confirm_run') is not True:raise ValueError('请确认实际执行')
 resources=budget(payload.get('resources',{}))
 if resources['workers']!=1:raise ValueError('当前已验证WSL执行器仅允许单组合并发，避免未验证的资源竞争')
 if action=='start':
  selected=payload.get('pair_ids')
  available={row['pair_id'] for row in rows}
  if not isinstance(selected,list) or not selected or any(not isinstance(ident,str) or ident not in available for ident in selected):
   raise ValueError('所选组合不在当前配对范围内，请刷新后重新选择')
  engine=payload.get('engine_id','lightdock_wsl');adapter=engine_for(root,runtime,engine);params=payload.get('parameters',{})
  if engine=='haddock3_wsl' and params.get('search_scope','LOCAL')!='LOCAL':raise ValueError('HADDOCK全表面协议尚未验证')
  # Validate every native parameter before persisting executable work.
  if hasattr(adapter,'parameters'):validated=adapter.parameters(params)
  else:
   from ..docking.sampling import sampling_parameters
   validated=sampling_parameters(params);validated.pop('replicate_group',None)
  batch=queue.enqueue(selected,engine,validated);ident=batch['batch_id']
 else:
  ident=payload.get('batch_id')
  if not any(b['batch_id']==ident for b in queue.snapshot()['batches']):raise ValueError('批次不存在')
  if action=='retry':queue.retry(ident)
 return {'status':'COMPLETED','batch_id':ident,'snapshot':execute(root,runtime,ident,resources)}
