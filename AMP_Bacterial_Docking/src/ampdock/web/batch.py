"""Explicit, bounded sequential execution of selected prepared input pairs."""
import json
from pathlib import Path
from ..docking.ppi import checked_input
from ..docking.sampling import sampling_parameters
from ..utils.core import uid,now,atomic_view


def run_batch(root,engine,payload,cancel=None,progress=None):
    pairs=payload.get('pairs')
    if not isinstance(pairs,list) or not 1<=len(pairs)<=20:
        raise ValueError('每次请选择1–20组具体结构组合')
    if payload.get('acknowledge_exploratory') is not True:
        raise ValueError('请确认本次为探索性结构计算')
    params=engine.parameters(payload) if hasattr(engine,"parameters") else sampling_parameters(payload)
    checked=[];seen=set()
    for pair in pairs:
        if not isinstance(pair,dict):raise ValueError('组合格式无效')
        key=(pair.get('candidate_input_id'),pair.get('receptor_input_id'))
        if not all(isinstance(x,str) for x in key):raise ValueError('请选择双方具体结构')
        if key in seen:raise ValueError('同一结构组合不能重复勾选')
        seen.add(key)
        candidate,_=checked_input(root,key[0],'candidate')
        receptor,_=checked_input(root,key[1],'receptor')
        checked.append({'candidate_input_id':key[0],'receptor_input_id':key[1],
            'candidate_label':candidate['label'],'receptor_label':receptor['label'],
            'input_sha256':{'candidate':candidate['sha256'],'receptor':receptor['sha256']},'status':'QUEUED'})
    ident=uid('batch');folder=Path(root)/'results/ppi_batches'/ident;folder.mkdir(parents=True)
    report={'batch_id':ident,'created_at':now(),'status':'RUNNING','total':len(checked),
      'completed':0,'failed':0,'pairs':checked,'engine_id':getattr(engine,'engine_id','lightdock_wsl'),'parameters':params,'manifest_file':(folder/'batch.json').relative_to(root).as_posix()}
    def save():atomic_view(folder/'batch.json',json.dumps(report,ensure_ascii=False,indent=2))
    save()
    for index,pair in enumerate(checked):
        if cancel and cancel.is_set():report['status']='CANCELLED';break
        pair.update(status='RUNNING',started_at=now());save()
        def update(value):
            if progress:progress({**value,'message':f'第{index+1}/{len(checked)}组 · '+value.get('message','计算中'),
              'batch_id':ident,'pair_index':index+1,'pair_count':len(checked)})
        try:
            # A batch identifies selected pairs only; each pair retains its own native run and repeat group.
            request={**params,'mode':'EXPLORATORY_PPI','acknowledge_exploratory':True,
                     'structures_only':payload.get('structures_only') is True,
                     'candidate_input_id':pair['candidate_input_id'],'receptor_input_id':pair['receptor_input_id'],
                     'replicate_group':uid('sampling')}
            result=engine.run(request,cancel=cancel,progress=update)
            pair['run_ids']=result.get('replicate_run_ids') or ([result['run_id']] if result.get('run_id') else [])
            pair['status']=result.get('status','FAIL');pair['error']=result.get('error','')
            if pair['status']=='COMPLETED':report['completed']+=1
            elif pair['status']=='CANCELLED':report['status']='CANCELLED'
            else:report['failed']+=1
        except InterruptedError:
            pair.update(status='CANCELLED');report['status']='CANCELLED'
        except Exception as error:
            pair.update(status='FAIL',error=str(error));report['failed']+=1
        pair['ended_at']=now();save()
        if report['status']=='CANCELLED':break
    if report['status']!='CANCELLED':
        report['status']='PARTIAL' if report['failed'] and report['completed'] else 'FAIL' if report['failed'] else 'COMPLETED'
    if report['status']=='CANCELLED':
        for pair in checked:
            if pair['status']=='QUEUED':pair['status']='NOT_STARTED'
    report['ended_at']=now()
    if report['failed']:report['error']=f"已完成{report['completed']}组，失败{report['failed']}组；查看各组原因后可单独重试。"
    save();return report


def batch_list(root):
    rows=[]
    for file in sorted((Path(root)/'results/ppi_batches').glob('*/batch.json'),reverse=True):
        try:
            value=json.loads(file.read_text(encoding='utf-8'))
            if isinstance(value,dict):rows.append(value)
        except (ValueError,OSError):continue
    return rows
