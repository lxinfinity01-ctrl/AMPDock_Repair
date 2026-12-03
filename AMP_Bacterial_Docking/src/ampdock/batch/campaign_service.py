"""Shared web/CLI entry points; global campaign and study inputs are explicit."""
import json,os,subprocess
from pathlib import Path
from .campaign import active_campaign
from ..utils.core import digest,uid,write_new
from ..structures.standardize import diagnose,process

def view(runtime):
    result=active_campaign(runtime)
    return result or {'campaign_id':None,'pairs':[],'preparation_tasks':[],'summary':{'total_pairs':0},'scope':'No active research campaign'}

def registered_preview(root):
    from ..docking.ppi import input_rows,reference_rows
    from ..analysis.profile import latest_declaration
    from ..science.store import ScienceStore
    root=Path(root).resolve();models=input_rows(root);rows=[];store=ScienceStore(root)
    for role in ('candidate','receptor'):
        for obj in reference_rows(root,role):
            key='candidate_id' if role=='candidate' else 'target_id';ident=obj[key]
            available=[m for m in models if m['role']==role and m.get(key)==ident]
            entity={'id':role+':'+ident,'role':role,'sequence':obj.get('sequence_normalized',obj.get('target_sequence','')),
                    'molecular_form':'UNKNOWN','model_source_type':'UNKNOWN','identity_classification':'UNRESOLVED','required_components':[]}
            if len(available)==1:
                model=available[0];decl=latest_declaration(root,model) or {}
                context=decl.get('system_context')
                entity.update(structure={'file':model['path'],'sha256':model['sha256']},molecular_form=decl.get('molecular_form','UNKNOWN'),model_source_type=decl.get('model_source_type','UNKNOWN'))
                entity['required_components']={'MEMBRANE':['MEMBRANE'],'NUCLEIC_ACID':['RNA'],'COFACTOR':['COFACTOR']}.get(context,[])
                identity=store.latest('identity',{'input_id':model['input_id']})
                if identity:
                    try:entity['identity_classification']=store.verify(identity)['classification']
                    except (ValueError,OSError):pass
                reviewed=store.latest('structure',{'input_id':model['input_id']})
                if reviewed:
                    try:
                        ref=store.verify(reviewed).get('qc_evidence')
                        if ref:entity['native_qc']={'file':ref['path'],'sha256':ref['sha256']}
                    except (ValueError,OSError,KeyError):pass
            row=diagnose(root,entity)
            if len(available)>1:
                row['issues'].append({'code':'MODEL_SELECTION_REQUIRED','owner':role,'category':'INPUT'})
            rows.append(row)
    return {'entities':rows,'execution_status':'NOT_EXECUTED','docking_started':False,'scope':'Current study inputs only; identity/model declarations remain necessary'}

def standardize_active(runtime):
    runtime=Path(runtime).resolve();pointer=runtime/'state/research_campaigns/active.json'
    if not pointer.exists():raise ValueError('没有全量研究任务；先登记输入')
    from .campaign import Campaign
    campaign=Campaign(runtime,json.loads(pointer.read_text())['campaign_id']);manifest=campaign.manifest()
    file=runtime/'results/standard_preparation_requests'/(uid('request')+'.json')
    write_new(file,json.dumps({'entities':manifest['entities'],'toolchain':manifest.get('toolchain',{})},ensure_ascii=False,indent=2))
    return process(runtime,file,repair=False)

def start_preparation(runtime):
    runtime=Path(runtime).resolve();pointer=runtime/'state/research_campaigns/active.json'
    if not pointer.exists():raise ValueError('没有活动科研任务')
    ident=json.loads(pointer.read_text())['campaign_id'];script=runtime/'tools/campaign_preparation_worker.py'
    if not script.exists():raise ValueError('准备执行器不可用')
    destination=runtime/'results/campaign_preparation_launches'/uid('launch');destination.mkdir(parents=True)
    if os.name=='nt':
        from ..docking.engines.haddock_wsl import linux_path
        command=['wsl.exe','-d','AMP_Docking_Ubuntu_2204','--exec','/opt/ampdock-lightdock/bin/python','-B',linux_path(script),ident]
    else:command=['/opt/ampdock-lightdock/bin/python','-B',str(script),ident]
    with (destination/'worker.log').open('wb') as log:
        proc=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,start_new_session=os.name!='nt',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    write_new(destination/'launch.json',json.dumps({'argv':command,'host_pid':proc.pid},indent=2))
    return {'status':'STARTED','campaign_id':ident,'pid':proc.pid,'scope':'Preparation worker launched, not preparation or docking completed'}
