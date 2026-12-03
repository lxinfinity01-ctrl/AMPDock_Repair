"""Uniform local full-length model preparation, independent of study names.

Only already prepared inputs from registered local studies are considered. Each
source is rechecked. Exact, unambiguous references are copied into the destination;
there are no remote calls, truncation, structure approval or engine execution.
"""
import json
import re
from pathlib import Path
from ..docking.ppi import input_rows,checked_input,register_input,reference_rows
from ..docking.input_checks import applicability
from ..targets.registry import validate
from ..sequence_qc.service import annotate,qc
from ..utils.core import database,records,digest,now,uid,write_new,atomic_view,csv_text,TARGET_FIELDS,audit

def text(value):return str(value or '').strip().casefold()
def strain(value):
    return text(str(value or '').removesuffix('（公开参考，非用户样本鉴定）'))

def source_roots(runtime):
    # Soft deletion hides history; retained, rechecked models remain reusable.
    runtime=Path(runtime).resolve();roots=[runtime]
    for file in sorted((runtime/'state/research_tasks').glob('study_*.json')):
        ident=file.stem
        if not re.fullmatch(r'study_[A-Za-z0-9_]+',ident):continue
        folder=runtime/'studies'/ident
        if folder.is_symlink() or folder.resolve()!=folder or not (folder/'.ampdock-project').is_file():continue
        roots.append(folder)
    return roots

def catalog(runtime):
    result=[];invalid=[]
    for folder in source_roots(runtime):
        rows=input_rows(folder)
        if not rows:continue
        objects={'candidate':{r['candidate_id']:r for r in reference_rows(folder,'candidate')},
                 'receptor':{r['target_id']:r for r in reference_rows(folder,'receptor')}}
        for row in rows:
            role=row.get('role')
            if role not in objects:continue
            try:
                checked,file=checked_input(folder,row.get('input_id'),role)
                key='candidate_id' if role=='candidate' else 'target_id'
                obj=objects[role][checked[key]]
                result.append({'root':folder,'file':file,'input':checked,'object':obj})
            except (ValueError,OSError,KeyError,TypeError,UnicodeError) as error:
                invalid.append({'source_project':folder.relative_to(runtime).as_posix(),
                                'input_id':row.get('input_id'),'reason':str(error)})
    return result,invalid

def unique(options):
    selected={}
    for item in options:
        row=item['input'];key=(row['sha256'],row['reference_sha256'],text(item['object'].get('accession')) if row['role']=='receptor' else '')
        selected.setdefault(key,item)
    return list(selected.values())

def prepare(root,runtime_root,selections=None):
    root=Path(root).resolve();runtime=Path(runtime_root).resolve()
    selections=selections or []
    if not isinstance(selections,list) or len(selections)>1000 or any(not isinstance(s,dict) for s in selections):
        raise ValueError("本机模型选择格式无效")
    sources,invalid=catalog(runtime)
    candidates=reference_rows(root,'candidate');targets=reference_rows(root,'receptor')
    current={'candidate':{},'receptor':{}}
    for row in input_rows(root):
        try:
            valid,_=checked_input(root,row['input_id'],row['role'])
            key='candidate_id' if row['role']=='candidate' else 'target_id'
            current[row['role']].setdefault(valid[key],[]).append(valid)
        except (ValueError,OSError,KeyError,TypeError,UnicodeError):continue
    report={'policy_version':'exact-local-reference-v1','engine_started':False,'applied':[],'issues':[],
            'invalid_sources':invalid,'scope':'完整序列 / 具体物种菌株参考的探索性PPI；不证明身份或活性'}
    for role,objects,key in [('candidate',candidates,'candidate_id'),('receptor',targets,'target_id')]:
        for obj in objects:
            ident=obj[key]
            if current[role].get(ident):continue
            context=applicability(obj,role)
            if not context['allowed']:
                report['issues'].append({'role':role,'object_id':ident,'status':'CONTEXT_REVIEW','message':'；'.join(context['reasons'])});continue
            if role=='candidate':
                options=[s for s in sources if s['input']['role']==role and s['input']['sequence']==obj.get('sequence_normalized')]
            else:
                if obj.get('target_class')!='PROTEIN' or not obj.get('organism') or not obj.get('strain') or not obj.get('gene_name'):
                    report['issues'].append({'role':role,'object_id':ident,'status':'NEEDS_REFERENCE','message':'可以上传与参考序列一致的本地 PDB。自动复用已有受体模型时需要物种、菌株和基因。'});continue
                options=[]
                for source in sources:
                    if source['input']['role']!=role:continue
                    reference=source['object']
                    if not reference.get('accession'):continue
                    if text(obj['organism'])!=text(reference.get('organism')) or strain(obj['strain'])!=strain(reference.get('strain')):continue
                    if text(obj['gene_name'])!=text(reference.get('gene_name')):continue
                    if obj.get('accession') and text(obj['accession'])!=text(reference.get('accession')):continue
                    if obj.get('target_sequence') and obj['target_sequence']!=source['input']['sequence']:continue
                    options.append(source)
            options=unique(options)
            chosen=next((s for s in selections if s.get('role')==role and s.get('object_id')==ident),None)
            selection_method='UNIQUE_EXACT_MATCH'
            if chosen:
                options=[s for s in options if s['input']['input_id']==chosen.get('input_id') and s['root'].relative_to(runtime).as_posix()==chosen.get('source_project')]
                selection_method='USER_SELECTED'
            if len(options)!=1:
                report['issues'].append({'role':role,'object_id':ident,'status':'AMBIGUOUS' if options else 'NO_MATCH',
                    'message':'有多个模型版本，请选择后导入当前任务。' if options else '本机未找到完全匹配且已校验的完整模型，仍需准备。',
                    'options':[{'input_id':s['input']['input_id'],'source_project':s['root'].relative_to(runtime).as_posix(),
                                'name':s['input']['name'],'length':s['input']['sequence_length'],'accession':s['object'].get('accession',''),'sha256':s['input']['sha256'],'path':s['input']['path']} for s in options]})
                continue
            source=options[0];prepared=source['input'];reference=source['object']
            provenance={'source_project':source['root'].relative_to(runtime).as_posix(),'source_input_id':prepared['input_id'],
                        'source_sha256':prepared['sha256'],'reference_sha256':prepared['reference_sha256']}
            reason='统一本机参考准备；来源 '+json.dumps(provenance,ensure_ascii=False)+'。'+prepared.get('reason','')
            try:
                if role=='receptor' and (not obj.get('target_sequence') or not obj.get('accession')):
                    updated={**obj,'target_sequence':prepared['sequence'],'accession':reference['accession'],
                             'notes':obj.get('notes','')+'；统一准备复用已校验的本机公开参考单体，仅作探索性计算。',
                             'evidence_source':obj.get('evidence_source','')+'；'+reason}
                    file=write_new(root/'data/raw/incoming'/uid('reference_target')/'target.csv',csv_text([updated],TARGET_FIELDS))
                    validate(root,file)
                raw=source['file'].read_bytes()
                if digest(raw)!=prepared['sha256']:raise ValueError('模型来源在准备过程中变化，请重试检查')
                added=register_input(root,raw,prepared['name'],role,ident,'统一准备程序',reason,
                                     source='本机参考复用 · '+provenance['source_project']+' · '+prepared['input_id'])
                checked_input(root,added['input_id'],role)
                if role=='candidate' and not obj.get('identity_annotation') and reference.get('identity_annotation'):
                    annotate(root,ident,reference['identity_annotation'],'统一准备程序',reason,False,'PROTEIN_LIKE');qc(root)
                report['applied'].append({'role':role,'object_id':ident,'input_id':added['input_id'],
                                          'length':added['sequence_length'],'sha256':added['sha256'],'selection_method':selection_method,**provenance})
            except (ValueError,OSError,KeyError,TypeError,UnicodeError) as error:
                report['issues'].append({'role':role,'object_id':ident,'status':'PREPARATION_ERROR','message':str(error)})
    report['prepared_inputs']=len(input_rows(root))
    stamp=now();report['checked_at']=stamp
    folder=root/'results/reference_preparation'/uid('automatic');folder.mkdir(parents=True)
    report['report_file']=(folder/'report.json').relative_to(root).as_posix()
    write_new(folder/'report.json',json.dumps(report,ensure_ascii=False,indent=2))
    atomic_view(root/'state/reference_preparation.json',json.dumps(report,ensure_ascii=False,indent=2))
    audit(root,'uniform_reference_preparation',{'applied':len(report['applied']),'issues':len(report['issues']),
                                               'report_file':report['report_file'],'engine_started':False})
    return report
