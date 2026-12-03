"""Fail-closed, form-aware scientific entry gate, separate from computation/QC."""
import json,math
from pathlib import Path
from .store import ScienceStore,evidence,evidence_path
from ..utils.core import digest
from ..docking.ppi import checked_input,reference_rows
from ..analysis.profile import checked_structure_bytes,confidence_source,pae_binding,FORMS,SOURCE_TYPES
from ..analysis.quality import input_quality

VERSION='scientific-admission-v1'
IDENTITIES={'CONFIRMED_AMP','CANDIDATE_AMP','KNOWN_PROTEIN','UNRESOLVED'}
ENGINES={'lightdock_wsl','haddock3_wsl'}
SCOPES={'EXPLORATORY_REFERENCE_PPI','AMP_ACTIVITY_EXPLORATION'}
def _required(data,fields):
 for field in fields:
  if not isinstance(data.get(field),str) or not data[field].strip():raise ValueError('缺少科学字段：'+field)
def binding(root,input_id,role):
 row,path=checked_input(root,input_id,role)
 current=next((x for x in reference_rows(root,role) if x.get('candidate_id' if role=='candidate' else 'target_id')==row.get('candidate_id' if role=='candidate' else 'target_id')),None)
 if not current:raise ValueError('参考对象不存在')
 return row,{'input_id':input_id,'role':role,'input_sha256':row['sha256'],'sequence_sha256':digest(row['sequence']),'reference_sha256':row['reference_sha256'],'reference_metadata_sha256':digest(current),'declaration_sha256':digest(row.get('scientific_declaration')),'pae_binding_sha256':digest(row.get('pae'))}

def save_identity(root,input_id,role,data,reviewer,reason):
 row,bound=binding(root,input_id,role);_required(data,['classification','reference_accession','reference_name','source_scope'])
 if data['classification'] not in IDENTITIES or data['source_scope'] not in {'REFERENCE_ONLY','USER_SAMPLE','UNKNOWN'}:raise ValueError('身份或来源范围无效')
 if data.get('reference_sequence')!=row['sequence']:raise ValueError('参考序列必须与实际建模实体逐残基一致；加工片段须单独登记')
 refs=evidence(root,data.get('evidence'))
 if data['classification']=='CONFIRMED_AMP' and not (any(x['kind']=='EXPERIMENT' for x in refs) and str(data.get('activity_experiment','')).strip()):raise ValueError('CONFIRMED_AMP须有独立实验原始证据与方法，序列匹配不证明活性')
 if role=='receptor':
  current=next(x for x in reference_rows(root,role) if x['target_id']==row['target_id'])
  for field in ['organism','strain']:
   registered=str(current.get(field) or '').strip().casefold()
   supplied=str(data.get(field) or '').strip().casefold()
   if registered and supplied and supplied!=registered:raise ValueError('已填写的受体物种或菌株与登记目标不一致')
 return ScienceStore(root).append('identity',{**data,'input_id':input_id,'binding':bound,'evidence':refs,'activity_status':'EXPERIMENT_REVIEW_RECORDED' if data['classification']=='CONFIRMED_AMP' else 'UNVERIFIED','evidence_level':'REVIEW_RECORDED'},reviewer,reason)

def _qc(root,ref,sha):
 evidence(root,[ref]);data=json.loads(evidence_path(root,ref)[1].read_text(encoding='utf-8'));metrics=data.get('metrics',{})
 from ..analysis.model_qc import METRICS
 if ref.get('kind')!='MATURE_QC' or data.get('status')!='COMPLETED' or data.get('input_sha256')!=sha or data.get('input_unchanged') is not True:raise ValueError('成熟单体质控未完成或未绑定同一结构')
 if any(type(metrics.get(k)) not in (int,float) or not math.isfinite(metrics[k]) or metrics[k]<0 for k in METRICS):raise ValueError('成熟质控指标缺失或非有限数值')
 if metrics['cbeta_outliers']!=0:raise ValueError('尚有Cβ异常，需独立结构处理后重新审查')
 return metrics

def save_structure(root,input_id,role,data,reviewer,reason):
 row,raw=checked_structure_bytes(root,input_id)
 if row['role']!=role:raise ValueError('结构角色不符')
 _,bound=binding(root,input_id,role);_required(data,['decision','molecular_form','model_source_type','state','confidence_assessment'])
 if data['decision'] not in {'ADMITTED','HOLD'} or data['molecular_form'] not in FORMS or data['model_source_type'] not in SOURCE_TYPES:raise ValueError('结构审查类型无效')
 issues=data.get('unresolved_issues')
 if not isinstance(issues,list) or any(not isinstance(x,str) or not x.strip() for x in issues):raise ValueError('未解决问题须明确列出，未知不能按零处理')
 refs=evidence(root,data.get('evidence'));source=confidence_source({'scientific_declaration':{'model_source_type':data['model_source_type']}},raw);q=input_quality(raw,source['interpret_as_plddt']);metrics=None
 if data['decision']=='ADMITTED':
  if issues or data['molecular_form'] in {'UNKNOWN','FLEXIBLE_PEPTIDE'} or data['model_source_type']=='UNKNOWN':raise ValueError('存在未解决问题或未验证的分子路线，不能准入')
  metrics=_qc(root,data.get('qc_evidence',{}),row['sha256'])
  if q['missing_heavy_atoms'] or q['ca_chain_breaks']:raise ValueError('结构不完整或断链')
  if source['interpret_as_plddt']:
   if q['plddt_status']!='ASSESSED' or not pae_binding(root,row):raise ValueError('预测单体必须有有效pLDDT及同版本PAE评估')
   _required(data,['domain_orientation_assessment'])
   if q['residues_plddt_below_50']:
    resolution=data.get('uncertainty_resolution',{})
    if resolution.get('strategy') not in {'ENSEMBLE_WITH_EVIDENCE','EXPERIMENTAL_CONSTRAINTS'} or sorted(resolution.get('residues',[]))!=sorted(q['residues_plddt_below_50']):raise ValueError('极低置信区域须逐残基说明有证据的处理，不自动裁剪或忽略')
    evidence(root,resolution.get('evidence'))
 return ScienceStore(root).append('structure',{**data,'input_id':input_id,'binding':bound,'evidence':refs,'computed_input_quality':q,'native_qc_metrics':metrics,'activity_status':'UNVERIFIED'},reviewer,reason)

def save_hypothesis(root,candidate_input_id,receptor_input_id,engine,data,reviewer,reason):
 if engine not in ENGINES:raise ValueError('方法尚未接入验证')
 _required(data,['decision','scope','statement','candidate_state','receptor_state','method_justification'])
 if data['decision'] not in {'ADMITTED','HOLD'} or data['scope'] not in SCOPES:raise ValueError('科学假说范围无效')
 allowed=data.get('allowed_search_scopes',[])
 if not isinstance(allowed,list) or not allowed or any(x not in {'LOCAL','ALL_SURFACE'} for x in allowed):raise ValueError('须明确审查的采样范围')
 _,cb=binding(root,candidate_input_id,'candidate');_,rb=binding(root,receptor_input_id,'receptor');refs=evidence(root,data.get('evidence'))
 return ScienceStore(root).append('hypothesis',{**data,'candidate_input_id':candidate_input_id,'receptor_input_id':receptor_input_id,'engine':engine,'bindings':{'candidate':cb,'receptor':rb},'evidence':refs},reviewer,reason)

def method_blockers(engine, search_scope):
 blockers=[]
 if engine not in ENGINES:blockers.append('METHOD_NOT_VALIDATED')
 if search_scope not in {'LOCAL','ALL_SURFACE'}:blockers.append('SEARCH_SCOPE_INVALID')
 if engine=='haddock3_wsl' and search_scope=='ALL_SURFACE':blockers.append('METHOD_FULL_SURFACE_PROTOCOL_NOT_VALIDATED')
 return blockers

def evaluate(root,candidate_input_id,receptor_input_id,engine,search_scope='LOCAL'):
 blockers=method_blockers(engine,search_scope);records={};bindings={};identities={};structures={};store=ScienceStore(root)
 for role,ident in [('candidate',candidate_input_id),('receptor',receptor_input_id)]:
  try:
   row,bound=binding(root,ident,role);bindings[role]=bound
   for kind in ['identity','structure']:
    record=store.latest(kind,{'input_id':ident})
    if not record:blockers.append(role.upper()+'_'+kind.upper()+'_REVIEW_MISSING');continue
    data=store.verify(record);records[role+'_'+kind]=record['record_id']
    if data['binding']!=bound:blockers.append(role.upper()+'_'+kind.upper()+'_BINDING_STALE')
    if kind=='identity':
     identities[role]=data
     if data['classification']=='UNRESOLVED' or data['source_scope']=='UNKNOWN':blockers.append(role.upper()+'_IDENTITY_UNRESOLVED')
    else:
     structures[role]=data
     if data['decision']!='ADMITTED':blockers.extend([role.upper()+'_STRUCTURE_HOLD',*data['unresolved_issues']])
     if data['molecular_form'] not in {'FULL_LENGTH_PROTEIN','STRUCTURED_PEPTIDE'}:blockers.append(role.upper()+'_FORM_ADAPTER_NOT_VALIDATED')
  except (ValueError,OSError,KeyError,TypeError) as exc:blockers.append(role.upper()+': '+str(exc))
 try:
  record=store.latest('hypothesis',{'candidate_input_id':candidate_input_id,'receptor_input_id':receptor_input_id,'engine':engine})
  if not record:blockers.append('HYPOTHESIS_AND_RECEPTOR_STATE_REVIEW_MISSING')
  else:
   h=store.verify(record);records['hypothesis']=record['record_id']
   if h['bindings']!=bindings:blockers.append('HYPOTHESIS_INPUT_BINDING_STALE')
   if h['decision']!='ADMITTED':blockers.append('HYPOTHESIS_HOLD')
   if search_scope not in h['allowed_search_scopes']:blockers.append('SEARCH_SCOPE_NOT_REVIEWED')
   if h['scope']=='AMP_ACTIVITY_EXPLORATION' and identities.get('candidate',{}).get('classification')=='KNOWN_PROTEIN':blockers.append('KNOWN_PROTEIN_REQUIRES_PPI_SCOPE_OR_SEPARATE_AMP_EVIDENCE')
   for role in ['candidate','receptor']:
    if role in structures and h[role+'_state']!=structures[role]['state']:blockers.append(role.upper()+'_STATE_REVIEW_MISMATCH')
 except (ValueError,OSError,KeyError,TypeError) as exc:blockers.append('HYPOTHESIS: '+str(exc))
 blockers=list(dict.fromkeys(blockers));return {'version':VERSION,'status':'REVIEW' if blockers else 'ADMITTED','execution_status':'NOT_EXECUTED','further_validation_eligibility':'NOT_ASSESSED','blockers':blockers,'records':records,'bindings':bindings,'search_scope':search_scope,'identity_classification':{k:v['classification'] for k,v in identities.items()},'scope':'Admission to exploratory calculation only; not AMP activity, binding or formal result PASS'}

def structure_docking_admission(root, candidate, receptor, engine, search_scope='LOCAL'):
 """Assess the already checked PDB versions for an exploratory engine run."""
 blockers = method_blockers(engine, search_scope)
 inputs = {'candidate': candidate, 'receptor': receptor}
 store = ScienceStore(root)
 for role, row in inputs.items():
  review = store.latest('structure', {'input_id': row['input_id']})
  if review:
   data = store.verify(review)
   if data['binding'].get('input_sha256') == row['sha256']:
    if data['decision'] == 'HOLD':
     blockers.append(role.upper() + '_STRUCTURE_HOLD')
    if data['molecular_form'] == 'FLEXIBLE_PEPTIDE':
     blockers.append(role.upper() + '_FORM_ADAPTER_NOT_VALIDATED')
  if row['sequence_length'] < 2:
   blockers.append(role.upper() + '_SEQUENCE_TOO_SHORT_FOR_ENGINE')
 review = store.latest('hypothesis', {'candidate_input_id': candidate['input_id'],
                                    'receptor_input_id': receptor['input_id'], 'engine': engine})
 if review:
  data = store.verify(review)
  if data['decision'] == 'HOLD' and all(
      data['bindings'][role].get('input_sha256') == row['sha256'] for role, row in inputs.items()):
   blockers.append('HYPOTHESIS_HOLD')
 return {
  'version': VERSION, 'basis': 'VALIDATED_PDB_INPUTS',
  'status': 'REVIEW' if blockers else 'ADMITTED', 'blockers': blockers,
  'search_scope': search_scope, 'execution_status': 'NOT_EXECUTED',
  'further_validation_eligibility': 'NOT_ASSESSED', 'identity_classification': {},
  'bindings': {role: {'input_id': row['input_id'], 'input_sha256': row['sha256']}
               for role, row in inputs.items()},
  'scope': '基于已核对 PDB 的探索性构象计算，结果适用于所选模型。'}


def require_admission(root,candidate_input_id,receptor_input_id,engine,parameters=None, *, structures_only=False):
 search_scope=(parameters or {}).get('search_scope','LOCAL')
 if structures_only:
  candidate, _ = checked_input(root, candidate_input_id, 'candidate')
  receptor, _ = checked_input(root, receptor_input_id, 'receptor')
  result = structure_docking_admission(root, candidate, receptor, engine, search_scope)
 else:
  result=evaluate(root,candidate_input_id,receptor_input_id,engine,search_scope)
 if result['status']!='ADMITTED':raise ValueError('科学准入未通过，NOT_EXECUTED：'+'；'.join(result['blockers']))
 return result
