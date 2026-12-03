"""Import independently reviewed models without changing historical run states."""
import csv,io,json,math,zipfile,re
from pathlib import Path
from .store import ScienceStore,evidence,evidence_path
from ..utils.core import digest

STATUSES={'REJECT','REVIEW','ELIGIBLE_FOR_FURTHER_VALIDATION'}
def model_status(native):
 """Geometry gate, not a validated binding classifier or energy estimate."""
 for k in ['heavy_heavy_bad_contacts','all_atom_bad_contacts','severe_pairs_below_2A','contact_pairs_5A']:
  if type(native.get(k)) is not int or native[k]<0:return 'REVIEW'
 if native['heavy_heavy_bad_contacts'] or native['severe_pairs_below_2A'] or native['contact_pairs_5A']==0:return 'REJECT'
 if native['all_atom_bad_contacts'] or native.get('input_admission')!='ADMITTED' or native.get('complete_native_qc') is not True or native.get('unresolved_issues')!=[]:return 'REVIEW'
 return 'ELIGIBLE_FOR_FURTHER_VALIDATION'

def import_phase1(root,source,reviewer,reason):
 refs=evidence(root,[source]);file=evidence_path(root,refs[0])[1];store=ScienceStore(root);existing=store.latest('model_audit',{'source_sha256':refs[0]['sha256']})
 if existing:store.verify(existing);return existing
 rows=[];root=Path(root).resolve()
 with zipfile.ZipFile(file) as z:
  names=z.namelist()
  if len(names)!=7 or len(set(names))!=7 or any('/' in n or '\\' in n for n in names) or sum(x.file_size for x in z.infolist())>10*1024*1024:raise ValueError('审计归档布局或大小无效')
  if z.testzip():raise ValueError('审计归档CRC失败')
  manifest=z.read('manifest.md').decode('utf-8')
  for name in names:
   if name=='manifest.md':continue
   if not any(name in line and digest(z.read(name)) in line for line in manifest.splitlines()):raise ValueError('审计归档内部SHA不一致')
  reader=csv.DictReader(io.StringIO(z.read('43_review_model_reaudit.csv').decode('utf-8-sig')))
  seen=set()
  for r in reader:
   key=(r['run_id'],r['model_id'])
   if key in seen:raise ValueError('重复审计模型')
   seen.add(key);sourcefile=(root/r['original_file']).resolve()
   if not sourcefile.is_relative_to(root/'results/ppi_analysis') or digest(sourcefile.read_bytes())!=r['original_sha256']:raise ValueError('审计对象与本研究模型原件不一致')
   native={'heavy_heavy_bad_contacts':int(r['native_Probe_heavy_heavy_bad_contact_count']),'all_atom_bad_contacts':int(r['native_Probe_all_interchain_bad_contact_count']),'severe_pairs_below_2A':int(r['severe_clash_count_distance_lt2A']),'contact_pairs_5A':int(r['contact_pairs_5A'])}
   calculated=model_status(native)
   if r['phase1_status'] not in STATUSES or r['phase1_status']!=calculated:raise ValueError('审计状态缺少同等级科学依据；未知不能按通过')
   rows.append({'run_id':r['run_id'],'model_id':r['model_id'],'original_file':r['original_file'],'original_sha256':r['original_sha256'],'original_geometry_status':r['original_geometry_status'],'quality_status':calculated,'native':native,'native_max_heavy_heavy_overlap_A':float(r['native_Probe_max_heavy_heavy_overlap_A']),'cluster_id':r['cluster_id']})
 if not rows:raise ValueError('归档无模型审计')
 return store.append('model_audit',{'source_sha256':source['sha256'],'evidence':refs,'models':rows,'execution_status':'COMPLETED','scope':'INDEPENDENT_MODEL_REAUDIT_ONLY; original native statuses preserved'},reviewer,reason)

def run_audits(root,run_id):
 store=ScienceStore(root);models={};sources=[]
 for record in sorted(store.records('model_audit'),key=lambda r:(r['content']['created_at'],r['record_id'])):
  data=record['content']['data'];matches=[m for m in data['models'] if m['run_id']==run_id]
  if not matches:continue
  store.verify(record);sources.append(record['record_id'])
  for m in matches:
   file=(Path(root)/m['original_file']).resolve()
   if not file.is_relative_to(Path(root).resolve()/'results') or digest(file.read_bytes())!=m['original_sha256']:raise ValueError('被审计模型原件校验失败')
   models[m['model_id']]=m
 historical_counts={k:sum(m['quality_status']==k for m in models.values()) for k in STATUSES}
 current={key:m['quality_status'] for key,m in models.items()};invalidated=[]
 for key,m in models.items():
  if m['quality_status']!='ELIGIBLE_FOR_FURTHER_VALIDATION':continue
  try:_current_admission(root,m)
  except (ValueError,OSError,KeyError,TypeError) as exc:current[key]='REVIEW';invalidated.append({'model_id':key,'reason':str(exc)})
 counts={k:sum(status==k for status in current.values()) for k in STATUSES}
 status='NOT_ASSESSED' if not models else 'ELIGIBLE_FOR_FURTHER_VALIDATION' if counts['ELIGIBLE_FOR_FURTHER_VALIDATION'] else 'REVIEW' if counts['REVIEW'] else 'REJECT'
 return {'status':status,'audited_model_count':len(models),'counts':counts,'historical_counts':historical_counts,'invalidated_eligibility':invalidated,'audit_record_ids':sources,'scope':'AUDITED_MODELS_ONLY; execution status unchanged','activity_status':'UNVERIFIED'}


def save_model_review(root,data,reviewer,reason):
 from ..analysis.service import checked_analysis
 from ..analysis.interpretation import interpret_report
 from .admission import evaluate,_qc
 directory,report=checked_analysis(root,data.get('analysis_id'));model=next((m for m in report['models'] if m['pose_id']==data.get('model_id')),None)
 if not model:raise ValueError('模型不属于已校验分析')
 file=(Path(root)/model['file']).resolve()
 if not file.is_relative_to(directory) or digest(file.read_bytes())!=model['sha256']:raise ValueError('模型原件校验失败')
 refs=evidence(root,data.get('evidence'));probe_ref=data.get('probe_evidence');evidence(root,[probe_ref]);p=json.loads(evidence_path(root,probe_ref)[1].read_text(encoding='utf-8'))
 if p.get('status')!='COMPLETED' or p.get('original_sha256',p.get('input_sha256'))!=model['sha256'] or p.get('heavy_coordinates_unchanged') is not True:raise ValueError('原生Probe结果未绑定相同模型/重原子坐标')
 if not isinstance(data.get('unresolved_issues'),list):raise ValueError('须明确未解决问题列表')
 issues=list(data['unresolved_issues'])
 if any(not isinstance(x,str) or not x for x in issues):raise ValueError('未解决问题格式无效')
 request={'candidate_input_id':data.get('candidate_input_id'),'receptor_input_id':data.get('receptor_input_id'),'engine':data.get('engine','lightdock_wsl')}
 # Bind the admission to the native run input hashes, not an unrelated clean pair.
 run=json.loads((Path(root)/'results/ppi_runs'/report['run_id']/'report.json').read_text(encoding='utf-8'))
 actual_scope=run.get('search_scope',run.get('parameters',{}).get('search_scope'))
 if actual_scope is None:
  sampling_file=Path(root)/'results/ppi_runs'/report['run_id']/'sampling.json'
  if sampling_file.exists():actual_scope=json.loads(sampling_file.read_text()).get('search_scope')
 if actual_scope not in {'LOCAL','ALL_SURFACE'}:raise ValueError('原运行采样范围未核实，不能默认作为局部计算放行')
 if data.get('search_scope',actual_scope)!=actual_scope:raise ValueError('模型审查采样范围与实际原生运行不一致')
 decision=evaluate(root,request['candidate_input_id'],request['receptor_input_id'],request['engine'],actual_scope)
 if request['engine']!=run.get('engine_id','lightdock_wsl'):raise ValueError('模型运行引擎与方法审查不一致')
 for role in ['candidate','receptor']:
  if decision.get('bindings',{}).get(role,{}).get('input_sha256')!=run.get('input_sha256',{}).get(role):raise ValueError('准入结构不是该运行的实际输入')
 complete=False
 if data.get('qc_evidence'):
  metrics=_qc(root,data['qc_evidence'],model['sha256']);complete=metrics['ramachandran_outliers_percent']==0 and metrics['rotamer_outliers_percent']<=1.5
 g=model.get('interface',{});native={'heavy_heavy_bad_contacts':p.get('cross_chain_heavy_heavy_bad_contact_count'),'all_atom_bad_contacts':p.get('cross_chain_bad_contact_count'),'severe_pairs_below_2A':g.get('severe_pairs_below_2_angstrom'),'contact_pairs_5A':g.get('residue_contact_count'),'input_admission':decision['status'],'complete_native_qc':complete,'unresolved_issues':issues}
 verdict=interpret_report(report)['poses'][model['pose_id']]['code']
 if verdict!='CANDIDATE':native['unresolved_issues'].append('ORIGINAL_GEOMETRY_GATE_'+verdict)
 for role,key in [('candidate','candidate_residues'),('receptor','receptor_residues')]:
  quality=report.get('input_quality',{}).get(role,{})
  if quality.get('plddt_status')=='ASSESSED':
   if 'residues_plddt_below_70' not in quality:native['unresolved_issues'].append(role+'_INTERFACE_CONFIDENCE_LT70_NOT_ASSESSED')
   elif set(g.get(key,[]))&set(quality['residues_plddt_below_70']):native['unresolved_issues'].append(role+'_INTERFACE_PLDDT_LT70')
 status=model_status(native);modelrow={'run_id':report['run_id'],'model_id':model['pose_id'],'original_file':model['file'],'original_sha256':model['sha256'],'quality_status':status,'native':native,'admission_request':request,'admission_records':decision['records'],'search_scope':actual_scope}
 allrefs=refs+[probe_ref]+([data['qc_evidence']] if data.get('qc_evidence') else [])
 return ScienceStore(root).append('model_audit',{'source_sha256':digest(allrefs),'evidence':allrefs,'models':[modelrow],'scope':'INDEPENDENT_FURTHER_VALIDATION_REVIEW; not binding confirmation'},reviewer,reason)

def _current_admission(root,m):
 from .admission import evaluate
 q=m['admission_request'];admission=evaluate(root,q['candidate_input_id'],q['receptor_input_id'],q['engine'],m['search_scope'])
 if admission['status']!='ADMITTED' or admission['records']!=m['admission_records']:raise ValueError('NOT_EXECUTED：构象的科学准入已失效或发生变化')
 return admission

def require_model_eligibility(root,file):
 from .admission import evaluate
 store=ScienceStore(root);hashvalue=digest(Path(file).read_bytes());matches=[]
 for record in store.records('model_audit'):
  for m in record['content']['data']['models']:
   if m['original_sha256']==hashvalue:matches.append((record,m))
 if not matches:raise ValueError('NOT_EXECUTED：尚无绑定当前构象的进一步验证资格审查')
 record,m=max(matches,key=lambda v:(v[0]['content']['created_at'],v[0]['record_id']));store.verify(record)
 if m['quality_status']!='ELIGIBLE_FOR_FURTHER_VALIDATION':raise ValueError('NOT_EXECUTED：当前构象独立审计为'+m['quality_status'])
 _current_admission(root,m)
 return {'status':'ELIGIBLE_FOR_FURTHER_VALIDATION','audit_record_id':record['record_id'],'input_sha256':hashvalue,'scope':'Further validation only; no binding confirmation'}
