"""Reusable batch evidence summary, with smoke and historical runs kept separate."""
import json
from pathlib import Path
from ..utils.core import now,digest,csv_text

def summarize(root,runtime,data,include_evidence=True):
 production={j for b in data['batches'] if b.get('purpose','PRODUCTION')=='PRODUCTION' for j in b.get('job_ids',[])}
 smoke={j for b in data['batches'] if b.get('purpose')=='SMOKE' for j in b.get('job_ids',[])}
 jobs=[j for j in data['jobs'] if j['job_id'] in production];pairs=[]
 for pair in data['pairs']:
  row=dict(pair);runs=[j for j in jobs if j['pair_id']==pair['pair_id']];job=runs[0] if runs else None
  row.update(docking_status=job['status'] if job else 'NOT_STARTED',QC_status='NOT_CHECKED',result_status='NOT_RUN',runs=[{'job_id':j['job_id'],'run_id':j.get('run_id'),'status':j['status'],'attempt':j.get('attempt')} for j in runs])
  if job:
   row.update(run_id=job.get('run_id'),result_status='REVIEW_REQUIRED' if job['status']=='COMPLETED' else job['status'],engine=next((b['engine'] for b in data['batches'] if job['job_id'] in b.get('job_ids',[]) and b.get('engine')),None))
   if include_evidence and job.get('run_id') and job['status']=='COMPLETED':
    try:
     from ..analysis.result_management import detail
     from ..analysis.service import checked_analysis
     from ..analysis.model_qc import latest_qc
     evidence=detail(root,job['run_id'],runtime);aid=evidence.get('analysis_id');qc=None
     if aid:
      _,analysis=checked_analysis(root,aid);qc=latest_qc(root,analysis)
     row.update(analysis_id=aid,counters=evidence.get('counters'),conclusion=evidence.get('conclusion'),next=evidence.get('next'),affinity=evidence.get('affinity'),interface=evidence.get('interface'),QC_status=qc['status'] if qc else 'NOT_CHECKED',qc_summary={k:qc.get(k) for k in ['qc_id','status','total','complete','eligible']} if qc else None)
    except (OSError,ValueError,KeyError,TypeError) as exc:row.update(QC_status='UNAVAILABLE',evidence_error=str(exc))
  row['execution_status']=(job.get('result') or {}).get('execution_status',job['status']) if job else 'NOT_EXECUTED'
  from ..science.audits import run_audits
  audits=[]
  for native_run in dict.fromkeys(j.get('run_id') for j in runs if j.get('run_id')):
   try:
    a=run_audits(root,native_run)
    if a['audited_model_count']:audits.append({'run_id':native_run,**a})
   except (OSError,ValueError,KeyError) as exc:audits.append({'run_id':native_run,'status':'REVIEW','error':str(exc),'audited_model_count':0})
  row['independent_audits']=audits;row['scientific_quality']=('ELIGIBLE_FOR_FURTHER_VALIDATION' if any(a['status']=='ELIGIBLE_FOR_FURTHER_VALIDATION' for a in audits) else 'REVIEW' if any(a['status']=='REVIEW' for a in audits) else 'REJECT') if audits else 'NOT_ASSESSED'
  row['further_validation_eligibility']='REVIEW' if not audits else row['scientific_quality']
  pairs.append(row)
 counts={
  'candidates':len({p['candidate_id'] for p in pairs}),
  'targets':len({p['target_id'] for p in pairs}),
  'pairs':len(pairs),
  'completed_pairs':sum(p['docking_status']=='COMPLETED' for p in pairs),
  'failed_pairs':sum(p['docking_status']=='FAILED' for p in pairs),
  'smoke_jobs':len(smoke),
  'geometry_candidate_pairs':sum(((p.get('counters') or {}).get('geometry_candidates') or 0)>0 for p in pairs),
  'qc_passed_pairs':sum(((p.get('counters') or {}).get('continuation') or 0)>0 for p in pairs),
 }
 counts['exploratory_ready_pairs']=sum(p['preparation_status']=='READY' for p in pairs)
 counts['scientifically_admitted_pairs']=sum(p['preparation_status']=='READY' and
     (p.get('scientific_admission') or {}).get('basis')!='VALIDATED_PDB_INPUTS' for p in pairs)
 counts['independently_audited_models']=sum(a['audited_model_count'] for p in pairs for a in p['independent_audits'])
 counts['unfinished_pairs']=len(pairs)-counts['completed_pairs'];counts['needs_review_pairs']=sum(p['result_status']=='REVIEW_REQUIRED' for p in pairs)
 return {'generated_at':now(),'pairing':data.get('pairing'),'counts':counts,'pairs':pairs,'batches':data['batches'],'discovery':data.get('discovery',[]),'limitations':['计算完成不等于结构质控通过或真实结合；不同引擎原始分数不混合。','当前WSL执行器仅验证了单组合连续运行；内存为准入预算，未实现操作系统硬限制。','短柔性肽、膜蛋白、RNA及脂质的专用执行适配器仍待接入；不强行套用普通蛋白对接。','续算保留已完成组合；中断的原生作业需核查后按组合重试，不承诺引擎步级恢复。']}


def pair_csv(root, runtime):
    from .service import view

    columns = [('顺序', 'pairing_index'), ('候选', 'candidate_name'), ('受体', 'target_name'),
               ('准备状态', 'preparation_status'), ('队列状态', 'docking_status'), ('引擎', 'engine'),
               ('质控状态', 'QC_status'), ('运行编号', 'run_id'), ('需处理项', 'reason')]

    def cell(value):
        if isinstance(value, str) and value.lstrip().startswith(('=', '+', '-', '@')):
            return "'" + value
        return value

    rows = [{label: cell(pair.get(key)) for label, key in columns} for pair in view(root, runtime)['pairs']]
    return '\ufeff' + csv_text(rows, [label for label, _ in columns])

def global_matrix(inventory):
 rows=[]
 for c in inventory['candidates']:
  for t in inventory['targets']:
   ident=t['identity']
   rows.append({'inventory_pair_id':'inventory_'+digest([c['sequence'],ident])[:24],'candidate_sequence_sha256':digest(c['sequence']),'candidate_length':c['length'],'target_identity':ident,'status':'SOURCE_PROJECT_PREPARATION_REQUIRED','reason':'在来源任务中核对组合与结构版本','candidate_sources':c['sources'],'target_sources':t['sources']})
 return rows

def document(root,runtime):
 from .service import view
 from .inventory import scan
 data=view(root,runtime);summary=data['summary'];inventory=scan(runtime);audit=global_matrix(inventory);base=Path(root).resolve();pairs={(p['candidate_id'],p['target_id']):p for p in summary['pairs']}
 for row in audit:
  cs=[s['candidate_id'] for s in row['candidate_sources'] if Path(s['root']).resolve()==base]
  ts=[s['target_id'] for s in row['target_sources'] if Path(s['root']).resolve()==base]
  match=next((pairs[(c,t)] for c in cs for t in ts if (c,t) in pairs),None)
  if match:row.update(active_pair_id=match['pair_id'],status=match['docking_status'],preparation_status=match['preparation_status'],reason=match.get('reason'),run_id=match.get('run_id'),QC_status=match['QC_status'])
 summary.update(all_project_inventory=inventory,all_project_metadata_matrix=audit)
 return summary

def export_summary(root,runtime,destination):
 summary=document(root,runtime)
 target=Path(destination);target.parent.mkdir(parents=True,exist_ok=True);target.write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
 return summary
