"""Read-only summaries of separately archived validation studies."""
import json
from pathlib import Path

def validation_reviews(root,inputs):
    root=Path(root).resolve();result=[]
    def read(file):
        file=Path(file).resolve()
        if not file.is_relative_to(root):raise ValueError('Validation artifact escaped study')
        if file.stat().st_size>4*1024*1024:raise ValueError('Validation metadata exceeds limit')
        return json.loads(file.read_text(encoding='utf-8-sig'))
    def relative(file):
        file=file.resolve()
        if not file.is_relative_to(root):raise ValueError('Artifact link escaped study')
        return file.relative_to(root).as_posix() if file.is_file() else None
    for folder in sorted((root/'results').glob('validation_*')):
        if not (folder/'audit.json').is_file():continue
        bound={};lengths={}
        try:
            audit=read(folder/'audit.json');bound={role:audit['inputs'][role]['structure_sha256'] for role in ('candidate','receptor')}
            if not all(any(i.get('role')==role and i.get('sha256')==sha for i in inputs) for role,sha in bound.items()):continue
            lengths={role:audit['inputs'][role]['sequence_length'] for role in bound}
            config=read(folder/'configuration.json');compute=read(folder/'compute_status.json') if (folder/'compute_status.json').is_file() else {'status':'NOT_ASSESSED'}
            counts={'completed_runs':0,'final_poses':0,'reviewed_poses':0,'qc_representatives':0,'qc_total':0,'qc_incomplete':0,'complete_molprobity':0,'continuation_eligible':0};planned_known=True
            for run in sorted((folder/'runs').glob('group*_step*')):
                if not (run/'run_report.json').is_file():continue
                r=read(run/'run_report.json')
                if r.get('status')!='COMPLETED' or r.get('input_sha256')!=bound:continue
                n=r.get('score_count')
                if type(n) is not int or not 0<=n<=1600:raise ValueError('Invalid final-pose count')
                counts['completed_runs']+=1;counts['final_poses']+=n
                reviews=sorted((run/'reviews').glob('review_*'))
                if not reviews:continue
                review=reviews[-1]
                if (review/'screen_summary.json').is_file():
                    s=read(review/'screen_summary.json');m=s.get('screened')
                    if type(m) is not int or not 0<=m<=n:raise ValueError('Invalid reviewed-pose count')
                    counts['reviewed_poses']+=m
                    total=s.get('representatives')
                    if total is None:planned_known=False
                    elif type(total) is not int or not 0<=total<=8:raise ValueError('Invalid selected-representative count')
                    else:counts['qc_total']+=total
                if (review/'representative_validation.json').is_file():
                    reps=read(review/'representative_validation.json')
                    if not isinstance(reps,list) or len(reps)>8:raise ValueError('Invalid representative ledger')
                    counts['qc_representatives']+=sum(x.get('status')=='COMPLETED_BOUNDED' and x.get('molprobity_after',{}).get('status')=='COMPLETED' for x in reps)
                    counts['qc_incomplete']+=sum(x.get('status')!='COMPLETED_BOUNDED' or x.get('molprobity_after',{}).get('status')!='COMPLETED' for x in reps)
                    counts['complete_molprobity']+=sum(x.get('molprobity_after',{}).get('status')=='COMPLETED' for x in reps)
                    counts['continuation_eligible']+=sum(x.get('gate_eligible') is True and x.get('geometry_status')=='几何初筛候选' and x.get('molprobity_after',{}).get('status')=='COMPLETED' for x in reps)
            if counts['completed_runs']>6 or counts['final_poses']>9600:raise ValueError('Validation budget exceeded')
            if not planned_known:counts['qc_total']=None
            af3=read(folder/'af3/submission_status.json') if (folder/'af3/submission_status.json').is_file() else {'status':'NOT_ASSESSED'}
            result.append({'id':folder.name,'input_sha256':bound,'lengths':{role:audit['inputs'][role]['sequence_length'] for role in bound},'compute_status':compute.get('status','NOT_ASSESSED'),'updated_at':compute.get('updated_at'),'reason':compute.get('reason'),'counts':counts,'max_runs':config['limits']['max_docking_runs'],'af3_status':af3.get('status','NOT_ASSESSED'),'af3_initial_jobs':af3.get('initial_jobs'),'report_file':relative(folder/'验证执行报告.md'),'af3_jobs_file':relative(folder/'af3/initial_5_seed_jobs.json'),'robustness':read(folder/'robustness_summary.json') if (folder/'robustness_summary.json').is_file() else None,'experimental':read(folder/'experimental_status.json') if (folder/'experimental_status.json').is_file() else None,'binding':'NOT_ASSESSED','scope':'Separate supplementary review; execution/QC counts are not independent poses or evidence of binding'})
        except (OSError,ValueError,KeyError,TypeError,AttributeError) as error:
            result.append({'id':folder.name,'input_sha256':bound or None,'lengths':lengths,'compute_status':'UNAVAILABLE','reason':'补充验证记录未能完整读取：'+str(error),'counts':None,'binding':'NOT_ASSESSED'})
    return result
