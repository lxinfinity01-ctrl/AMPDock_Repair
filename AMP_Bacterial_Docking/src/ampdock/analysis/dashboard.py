"""Read-only evidence summaries for existing studies; no scientific scores are merged."""
from contextlib import closing
import json
import sqlite3
from .routing import classify, limits

def summarize(workspace):
    rows=workspace.history();config=limits(workspace.root)
    for row in rows:
        base=workspace.project_root(row['study_id']);db=base/'state/task_status.sqlite'
        with closing(sqlite3.connect(db.as_uri()+'?mode=ro',uri=True)) as con:
            con.row_factory=sqlite3.Row
            candidates=[json.loads(r['data']) for r in con.execute('SELECT * FROM candidates')]
            targets=[json.loads(r['data']) for r in con.execute('SELECT * FROM targets')]
        row['length_classes']=sorted(set(classify(int(c.get('sequence_length') or len(c.get('sequence_normalized',c.get('sequence_raw','')))),config) for c in candidates))
        row['lengths']=sorted(set(int(c.get('sequence_length') or len(c.get('sequence_normalized',c.get('sequence_raw','')))) for c in candidates))
        row['target_names']=[t.get('target_name','') for t in targets]
        row['engines']=[];passed=0;assessed=0
        for file in (base/'results/ppi_runs').glob('*/report.json'):
            report=json.loads(file.read_text(encoding='utf-8'));row['engines'].append(report.get('engine_id','lightdock_wsl'))
        row['engines']=sorted(set(row['engines']))
        completed_analyses = 0
        for file in (base / 'results/research_analysis').glob('*/report.json'):
            try:
                record = json.loads(file.read_text(encoding='utf-8'))
            except (OSError, ValueError):
                continue
            if isinstance(record, dict) and record.get('status') == 'COMPLETED':
                completed_analyses += 1
        row['completed_analyses'] = completed_analyses
        # Only explicit mature-QC PASSED records count, never docking success.
        for file in (base/'results/model_validation').glob('*/report.json'):
            report=json.loads(file.read_text(encoding='utf-8'));assessed+=1
            passed+=report.get('status')=='PASSED'
        row['qc_passed']=bool(passed);row['qc_assessed']=bool(assessed)
        draft=workspace.draft(row['study_id'])['data'].get('research_conditions',{})
        row['structure_type']=draft.get('structure_type','unknown')
    return {'studies':rows,'qc_passed_tasks':sum(r['qc_passed'] for r in rows),'qc_scope':'仅统计明确PASSED的成熟质控报告；历史其他格式不推断为通过'}


def result_summary(root,runtime):
    runs=[]
    for file in (root/'results/ppi_runs').glob('*/report.json'):
        item=json.loads(file.read_text(encoding='utf-8'))
        if item.get('mode')=='EXPLORATORY_PPI':runs.append(item)
    if not runs:return None
    run=max(runs,key=lambda r:r.get('ended_at',r.get('started_at','')))
    analyses=[]
    for file in (root/'results/ppi_analysis').glob('*/analysis.json'):
        item=json.loads(file.read_text(encoding='utf-8'))
        if item.get('run_id')==run['run_id']:analyses.append(item)
    analysis=max(analyses,key=lambda a:a.get('ended_at',a.get('created_at',''))) if analyses else {}
    interpretation=analysis.get('interpretation',{}).get('summary',{})
    qc=analysis.get('mature_qc',{})
    status={key:'NOT_RUN' for key in ['arpeggio','prodigy']}
    for file in sorted((root/'results/research_analysis').glob('*/report.json')):
        item=json.loads(file.read_text(encoding='utf-8'))
        if item.get('tool') in status and run['run_id'] in item.get('input',''):status[item['tool']]=item['status']
    return {'run_id':run['run_id'],'length':run.get('inputs',{}).get('candidate',{}).get('sequence_length'),
      'model_count':run.get('model_count'),'geometry_passed':interpretation.get('counts',{}).get('CANDIDATE'),
      'geometry_scope':'已筛选构象的保守初筛候选数，不等于完整立体化学通过',
      'mature_qc_status':qc.get('status','NOT_ASSESSED'),'mature_qc_passed':qc.get('passed_count'),
      'core_conclusion':interpretation.get('label','尚无足够证据形成结论'),
      'next':interpretation.get('next','先完成构象与界面几何评估'),
      'analysis_status':status,'length_classes':limits(runtime)}
