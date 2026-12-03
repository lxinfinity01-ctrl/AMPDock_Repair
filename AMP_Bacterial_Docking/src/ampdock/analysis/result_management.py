"""Read-only scientific evidence with independent, versioned run-role metadata.

No raw run, pose, score, QC or validation artifact is rewritten.
"""
import json
import sqlite3
from contextlib import closing
from pathlib import Path
from ..utils.core import digest, now, database, records
from ..docking.ppi import input_rows
from .credibility import evidence_summary
from .result_evidence import ARCHIVE_RUN, archive_detail, archive_pairs, standard_assessment
from .validation_status import validation_reviews

ROLES={'supporting','historical','pending_selection'}
SCHEMA='''
CREATE TABLE IF NOT EXISTS result_tasks(task_id TEXT PRIMARY KEY,primary_run_id TEXT,revision INTEGER NOT NULL DEFAULT 0);
CREATE TABLE IF NOT EXISTS run_roles(task_id TEXT NOT NULL,run_id TEXT NOT NULL,role TEXT NOT NULL CHECK(role IN ('supporting','historical','pending_selection')),PRIMARY KEY(task_id,run_id));
CREATE TABLE IF NOT EXISTS role_events(id INTEGER PRIMARY KEY,task_id TEXT NOT NULL,run_id TEXT NOT NULL,role TEXT NOT NULL,created_at TEXT NOT NULL);
PRAGMA user_version=1;
'''

def migrate(root):
    file=Path(root)/'state/result_management.sqlite'
    if file.exists():
        with closing(sqlite3.connect(file)) as con:
            if con.execute('PRAGMA user_version').fetchone()[0]>1:raise ValueError('结果管理数据库版本高于当前程序')
    with closing(sqlite3.connect(file)) as con:con.executescript(SCHEMA);con.commit()
    return file

def read(file):
    return json.loads(file.read_text(encoding='utf-8-sig'))

def task_key(hashes,fallback=''):
    if not isinstance(hashes,dict) or not all(isinstance(hashes.get(k),str) and len(hashes[k])==64 for k in ('candidate','receptor')):
        return 'unbound_'+digest(fallback)[:24]
    return 'pair_'+digest({k:hashes[k] for k in ('candidate','receptor')})[:24]

def metadata(root):
    file=Path(root)/'state/result_management.sqlite'
    if not file.exists():return {},{}
    with closing(sqlite3.connect(file.as_uri()+'?mode=ro',uri=True)) as con:
        tasks={r[0]:{'primary_run_id':r[1],'revision':r[2]} for r in con.execute('SELECT task_id,primary_run_id,revision FROM result_tasks')}
        roles={(r[0],r[1]):r[2] for r in con.execute('SELECT task_id,run_id,role FROM run_roles')}
    return tasks,roles

def catalog(root):
    root=Path(root).resolve();relations,roles=metadata(root);tasks={};issues=[]
    with database(root) as con:registered=records(con,'candidates')
    candidate_labels={c['candidate_id']:c.get('original_id') or '序列 '+str(i+1) for i,c in enumerate(registered)}
    analyses={}
    for file in (root/'results/ppi_analysis').glob('*/analysis.json'):
        try:
            data=read(file);rid=data['run_id']
            if rid not in analyses or data.get('ended_at','')>analyses[rid].get('ended_at',''):analyses[rid]=data
        except (OSError,ValueError,KeyError,TypeError):issues.append({'file':str(file.relative_to(root)),'status':'UNAVAILABLE'})
    for file in sorted((root/'results/ppi_runs').glob('*/report.json'),reverse=True):
        try:
            data=read(file)
            if data.get('mode')!='EXPLORATORY_PPI':continue
            rid=data['run_id']
            if rid!=file.parent.name:raise ValueError('运行编号与目录不一致')
            tid=task_key(data.get('input_sha256'),rid);inputs=data.get('inputs') or {};candidate=inputs.get('candidate') or {};receptor=inputs.get('receptor') or {}
            if tid not in tasks:tasks[tid]={'task_id':tid,'candidate_name':candidate_labels.get(candidate.get('candidate_id')) or candidate.get('name') or '候选待核实','length':candidate.get('sequence_length'),'target_name':receptor.get('label') or receptor.get('name') or '靶点待核实','structure_type':'待人工确认','input_sha256':data.get('input_sha256'),'runs':[],'supporting_series':[],**relations.get(tid,{'primary_run_id':None,'revision':0})}
            a=analyses.get(rid);bound=a and a.get('input_sha256')==data.get('input_sha256')
            counts=((a or {}).get('interpretation') or {}).get('summary',{}).get('counts',{}) if bound else {}
            tasks[tid]['runs'].append({'task_id':tid,'run_id':rid,'engine':data.get('engine') or 'LightDock','engine_id':data.get('engine_id','lightdock_wsl'),'engine_version':data.get('engine_version',data.get('version')),'status':data.get('status','UNKNOWN'),'time':data.get('ended_at',data.get('started_at')),'started_at':data.get('started_at'),'model_count':data.get('model_count'),'score_count':data.get('score_count'),'analysis_id':a['analysis_id'] if bound else None,'geometry_candidates':counts.get('CANDIDATE'),'role':'primary' if tasks[tid]['primary_run_id']==rid else roles.get((tid,rid),'pending_selection'),'source':str(file.relative_to(root)).replace('\\','/')})
        except (OSError,ValueError,KeyError,TypeError) as exc:issues.append({'file':str(file.relative_to(root)),'status':'UNAVAILABLE','reason':str(exc)})
    for review in validation_reviews(root,input_rows(root)):
        tid=task_key(review.get('input_sha256'),review['id'])
        if tid in tasks:
            members=[]
            for source in sorted((root/'results'/review['id']/'runs').glob('group*_step*/run_report.json')):
                run=read(source)
                if run.get('input_sha256')!=review.get('input_sha256'):continue
                reviews=sorted((source.parent/'reviews').glob('review_*'));qc_rows=[]
                if reviews and (reviews[-1]/'representative_validation.json').exists():qc_rows=read(reviews[-1]/'representative_validation.json')
                members.append({'batch':source.parent.name,'created_at':run.get('created_at'),'status':run.get('status'),'steps':run.get('steps'),'poses':run.get('score_count'),'qc_total':len(qc_rows) if qc_rows else None,'qc_complete':sum(x.get('molprobity_after',{}).get('status')=='COMPLETED' for x in qc_rows) if qc_rows else None,'eligible':sum(x.get('gate_eligible') is True and x.get('geometry_status')=='几何初筛候选' and x.get('molprobity_after',{}).get('status')=='COMPLETED' for x in qc_rows) if qc_rows else None,'source':source.relative_to(root).as_posix()})
            tasks[tid]['supporting_series'].append({**review,'engine':'LightDock','engine_version':None,'kind':'validation_series','role':'supporting','task_id':tid,'runs':members,'consistency_status':'NOT_ASSESSED'})
    for task in tasks.values():
        if task['primary_run_id'] and not any(r['run_id']==task['primary_run_id'] for r in task['runs']):task['selection_issue']='主运行原件不可用，待核查'
    try:
        archive = archive_pairs(root)
    except (OSError, ValueError, KeyError, TypeError) as error:
        archive = []
        issues.append({'status': 'UNAVAILABLE', 'reason': '独立分析归档待核查：' + str(error)})
    return {'schema_version':1,'tasks':list(tasks.values()),'archive_pairs':archive,'issues':issues,'ranking_policy':'原始评分仅按同引擎同体系解释；补充验证不并入主批次统计'}

def set_role(root,task_id,run_id,role,revision):
    tasks=catalog(root)['tasks'];task=next((t for t in tasks if t['task_id']==task_id),None)
    if not task or not any(r['run_id']==run_id for r in task['runs']):raise ValueError('运行不属于所选研究组合')
    if role not in ROLES|{'primary'}:raise ValueError('未知的运行角色')
    if type(revision) is not int:raise ValueError('请提供当前选择版本')
    file=Path(root)/'state/result_management.sqlite'
    if not file.exists():migrate(root)
    with closing(sqlite3.connect(file,timeout=10)) as con:
        con.execute('BEGIN IMMEDIATE')
        current=con.execute('SELECT primary_run_id,revision FROM result_tasks WHERE task_id=?',(task_id,)).fetchone() or (None,0)
        if current[1]!=revision:raise ValueError('另一窗口已修改主结果，请刷新后重试')
        primary=current[0]
        if role=='primary':
            if primary and primary!=run_id:con.execute('INSERT OR REPLACE INTO run_roles VALUES(?,?,?)',(task_id,primary,'historical'))
            primary=run_id
        else:
            if primary==run_id:primary=None
            con.execute('INSERT OR REPLACE INTO run_roles VALUES(?,?,?)',(task_id,run_id,role))
        con.execute('INSERT OR REPLACE INTO result_tasks VALUES(?,?,?)',(task_id,primary,revision+1))
        con.execute('INSERT INTO role_events(task_id,run_id,role,created_at) VALUES(?,?,?,?)',(task_id,run_id,role,now()));con.commit()
    return {'status':'SAVED','task_id':task_id,'primary_run_id':primary,'revision':revision+1}

def detail(root,run_id,runtime=None):
    root=Path(root).resolve()
    if ARCHIVE_RUN.fullmatch(run_id):
        return archive_detail(root, run_id)
    row=next((r for t in catalog(root)['tasks'] for r in t['runs'] if r['run_id']==run_id),None)
    if not row:raise ValueError('当前研究没有此运行')
    report=read(root/row['source']);evidence=None;analysis={};warnings=[]
    if row['analysis_id']:
        analysis=read(root/'results/ppi_analysis'/row['analysis_id']/'analysis.json')
        try:evidence=evidence_summary(root,analysis,runtime)
        except (OSError,ValueError,KeyError,TypeError) as exc:warnings.append('分析证据待核查：'+str(exc))
    records=[]
    model_paths={m.get('file'):m for m in report.get('models',[])}
    for file in (root/'results/research_analysis').glob('*/report.json'):
        record=read(file);model=model_paths.get(record.get('input'))
        if model and record.get('input_sha256')==model.get('sha256'):records.append(record)
    geometry=(evidence or {}).get('geometry',{});qc=(evidence or {}).get('mature_qc',{})
    counters={'generated':report.get('model_count'),'geometry_candidates':geometry.get('counts',{}).get('CANDIDATE'),'geometry_assessed':geometry.get('assessed'),'qc_complete':qc.get('complete'),'qc_total':qc.get('total'),'continuation':qc.get('eligible'),'continuation_total':qc.get('total'),'qc_passed':None}
    n=counters['geometry_candidates'];complete=counters['qc_complete'];total=counters['qc_total']
    conclusion=('本批次尚无构象通过几何初筛' if n==0 else '已获得'+str(n)+'个几何初筛候选' if n is not None else '几何初筛证据尚不完整')
    conclusion+=('，完整结构质量验证尚未完成' if complete is None or total is None or complete<total else '，已完成选定代表的完整质控')
    interface=next((r for r in reversed(records) if r.get('tool')=='arpeggio'),None);affinity=next((r for r in reversed(records) if r.get('tool')=='prodigy'),None)
    conclusion+=('；界面相互作用及结合亲和力尚未评价' if not interface and not affinity else '；界面与亲和力评价状态见独立证据')+'，目前不能确认可靠的真实结合。'
    files=[]
    for name in dict.fromkeys([row['source'],*report.get('files',[]),*(evidence or {}).get('available_files',[]),*([qc['report_file']] if qc.get('report_file') else [])]):
        file=(root/name).resolve()
        if file.is_relative_to(root) and file.is_file():files.append({'file':name,'name':file.name})
    interface_rows=[]
    if interface and interface.get('status')=='COMPLETED':
        for name in interface.get('files',[]):
            f=(root/name).resolve()
            if f.name=='interactions.json' and f.is_relative_to(root/'results/research_analysis') and f.is_file():interface_rows=read(f)[:2000]
    next_step=('先复核运行错误与输出完整性。' if report.get('status') not in {'COMPLETED','PARTIAL'} else '先完成构象导出与几何初筛。' if n is None else '先复核构象碰撞、输入质量与采样条件，再重新筛选。' if n==0 else '优先完成代表构象的结构质量检查，再开展界面相互作用分析。' if complete is None or total is None or complete<total else '开展界面相互作用分析，核对接触化学与结合位置。' if not interface else '开展亲和力评价，并核查模型适用性。' if not affinity else '核查跨方法一致性，并设计独立结合验证。')
    from ..science.audits import run_audits
    try:independent_audit=run_audits(root,run_id)
    except (OSError,ValueError,KeyError) as exc:independent_audit={'status':'REVIEW','error':str(exc),'scope':'AUDIT_UNVERIFIED'}
    score_spec = report.get('native_score_spec') or {
        'name': 'LightDock fastDFIRE' if report.get('scoring_function') == 'fastdfire' else 'LightDock DFIRE',
        'unit': 'arbitrary units', 'direction': 'descending'}
    assessment = standard_assessment(root, report, analysis, evidence, records, score_spec)
    return {'independent_audit':independent_audit,'interface_rows':interface_rows,'run':row,'counters':counters,'conclusion':conclusion,'next':next_step,'evidence':evidence,'poses':(evidence or {}).get('poses',[]),'analysis_id':row['analysis_id'],'comparison':(evidence or {}).get('comparison',{'status':'NOT_ASSESSED'}),'parameters':report.get('parameters',{}),'input_ids':{k:v.get('input_id') for k,v in report.get('inputs',{}).items()},'input_sha256':report.get('input_sha256'),'interface':interface,'affinity':affinity,'files':files,'warnings':warnings,'failure_reason':report.get('error',report.get('reason')),'score_spec':score_spec,'assessment':assessment,'qc_status':qc.get('status','NOT_ASSESSED'),'qc_rule':qc.get('rule_version'),'geometry_rule':(evidence or {}).get('decision',{}).get('geometry_rule_version'),'qc_pass_definition':'未定义通用质控通过规则；继续条件与工具完成分别记录'}
