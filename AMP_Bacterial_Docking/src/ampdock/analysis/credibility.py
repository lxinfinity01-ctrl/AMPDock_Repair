"""One evidence view shared by HTTP, model inspection and append-only reports."""
import copy,csv,io,json,math,zipfile
from pathlib import Path
from .interpretation import interpret_report
from .model_qc import latest_qc
from ..utils.core import digest,uid,now,write_new

LABELS={'RUNNING':'检查进行中','COMPLETED':'检查执行完成','PARTIAL':'部分完成','FAILED':'执行失败','TIMED_OUT':'超时','CANCELLED':'已取消','NOT_ASSESSED':'未评估','RECORDED':'已有比较记录','UNAVAILABLE':'记录不可用'}

def checked_json(root,file,limit=16*1024*1024):
 root=Path(root).resolve();file=Path(file).resolve()
 if not file.is_relative_to(root) or file.stat().st_size>limit:raise ValueError('Evidence path or size invalid')
 value=json.loads(file.read_text(encoding='utf-8-sig'))
 if not isinstance(value,dict):raise ValueError('Evidence metadata must be an object')
 return value

def comparison(root,report):
 root=Path(root);file=root/'results/ppi_analysis'/report['analysis_id']/'cross_method.json'
 if report.get('engine_id')!='haddock3_wsl':
  cons=report.get('consistency') or {};rows=cons.get('comparisons') or []
  return {'status':'RECORDED' if rows else 'NOT_ASSESSED','compared_runs':len(rows),'controlled_runs':sum(r.get('controlled_repeat') is True for r in rows),'design':'固定起点受控比较与区域探索分别记录','scope':cons.get('interpretation','尚无比较证据'),'common_interface':'NOT_ASSESSED','records':rows}
 if not file.is_file():return {'status':'NOT_ASSESSED','reason':'跨方法比较文件缺失','common_interface':'NOT_ASSESSED'}
 try:
  value=checked_json(root,file)
  if value.get('analysis_id')!=report['analysis_id'] or value.get('input_sha256')!=report.get('input_sha256'):raise ValueError('Comparison input binding mismatch')
  pairs=value.get('pairs',[])
  if not isinstance(pairs,list) or len(pairs)>100000:raise ValueError('Invalid comparison rows')
  ids={m['pose_id'] for m in report['models']}
  for p in pairs:
   if p.get('current') not in ids:raise ValueError('Comparison references missing current pose')
   for key in ('contact_pair_jaccard','receptor_contact_jaccard','candidate_contact_jaccard'):
    x=p.get(key)
    if x is not None and (type(x) not in (int,float) or not math.isfinite(x) or not 0<=x<=1):raise ValueError('Invalid contact agreement')
   x=p.get('receptor_aligned_candidate_ca_pose_difference_angstrom')
   if type(x) not in (int,float) or not math.isfinite(x) or x<0:raise ValueError('Invalid pose difference')
  contact=[p['contact_pair_jaccard'] for p in pairs if p.get('contact_pair_jaccard') is not None]
  return {'status':'RECORDED' if pairs else 'NOT_ASSESSED','compared_pairs':len(pairs),'compared_runs':len({p['other_run'] for p in pairs}),
   'max_contact_pair_jaccard':max(contact) if contact else None,'minimum_global_pose_difference_angstrom':min((p['receptor_aligned_candidate_ca_pose_difference_angstrom'] for p in pairs),default=None),
   'current_representatives':len({p['current'] for p in pairs}),'other_representatives':len({(p['other_run'],p['other']) for p in pairs}),
   'local_frame_status':'NOT_ASSESSED','common_interface':'NOT_ASSESSED','design':'HADDOCK种子/跨方法比较，按归档记录区分；全局差异可能包含受体结构域运动。',
   'source_file':file.relative_to(root).as_posix(),'source_sha256':digest(file.read_bytes()),'scope':'相近姿态、接触Jaccard和比较对数均不是准确率或结合概率；局部参考系与共同界面尚未验证。'}
 except (OSError,ValueError,KeyError,TypeError) as error:return {'status':'FAILED','reason':str(error),'common_interface':'NOT_ASSESSED'}

def evidence_summary(root,report,runtime_root=None):
 root=Path(root).resolve();interpretation=interpret_report(report);qc=latest_qc(root,report)
 if qc is None:
  legacy=report.get('mature_qc') or {};status=legacy.get('status','NOT_ASSESSED')
  if status=='NOT_ASSESSED' and ('failed' in legacy.get('reason','').lower() or legacy.get('returncode')):status='FAILED'
  qc={'status':status,'reason':legacy.get('reason','没有独立成熟质控记录'),'models':[],'complete':None,'total':None,'eligible':None,'legacy':True}
 by_pose={r['pose_id']:r for r in qc.get('models',[])};rows=[]
 for m in sorted(report.get('models',[]),key=lambda m:m['rank']):
  v=interpretation['poses'][m['pose_id']];q=by_pose.get(m['pose_id']);native=q['molprobity'] if q else {}
  status=native.get('status','NOT_ASSESSED');metrics=native.get('metrics') or {}
  quality_reason=(native.get('reason') or '')[:500] or ('成熟工具执行完成；具体指标与继续条件分别列出。' if status=='COMPLETED' else '此构象未完成独立成熟质控。')
  if status=='PARTIAL' and metrics and native.get('full_validation_status')=='FAILED':
   quality_reason='核心几何指标已计算；完整 N/Q/H 翻转检查未完成。'
   if native.get('hydrogen_preparation',{}).get('status')=='PARTIAL':quality_reason+='加氢优化也只部分完成。'
   quality_reason+='原始失败原因与日志保存在独立质控记录中；不能计为完整质控通过。'
  g=m.get('interface') or {}
  rows.append({'pose_id':m['pose_id'],'rank':m['rank'],'score':m.get('native_score',m.get('dfire_score')),'score_spec':report.get('native_score_spec') or {'name':'DFIRE','direction':'descending','unit':'arbitrary units'},
   'cluster_id':m.get('cluster_id'),'contact_residue_pairs':g.get('residue_contact_count'),'vdw_overlap_pairs':g.get('vdw_overlap_pairs'),'severe_pairs':g.get('severe_pairs_below_2_angstrom'),
   'geometry_code':v['code'],'geometry_label':'几何初筛候选' if v['code']=='CANDIDATE' else v['label'],'geometry_reasons':v['reasons'],'next':v['next'],'mature_status':status,'mature_label':LABELS.get(status,status),'metrics':metrics,
   'continuation_eligible':q['gate_eligible'] if q else None,'mature_reason':quality_reason,'mature_scope':native.get('scope'),'full_validation_status':native.get('full_validation_status'),'hydrogen_preparation_status':(native.get('hydrogen_preparation') or {}).get('status'),'evidence_label':('可继续验证，仍未确认结合' if q and q['gate_eligible'] else '需复核：成熟质控未完成或未满足继续条件' if q else v['label']),'quality_gate_issues':[label for key,label in [('cbeta_outliers','存在Cβ异常'),('ramachandran_outliers_percent','存在Ramachandran异常'),('rotamer_outliers_percent','侧链构象异常超过现有1.5%条件')] if key in metrics and metrics[key]>(1.5 if key=='rotamer_outliers_percent' else 0)],'file':m['file'],'sha256':m['sha256']})
 counts=interpretation['summary']['counts'];decision=copy.deepcopy(interpretation['summary'])
 decision.update(version='ampdock-credibility-v1',geometry_rule_version=decision['version'],geometry_counts=decision.pop('counts'),geometry_eligible_pose_ids=decision.get('eligible_pose_ids',[]),eligible_pose_ids=[p['pose_id'] for p in rows if p['continuation_eligible'] is True])
 if qc.get('total') or qc.get('status') in ('FAILED','PARTIAL','TIMED_OUT','CANCELLED'):
  decision['reasons']=[f"已检查 {len(rows)} 个构象，其中 {counts['CANDIDATE']} 个通过当前几何初筛。",f"选定 {qc.get('total') if qc.get('total') is not None else '数量未核实'} 个代表补做成熟质控：{LABELS.get(qc['status'],qc['status'])}，{qc.get('eligible') if qc.get('eligible') is not None else '未评估'} 个满足现有继续条件。"]
  if qc.get('status')=='RUNNING' and decision['code']!='REJECT':
   decision.update(code='REVIEW',label='成熟质控进行中，暂不能确认继续条件',tone='amber',next='等待本次独立质控完成，再结合原生指标判读。')
  elif qc.get('eligible') in (None,0) and decision['code']!='REJECT':
   decision.update(code='REVIEW',label='需复核，尚无代表满足当前继续条件' if qc.get('eligible')==0 else '需复核，成熟质控证据不可核实',tone='amber',next='先复核已发现的侧链/主链几何问题并补齐成熟质控；当前几何候选不能作为已完成质量验证的模型。')
  elif qc.get('status')!='COMPLETED':decision['next']='逐个核查已完成代表的原生指标，并补齐其余未完成检查；继续条件不证明结合。'
 sample=report.get('sampling') or {}
 seed=sample.get('seed',report.get('seed')) if report.get('engine_id')=='haddock3_wsl' else sample.get('gso_seed')
 directory=root/'results/ppi_analysis'/report['analysis_id'];files=[];missing=[]
 for name in report.get('files',[]):
  p=(root/name).resolve()
  if p.is_relative_to(directory) and p.is_file():files.append(name)
  else:missing.append({'file':name,'reason':'归档中未生成或文件缺失；不能作为已有检查证据。'})
 baselines=[];baseline_keys=set()
 for file in sorted((Path(runtime_root or root)/'results/docking_benchmarks').glob('*/report.json'),reverse=True)[:50]:
  try:
   b=checked_json(Path(runtime_root or root),file)
   key=digest([b.get('native_sha256'),[(m.get('sha256'),m.get('rank')) for m in b.get('models',[])]])
   if key in baseline_keys:continue
   baseline_keys.add(key)
   if b.get('engine_id')==report.get('engine_id','lightdock_wsl'):baselines.append({'benchmark_id':b['benchmark_id'],'status':b['status'],'top_n':b.get('top_n',[]),'scope':b.get('qualification_scope','小规模已知参考评价，不外推为研究配对准确率。'),'report_file':b.get('report_file'),'download_url':'/api/method-benchmark?file='+__import__('urllib.parse',fromlist=['quote']).quote(b.get('report_file',''),safe='')})
  except (OSError,ValueError,KeyError,TypeError):continue
 return {'version':'ampdock-credibility-v1','analysis_id':report['analysis_id'],'run_id':report['run_id'],'input_sha256':report.get('input_sha256'),
  'decision':decision,'execution':{'status':report.get('status','NOT_ASSESSED'),'meaning':'计算与构象导出状态'},'geometry':{'status':'COMPLETED' if rows else 'NOT_ASSESSED','assessed':len(rows),'scored':report.get('score_count'),'counts':counts,'meaning':'当前保守几何筛查；不是成熟质控或结合验证'},
  'mature_qc':{k:v for k,v in qc.items() if k not in ('models','file_hashes')},'comparison':comparison(root,report),
  'reference_validation':{'status':'NOT_ASSESSED','reason':'本研究配对没有已知天然复合物参考，不能计算其预测准确率。','method_examples':baselines},
  'sampling':{'engine_id':report.get('engine_id','lightdock_wsl'),'seed':seed,'design':sample.get('sampling_design'),'parameters':report.get('parameters',{})},
  'poses':rows,'available_files':files,'missing_files':missing,'limits':['几何初筛、工具执行完成、项目继续条件、预测准确性和生物学有效性分别解释。','方法内评分用于排序；不解释为跨体系亲和力、Kd或抗菌活性。','接触线表示距离接触；没有完成角度检查时不标为氢键。','候选身份、活性依据和受体天然装配条件需按本次输入来源核对；孤立预测模型不能代表天然复合物功能。']}

def enriched_report(root,report,runtime_root=None):
 result=copy.deepcopy(report);result['interpretation']=interpret_report(report);summary=evidence_summary(root,report,runtime_root);result['evidence_summary']=summary
 result['files']=summary['available_files'];result['missing_files']=summary['missing_files'];return result

def markdown(summary):
 g=summary['geometry'];q=summary['mature_qc'];c=summary['comparison'];score=summary['poses'][0]['score_spec'] if summary['poses'] else {}
 cell=lambda v:str(v if v is not None else '未评估').replace('|','/').replace('\n',' ')
 lines=['# 对接可信度与构象取舍报告','',f"分析：{summary['analysis_id']}；原运行：{summary['run_id']}",
  f"已检查 {g['assessed']} 个构象；几何初筛候选 {g['counts']['CANDIDATE']} 个。",summary['decision']['label'],summary['decision']['next'],
  f"成熟质控：{LABELS.get(q['status'],q['status'])}；执行完成 {cell(q.get('complete'))}/{cell(q.get('total'))}；满足现有继续条件 {cell(q.get('eligible'))}。",
  '工具完成不等于指标全部合格；继续条件不是结合或准确率判据。',q.get('reason',''),
  f"评分：{score.get('name','未知')}；方向：{score.get('direction','未知')}；单位：{score.get('unit','未知')}。",
  f"搜索种子：{cell(summary['sampling']['seed'])}。",'',
  '| 构象 | 原始名次 | 评分 | 簇 | 接触残基对 | 重叠/严重对 | 几何筛查 | 成熟质控 | 继续条件 | 具体依据 |',
  '|---|---|---|---|---|---|---|---|---|---|']
 for p in summary['poses']:
  lines.append('| '+' | '.join(cell(x) for x in [p['pose_id'],p['rank'],p['score'],p['cluster_id'],p['contact_residue_pairs'],f"{p['vdw_overlap_pairs']}/{p['severe_pairs']}",p['geometry_label']+'；'+p['evidence_label'],p['mature_label'],p['continuation_eligible'],'；'.join(p['geometry_reasons'])+'；'+p['mature_reason']])+' |')
 lines+=['','## 成熟工具原生指标','',json.dumps({p['pose_id']:p['metrics'] for p in summary['poses'] if p['metrics']},ensure_ascii=False,indent=2),
  '','## 重复与方法比较','',json.dumps(c,ensure_ascii=False,indent=2),'','## 参考评价与限制','',json.dumps(summary['reference_validation'],ensure_ascii=False,indent=2),*['- '+x for x in summary['limits']],
  '','## 文件与证据缺项','',json.dumps(summary['missing_files'],ensure_ascii=False,indent=2),'','阈值、参数、完整来源、残基映射和结构文件见本包；原有分析与评分未覆盖。']
 return '\n'.join(lines)

def export_review(root,analysis_id,runtime_root=None):
 from .service import checked_analysis
 root=Path(root).resolve();directory,report=checked_analysis(root,analysis_id);summary=evidence_summary(root,report,runtime_root)
 work=root/'results/credibility_reports'/uid('review');work.mkdir(parents=True)
 for p in summary['poses']:
  file=(root/p['file']).resolve();raw=file.read_bytes()
  if not file.is_relative_to(directory) or digest(raw)!=p['sha256']:raise ValueError('Export coordinate identity mismatch')
  write_new(work/'models'/(p['pose_id']+'.pdb'),raw)
 for name in ('analysis.json','workflow.cfg','request.json','residue_mapping.json','native_commands.json','sampling_provenance.json','source_report.json'):
  file=directory/name
  if file.is_file():write_new(work/'source'/name,file.read_bytes())
 stream=io.StringIO(newline='');fields=['pose_id','rank','score','cluster_id','contact_residue_pairs','vdw_overlap_pairs','severe_pairs','geometry_label','mature_status','continuation_eligible','sha256']
 writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(summary['poses'])
 write_new(work/'poses.csv',stream.getvalue());write_new(work/'evidence.json',json.dumps(summary,ensure_ascii=False,indent=2));write_new(work/'report.md',markdown(summary))
 # Copy verified independent mature evidence as well as the summary used by the UI.
 q=summary['mature_qc'];qfile=q.get('report_file')
 if qfile:
  source=(root/qfile).resolve()
  if source.is_relative_to(root/'results/model_validation') and source.is_file():
   for file in source.parent.rglob('*'):
    if file.is_file() and file.name!='bundle.zip':write_new(work/'mature_qc'/file.relative_to(source.parent),file.read_bytes())
 for key in ('source_file',):
  name=summary['comparison'].get(key)
  if name:write_new(work/'comparison.json',(root/name).read_bytes())
 hashes={p.relative_to(work).as_posix():digest(p.read_bytes()) for p in work.rglob('*') if p.is_file()};write_new(work/'manifest.json',json.dumps({'created_at':now(),'analysis_id':analysis_id,'files':hashes},indent=2))
 with zipfile.ZipFile(work/'review.zip','w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(work.rglob('*')):
   if p.is_file() and p.name!='review.zip':z.write(p,p.relative_to(work).as_posix())
 return {'status':'COMPLETED','analysis_id':analysis_id,'files':[(work/n).relative_to(root).as_posix() for n in ('report.md','evidence.json','poses.csv','manifest.json','review.zip')]}
