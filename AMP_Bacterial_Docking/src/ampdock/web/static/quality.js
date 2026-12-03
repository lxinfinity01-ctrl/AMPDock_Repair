'use strict';
actions.ppi_analyze='构象筛选与质量评估';
const geometryNames={SEVERE_OVERLAP:'严重原子重叠',VDW_OVERLAP_REVIEW:'存在范德华重叠',CONTACT_REVIEW:'有接触，待复核',NO_CONTACT:'未见 5 Å 内接触'};
function qualityPlotSvg(report){
  const rows=report.models,w=900,h=300,pad=55,values=rows.map(m=>nativeScore(m));
  const low=Math.min(...values),high=Math.max(...values),range=high-low||1;
  const x=i=>pad+(w-2*pad)*i/Math.max(1,rows.length-1),y=v=>h-pad-(h-2*pad)*(v-low)/range;
  return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+w+' '+h+'" role="img" aria-label="筛选构象评分与重原子几何检查"><rect width="100%" height="100%" fill="white"/><text x="'+pad+'" y="23" font-size="15">'+E(report.native_score_spec?.name||'DFIRE')+' · selected poses (rank order)</text><path d="M'+pad+' 40V'+(h-pad)+'H'+(w-pad)+'" fill="none" stroke="#64748b"/>'+[low,high].map(v=>'<text x="5" y="'+y(v).toFixed(2)+'" font-size="12">'+v.toFixed(2)+'</text>').join('')+rows.map((m,i)=>'<circle cx="'+x(i).toFixed(2)+'" cy="'+y(nativeScore(m)).toFixed(2)+'" r="4" fill="'+(m.interface.severe_pairs_below_2_angstrom?'#c24135':m.interface.vdw_overlap_pairs?'#b47612':'#27755c')+'"><title>'+E(m.pose_id)+' · '+nativeScore(m)+' · '+E(geometryNames[m.interface.screen])+'</title></circle>').join('')+'<text x="'+pad+'" y="'+(h-12)+'" font-size="12">Rank '+rows[0].rank+' → '+rows[rows.length-1].rank+' · red: severe overlap; amber: VdW overlap; green: no overlap detected</text></svg>';
}
function downloadBlob(blob,name){
  const url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
}

let resultOverviewRequest=0;
function resultJointSupport(rows,pairs){
  const unavailable={available:false,triplets:null,without_severe_overlap:null};
  if(rows.length!==3||pairs.length!==3||!pairs.every(p=>p.complete&&p.controlled&&Array.isArray(p.matching_pairs)))return unavailable;
  const ids=rows.map(r=>new Set(r.report.models.map(m=>m.pose_id)));
  const safe=rows.map(r=>new Set(r.report.models.filter(m=>m.interface.heavy_atom_contacts>0&&m.interface.severe_pairs_below_2_angstrom===0).map(m=>m.pose_id)));
  const eligible=rows.map(r=>new Set(r.report.interpretation?.summary?.eligible_pose_ids||[]));
  const maps=[];
  for(let k=0;k<pairs.length;k++){
    const p=pairs[k],i=rows.findIndex(r=>r.run.run_id===p.left_id),j=rows.findIndex(r=>r.run.run_id===p.right_id),map=new Map();
    if(p.matching_pairs.length!==p.shared)return unavailable;
    for(const m of p.matching_pairs){
      const a=p.current_run_id===p.left_id?m.current:m.other,b=p.current_run_id===p.left_id?m.other:m.current;
      if(!ids[i].has(a)||!ids[j].has(b)||!Number.isFinite(m.ligand_ca_rmsd)||m.ligand_ca_rmsd>p.threshold+0.0005)return unavailable;
      if(!map.has(a))map.set(a,new Set());map.get(a).add(b);
    }
    maps.push(map);
  }
  let triplets=0,without=0,screened=0,screenedExample=null;
  for(const [a,bs] of maps[0])for(const b of bs)for(const c of maps[1].get(a)||[]){
    if(!maps[2].get(b)?.has(c))continue;
    triplets++;if(safe[0].has(a)&&safe[1].has(b)&&safe[2].has(c))without++;
    if(eligible[0].has(a)&&eligible[1].has(b)&&eligible[2].has(c)){screened++;if(!screenedExample)screenedExample=[a,b,c];}
  }
  return {available:true,triplets,without_severe_overlap:without,initial_screened:screened,screened_example:screenedExample};
}
function resultOverviewData(group,reports,failures=[]){
  const rows=group.primaryRuns.map(run=>{
    const report=reports.find(r=>r.run_id===run.run_id);
    const valid=report?.status==='COMPLETED'&&resultInputKey(report)===group.key&&Array.isArray(report.models)&&Array.isArray(report.clusters)&&Number.isInteger(report.score_count)&&report.score_count>0;
    return {run,report:valid?report:null,label:resultRunLabel(run,group)};
  });
  const pairs=[];
  for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
    const a=rows[i],b=rows[j],ar=a.report,br=b.report;
    let entry=null,threshold=null,currentRun=null;
    for(const [left,right] of [[ar,br],[br,ar]]){
      if(!left||!right)continue;
      const candidate=left.consistency?.comparisons?.find(c=>c.run_id===right.run_id&&c.analysis_id===right.analysis_id);
      if(candidate){entry=candidate;threshold=left.parameters?.cluster_rmsd_angstrom;currentRun=left.run_id;break;}
    }
    const independent=entry?.independent_random_sampling===true&&
      Number.isInteger(ar?.sampling?.gso_seed)&&Number.isInteger(br?.sampling?.gso_seed)&&ar.sampling.gso_seed!==br.sampling.gso_seed;
    const ap=ar?.sampling?.provenance,bp=br?.sampling?.provenance;
    const controlled=independent&&entry?.controlled_repeat===true&&entry.comparison_design==='FIXED_START_REPEATS'&&
      ar?.sampling?.sampling_design==='FIXED_START_REPEATS'&&br?.sampling?.sampling_design==='FIXED_START_REPEATS'&&
      !!ap?.fixed_start_sha256&&ap.fixed_start_sha256===bp?.fixed_start_sha256&&
      !!ap?.region_sha256&&ap.region_sha256===bp?.region_sha256;
    const sameParameters=ar&&br&&ar.steps===br.steps&&ar.parameters?.cluster_rmsd_angstrom===br.parameters?.cluster_rmsd_angstrom;
    const selected=controlled?entry?.all_selected_comparison:null;
    const selectedValid=selected&&selected.threshold_angstrom===threshold&&selected.pairs_compared===ar.models.length*br.models.length;
    const tested=controlled?(selectedValid?selected.pairs_compared:null):entry?.representative_pairs_compared,shared=controlled?(selectedValid?selected.pairs_within_threshold:null):entry?.pairs_within_current_cluster_rmsd,min=controlled?(selectedValid?selected.minimum_ligand_ca_rmsd:null):entry?.best_matches?.[0]?.ligand_ca_rmsd;
    const complete=independent&&sameParameters&&Number.isInteger(tested)&&tested>0&&Number.isInteger(shared)&&shared>=0&&shared<=tested&&Number.isFinite(min)&&min>=0&&Number.isFinite(threshold)&&threshold>0;
    pairs.push({left:a.label,right:b.label,left_id:a.run.run_id,right_id:b.run.run_id,complete:!!complete,
      independent,controlled:!!(controlled&&sameParameters),current_run_id:currentRun,matching_pairs:selectedValid?selected.matching_pairs:null,
      scope:controlled&&sameParameters?'固定区域与起点的受控比较 · 全部筛选构象':'区域探索或设置未确认 · 仅簇代表，不能隔离位置与搜索影响',
      tested:complete?tested:null,shared:complete?shared:null,minimum_rmsd:complete?min:null,threshold:complete?threshold:null});
  }
  const analyzed=rows.filter(r=>r.report),expected=Math.max(rows.length,...rows.map(r=>Number.isInteger(r.run.replicate_count)&&r.run.replicate_count<=3?r.run.replicate_count:1)),
    allComplete=rows.length===expected&&rows.every(r=>r.run.status==='COMPLETED'&&r.report);
  let outcome='INCOMPLETE',conclusion='本轮计算或分析尚未完成，暂不能判断一致性。';
  if(rows.some(x=>x.run.engine_id==='haddock3_wsl')){outcome='HADDOCK_INDEPENDENT_SAMPLING';conclusion='HADDOCK盲对接；本批次运行数量与种子见记录，已有跨方法比较单独展示，不按LightDock固定起点重复判读。';}
  else if(rows.length<2){outcome='INSUFFICIENT_REPEATS';conclusion='受控重复尚未完成，暂不能判断结果一致性。';}
  else if(allComplete&&pairs.every(p=>p.complete)){
    if(!pairs.every(p=>p.controlled)){outcome='EXPLORATORY_ONLY';conclusion=pairs.every(p=>p.shared===0)?'有限区域探索尚未获得共同姿态；受控重复验证未完成。':'区域探索出现相近姿态；受控重复验证未完成。';}
    else if(pairs.every(p=>p.shared===0)){outcome='FIXED_START_DISAGREEMENT';conclusion='固定区域与起点后，当前筛选构象仍未一致复现；尚不能推荐可靠构象。';}
    else if(pairs.every(p=>p.shared>0)){outcome='FIXED_START_SIMILAR';conclusion='固定区域与起点的重复间出现相近筛选姿态；仍需界面与结构质量复核。';}
    else{outcome='FIXED_START_PARTIAL';conclusion='固定区域与起点后，仅部分重复出现相近姿态；尚不能确定统一构象。';}
  }
  const joint=allComplete?resultJointSupport(rows,pairs):{available:false,triplets:null,without_severe_overlap:null};
  if(outcome==='FIXED_START_SIMILAR'&&joint.available){
    if(joint.triplets===0){outcome='FIXED_START_PAIRWISE_ONLY';conclusion='固定起点后两两存在相近姿态，尚未发现三次共同的相近构象组。';}
    else if(joint.without_severe_overlap===0){outcome='FIXED_START_GEOMETRY_REVIEW';conclusion='固定起点后能复现相近姿态，但尚无三次共同且通过严重重叠筛查的候选构象。';}
  }
  return {rows,pairs,outcome,conclusion,failures,expected,joint,expected_pairs:expected*(expected-1)/2,analyzed:analyzed.length,
    score_count:analyzed.reduce((n,x)=>n+x.report.score_count,0),
    selected_count:analyzed.reduce((n,x)=>n+x.report.models.length,0),
    independent_pairs:pairs.filter(p=>p.complete).length,controlled_pairs:pairs.filter(p=>p.complete&&p.controlled).length};
}
function resultOverviewMarkdown(group,data){
  const cell=v=>String(v??'未记录').replace(/\|/g,'\\|').replace(/\r?\n/g,' ');
  const lines=['# 对接综合评估（主要结果）','',resultGroupTitle(group),'',
    '本轮结论：'+data.conclusion,
    '本轮计划 '+data.expected+' 次，已有 '+data.rows.length+' 次运行记录，'+data.analyzed+' 份完成的分析；'+data.score_count+' 条末步评分，'+data.selected_count+' 个筛选构象。',
    '单次最高分或最后一次运行不直接代表最终可靠构象。','',
    '| 运行标注 | 评分数 | 筛选数 | 簇数 | 分析编号 |','| --- | --- | --- | --- | --- |'];
  for(const row of data.rows)lines.push('| '+[row.label,row.report?.score_count,row.report?.models.length,row.report?.clusters.length,row.report?.analysis_id].map(cell).join(' | ')+' |');
  lines.push('','| 比较 | 比较类型 | 最小候选 Cα RMSD / Å | 阈值 / Å | 阈值内构象对 / 比较对数 |','| --- | --- | --- | --- | --- |');
  for(const p of data.pairs)lines.push('| '+[p.left+' × '+p.right,p.scope,p.minimum_rmsd,p.threshold,p.complete?p.shared+' / '+p.tested:'未完成当前分析版本的比较'].map(cell).join(' | ')+' |');
  if(data.joint.available)lines.push('','三次共同姿态核查：'+(data.joint.triplets?'存在三对 RMSD 均在阈值内的三构象组。':'未找到三对 RMSD 均在阈值内的三构象组。'),
    '其中三个构象均有接触且均未触发 <2 Å 严重重叠的组数：'+data.joint.without_severe_overlap+'。组数不代表独立簇数或统计成功率，未触发严重重叠不等于完整几何合格。');
  lines.push('','## 范围与追溯','',
    '综合评估读取本轮全部单次分析及其已保存的交叉比较。受控比较检查全部已筛选构象，历史探索比较只涉及簇检查代表，均未遍历全部未导出姿态。',
    '固定区域与起点的受控比较：'+data.controlled_pairs+' / '+data.expected_pairs+' 对。区域探索不能单独判断同一区域重复性。',
    '固定起点重复仅改变 GSO 搜索种子，不检验不同初始取向的稳健性。步数不是收敛证据，相近代表也不证明三次存在同一个共同簇。',
    '局部区域覆盖有限；全局覆盖和增加步数后的稳定性须另行评估。不能从本结果推断结合自由能或抗菌活性。',
    '原始试算保留为初次计算参考，单独列在运行记录中，不替代本轮重复的一致性评估。',
    '参考运行：'+(group.baseline?.run_id||'无单独原始试算'),
    ...data.rows.map(x=>x.label+'：'+x.run.run_id+'；分析 '+(x.report?.analysis_id||'未完成')));
  if(data.failures.length)lines.push('','读取问题：',...data.failures.map(x=>cell(x)));
  const assessment=resultOverviewAssessment(data);
  lines.push('',dockingInterpretationMarkdown(assessment.value,assessment.standard));
  if(data.joint.available)lines.push('','三次共同且均通过当前初筛的构象组数：'+data.joint.initial_screened+'。该组数不是独立样本数、成功率或已验证结合的数量。');
  for(const row of data.rows){const e=row.report?.evidence_summary;if(e)lines.push('','## 当前可信度证据',e.decision.label,...e.decision.reasons,e.decision.next,JSON.stringify(e,null,2));}
  return lines.join('\n');
}

function resultOverviewAssessment(data){
  const spec=data.rows.find(r=>r.report?.interpretation?.standard)?.report.interpretation.standard;
  if(!spec)return {value:null,standard:null};
  const counts={PENDING:0,REJECT:0,REVIEW:0,CANDIDATE:0};
  for(const row of data.rows){if(!row.report?.interpretation){counts.PENDING++;continue;}for(const code of Object.keys(counts))counts[code]+=row.report.interpretation.summary.counts[code]||0;}
  const incomplete=data.analyzed!==data.expected||data.rows.length!==data.expected;
  const code=incomplete?'PENDING':counts.CANDIDATE?'CANDIDATE':counts.REVIEW?'REVIEW':counts.PENDING?'PENDING':'REJECT';
  const level=spec.levels.find(l=>l.code===code);
  const reasons=['本轮已检查 '+data.selected_count+' 个构象：初筛候选 '+counts.CANDIDATE+'，需复核 '+counts.REVIEW+'，暂不采用 '+counts.REJECT+'；证据不足 '+counts.PENDING+'。',data.conclusion];
  if(incomplete)reasons.push('计划的计算或质量评估尚不齐全，本轮结论待补全。');
  if(data.joint.available)reasons.push('三次共同且均通过当前初筛的构象组 '+data.joint.initial_screened+' 组；组数不代表独立簇数或成功率。');
  return {standard:spec,value:{...level,version:spec.version,reasons,counts}};
}

function resultInspectionRepresentative(data){
  const choices=[];
  for(const row of data.rows){const report=row.report;if(!report)continue;
    for(const cluster of report.clusters||[]){const model=report.models.find(m=>m.pose_id===cluster.inspection_representative);if(model)choices.push({report,model,cluster,row});}
  }
  const priority=x=>x.report.interpretation?.poses?.[x.model.pose_id]?.code==='CANDIDATE'?0:x.model.interface?.heavy_atom_contacts>0?1:2;
  return choices.sort((a,b)=>priority(a)-priority(b)||(a.model.interface?.severe_pairs_below_2_angstrom??Infinity)-(b.model.interface?.severe_pairs_below_2_angstrom??Infinity)||(a.model.interface?.vdw_overlap_pairs??Infinity)-(b.model.interface?.vdw_overlap_pairs??Infinity)||(b.cluster.size||0)-(a.cluster.size||0))[0]||null;
}
function resultScreeningHeadline(data){
  if(data.analyzed!==data.expected||data.rows.length!==data.expected||data.rows.some(x=>!x.report?.interpretation?.summary?.counts))return '本轮质量评估尚未完成，暂不能判断初筛候选。';
  const counts=data.rows.reduce((n,x)=>n+(x.report.interpretation.summary.counts.CANDIDATE||0),0);
  const evidence=data.rows.length===1?data.rows[0].report.evidence_summary:null;
  if(evidence?.mature_qc?.total)return '几何初筛候选 '+counts+' 个；补检 '+evidence.mature_qc.total+' 个代表，'+(evidence.mature_qc.eligible??'未评估')+' 个满足现有继续条件。';
  return counts?'本轮有 '+counts+' 个通过当前几何初筛的候选构象，仍待验证。':'本轮暂未获得通过当前初筛的候选构象。';
}
function resultHomeSummary(group,data,showConclusion=true){
  const representative=resultInspectionRepresentative(data),assessment=resultOverviewAssessment(data);
  if(data.rows.length===1&&data.rows[0].report?.evidence_summary?.decision)assessment.value=data.rows[0].report.evidence_summary.decision;
  return '<section class="result-screening-headline"><span class="quiet">已存批次评估</span><h3>'+E(resultScreeningHeadline(data))+'</h3><details><summary>评估范围</summary><p>仅对已导出并检查的 '+E(data.selected_count)+' 个构象作此判断；全部 '+E(data.score_count)+' 条末步评分未全部经过几何验证。初筛未通过不证明不存在结合。</p></details></section>'+(typeof credibilityGroupHtml==='function'?credibilityGroupHtml(data):'')+dockingInterpretationHtml(assessment.value,assessment.standard,{details:false,title:'本轮依据与下一步'})+(showConclusion?'<details class="result-representative-source"><summary>跨运行复现与证据范围</summary><p>'+E(data.conclusion)+'</p></details>':'')+
    (representative?'<div class="result-inspection"><div><strong>检查代表 · '+E(representative.model.pose_id)+'</strong><p>范德华重叠 '+E(representative.model.interface.vdw_overlap_pairs)+' 对 · 严重重叠 '+E(representative.model.interface.severe_pairs_below_2_angstrom)+' 对</p><details class="result-representative-source"><summary>选取依据</summary><p>'+E(representative.row.label)+' · 簇 '+E(representative.cluster.cluster_id)+'（'+E(representative.cluster.size)+' 个筛选构象）。选自单次分析的簇检查代表，不等于跨重复共同姿态；未触发严重重叠也不代表完整几何合格。</p></details></div><button class="button primary" data-action="molecule-view" data-analysis="'+E(representative.report.analysis_id)+'" data-pose="'+E(representative.model.pose_id)+'">查看三维与出图</button></div>':'<p>暂无检查代表，请先完成质量评估。</p>')+
    (data.failures.length?'<p class="interpretation-warning">'+data.failures.map(E).join('<br>')+'</p>':'');
}

const resultSummaryCache=new Map();
async function hydrateResultSummaries(){
  const studyId=store.studyId,groups=resultGroups((store.data.ppi_runs||[]).filter(r=>r.mode==='EXPLORATORY_PPI'));
  const nodes=[...document.querySelectorAll('[data-result-summary]')];
  await Promise.all(nodes.map(async node=>{
    const group=groups.find(g=>g.key===node.dataset.resultSummary);if(!group?.primary)return;
    const cacheKey=studyId+'|'+group.key+'|'+group.primaryRuns.map(r=>r.run_id+':'+r.quality_analysis.analysis_id).join('|');
    let pending=resultSummaryCache.get(cacheKey);
    if(!pending){pending=Promise.all(group.primaryRuns.map(async run=>{try{return {report:await api('/api/ppi-analysis?run='+encodeURIComponent(run.run_id))};}catch(error){return {error:resultRunLabel(run,group)+'：'+error.message};}}));resultSummaryCache.set(cacheKey,pending);if(resultSummaryCache.size>100)resultSummaryCache.delete(resultSummaryCache.keys().next().value);}
    const fetched=await pending;
    if(store.studyId!==studyId||!Array.from(document.querySelectorAll('[data-result-summary]')).includes(node))return;
    const data=resultOverviewData(group,fetched.filter(x=>x.report).map(x=>x.report),fetched.filter(x=>x.error).map(x=>x.error));
    node.innerHTML=resultHomeSummary(group,data);
    if(fetched.some(x=>x.error))resultSummaryCache.delete(cacheKey);
  }));
}

async function showResultOverview(key){
  const studyId=store.studyId,request=++resultOverviewRequest;
  const group=resultGroups((store.data.ppi_runs||[]).filter(r=>r.mode==='EXPLORATORY_PPI')).find(g=>g.key===key);
  if(!group)return;
  const marker='result-overview';
  modal(group.primary?'综合评估 · 最近完成评估':'当前计算检查 · 尚无完整评估',E(resultGroupTitle(group)),
    '<div class="modal-body" id="'+marker+'"><p>正在读取本轮全部重复的质量评估…</p></div>','',true);
  const fetched=await Promise.all(group.primaryRuns.map(async run=>{
    if(run.status!=='COMPLETED'||!run.quality_analysis)return {error:resultRunLabel(run,group)+'：质量评估尚未完成'};
    try{return {report:await api('/api/ppi-analysis?run='+encodeURIComponent(run.run_id))};}
    catch(error){return {error:resultRunLabel(run,group)+'：'+error.message};}
  }));
  if(store.studyId!==studyId||request!==resultOverviewRequest||!$('#modal').open||!$('#'+marker))return;
  const data=resultOverviewData(group,fetched.filter(x=>x.report).map(x=>x.report),fetched.filter(x=>x.error).map(x=>x.error));
  const rowHtml=data.rows.map(row=>{
    const r=row.report,models=r?.models||[];
    const noSevere=r?models.filter(m=>m.interface.severe_pairs_below_2_angstrom===0&&m.interface.heavy_atom_contacts>0).length:null;
    return '<tr><td><strong>'+E(row.label)+'</strong><span class="subline">种子 '+E((row.run.engine_id==='haddock3_wsl'?row.run.seed:row.run.gso_seed)??'未记录')+'</span></td><td>'+E(r?.score_count??'未完成')+'</td><td>'+E(r?.models.length??'—')+' / '+E(r?.clusters.length??'—')+'</td><td>'+E(noSevere??'—')+'</td><td>'+(r?'<button class="button small" data-action="ppi-quality" data-id="'+E(row.run.run_id)+'">查看本次构象与出图</button>':'<button class="button small" data-action="ppi-results" data-id="'+E(row.run.run_id)+'">查看运行记录</button>')+'</td></tr>';
  }).join('');
  const pairHtml=data.pairs.map(p=>'<tr><td>'+E(p.left)+' × '+E(p.right)+'<span class="subline">'+E(p.scope)+'</span></td><td>'+E(p.minimum_rmsd===null?'未完成比较':p.minimum_rmsd+' Å')+'</td><td>'+E(p.threshold===null?'—':p.threshold+' Å')+'</td><td>'+E(p.complete?p.shared+' / '+p.tested:'当前分析版本的比较未完成')+'</td></tr>').join('');
  $('#'+marker).innerHTML='<section class="result-outcome"><span class="result-priority">主要结论</span><h3>'+E(data.conclusion)+'</h3>'+
    '<p>本轮计划 '+data.expected+' 次，已有 '+data.rows.length+' 次运行记录，已读取 '+data.analyzed+' 份质量评估，共 '+data.score_count+' 条评分、'+data.selected_count+' 个筛选构象。'+
    '固定区域与起点的受控比较 '+data.controlled_pairs+' / '+data.expected_pairs+' 对。请结合实际采样设计解释下方姿态差异。</p></section>'+
    resultHomeSummary(group,data,false)+(data.joint.available?'<section class="interpretation-warning"><strong>三次共同姿态与几何质量</strong><p>'+(data.joint.triplets?'存在三对 RMSD 均在阈值内的三构象组。':'尚未发现三对 RMSD 均在阈值内的三构象组。')+'其中三个构象均有接触、且均未触发 &lt;2 Å 严重重叠的组数：'+data.joint.without_severe_overlap+'。该组数不是独立簇数或成功率，未触发严重重叠也不等于完整几何合格。</p></section>':'')+
    '<div class="header-actions"><button class="button primary" id="result-overview-download">下载综合评估报告</button></div>'+
    (data.failures.length?'<div class="interpretation-warning">'+data.failures.map(E).join('<br>')+'</div>':'')+
    dockingStandardHtml(resultOverviewAssessment(data).standard)+'<h3>本轮结果怎么看</h3><p>先核对本页结论与检查代表；需要评分、碰撞或逐构象细节时，再进入单次评估。原始试算保留在运行记录中。</p>'+
    '<div class="table-scroll"><table><thead><tr><th>本轮运行</th><th>全部评分</th><th>筛选构象 / 簇</th><th>有接触且无 &lt;2 Å 严重重叠的构象</th><th>详细查看</th></tr></thead><tbody>'+rowHtml+'</tbody></table></div>'+
    '<p class="quiet">未触发严重重叠仍可能存在范德华球重叠，不能直接当作合格结合构象。</p>'+
    '<h3>跨运行姿态比较与受控条件核查</h3><div class="table-scroll"><table><thead><tr><th>比较与类型</th><th>最小候选 Cα RMSD</th><th>聚类阈值</th><th>阈值内构象对 / 比较对数</th></tr></thead><tbody>'+pairHtml+'</tbody></table></div>'+
    '<p>受控比较检查全部筛选构象，历史区域探索只比较簇检查代表。固定起点重复仅改变搜索种子，不检验不同初始取向的稳健性；区域探索不能隔离位置与搜索影响。有限区域不代表完整表面，步数不等于收敛，三次共同姿态需通过联合核查，均不能据此证明结合或抗菌活性。</p>'+
    '<details class="target-advanced"><summary>分析来源与计算记录</summary><pre class="quality-json">'+E(JSON.stringify({scope:'本轮重复的综合评估；原始试算单列参考',runs:data.rows.map(x=>({label:x.label,run_id:x.run.run_id,analysis_id:x.report?.analysis_id})),comparisons:data.pairs.map(({matching_pairs,...rest})=>rest),joint:data.joint},null,2))+'</pre></details>';
  $('#result-overview-download').onclick=()=>downloadBlob(new Blob([resultOverviewMarkdown(group,data)],{type:'text/markdown;charset=utf-8'}),'docking-overview-'+group.primaryRuns[0].run_id+'.md');
}
async function showQuality(id){
  const studyId=store.studyId,marker='quality-'+id;
  const knownRun=store.data?.ppi_runs?.find(x=>x.run_id===id);
  const role=knownRun&&typeof resultRunLabel==='function'?resultRunLabel(knownRun):'';
  modal(role?role+' · 单次详细评估':'构象筛选与初步质量评估','', '<div class="modal-body" id="'+E(marker)+'">正在读取分析…</div>','',true);
  let r;
  try{r=await api('/api/ppi-analysis?run='+encodeURIComponent(id));}catch(error){if(store.studyId===studyId&&$('#'+marker))$('#'+marker).textContent='评估报告读取失败：'+error.message;return;}
  if(store.studyId!==studyId||!$('#modal').open||!$('#'+marker))return;
  const sampling=r.sampling,cons=r.consistency;
  const inputRows=['candidate','receptor'].map(role=>{const q=r.input_quality[role];return '<tr><td>'+(role==='candidate'?'候选':'受体')+'</td><td>'+q.residues+'</td><td>'+q.missing_heavy_atoms.length+'</td><td>'+q.ca_chain_breaks.length+'</td><td>'+(q.mean_plddt===null?'未按 pLDDT 解释':q.mean_plddt+' / '+q.residues_plddt_below_50.length+' 个低于 50')+'</td></tr>';}).join('');
  const group=typeof resultGroups==='function'?resultGroups((store.data?.ppi_runs||[]).filter(x=>x.mode==='EXPLORATORY_PPI')).find(g=>g.runs.some(x=>x.run_id===id)):null;
  const buttons=(group?'<button class="button primary" data-action="ppi-overview" data-group="'+E(group.key)+'">返回综合评估（主要结果）</button>':'')+r.files.map(f=>dl(f,shortFile(f),'button small')).join('');
  const rows=r.models.map(m=>{const g=m.interface,p=r.interpretation?.poses?.[m.pose_id],e=r.evidence_summary?.poses.find(x=>x.pose_id===m.pose_id);return '<tr><td>'+m.rank+'</td><td class="mono">'+E(m.pose_id)+'</td><td>'+nativeScoreText(m)+'</td><td>'+m.cluster_id+'</td><td>'+g.vdw_overlap_pairs+' / '+g.severe_pairs_below_2_angstrom+'</td><td>'+g.residue_contact_count+'</td><td><span class="docking-badge '+E(p?.tone||'gray')+'">'+E(p?.code==='CANDIDATE'?'几何初筛候选':p?.label||'证据不足，待评估')+'</span><details><summary>取舍依据</summary><ul>'+(p?.reasons||[]).map(s=>'<li>'+E(s)+'</li>').join('')+'</ul></details></td><td>'+(typeof poseMatureHtml==='function'?poseMatureHtml(e):'未评估')+'</td><td><button class="button small" data-action="molecule-view" data-analysis="'+E(r.analysis_id)+'" data-pose="'+E(m.pose_id)+'">解读、三维与出图</button>'+dl(m.file,'PDB')+'</td></tr>';}).join('');
  const clusterRows=r.clusters.map(c=>'<tr><td>'+c.cluster_id+'</td><td>'+c.size+'</td><td>'+E(c.sampling_regions.join(', '))+'</td><td>'+E(c.representative)+'</td><td><button class="button small" data-action="molecule-view" data-analysis="'+E(r.analysis_id)+'" data-pose="'+E(c.inspection_representative)+'">'+E(c.inspection_representative)+' · 查看</button></td></tr>').join('');
  const comparisonRows=cons.comparisons.map(c=>'<tr><td class="mono">'+E(c.run_id)+'</td><td>'+(c.controlled_repeat?'固定区域与起点的受控比较':c.independent_random_sampling?'区域探索或设置未确认':'搜索种子独立性未确认')+'</td><td>'+(c.best_matches.length?c.best_matches[0].ligand_ca_rmsd+' Å':'无可比较构象')+'</td><td>'+(c.best_matches[0]?.contact_jaccard??'未记录')+'</td></tr>').join('');
  $('#'+marker).innerHTML=(typeof credibilityHtml==='function'?credibilityHtml(r.evidence_summary):'')+dockingInterpretationHtml(r.evidence_summary?.decision||r.interpretation?.summary,r.interpretation?.standard,{title:'结合当前证据的判读',details:false,context:r.interpretation?.sampling+' '+r.interpretation?.repeat})+'<div class="interpretation-conclusion"><strong>已完成初步结构评估 · 仍需研究复核</strong><p>全部 '+r.score_count+' 条评分中筛选 '+r.models.length+' 个构象，得到 '+r.clusters.length+' 个构象簇。几何检查用于定位问题，不产生结合亲和力或抗菌结论。</p></div>'+
    '<div class="header-actions"><button class="button" data-action="ppi-model-validate" data-analysis="'+E(r.analysis_id)+'">补做独立成熟质控</button><button class="button primary" data-action="ppi-review-export" data-analysis="'+E(r.analysis_id)+'">导出可信度报告与结构包</button><button class="button primary" id="quality-readout">下载原始几何筛查解读</button><button class="button" data-action="ppi-evidence" data-analysis="'+E(r.analysis_id)+'">方法与补充证据</button>'+buttons+'</div><h3>采样与输入核查</h3><p>'+ (r.engine_id==='haddock3_wsl'?'HADDOCK随机表面盲对接＋能量最小化；未运行MD。种子 '+E(sampling.seed)+'，采样覆盖未评估。':'设计：'+(sampling.sampling_design==='FIXED_START_REPEATS'?'固定区域与起点，只改变搜索种子':'区域探索或历史未知设置；受控重复未验证')+'。实际计算区域 '+E(sampling.selected_swarms.join(', '))+'；共生成 '+sampling.generated_swarms+' 个区域。'+(sampling.full_surface_sampled?'已运行所有生成区域。':'尚未覆盖全部生成区域。')+' 初始种子 '+sampling.starting_points_seed+'，GSO 种子 '+E(sampling.gso_seed??'旧运行未显式记录')+'。')+'</p>'+
    '<div class="table-scroll"><table><thead><tr><th>输入</th><th>残基数</th><th>缺重原子残基</th><th>Cα 异常连接</th><th>预测置信度</th></tr></thead><tbody>'+inputRows+'</tbody></table></div>'+
    '<details class="target-advanced"><summary>查看输入质量问题与采样标记</summary><pre class="quality-json">'+E(JSON.stringify({flags:r.flags,input_quality:r.input_quality},null,2))+'</pre></details>'+
    '<h3>筛选构象与几何质量</h3><p>评分名次对应全部原始评分。重叠对列依次为范德华球重叠 ≥0.4 Å / 重原子距离 &lt;2 Å。接触为跨分子重原子距离 ≤5 Å；未验证氢键角度。</p>'+
    '<div class="quality-plot">'+qualityPlotSvg(r)+'</div><button class="button small" id="quality-export-plot">导出评分图 SVG</button>'+
    '<div class="table-scroll"><table><thead><tr><th>名次</th><th>区域/原生号</th><th>'+E(r.native_score_spec?.name||'DFIRE')+'</th><th>簇</th><th>重叠对/严重对</th><th>接触残基对</th><th>几何筛查与取舍依据</th><th>成熟质控与继续条件</th><th>查看</th></tr></thead><tbody>'+rows+'</tbody></table></div>'+
    '<h3>构象聚类</h3><p>受体 Cα 最小二乘对齐后，按候选 Cα RMSD ≤'+r.parameters.cluster_rmsd_angstrom+' Å 聚类。簇大小仅针对筛选集合；“检查代表”优先减少严重重叠，同时保留评分最高代表。</p>'+
    '<div class="table-scroll"><table><thead><tr><th>簇</th><th>构象数</th><th>采样区域</th><th>评分代表</th><th>检查代表</th></tr></thead><tbody>'+clusterRows+'</tbody></table></div>'+
    '<details class="target-advanced"><summary>查看迭代评分轨迹</summary><p>各区域每个保存步的最高分和中位数仅用于观察搜索进展；分值改善不能单独证明结构已收敛。</p><pre class="quality-json">'+E(JSON.stringify(r.score_checkpoints||[],null,2))+'</pre></details><h3>跨运行比较与采样设计</h3><p>当前分析与 '+cons.independent_comparisons+' 份不同搜索种子的分析完成比较；其中固定起点受控比较 '+(cons.controlled_comparisons||0)+' 份。'+E(Number.isInteger(cons.controlled_comparisons)?cons.interpretation:'历史设置未核验实际区域与全部起点，不作为受控重复证据。')+'</p>'+
    (comparisonRows?'<div class="table-scroll"><table><thead><tr><th>比较运行</th><th>独立性</th><th>代表间最小 RMSD</th><th>该对接触 Jaccard</th></tr></thead><tbody>'+comparisonRows+'</tbody></table></div>':'<p>尚无可比较的分析。可在开始对接时选择固定区域与起点重复，或另行选择区域探索。</p>')+
    '<details class="target-advanced"><summary>方法、限制与完整重复比较</summary><pre class="quality-json">'+E(JSON.stringify({methods:r.methods,limitations:r.limitations,consistency:r.consistency,evidence_summary:r.evidence_summary},null,2))+'</pre></details>';
  $('#quality-export-plot').onclick=()=>downloadBlob(new Blob([qualityPlotSvg(r)],{type:'image/svg+xml'}),r.analysis_id+'-scores.svg');
  $('#quality-readout').onclick=()=>{
    const lines=['# 本次统一结果解读','分析：'+r.analysis_id+'；运行：'+r.run_id,'',dockingInterpretationMarkdown(r.interpretation?.summary,r.interpretation?.standard),'',r.interpretation?.sampling||'',r.interpretation?.repeat||''];
    for(const m of r.models){const p=r.interpretation?.poses?.[m.pose_id];lines.push('','### '+m.pose_id+' · '+(p?.label||'证据不足'),...(p?.reasons||[]).map(x=>'- '+x),'下一步：'+(p?.next||'完成质量评估。'));}
    downloadBlob(new Blob([lines.join('\n')],{type:'text/markdown;charset=utf-8'}),r.analysis_id+'-interpretation.md');
  };
}
function analyzeDialog(id){
  if((store.data.ppi_runs||[]).find(r=>r.run_id===id)?.engine_id==='haddock3_wsl'){modal('HADDOCK质量评估','检查全部刚体和最小化模型，按4 Å姿态差异聚类。','<form id="quality-form" data-run="'+E(id)+'" class="modal-body"><p>原始计算保留，重新分析另存目录。</p><input type="hidden" name="top_n" value="40"><input type="hidden" name="cluster_rmsd" value="4"></form>',footer('开始分析','quality-form'));return;}
  modal('筛选与质量评估','读取原始评分并在独立目录补导出候选构象。原始运行保持不变。',
    '<div class="modal-body"><form id="quality-form" data-run="'+E(id)+'"><div class="field"><label for="quality-count">全局评分筛选数</label><select id="quality-count" name="top_n"><option value="40">40（并保留每个区域前 10）</option><option value="100">100</option><option value="200">200</option></select></div><div class="field"><label for="quality-rmsd">构象聚类 RMSD 阈值 / Å</label><input id="quality-rmsd" name="cluster_rmsd" type="number" min="0.5" max="15" step="0.5" value="4" required></div><p>检查输入重原子完整性、预测置信度、跨分子原子碰撞和界面接触，生成可下载报告。</p></form></div>',footer('开始分析','quality-form'));
}
document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');if(!el||el.disabled)return;
  try{
    if(el.dataset.action==='ppi-overview')await showResultOverview(el.dataset.group);
    if(el.dataset.action==='ppi-analyze')analyzeDialog(el.dataset.id);
    if(el.dataset.action==='ppi-quality')await showQuality(el.dataset.id);
    if(el.dataset.action==='molecule-view')await showMolecule(el.dataset.analysis,el.dataset.pose);
  }catch(error){toast(error.message,'error');}
});
document.addEventListener('submit',async event=>{
  if(event.target.id!=='quality-form')return;event.preventDefault();
  const values=new FormData(event.target),run=event.target.dataset.run;
  if(await submit('ppi_analyze',{run_id:run,top_n:Number(values.get('top_n')),cluster_rmsd:Number(values.get('cluster_rmsd'))}))$('#modal').close();
});
