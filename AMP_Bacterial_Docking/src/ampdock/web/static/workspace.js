'use strict';
pages.workspace='研究总览';pages.results='结果报告';
const readinessLabels={READY:'可试算',MISSING:'待补结构',CONTEXT:'需审体系条件',SPECIAL:'需专门方案'};
function readinessCell(row,cell,label){return '<button class="readiness-cell status-'+cell.status.toLowerCase()+'" data-action="readiness-detail" data-candidate="'+E(row.candidate_id)+'" data-key="'+E(cell.key)+'" aria-label="'+E(row.label+' · '+row.sequence_length+' aa × '+label+'：'+readinessLabels[cell.status])+'">'+E(readinessLabels[cell.status])+'</button>';}
function readinessPairs(){return (store.data.readiness?.rows||[]).flatMap(row=>(row.cells||[]).filter(cell=>cell.status==='READY').flatMap(cell=>(cell.pairs||[]).map((pair,index)=>({row,cell,pair,index}))));}
function readinessPairIdentity(pair){
  const inputs=store.data.ppi_inputs||[],c=inputs.find(x=>x.input_id===pair.candidate_input_id),r=inputs.find(x=>x.input_id===pair.receptor_input_id);
  return '候选模型：'+(pair.candidate_name||c?.name||pair.candidate_input_id)+' · '+pair.candidate_length+' aa；受体模型：'+(pair.receptor_name||r?.name||pair.receptor_input_id)+' · '+pair.receptor_length+' aa';
}
function readinessPairButton(row,cell,index,label='选择此组合并设置计算',primary=true){return '<button class="button '+(primary?'primary':'')+'" data-action="readiness-start" data-candidate="'+E(row.candidate_id)+'" data-key="'+E(cell.key)+'" data-pair="'+index+'">'+E(label)+'</button>';}
function workspace(){
  const d=store.data,m=d.readiness;if(!m)return empty('正在读取研究准备情况','请刷新本机服务。','info');
  const ready=readinessPairs(),selected=m.rows.find(r=>r.candidate_id===store.readinessCandidate)||m.rows[0];
  return header('准备与计算','','<button class="button" data-action="upload">'+icon('upload')+'导入序列</button><a class="button" href="#prepare">登记细菌与靶点</a>','RESEARCH OVERVIEW','overview')+
  '<p class="compact-status">'+pill('完整单链蛋白 · 探索性试算')+'</p>'+
  '<div class="metrics">'+metric('候选序列',m.rows.length,'条','','sequence')+metric('已登记靶点',m.registered_targets??m.columns.length,'个','','target')+metric('可试算模型组合',ready.length,'组','','cpu')+metric('研究试算完成',d.counts.real_docking_runs,'次','','structure')+'</div>'+
  '<section class="panel"><div class="panel-header"><div><h2>就绪组合'+helpButton('readiness')+'</h2></div>'+(ready.length&&m.batch_execution_available?'<button class="button" data-action="ppi-batch">批量计算</button>':'')+'</div><div class="ready-list">'+(ready.length?ready.map(x=>'<div class="ready-pair"><div><strong>'+E(x.row.label)+' · '+E(x.row.sequence_length)+' aa × '+E(x.pair.target_name)+'</strong><p>'+E(x.pair.organism||'物种未登记')+' · '+E(x.pair.strain||'菌株未登记')+'</p><p>'+E(readinessPairIdentity(x.pair))+'</p>'+(typeof scientificPairHtml==='function'?scientificPairHtml(x.pair):'')+'</div><div class="header-actions">'+readinessPairButton(x.row,x.cell,x.index,x===ready[0]?'选择此组合并设置计算':'设置此组合',x===ready[0])+'<button class="button text" data-action="readiness-detail" data-candidate="'+E(x.row.candidate_id)+'" data-key="'+E(x.cell.key)+'">查看准备依据</button></div></div>').join(''):'<p>目前没有双方结构均已准备的组合。请补齐下方缺项后重新检查。</p>')+'</div></section>'+
  unifiedPreparationPanel()+(!m.columns.length?'<section class="panel guide-content"><h2>尚未登记靶点</h2><p>先登记靶点名称或编号、类型和完整序列，再准备受体模型。</p><a class="button primary" href="#prepare">登记细菌与靶点</a></section>':
  '<section class="panel"><div class="panel-header"><div><h2>'+m.rows.length+' 条序列 × '+m.columns.length+' 个目标分组：准备情况'+helpButton('readiness')+'</h2><p>共 '+E(m.registered_targets??m.columns.length)+' 条具体靶点登记；点击状态查看物种、菌株与模型版本。</p></div></div><div class="matrix-desktop table-scroll"><table class="readiness-matrix"><thead><tr><th>完整候选序列</th>'+m.columns.map(c=>'<th scope="col">'+E(c.label)+'<small>'+E(c.organism||'')+(c.strain?' · '+E(c.strain):'')+'</small></th>').join('')+'</tr></thead><tbody>'+m.rows.map(r=>'<tr><th scope="row">'+E(r.label)+'<strong>'+E(r.sequence_length)+' aa</strong></th>'+r.cells.map((c,i)=>'<td>'+readinessCell(r,c,m.columns[i]?.label||c.key)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'+
  '<div class="matrix-mobile"><label for="matrix-candidate">选择要查看的完整序列</label><select id="matrix-candidate">'+m.rows.map(r=>'<option value="'+E(r.candidate_id)+'" '+(r===selected?'selected':'')+'>'+E(r.label)+' · '+E(r.sequence_length)+' aa</option>').join('')+'</select>'+(selected?'<p>'+E(selected.note)+'</p><div class="mobile-status-list">'+selected.cells.map((c,i)=>'<div><strong>'+E(m.columns[i]?.label||c.key)+'</strong>'+readinessCell(selected,c,m.columns[i]?.label||c.key)+'</div>').join('')+'</div>':'<p>请先导入候选序列。</p>')+'</div></section>')+
  '<div class="header-actions research-links"><span>后续研究与出图'+helpButton('research')+'</span><a href="#results" class="button">查看已有试算结果</a><a href="#plans" class="button text">查看 dry-run 计划</a></div>';
}
function readinessDetail(cid,key){
  const m=store.data.readiness,row=m.rows.find(r=>r.candidate_id===cid),cell=row?.cells.find(c=>c.key===key),column=m.columns.find(c=>c.key===key);if(!cell)return;
  const targets=(column?.target_ids||[]).map(id=>store.data.targets?.find(t=>t.target_id===id)).filter(Boolean);
  modal(row.label+' · '+row.sequence_length+' aa × '+(column?.label||key),'','<div class="modal-body">'+pill(readinessLabels[cell.status],cell.status==='READY'?'green':'orange')+'<p>'+E(row.note)+'</p>'+((cell.reasons||[]).length?'<h3>还需要准备</h3><ul>'+cell.reasons.map(s=>'<li>'+E(s)+'</li>').join('')+'</ul>':'')+(cell.pairs||[]).map((p,index)=>'<div class="pair-evidence"><h3>'+E(p.target_name)+'</h3><p>'+E(p.organism)+' · '+E(p.strain||'菌株未登记')+'</p><p>'+E(readinessPairIdentity(p))+'</p><p>参考编号：'+E(p.accession||'见准备记录')+'。'+E(p.preparation_note)+'</p>'+(typeof scientificPairHtml==='function'?scientificPairHtml(p):'')+readinessPairButton(row,cell,index)+'</div>').join('')+(cell.status!=='READY'?'<div class="preparation-next"><h3>下一步：补齐具体输入</h3><p>候选需与完整候选序列一致的模型；受体需先补齐靶蛋白自身的完整参考序列，再上传相符的结构。</p><div class="header-actions"><button class="button" data-action="ppi-import-candidate" data-linked="'+E(cid)+'">准备候选结构</button>'+targets.map(t=>'<button class="button" data-action="ppi-import-receptor" data-linked="'+E(t.target_id)+'">准备受体：'+E(t.target_name)+'</button>').join('')+'<button class="button" data-action="prepare-references">检查已有本机模型</button></div><a class="button text" href="#targets" data-action="close-readiness">补充靶点参考序列与体系资料</a></div>':'')+(row.identity_annotation?'<details><summary>候选序列匹配记录</summary><p>'+E(row.identity_annotation)+'</p></details>':'')+'<details><summary>准备范围</summary><p>'+E(m.scope)+'</p></details></div>','',true);
}
function readinessStart(cid,key,pairIndex){
  const row=store.data.readiness?.rows.find(r=>r.candidate_id===cid),cell=row?.cells.find(c=>c.key===key);if(!cell||cell.status!=='READY')return;
  if(pairIndex===undefined&&cell.pairs.length!==1){
    modal('选择具体模型组合','此格包含多个模型版本，请明确选择双方输入。','<div class="modal-body">'+cell.pairs.map((p,i)=>'<div class="pair-evidence"><h3>'+E(p.target_name)+'</h3><p>'+E(p.organism)+' · '+E(p.strain||'菌株未登记')+'</p><p>'+E(readinessPairIdentity(p))+'</p>'+readinessPairButton(row,cell,i,'选择具体组合')+'</div>').join('')+'</div>','',true);return;
  }
  const pair=cell.pairs[pairIndex===undefined?0:pairIndex];if(!pair)return;if(pair.scientific_profile?.blockers?.length){readinessDetail(cid,key);return;}
  ppiStartDialog({candidate_input_id:pair.candidate_input_id,receptor_input_id:pair.receptor_input_id,identity:row.label+' · '+row.sequence_length+' aa × '+pair.target_name+' · '+(pair.organism||'物种未登记')+' · '+(pair.strain||'菌株未登记')});
}
function resultInputKey(r){
  const c=r.input_sha256?.candidate,rec=r.input_sha256?.receptor;
  return (c&&rec?'sha:'+c+':'+rec:'run:'+r.run_id)+(r.engine_id==='haddock3_wsl'?':haddock3_wsl':'');
}
function resultDateTime(value){return typeof dateTime==='function'?dateTime(value):String(value||'—');}
function resultRunOrder(a,b){return String(a.started_at||a.run_id).localeCompare(String(b.started_at||b.run_id))||a.run_id.localeCompare(b.run_id);}
function resultBatchState(batch){
  const rows=batch.members,expected=Math.max(rows.length,...rows.map(r=>Number.isInteger(r.replicate_count)&&r.replicate_count>0&&r.replicate_count<=3?r.replicate_count:1));
  const statuses=rows.map(r=>r.status);
  const status=statuses.includes('RUNNING')||statuses.includes('QUEUED')?'RUNNING':statuses.includes('FAIL')?'FAIL':statuses.includes('CANCELLED')?'CANCELLED':rows.length<expected?'PARTIAL':statuses.every(s=>s==='COMPLETED')?(rows.every(r=>r.quality_analysis?.analysis_id)?'ANALYZED':'AWAITING_ANALYSIS'):'PARTIAL';
  return {...batch,expected,status,time:rows.at(-1).finished_at||rows.at(-1).completed_at||rows.at(-1).started_at||rows.at(-1).run_id};
}
function resultBatchStatus(batch){return {RUNNING:'进行中',FAIL:'失败',CANCELLED:'已停止（保留已完成部分）',PARTIAL:'部分完成',ANALYZED:'计算与质量评估完成',AWAITING_ANALYSIS:'计算完成，待质量评估'}[batch.status]||batch.status;}
function resultGroups(runs){
  const map=new Map();
  for(const r of runs){const key=resultInputKey(r);if(!map.has(key))map.set(key,{key,runs:[]});map.get(key).runs.push(r);}
  return [...map.values()].map(g=>{
    g.runs.sort(resultRunOrder);g.reference=g.runs[0];g.campaigns=[];
    const campaigns=new Map();
    for(const r of g.runs)if(r.replicate_group){if(!campaigns.has(r.replicate_group))campaigns.set(r.replicate_group,[]);campaigns.get(r.replicate_group).push(r);}
    g.campaigns=[...campaigns].map(([id,members])=>({id,members})).sort((a,b)=>resultRunOrder(a.members.at(-1),b.members.at(-1)));
    g.campaigns=g.campaigns.map(batch=>resultBatchState({...batch,kind:'campaign'}));
    g.batches=[...g.campaigns,...g.runs.filter(r=>!r.replicate_group).map(r=>resultBatchState({id:r.run_id,members:[r],kind:'standalone'}))].sort((a,b)=>resultRunOrder(a.members.at(-1),b.members.at(-1)));
    g.latest=g.batches.at(-1);g.primary=g.batches.filter(b=>b.status==='ANALYZED').at(-1)||null;
    g.primaryRuns=(g.primary||g.latest).members;
    g.baseline=g.runs.find(r=>!r.replicate_group)||null;
    return g;
  }).sort((a,b)=>resultRunOrder(b.runs.at(-1),a.runs.at(-1)));
}
function resultGroupTitle(g){
  const r=g.reference,c=r.inputs?.candidate,row=store.data.readiness?.rows.find(x=>x.candidate_id===c?.candidate_id);
  const label=row?row.label+' · '+row.sequence_length+' aa':(c?.label||'候选')+(c?.sequence_length?' · '+c.sequence_length+' aa':'');
  return label+' × '+(r.inputs?.receptor?.label||'受体')+(r.engine_id==='haddock3_wsl'?' · HADDOCK3':'');
}
function resultCampaignDesign(g){
  if(g.primaryRuns.every(r=>r.engine_id==='haddock3_wsl'))return 'HADDOCK独立种子盲对接';
  return g.primaryRuns.every(r=>r.sampling_design==='FIXED_START_REPEATS')?'固定起点重复':'区域探索';
}
function resultRunLabel(r,g){
  if(r.mode!=='EXPLORATORY_PPI')return '官方流程验证';
  g=g||resultGroups((store.data.ppi_runs||[]).filter(x=>x.mode==='EXPLORATORY_PPI')).find(x=>x.key===resultInputKey(r));
  const campaign=g?.campaigns.find(c=>c.id===r.replicate_group);
  if(campaign){
    const n=campaign.members.findIndex(x=>x.run_id===r.run_id)+1;
    const total=Math.max(campaign.members.length,...campaign.members.map(x=>Number.isInteger(x.replicate_count)&&x.replicate_count<=3?x.replicate_count:1));
    const fixed=campaign.members.every(x=>x.sampling_design==='FIXED_START_REPEATS');
    return (campaign===g.primary?'':campaign===g.latest?'最近计算 · ':'较早批次 · ')+(r.engine_id==='haddock3_wsl'?'HADDOCK种子重复 ':fixed?'固定起点重复 ':'区域探索 ')+(r.replicate_index||n)+' / '+total;
  }
  return g?.baseline?.run_id===r.run_id?'原始试算 · 留存参考':'单次试算 · 留存参考';
}
function resultCard(r,g){
  const title=r.mode==='EXPLORATORY_PPI'?resultRunLabel(r,g):'官方流程验证';
  return '<article class="result-card"><div><div class="result-run-label">'+E(title)+'</div>'+pill(ppiStatus[r.status]||r.status,r.status==='COMPLETED'?'green':'orange')+
    '<p>'+E(engineRunSummary(r))+'</p>'+
    '<p>'+E(r.model_count||0)+' 个运行导出构象'+(r.quality_analysis?'；当前分析 '+E(r.quality_analysis.selected_count)+' 个':'')+' · '+E(r.seconds??'—')+' 秒</p>'+
    '<small class="mono">'+E(r.run_id)+'</small></div><div class="header-actions">'+
    (r.mode==='EXPLORATORY_PPI'&&r.status==='COMPLETED'&&!r.quality_analysis?'<button class="button" data-action="ppi-interpretation" data-id="'+E(r.run_id)+'">查看单次结果解读</button>':'')+
    (r.quality_analysis?'<button class="button" data-action="ppi-quality" data-id="'+E(r.run_id)+'">查看本次构象与出图</button>':'')+
    (r.mode==='EXPLORATORY_PPI'&&['FAIL','CANCELLED'].includes(r.status)&&r.inputs?.candidate?.input_id&&r.inputs?.receptor?.input_id?'<button class="button" data-action="ppi-retry" data-id="'+E(r.run_id)+'">重新设置此组合</button>':'')+
    '<button class="button text" data-action="ppi-results" data-id="'+E(r.run_id)+'">运行记录与原始文件</button>'+
    (r.bundle_file?dl(r.bundle_file,'下载本次结果包'):'')+'</div></article>';
}
function resultBrowserState(){
  store.resultBrowsers||={};const key=store.studyId||'legacy';return store.resultBrowsers[key]||(store.resultBrowsers[key]={text:'',combo:'',status:'',page:0,batchPage:0,examplePage:0});
}
function resultBrowserGroups(){
  const state=resultBrowserState(),all=resultGroups((store.data.ppi_runs||[]).filter(r=>r.mode==='EXPLORATORY_PPI')),query=state.text.trim().toLocaleLowerCase();
  const filtered=all.filter(g=>(!state.combo||g.key===state.combo)&&(!state.status||g.latest.status===state.status)&&(!query||[resultGroupTitle(g),g.key,...g.runs.flatMap(r=>[r.run_id,r.replicate_group,r.status,r.inputs?.candidate?.input_id,r.inputs?.receptor?.input_id])].join(' ').toLocaleLowerCase().includes(query)));
  const pages=Math.max(1,Math.ceil(filtered.length/20)),page=Math.min(Math.max(0,Number(state.page)||0),pages-1);state.page=page;
  return {all,groups:filtered.slice(page*20,(page+1)*20),total:filtered.length,pages,page};
}
function resultPager(action,page,pages,extra=''){
  return pages>1?'<div class="result-pagination"><button class="button small" data-action="'+action+'" data-page="'+(page-1)+'" '+extra+' '+(page===0?'disabled':'')+'>上一页</button><span>第 '+(page+1)+' / '+pages+' 页</span><button class="button small" data-action="'+action+'" data-page="'+(page+1)+'" '+extra+' '+(page===pages-1?'disabled':'')+'>下一页</button></div>':'';
}
function resultHistoryRuns(g){return g.runs.filter(r=>!g.primaryRuns.includes(r)&&r!==g.baseline&&!g.latest.members.includes(r)).reverse();}
function resultHistoryHtml(g,page=0){
  const rows=resultHistoryRuns(g),pages=Math.max(1,Math.ceil(rows.length/10));page=Math.min(Math.max(0,page),pages-1);
  return '<p class="result-history-count">较早记录 '+(page*10+1)+'–'+Math.min((page+1)*10,rows.length)+' / '+rows.length+' 次（按时间倒序）</p>'+rows.slice(page*10,(page+1)*10).map(r=>resultCard(r,g)).join('')+resultPager('result-history-page',page,pages,'data-group="'+E(g.key)+'"');
}
function resultBatchManifestPanel(batch){
  const pairs=Array.isArray(batch.pairs)?batch.pairs:[],count=status=>pairs.filter(p=>p.status===status).length;
  const labels={COMPLETED:'已完成',FAIL:'失败',CANCELLED:'已停止',NOT_STARTED:'未开始',RUNNING:'运行中',QUEUED:'排队中',PARTIAL:'部分完成'};
  const completed=Number.isInteger(batch.completed)?batch.completed:count('COMPLETED'),failed=Number.isInteger(batch.failed)?batch.failed:count('FAIL');
  return '<details class="result-batch-manifest"><summary><strong>'+E(labels[batch.status]||batch.status)+' · '+E(batch.batch_id)+'</strong><span>完成 '+completed+' · 失败 '+failed+' · 未开始 '+count('NOT_STARTED')+' · 运行 '+count('RUNNING')+' · 排队 '+count('QUEUED')+' · 停止 '+count('CANCELLED')+'</span><small>'+E(resultDateTime(batch.created_at))+' → '+(batch.ended_at?E(resultDateTime(batch.ended_at)):'尚未结束')+'</small></summary><div class="result-batch-body"><p>队列共 '+E(batch.total??pairs.length)+' 个具体模型组合，逐组执行。已完成仅表示计算和坐标导出，质量评估与研究结论另列。'+(batch.status==='CANCELLED'?'未开始的组合没有执行；已完成部分保留。':'')+'</p>'+(batch.error?'<p class="interpretation-warning">'+E(batch.error)+'</p>':'')+pairs.map((pair,index)=>'<article class="batch-manifest-pair"><div><strong>'+(index+1)+'. '+E(pair.candidate_label||pair.candidate_input_id)+' × '+E(pair.receptor_label||pair.receptor_input_id)+'</strong>'+pill(labels[pair.status]||pair.status,pair.status==='COMPLETED'?'green':'orange')+'<p class="mono">候选 '+E(pair.candidate_input_id)+' · 受体 '+E(pair.receptor_input_id)+'</p>'+(pair.error?'<p class="interpretation-warning">'+E(pair.error)+'</p>':'')+'<p>'+(pair.started_at?E(resultDateTime(pair.started_at)):'尚未启动')+(pair.ended_at?' → '+E(resultDateTime(pair.ended_at)):'')+'</p></div><div class="header-actions">'+(pair.run_ids||[]).map(id=>'<button class="button small" data-action="ppi-results" data-id="'+E(id)+'">运行 '+E(id)+'</button>').join('')+(['FAIL','CANCELLED','NOT_STARTED'].includes(pair.status)?'<button class="button small" data-action="ppi-batch-retry" data-batch="'+E(batch.batch_id)+'" data-index="'+index+'">重新设置此组合</button>':'')+'</div></article>').join('')+(batch.manifest_file?dl(batch.manifest_file,'下载队列原始清单'):'')+'</div></details>';
}
function resultBatchManifests(){
  const rows=store.data.ppi_batches||[];if(!rows.length)return '';
  const state=resultBrowserState(),pages=Math.max(1,Math.ceil(rows.length/5)),page=Math.min(Math.max(0,state.batchPage||0),pages-1);state.batchPage=page;
  return '<section class="panel result-batches"><div class="panel-header"><div><h2>串行组合队列</h2><p>共 '+rows.length+' 个队列；保留执行前失败、取消及未开始的组合，原始运行结果在下方分别评估。</p></div></div>'+rows.slice(page*5,(page+1)*5).map(resultBatchManifestPanel).join('')+resultPager('result-batches-page',page,pages)+'</section>';
}
function resultFilterBar(view){
  const state=resultBrowserState(),statuses=[['','全部最近状态'],['ANALYZED','计算与质量评估完成'],['AWAITING_ANALYSIS','计算完成，待评估'],['RUNNING','计算中'],['FAIL','失败'],['CANCELLED','已停止'],['PARTIAL','部分完成']],filtered=!!(state.text||state.combo||state.status);
  return '<details class="result-filters" id="result-filters" '+(state.filtersOpen?'open':'')+'><summary>筛选'+(filtered?' · 已启用':'')+'</summary><div class="result-filter-popover"><div class="result-filter-fields"><div class="field"><label for="result-search">搜索名称、输入或运行编号</label><input id="result-search" type="search" value="'+E(state.text)+'" placeholder="候选、受体、批次或运行 ID"></div><div class="field"><label for="result-combo">具体模型组合</label><select id="result-combo"><option value="">全部组合</option>'+view.all.map(g=>'<option value="'+E(g.key)+'" '+(state.combo===g.key?'selected':'')+'>'+E(resultGroupTitle(g))+' · '+E(g.reference.inputs?.candidate?.name||g.reference.inputs?.candidate?.input_id||g.reference.run_id)+' / '+E(g.reference.inputs?.receptor?.name||g.reference.inputs?.receptor?.input_id||g.reference.run_id)+'</option>').join('')+'</select></div><div class="field"><label for="result-status">最近计算状态</label><select id="result-status">'+statuses.map(([value,label])=>'<option value="'+value+'" '+(state.status===value?'selected':'')+'>'+label+'</option>').join('')+'</select></div></div><div class="result-filter-actions"><button class="button small" data-action="result-filter-apply">应用筛选</button><button class="button small text" data-action="result-filter-clear">清除筛选</button><span>符合 '+view.total+' / '+view.all.length+' 组</span></div></div></details>';
}

function supplementaryValidationHtml(g){
 const hash=(r,role)=>r.input_sha256?.[role]||r.inputs?.[role]?.sha256;
 const rows=(store.data?.validation_reviews||[]).filter(v=>v.input_sha256&&(g.runs||[]).some(r=>['candidate','receptor'].every(role=>hash(r,role)===v.input_sha256[role])));
 const labels={NOT_SUBMITTED:'待提交',RESULTS_PARTIALLY_IMPORTED:'已导入部分结果',NOT_ASSESSED:'未评估'};
 return rows.map(v=>{
  if(!v.counts)return '<section class="result-attempt evidence-problem" role="status"><strong>补充验证记录不可用</strong><p>'+E(v.reason||'计数或来源未能核实；不计为检查通过。')+'</p></section>';
  const c=v.counts,triples=v.robustness?.three_group_comparison||[],exp=v.experimental;
  return '<section class="result-attempt" aria-label="补充验证状态"><strong>补充验证 · '+E(v.lengths.candidate)+' aa × '+E(v.lengths.receptor)+' aa</strong><p>LightDock已完成 '+E(c.completed_runs)+' / '+E(v.max_runs)+' 次；已复查 '+E(c.reviewed_poses)+' 条姿态。</p><p>完整质控执行完成 '+E(c.qc_representatives)+' / '+E(c.qc_total??'总数未评估')+' 个代表；满足现有继续条件 '+E(c.continuation_eligible)+' 个。</p>'+
  (c.qc_incomplete?'<p class="interpretation-warning">'+E(c.qc_incomplete)+' 份代表质控未完整完成，不能计为完整通过。</p>':'')+
  triples.map(t=>'<p>'+E(t.steps)+' 步，三组共同姿态（≤6 Å）：'+E(t.three_group_common_pose_triples_by_rmsd?.['6.0']??'未评估')+'；只描述已比较代表，不判断是否结合。</p>').join('')+
  '<p>AF3：'+E(labels[v.af3_status]||v.af3_status)+'</p>'+(exp?'<p>直接结合、旋转酶功能、抗菌活性：'+[['full_length_binding','直接结合'],['gyrase_function','旋转酶功能'],['antimicrobial_activity','抗菌活性']].map(([key,label])=>E(label)+' '+E(exp[key]==='NOT_ASSESSED'?'未评估':exp[key]||'未评估')).join('；')+'。</p>':'')+
  '<p class="quiet">执行数量和项目继续条件不代表独立结合模型数、亲和力或实验验证通过。</p><div class="header-actions">'+(v.report_file?dl(v.report_file,'查看补充验证报告'):'')+(v.af3_jobs_file?dl(v.af3_jobs_file,'下载 AF3 任务'):'')+'</div></section>';
 }).join('');
}
function resultGroupPanel(g){
  const main=g.primaryRuns,primary=g.primary;
  const problems=[...new Set([g.latest.error,...g.latest.members.filter(r=>r.status==='FAIL').map(r=>r.error)].filter(Boolean))];
  const method=primary?(primary.kind==='standalone'?'单次试算':resultCampaignDesign(g)+' · '+main.length+' 次'):'评估未完成';
  return '<section class="panel result-group"><div class="panel-header"><div><h2>'+E(resultGroupTitle(g))+'</h2><p>'+E(method)+(primary?' · '+E(resultDateTime(primary.time)):'')+'</p></div></div>'+'<details class="result-records"><summary>同一配对的LightDock补充验证与实验状态</summary>'+supplementaryValidationHtml(g)+'</details>'+
    (g.latest!==primary?'<div class="result-attempt"><strong>最近计算：'+E(resultBatchStatus(g.latest))+'</strong><span class="subline">'+E(resultDateTime(g.latest.time))+'</span>'+problems.slice(0,2).map(error=>'<p class="interpretation-warning">'+E(error)+'</p>').join('')+(problems.length>2?'<p>另有 '+(problems.length-2)+' 项，详见最近计算记录。</p>':'')+(primary?'<p>下方结论来自最近完成的评估，本次计算尚未形成新结论。</p>':'')+'</div>':'')+
    '<div class="result-primary"><div class="result-inline-summary" data-result-summary="'+E(g.key)+'"><p>'+(primary?'正在读取结果解读…':'下一步：查看运行记录，处理错误或完成质量评估。')+'</p></div>'+
    '<div class="result-primary-actions"><button class="button" data-action="ppi-overview" data-group="'+E(g.key)+'">查看完整评估</button><button class="button text" data-action="ppi-standard">判读标准</button></div></div>'+
    (g.latest!==primary?'<details class="result-records"><summary>最近计算记录与问题 · '+E(resultBatchStatus(g.latest))+'</summary>'+g.latest.members.map(r=>resultCard(r,g)).join('')+'</details>':'')+
    (primary?'<details class="result-records"><summary>本轮 '+main.length+' 次'+(primary.kind==='standalone'?'单次试算':resultCampaignDesign(g))+' · 构象与出图</summary>'+main.map(r=>resultCard(r,g)).join('')+'</details>':'')+
    (g.baseline&&!main.includes(g.baseline)&&!g.latest.members.includes(g.baseline)?'<details class="result-records"><summary>原始试算 · 留存参考</summary>'+resultCard(g.baseline,g)+'</details>':'')+
    (resultHistoryRuns(g).length?'<details class="result-records"><summary>较早运行记录 · '+resultHistoryRuns(g).length+' 次</summary><div data-result-history="'+E(g.key)+'">'+resultHistoryHtml(g)+'</div></details>':'')+'</section>';
}

function results(){
  const runs=store.data.ppi_runs||[],study=runs.filter(r=>r.mode==='EXPLORATORY_PPI'),examples=runs.filter(r=>r.mode!=='EXPLORATORY_PPI'),view=resultBrowserGroups(),state=resultBrowserState(),batches=store.data.ppi_batches||[];
  const examplePages=Math.max(1,Math.ceil(examples.length/10));state.examplePage=Math.min(Math.max(0,state.examplePage||0),examplePages-1);
  const filtered=!!(state.text||state.combo||state.status);
  return (typeof validationIssuesHtml==='function'?validationIssuesHtml():'')+'<h1 class="visually-hidden">对接结果</h1><div class="result-tools"><span>'+(filtered?'符合 '+view.total+' / '+view.all.length+' 组':view.all.length+' 个对接组合')+' · '+study.length+' 次运行</span><div class="result-tools-actions">'+helpButton('results')+(study.length?resultFilterBar(view):'')+'</div></div>'+
    (study.length?(view.groups.length?view.groups.map(resultGroupPanel).join(''):empty('没有符合筛选条件的组合','展开筛选，调整或清除条件。','info'))+resultPager('result-groups-page',view.page,view.pages):empty('尚无研究运行记录','从准备与计算页面检查双方结构；队列问题可在下方记录中查看。','cpu'))+
    (batches.length?'<details class="panel result-extra-records"><summary>批量队列记录 · '+batches.length+' 次</summary>'+resultBatchManifests()+'</details>':'')+
    (examples.length?'<details class="panel example-results"><summary>官方流程验证记录 · '+examples.length+' 次</summary>'+examples.slice(state.examplePage*10,(state.examplePage+1)*10).map(r=>resultCard(r)).join('')+resultPager('result-examples-page',state.examplePage,examplePages)+'</details>':'')+
    '<a class="button text" href="#reports">数据导出与操作日志</a>';
}

function resultApplyFilters(){
  const state=resultBrowserState();state.text=$('#result-search')?.value||'';state.combo=$('#result-combo')?.value||'';state.status=$('#result-status')?.value||'';state.page=0;render();
}
function resultHistoryPage(key,page){
  const group=resultGroups((store.data.ppi_runs||[]).filter(r=>r.mode==='EXPLORATORY_PPI')).find(g=>g.key===key),node=[...document.querySelectorAll('[data-result-history]')].find(n=>n.dataset.resultHistory===key);if(group&&node)node.innerHTML=resultHistoryHtml(group,page);
}
document.addEventListener('click',event=>{const el=event.target.closest('[data-action]');if(!el)return;if(el.dataset.action==='readiness-detail')readinessDetail(el.dataset.candidate,el.dataset.key);if(el.dataset.action==='readiness-start')readinessStart(el.dataset.candidate,el.dataset.key,el.dataset.pair===undefined?undefined:Number(el.dataset.pair));if(el.dataset.action==='close-readiness')$('#modal').close();});
document.addEventListener('change',event=>{if(event.target.id==='matrix-candidate'){store.readinessCandidate=event.target.value;render();}});

document.addEventListener('click',event=>{
  const el=event.target.closest('[data-action]');if(!el||el.disabled)return;const state=resultBrowserState();
  if(el.dataset.action==='result-filter-apply')resultApplyFilters();
  if(el.dataset.action==='result-filter-clear'){Object.assign(state,{text:'',combo:'',status:'',page:0});render();}
  if(el.dataset.action==='result-groups-page'){state.page=Number(el.dataset.page)||0;render();}
  if(el.dataset.action==='result-batches-page'){state.batchPage=Number(el.dataset.page)||0;render();}
  if(el.dataset.action==='result-examples-page'){state.examplePage=Number(el.dataset.page)||0;render();}
  if(el.dataset.action==='result-history-page')resultHistoryPage(el.dataset.group,Number(el.dataset.page)||0);
});
document.addEventListener('change',event=>{if(['result-combo','result-status'].includes(event.target.id))resultApplyFilters();});
document.addEventListener('keydown',event=>{if(event.target?.id==='result-search'&&event.key==='Enter'){event.preventDefault();resultApplyFilters();}});

document.addEventListener('toggle',event=>{if(event.target.id==='result-filters')resultBrowserState().filtersOpen=event.target.open;},true);
