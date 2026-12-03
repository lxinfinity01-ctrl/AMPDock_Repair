'use strict';
/* Scientific reports are scoped by input pair; raw run artifacts stay immutable. */
const rr={study:null,catalog:null,task:null,tab:'overview',engine:'all',run:null,detail:null,page:0,historyPage:0,preview:false,pose:null,previewRequest:0,request:0,viewer:null};
const rrArchive={request:0,viewer:null,group:null,study:null,preview:null};
const rrRole={primary:'当前主结果',supporting:'补充验证',historical:'历史运行',pending_selection:'待指定'};
const rrStatus={COMPLETED:'已完成',PARTIAL:'部分完成',FAILED:'执行失败',FAIL:'执行失败',CANCELLED:'已取消',RUNNING:'运行中',NOT_ASSESSED:'未评估',NOT_RUN:'尚未运行',RECORDED:'已有比较证据',TIMED_OUT:'超时'};
const rrValue=v=>v===null||v===undefined?'未评估':E(typeof v==='number'&&!Number.isInteger(v)?(v!==0&&Math.abs(v)<0.001?v.toExponential(3):Number(v.toFixed(3))):v);
const rrScopeApi=scopeApi;scopeApi=function(url){if(store.studyId&&['/api/result-catalog','/api/result-run','/api/result-role'].includes(url.split('?')[0]))return url+(url.includes('?')?'&':'?')+'study='+encodeURIComponent(store.studyId);return rrScopeApi(url);};
function rrTask(){return rr.catalog?.tasks.find(t=>t.task_id===rr.task);}
function rrRun(){return rrTask()?.runs.find(r=>r.run_id===rr.run);}
function rrDefaultRun(task){
 return task.runs.find(run=>run.run_id===task.primary_run_id)||task.runs.find(run=>run.status==='COMPLETED');
}
function rrUseTask(task){
 const run=task&&rrDefaultRun(task);
 Object.assign(rr,{task:task?.task_id||null,run:run?.run_id||null,detail:null,
  tab:run?'overview':'history',engine:'all',preview:!!run&&run.run_id!==task.primary_run_id,pose:null,page:0,historyPage:0});
}
function rrSaveView(){
 const {task,run,tab,engine,preview,pose,page,historyPage}=rr;
 writeStudyView('result',{task,run,tab,engine,preview,pose,page,historyPage});
}
function rrTitle(t){return t?(t.candidate_name+' · '+(t.length?t.length+' aa':'长度待核实'))+' × '+t.target_name:'对接结果';}
function rrSelectRuns(t){return t.runs.filter(r=>rr.engine==='all'||r.engine_id===rr.engine);}
function rrBatchLabel(r,i){return (r.engine||r.engine_id)+' · '+dateTime(r.time||r.started_at)+' · '+(r.model_count??'未知')+'个构象 · '+(rrStatus[r.status]||r.status);}
function rrMetric(label,value,note){return '<div class="rr-metric"><span>'+label+'</span><strong>'+value+'</strong><small>'+note+'</small></div>';}
function rrActions(r){return '<button class="button small" data-rr="overview-preview" data-run="'+E(r.run_id)+'">总览预览</button><button class="button small" data-rr="inspect" data-run="'+E(r.run_id)+'">查看</button><button class="button small" data-rr="primary" data-run="'+E(r.run_id)+'">设为主结果</button><button class="button small" data-rr="supporting" data-run="'+E(r.run_id)+'">作为补充</button>';}
function rrEmpty(title,text,action=''){return '<section class="panel rr-empty"><h2>'+title+'</h2><p>'+text+'</p>'+action+'</section>';}
function rrRank(value){
 return value?'第 '+E(value.rank.toLocaleString('en-US'))+'／'+E(value.total.toLocaleString('en-US')):'未评估';
}
function rrAssessmentHtml(result,scoreName,preview=''){
 if(!result)return '';
 const pose=result.representative, affinity=result.affinity?.metrics;
 const score=pose&&Number.isFinite(pose.score)?pose.score.toFixed(2):'未评估';
 const details=pose?'<details class="rr-evidence-detail"><summary>评分与界面依据</summary>'+
  '<div class="rr-mini-metrics"><span>'+E(scoreName)+' <b>'+E(score)+'</b></span><span>原始采样排名 <b>'+rrRank(pose.raw_rank)+'</b></span><span>导出构象排名 <b>'+rrRank(pose.export_rank)+'</b></span></div>'+
  '<p>'+E(pose.is_candidate?'代表构象':'供复核构象')+' '+E(pose.pose_id)+'</p>'+preview+
  rrComparisonHtml(result,scoreName)+'</details>':'';
 return '<h3>'+E(result.label)+'</h3><p>'+E(result.summary)+'</p>'+
  '<p class="rr-affinity-status">'+(Number.isFinite(affinity?.delta_g_kcal_mol)?
   '代表构象的 PRODIGY 预测 ΔG <strong>'+rrValue(affinity.delta_g_kcal_mol)+' kcal/mol</strong>':
   '结合强弱未评估')+'</p>'+details;
}
function rrComparisonHtml(result,scoreName){
 const rows=result.comparisons||[], best=result.highest_export, overlap=result.highest_comparison;
 const highest=best?'<p>评分排名首位的导出构象 '+E(best.pose_id)+'，得分 <strong>'+E(best.score.toFixed(2))+'</strong>。'+
  (overlap?'与当前构象共有 <strong>'+E(overlap.shared)+' 个受体接触残基</strong>（'+
   E(overlap.reference_residues)+' 与 '+E(overlap.compared_residues)+' 个，'+rrValue(overlap.contact_cutoff_angstrom)+' Å）。':
   '接触残基比较未评估。')+'</p>':'';
 const across=rows.length?'<p>已比较其他起始构象中通过基础质控的 <strong>'+E(rows.length)+' 个导出构象</strong>。</p>'+
   '<div class="table-wrap"><table><thead><tr><th>构象来源</th><th>接触阈值 / Å</th><th>受体残基数</th><th>共有受体残基数</th><th>Jaccard 重合度</th></tr></thead><tbody>'+
   rows.map(row=>'<tr><td>'+E(row.pose_id)+'</td><td>'+rrValue(row.contact_cutoff_angstrom)+'</td><td>'+
    E(row.reference_residues)+' / '+E(row.compared_residues)+'</td><td>'+rrValue(row.shared)+'</td><td>'+
    rrValue(row.jaccard)+'</td></tr>').join('')+'</tbody></table></div>':'';
 const source=scoreName?.toUpperCase().includes('DFIRE')?
  '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12385072/" target="_blank" rel="noopener noreferrer">肽–蛋白对接判读示例（表 1、图 4）</a>':'';
 return highest+across+'<p class="rr-footnote">对接分数用于同一配对的构象排序。'+source+'</p>';
}
function rrPaintArchive(pairs){
 const host=$('#rr-archive');
 if(!host)return;
 host.hidden=!pairs.length;
 if(!pairs.length)return;
 const selected=rrArchive.study===store.studyId?rrArchive.group:null;
 const run=pairs.find(pair=>pair.run_id===selected)||pairs[0];
 host.innerHTML='<div class="panel-header"><h2>独立批量对接结果</h2></div><div class="rr-body">'+
  '<label for="rr-archive-pair">配对</label><select id="rr-archive-pair">'+pairs.map(pair=>
   '<option value="'+E(pair.run_id)+'" '+(pair===run?'selected':'')+'>第 '+E(pair.group)+' 组 · '+
   E(pair.candidate_name)+' × '+E(pair.target_name)+'</option>').join('')+'</select>'+
  '<div id="rr-archive-assessment" aria-live="polite"></div></div>';
 return rrLoadArchive(run.run_id);
}
async function rrLoadArchive(id){
 const host=$('#rr-archive-assessment'), study=store.studyId, request=++rrArchive.request;
 if(!host)return;
 Object.assign(rrArchive,{study,group:id,preview:null});
 if(rrArchive.viewer){rrArchive.viewer.removeAllModels();rrArchive.viewer=null;}
 host.textContent='正在读取对接证据…';
 try{
  const data=await api('/api/result-run?run='+encodeURIComponent(id));
  if(request!==rrArchive.request||study!==store.studyId||!host.isConnected)return;
  const pose=data.assessment?.representative;
  const link=pose?.file?'<button class="button small" data-rr="archive-preview">三维预览</button>'+
   '<a class="button small" href="'+E(scopeApi('/api/download?file='+encodeURIComponent(pose.file)))+'">下载构象</a>'+
   '<div id="rr-archive-viewer" hidden aria-label="代表构象三维预览"></div>':'';
  rrArchive.preview=pose?.file||null;
  host.innerHTML='<div class="rr-archive-content">'+
   (data.structure_scope&&data.structure_scope!=='Exploratory isolated chains'?'<p>'+E(data.structure_scope)+'</p>':'')+
   rrAssessmentHtml(data.assessment,'fastDFIRE',link)+
   (data.report_file?'<a class="button small" href="'+E(scopeApi('/api/download?file='+encodeURIComponent(data.report_file)))+'">下载逐构象记录</a>':'')+
   '</div>';
 }catch(error){
  if(request===rrArchive.request&&study===store.studyId&&host.isConnected)host.textContent='独立分析暂时无法读取。'+error.message;
 }
}
async function rrPreviewArchive(button){
 const host=$('#rr-archive-viewer'),file=rrArchive.preview,request=rrArchive.request;
 if(!host||!file||rrArchive.viewer)return;
 button.disabled=true;
 host.hidden=false;
 host.textContent='正在读取代表构象…';
 try{
  const response=await fetch(scopeApi('/api/download?file='+encodeURIComponent(file)));
  if(!response.ok)throw Error('构象文件不可用');
  const pdb=await response.text();
  if(request!==rrArchive.request||!host.isConnected)return;
  if(rrArchive.viewer)rrArchive.viewer.removeAllModels();
  host.replaceChildren();
  const viewer=$3Dmol.createViewer(host,{backgroundColor:'#fafcfb',antialias:true});
  rrArchive.viewer=viewer;
  viewer.addModel(pdb,'pdb');
  viewer.setStyle({chain:'A'},{cartoon:{color:'#6d9285'}});
  viewer.setStyle({chain:'B'},{cartoon:{color:'#d89b65'},stick:{radius:0.15,color:'#d89b65'}});
  viewer.zoomTo();viewer.render();
 }catch(error){
  if(request===rrArchive.request&&host.isConnected)host.textContent='三维预览暂不可用。'+error.message;
 }finally{
  button.disabled=false;
 }
}
results=function(){
 return resultHeading()+'<div id="study-evidence"><section id="study-analysis" class="panel analysis-panel" aria-live="polite">正在读取分析记录…</section>'+
  '<section id="rr-archive" class="panel" hidden></section>'+
  '<div id="result-report" aria-live="polite"><p class="rr-loading">正在读取对接结果…</p></div>'+
  '<section class="panel rr-empty no-study-results"><h2>此任务还没有结果</h2><a class="button" href="'+studyRoute(store.studyId,'workspace')+'">查看计算准备</a></section></div>';
};
async function rrStudyRecords(){
 const host=$('#study-analysis');if(!host)return;
 try{
  const {records}=await api('/api/research-records');
  if(!host.isConnected)return;
  host.hidden=!records.length;
  host.innerHTML=records.length?'<div class="panel-header"><h2>分析记录与文件</h2></div><div id="research-records">'+records.map(researchRecord).join('')+'</div>':'';
 }catch(error){if(host.isConnected){host.hidden=false;host.textContent='分析记录读取失败：'+error.message;}}
}
hydrateResultSummaries=async function(){await Promise.all([rrStudyRecords(),rrLoad()]);};
async function rrLoad(){const study=store.studyId,epoch=++rr.request;try{const catalog=await api('/api/result-catalog');if(epoch!==rr.request||study!==store.studyId||store.page!=='results')return;
 if(rr.study!==study){
  const saved=readStudyView('result')||{};
  Object.assign(rr,{study,detail:null,task:saved.task||null,run:saved.run||null,
   tab:['overview','poses','interface','energy','quality','history','support'].includes(saved.tab)?saved.tab:'overview',
   engine:saved.engine||'all',preview:saved.preview===true,pose:saved.pose||null,
   page:Number.isSafeInteger(saved.page)&&saved.page>0?saved.page:0,
   historyPage:Number.isSafeInteger(saved.historyPage)&&saved.historyPage>0?saved.historyPage:0});
 }
 rr.catalog=catalog;
 const archive=rrPaintArchive(catalog.archive_pairs||[]);
 if(!rrTask())rrUseTask(catalog.tasks.find(task=>task.primary_run_id)||catalog.tasks[0]);
 const task=rrTask();
 if(task&&rr.engine!=='all'&&!task.runs.some(run=>run.engine_id===rr.engine))rr.engine='all';
 if(task&&rr.run&&!rrRun())rrUseTask(task);
 if(rr.pending?.study===study){
  const target=catalog.tasks.find(t=>t.runs.some(r=>r.run_id===rr.pending.run));
  if(target){rrUseTask(target);rr.run=rr.pending.run;rr.tab='poses';rr.preview=false;}
  rr.pending=null;
 }
 if(rr.run)await rrLoadRun(rr.run,true);else rrPaint();
 await archive;
}catch(e){if(epoch!==rr.request||study!==store.studyId||store.page!=='results')return;const host=$('#result-report');if(host){host.hidden=false;host.innerHTML=rrEmpty('结果暂时无法读取',E(e.message),'<button class="button" data-rr="reload">重新读取</button>');}}}
async function rrLoadRun(id,keepPosition=false){
 const study=store.studyId,epoch=++rr.request;
 rr.run=id||null;rr.detail=null;
 if(!keepPosition){rr.page=0;rr.pose=null;}
 rrPaint();
 if(!id)return;
 try{
  const value=await api('/api/result-run?run='+encodeURIComponent(id));
  if(study!==store.studyId||epoch!==rr.request||store.page!=='results')return;
  rr.detail=value;rrPaint();
 }catch(e){
  if(epoch===rr.request&&study===store.studyId&&store.page==='results'){
   const host=$('#rr-content');if(host)host.innerHTML=rrEmpty('本批次证据待核查',E(e.message));
  }
 }
}
function rrPaint(){const host=$('#result-report');if(!host||!rr.catalog)return;if(rr.viewer){rr.viewer.removeAllModels();rr.viewer=null;}
 host.hidden=!rr.catalog.tasks.length;
 if(host.hidden){host.replaceChildren();return;}
 const t=rrTask(),r=rrRun();
 if(rr.detail)rr.page=Math.min(rr.page,Math.max(0,Math.ceil(rr.detail.poses.length/3)-1));
 rrSaveView();
 host.innerHTML='<div class="rr-task-select"><label>研究组合<select id="rr-task">'+rr.catalog.tasks.map(t=>'<option value="'+E(t.task_id)+'" '+(t.task_id===rr.task?'selected':'')+'>'+E(rrTitle(t))+'</option>').join('')+'</select></label><span>'+E(t?.primary_run_id?'已指定主批次':'尚未指定主结果')+'</span>'+(t?'<button class="button small" data-rr="history">运行历史</button><button class="button small" data-rr="selection">管理主结果</button>':'')+'</div>'+
 '<div class="rr-report-head"><div><p>结构类型：'+E(t.structure_type)+'</p></div><button class="button small" data-rr="support">补充验证 · '+(t.runs.filter(r=>r.role==='supporting').length+t.supporting_series.length)+'</button></div><nav class="rr-tabs" aria-label="结果分析模块">'+[['overview','结果总览'],['poses','构象分析'],['interface','界面分析'],['energy','结合能评价'],['quality','质量控制与运行记录']].map(([key,label])=>'<button class="'+(rr.tab===key?'active':'')+'" data-rr="tab" data-tab="'+key+'">'+label+'</button>').join('')+'</nav>'+
 (['overview','support','history'].includes(rr.tab)?'':'<div class="rr-engine-switch" aria-label="引擎独立查看">'+[['all','所有引擎'],...new Map(t.runs.map(r=>[r.engine_id,r.engine])).entries()].map(([key,label])=>'<button class="button small '+(rr.engine===key?'primary':'')+'" data-rr="engine" data-engine="'+E(key)+'">'+E(label)+'</button>').join('')+'<label>查看批次<select id="rr-run"><option value="">选择具体运行，不改变主结果</option>'+rrSelectRuns(t).map((r,i)=>'<option value="'+E(r.run_id)+'" '+(r.run_id===rr.run?'selected':'')+'>'+E(rrBatchLabel(r,i))+'</option>').join('')+'</select></label></div>')+
 '<div id="rr-content">'+rrContent(t,r)+'</div>';
 if(rr.tab==='poses'&&rr.detail?.poses.length){const poses=rr.detail.poses.slice(rr.page*3,rr.page*3+3);rrPreview((poses.find(p=>p.pose_id===rr.pose)||poses[0])?.pose_id);}if(rr.tab==='interface'&&rr.detail?.interface){const pose=rr.detail.poses.find(p=>p.file===rr.detail.interface.input);if(pose)rrPreview(pose.pose_id);}
}
function rrContent(t,r){if(rr.tab==='history')return rrHistory(t);if(rr.tab==='support')return rrSupporting(t);if(rr.tab==='overview')return rrOverview(t);
 if(!r)return rrEmpty('选择要查看的运行批次','不同引擎的构象、评分和质控分别展示。','<button class="button" data-rr="history">从历史运行中选择</button>');
 if(!rr.detail)return '<p class="rr-loading">正在读取所选批次证据…</p>';
 return '<div class="rr-batch-context">'+pill(rrRole[r.role])+'<span>'+E(rrBatchLabel(r))+'</span>'+(r.role!=='primary'?'<span>仅查看此批次，不替换主结果</span>':'')+'</div>'+({poses:rrPoses,interface:rrInterface,energy:rrEnergy,quality:rrQuality}[rr.tab]||rrOverview)(t,rr.detail);}
function rrOverview(t){const primary=(rr.preview?rrRun():null)||t.runs.find(r=>r.run_id===t.primary_run_id);if(!primary)return rrEmpty('尚未指定主结果','请先明确哪一次运行作为当前研究的主要结果。历史运行和补充验证保留，统计不会自动合并。','<button class="button primary" data-rr="selection">选择主运行批次</button><button class="button" data-rr="history">浏览历史结果</button>')+rrSupportingSummary(t);
 if(rr.run!==primary.run_id||!rr.detail||rr.detail.run.run_id!==primary.run_id){if(rr.run!==primary.run_id)queueMicrotask(()=>rrLoadRun(primary.run_id));return '<p class="rr-loading">读取批次结果…</p>';}
 const d=rr.detail,c=d.counters,pose=d.assessment?.representative;
 const preview=pose?'<button class="button small" data-rr="assessment-preview" data-pose="'+E(pose.pose_id)+'">三维预览</button>':'';
 return '<section class="panel rr-conclusion"><div class="rr-conclusion-label">'+(primary.run_id!==t.primary_run_id?'批次预览（未设为主结果）':'结果判读')+' · '+E(primary.engine)+'</div>'+
  (d.assessment?rrAssessmentHtml(d.assessment,d.score_spec.name,preview):'<h3>'+E(d.conclusion)+'</h3>')+
  '<div class="rr-next"><b>下一步</b><span>'+E(d.next)+'</span></div></section><div class="rr-metrics">'+rrMetric('生成 / 导出构象',rrValue(c.generated),'本批次原始评分 '+rrValue(primary.score_count)+' 条')+rrMetric('几何初筛候选',rrValue(c.geometry_candidates)+'<small> / '+rrValue(c.geometry_assessed)+'</small>','分母为已进行几何评估的构象')+rrMetric('完整质控完成',rrValue(c.qc_complete)+'<small> / '+rrValue(c.qc_total)+'</small>','分母为选定代表；未完成不等于失败')+rrMetric('综合条件满足',rrValue(c.continuation)+'<small> / '+rrValue(c.continuation_total)+'</small>','沿用该批次明确的继续条件')+'</div><div class="rr-provenance-strip"><span>引擎 <b>'+E(primary.engine)+'</b></span><span>批次时间 <b>'+E(dateTime(primary.time))+'</b></span><span>结构质量 <b>'+E(rrStatus[d.qc_status]||d.qc_status)+'</b></span><span>界面 / 亲和力 <b>'+E(d.interface?'已有记录':'未运行')+' / '+E(d.affinity?'已有记录':'未运行')+'</b></span></div>'+rrSupportingSummary(t);}
function rrSupportingSummary(t){const support=t.runs.filter(r=>r.role==='supporting');return '<section class="panel rr-support-summary"><div><h3>补充验证</h3><p>'+support.length+' 个指定批次 · '+t.supporting_series.length+' 套独立验证归档。'+(rr.detail?.comparison?.status==='RECORDED'?'已有结构比较记录；尚不足以确认共同结合模式。':'尚缺少与主结果一致性的比较证据。')+'</p></div><button class="button" data-rr="support">查看补充证据 →</button></section>';}
function rrPoses(t,d){const g=d.evidence?.geometry?.counts||{},poses=d.poses,rows=poses.slice(rr.page*3,rr.page*3+3);return '<div class="rr-mini-metrics"><span>已评估 <b>'+rrValue(poses.length)+'</b></span><span>初筛候选 <b>'+rrValue(g.CANDIDATE)+'</b></span><span>待复核 <b>'+rrValue(g.REVIEW)+'</b></span><span>不采用 <b>'+rrValue(g.REJECT)+'</b></span><span>证据不足 <b>'+rrValue(g.PENDING)+'</b></span></div>'+(poses.length?'<div class="rr-pose-layout"><section class="panel rr-pose-list"><div class="panel-header"><h3>代表与构象</h3><span>'+E(d.score_spec.name)+' · '+E(d.score_spec.unit)+'</span></div>'+rows.map(p=>'<article class="rr-pose"><div><b>'+E(p.pose_id)+'</b><span>评分 '+rrValue(p.score)+' · 簇 '+rrValue(p.cluster_id)+'</span></div><p>'+E(p.geometry_label)+' · 范德华重叠 '+rrValue(p.vdw_overlap_pairs)+' 对 · 严重重叠 '+rrValue(p.severe_pairs)+' 对</p><p>质控：'+E(rrStatus[p.mature_status]||p.mature_status)+'</p><div><button class="button small" data-rr="preview" data-pose="'+E(p.pose_id)+'">三维预览</button><button class="button small" data-rr="pose-detail" data-pose="'+E(p.pose_id)+'">详细证据</button></div></article>').join('')+'<div class="rr-pagination"><button class="button small" data-rr="pose-page" data-page="'+(rr.page-1)+'" '+(!rr.page?'disabled':'')+'>上一页</button><span>'+(rr.page+1)+' / '+Math.ceil(poses.length/3)+' · 默认3个</span><button class="button small" data-rr="pose-page" data-page="'+(rr.page+1)+'" '+((rr.page+1)*3>=poses.length?'disabled':'')+'>下一页</button></div></section><section class="panel rr-view-panel"><div class="panel-header"><h3 id="rr-view-title">真实复合物结构</h3><span>拖动旋转 · 滚轮缩放</span></div><div id="rr-viewer"></div><p id="rr-view-status">读取经哈希核验的原始坐标…</p></section></div>':rrEmpty('尚无可展示的构象分析','请在质量控制与运行记录中核对本批次输出。'));}
async function rrPreview(pose){if(!pose||!rr.detail)return;const analysis=rr.detail.analysis_id,runId=rr.run,request=++rr.previewRequest;try{const data=await api('/api/ppi-model?analysis='+encodeURIComponent(analysis)+'&pose='+encodeURIComponent(pose));if(request!==rr.previewRequest||rr.run!==runId||!['poses','interface'].includes(rr.tab)||!$('#rr-viewer'))return;if(rr.viewer)rr.viewer.removeAllModels();const viewer=$3Dmol.createViewer($('#rr-viewer'),{backgroundColor:'#fafcfb',antialias:true});rr.viewer=viewer;viewer.addModel(data.receptor_pdb,'pdb');viewer.addModel(data.candidate_pdb,'pdb');viewer.setStyle({model:0},{cartoon:{color:'#6d9285'}});viewer.setStyle({model:1},{cartoon:{color:'#d89b65'}});viewer.zoomTo();viewer.render();$('#rr-view-title').textContent='构象 '+pose;$('#rr-view-status').textContent='受体：绿色 · 抗菌肽 / 蛋白：橙色；来自本次运行原始坐标';}catch(e){const el=$('#rr-view-status');if(el)el.textContent='三维结构暂不可用：'+e.message;}}
function rrInterface(t,d){if(!d.interface)return rrEmpty('尚未开展界面分析','');const rows=d.interface_rows||[];return '<section class="panel"><div class="panel-header"><h3>Arpeggio 原始界面证据</h3>'+pill(rrStatus[d.interface.status]||d.interface.status)+'</div><div class="rr-body"><p>来源：'+E(d.interface.tool)+'；距离单位 Å。原生接触类型保留；距离接触不能自行认定为已验证氢键或盐桥。</p></div><div class="table-wrap"><table><thead><tr><th>受体残基</th><th>抗菌肽残基</th><th>相互作用类型</th><th>距离 / Å</th></tr></thead><tbody>'+rows.map(r=>'<tr><td>'+E(r.receptor_chain+':'+r.receptor_residue)+'</td><td>'+E(r.peptide_chain+':'+r.peptide_residue)+'</td><td>'+E(r.interaction)+'</td><td>'+rrValue(r.distance_angstrom)+'</td></tr>').join('')+'</tbody></table></div><div class="rr-body">'+(d.interface.files||[]).map(f=>dl(f,shortFile(f))).join('')+'</div></section>'+(d.poses.some(p=>p.file===d.interface.input)?'<section class="panel rr-view-panel"><div class="panel-header"><h3 id="rr-view-title">界面来源复合物</h3><span>与分析输入相同的构象</span></div><div id="rr-viewer"></div><p id="rr-view-status">读取经哈希核验的原始坐标…</p></section>':'');}
function rrEnergy(t,d){const rows=[{tool:d.run.engine,name:d.score_spec.name,definition:'本引擎内部的构象排序分数',unit:d.score_spec.unit,value:d.poses[0]?.score,status:d.poses.length?'已计算（所选批次首位构象）':'无已关联评分',scope:'仅同引擎、同体系和设置内比较'}, {tool:'PDBePISA',name:'ΔiG',definition:'界面溶剂化自由能变化',unit:'kcal/mol',value:null,status:'无已关联计算记录',scope:'不是传统对接结合能'}, {tool:'PRODIGY',name:'预测 ΔG',definition:'基于界面接触的亲和力预测',unit:'kcal/mol',value:d.affinity?.metrics?.delta_g_kcal_mol,status:d.affinity?(rrStatus[d.affinity.status]||d.affinity.status):'尚未计算',scope:'短肽适用性与跨长度比较需核查'}, {tool:'PRODIGY',name:'预测 Kd',definition:'预测解离常数',unit:'M',value:d.affinity?.metrics?.kd_molar,status:d.affinity?(rrStatus[d.affinity.status]||d.affinity.status):'尚未计算',scope:'与温度及预测方法有关'}, {tool:'gmx_MMPBSA',name:'MM/GBSA ΔG_bind',definition:'基于轨迹的端点能量估计',unit:'kcal/mol',value:null,status:'无已关联计算记录',scope:'需要轨迹、拓扑、收敛及不确定度'}];return '<section class="panel"><div class="panel-header"><h3>'+E(d.run.engine)+' · 独立评分与能量证据</h3></div><div class="table-wrap"><table><thead><tr><th>来源</th><th>指标</th><th>定义</th><th>数值</th><th>单位</th><th>状态 / 适用范围</th></tr></thead><tbody>'+rows.map(r=>'<tr><td>'+E(r.tool)+'</td><td>'+E(r.name)+'</td><td>'+E(r.definition)+'</td><td>'+rrValue(r.value)+'</td><td>'+E(r.unit)+'</td><td>'+E(r.status)+'<small class="research-sub">'+E(r.scope)+'</small></td></tr>').join('')+'</tbody></table></div></section><p class="rr-footnote">切换引擎后查看其独立批次。HADDOCK Score 与 LightDock DFIRE 不合并排名；未计算项保留为空。</p>';}
function rrQuality(t,d){const representatives=d.poses.filter(p=>p.mature_status!=='NOT_ASSESSED'),rows=representatives.length?representatives:d.poses;return '<section class="panel"><div class="panel-header"><h3>结构质量与当前继续条件</h3>'+pill(rrStatus[d.qc_status]||d.qc_status)+'</div><div class="rr-body"><p>完整工具完成 '+rrValue(d.counters.qc_complete)+' / '+rrValue(d.counters.qc_total)+'；满足现有继续条件 '+rrValue(d.counters.continuation)+' / '+rrValue(d.counters.continuation_total)+'。未完成不等于质控失败。</p><p>'+E(d.qc_pass_definition)+'</p></div><div class="table-wrap"><table><thead><tr><th>构象</th><th>工具执行</th><th>加氢 / 完整检查</th><th>Clashscore</th><th>Ramachandran异常 / %</th><th>Rotamer异常 / %</th><th>继续条件</th><th>证据</th></tr></thead><tbody>'+rows.map(p=>'<tr><td>'+E(p.pose_id)+'</td><td>'+E(rrStatus[p.mature_status]||p.mature_status)+'</td><td>'+E(rrStatus[p.hydrogen_preparation_status]||p.hydrogen_preparation_status||'未记录')+' / '+E(rrStatus[p.full_validation_status]||p.full_validation_status||'未记录')+'</td><td>'+rrValue(p.metrics?.clashscore)+'</td><td>'+rrValue(p.metrics?.ramachandran_outliers_percent)+'</td><td>'+rrValue(p.metrics?.rotamer_outliers_percent)+'</td><td>'+E(p.continuation_eligible===true?'满足':p.continuation_eligible===false?'当前未满足':'未评估')+'</td><td><button class="button small" data-rr="pose-detail" data-pose="'+E(p.pose_id)+'">查看</button></td></tr>').join('')+'</tbody></table></div></section><details class="panel rr-technical"><summary>技术详情、运行参数与来源</summary><dl><dt>运行UUID</dt><dd>'+E(d.run.run_id)+'</dd><dt>原始结果</dt><dd>'+E(d.run.source)+'</dd><dt>规则版本</dt><dd>'+E(d.qc_rule||'未记录')+' / '+E(d.geometry_rule||'未记录')+'</dd></dl><pre>'+E(JSON.stringify({input_ids:d.input_ids,input_sha256:d.input_sha256,parameters:d.parameters},null,2))+'</pre>'+(d.failure_reason?'<p>运行失败原因：'+E(d.failure_reason)+'</p>':'')+(d.warnings||[]).map(w=>'<p>'+E(w)+'</p>').join('')+'</details><details class="panel rr-technical"><summary>原始运行日志与结果文件（'+d.files.length+'）</summary><div class="rr-file-grid">'+d.files.map(f=>dl(f.file,f.name)).join('')+'</div></details>';}
function rrSeriesRuns(v){return '<div class="table-wrap"><table><thead><tr><th>验证批次</th><th>时间</th><th>步数</th><th>姿态</th><th>完整质控</th><th>继续条件满足</th><th>原件</th></tr></thead><tbody>'+(v.runs||[]).map(r=>'<tr><td>'+E(r.batch)+'</td><td>'+E(dateTime(r.created_at))+'</td><td>'+rrValue(r.steps)+'</td><td>'+rrValue(r.poses)+'</td><td>'+rrValue(r.qc_complete)+' / '+rrValue(r.qc_total)+'</td><td>'+rrValue(r.eligible)+'</td><td>'+dl(r.source,'原始批次报告')+'</td></tr>').join('')+'</tbody></table></div>';}
function rrSupporting(t){const selected=t.runs.filter(r=>r.role==='supporting');return '<div class="rr-section-title"><h3>补充验证 · 独立证据</h3><button class="button" data-rr="history">从运行历史指定补充批次</button></div>'+t.supporting_series.map(v=>'<section class="panel rr-support-card"><div class="panel-header"><h3>'+E(v.engine)+' 独立补充验证</h3>'+pill('与主结果分开统计')+'</div><div class="rr-body"><div class="rr-mini-metrics"><span>完成运行 <b>'+rrValue(v.counts?.completed_runs)+'</b></span><span>复查姿态 <b>'+rrValue(v.counts?.reviewed_poses)+'</b></span><span>完整质控 <b>'+rrValue(v.counts?.complete_molprobity)+' / '+rrValue(v.counts?.qc_total)+'</b></span><span>当时继续条件满足 <b>'+rrValue(v.counts?.continuation_eligible)+' / '+rrValue(v.counts?.qc_total)+'</b></span></div><p>仍有 '+rrValue(v.counts?.qc_incomplete)+' 个代表未完成完整质控；与主结果是否支持共同结合模式：尚缺少足够比较证据。</p><details><summary>验证来源与原始报告</summary><p>'+E(v.id)+' · '+E(v.updated_at||'时间未记录')+' · 版本：'+E(v.engine_version||'原归档未单列')+'</p>'+rrSeriesRuns(v)+'<p>'+E(v.scope)+'</p>'+(v.report_file?dl(v.report_file,'原始验证报告'):'')+'</details></div></section>').join('')+selected.map(r=>'<section class="panel rr-support-card"><div class="rr-body"><h3>'+E(rrBatchLabel(r))+'</h3><p>版本 '+E(r.engine_version||'原记录未给出')+' · 几何候选 '+rrValue(r.geometry_candidates)+'；详细质控与一致性需进入本批次原始证据查看。</p>'+rrActions(r)+'</div></section>').join('')+(!selected.length&&!t.supporting_series.length?rrEmpty('尚未指定补充验证','可从历史运行中指定，不会覆盖主结果。'):'')+'<section class="panel rr-body"><h3>跨引擎比较</h3><p>比较结合位置、接触残基、构象与聚类；原始评分不跨引擎比较。</p>'+((rr.detail?.comparison?.status==='RECORDED')?'<p>当前查看批次已有 '+rrValue(rr.detail.comparison.compared_pairs??rr.detail.comparison.compared_runs)+' 项比较记录。共同界面：尚未验证。</p><details><summary>已有比较的数值与范围</summary><pre>'+E(JSON.stringify(rr.detail.comparison,null,2))+'</pre></details>':'<p>尚缺少与主结果对应的比较证据。</p>')+'</section>';}
function rrHistory(t){const rows=rrSelectRuns(t),page=Math.min(rr.historyPage,Math.max(0,Math.ceil(rows.length/5)-1));return '<div class="rr-section-title"><h3>历史运行</h3><span>所有原件保留；替换主结果不会删除旧批次</span></div><section class="panel"><div class="rr-body"><label>按引擎筛选<select id="rr-history-engine"><option value="all">所有引擎</option>'+[...new Map(t.runs.map(r=>[r.engine_id,r.engine])).entries()].map(([k,v])=>'<option value="'+E(k)+'" '+(rr.engine===k?'selected':'')+'>'+E(v)+'</option>').join('')+'</select></label></div><div class="table-wrap"><table><thead><tr><th>运行批次</th><th>引擎 / 版本</th><th>时间</th><th>构象数</th><th>状态 / 角色</th><th>操作</th></tr></thead><tbody>'+rows.slice(page*5,page*5+5).map((r,i)=>'<tr><td>批次 '+(page*5+i+1)+'</td><td>'+E(r.engine)+'<small class="research-sub">'+E(r.engine_version||'版本未记录')+'</small></td><td>'+E(dateTime(r.time))+'</td><td>'+rrValue(r.model_count)+'</td><td>'+E(rrStatus[r.status]||r.status)+'<small class="research-sub">'+E(rrRole[r.role])+'</small></td><td><div class="rr-row-actions">'+rrActions(r)+'</div></td></tr>').join('')+'</tbody></table></div><div class="rr-pagination"><button class="button small" data-rr="history-page" data-page="'+(page-1)+'" '+(!page?'disabled':'')+'>上一页</button><span>'+(page+1)+' / '+Math.max(1,Math.ceil(rows.length/5))+'</span><button class="button small" data-rr="history-page" data-page="'+(page+1)+'" '+((page+1)*5>=rows.length?'disabled':'')+'>下一页</button></div></section>'+t.supporting_series.map(v=>'<details class="panel rr-technical"><summary>独立补充验证归档 · '+(v.runs||[]).length+' 个历史批次</summary>'+rrSeriesRuns(v)+'</details>').join('');}
function rrSelection(){const t=rrTask();if(!t)return;modal('指定主结果与运行角色','每个研究组合仅有一个当前主运行。切换只更新关联，原始数据保留。','<div class="modal-body rr-selection-list">'+t.runs.map((r,i)=>'<article><strong>'+E(rrBatchLabel(r,i))+'</strong><p>'+E(rrRole[r.role])+'</p><div>'+rrActions(r)+'<button class="button small" data-rr="historical" data-run="'+E(r.run_id)+'">归入历史</button><button class="button small" data-rr="pending_selection" data-run="'+E(r.run_id)+'">待选择</button></div></article>').join('')+'</div>','',true);}
document.addEventListener('change',async event=>{if(event.target.id==='rr-archive-pair')await rrLoadArchive(event.target.value);if(event.target.id==='rr-task'){rrUseTask(rr.catalog.tasks.find(task=>task.task_id===event.target.value));if(rr.run)await rrLoadRun(rr.run);else rrPaint();}if(event.target.id==='rr-run')await rrLoadRun(event.target.value);if(event.target.id==='rr-history-engine'){rr.engine=event.target.value;rr.historyPage=0;rrPaint();}});
document.addEventListener('click',async event=>{const el=event.target.closest('[data-rr]');if(!el||el.disabled)return;const action=el.dataset.rr;try{if(['primary','supporting','historical','pending_selection'].includes(action)){const t=rrTask();el.disabled=true;await api('/api/result-role',{method:'POST',body:JSON.stringify({task_id:t.task_id,run_id:el.dataset.run,role:action,revision:t.revision})});if($('#modal').open)$('#modal').close();rr.tab=action==='primary'?'overview':'history';rr.run=action==='primary'?el.dataset.run:rr.run;await rrLoad();toast('展示关联已保存，原始运行数据保留。');return;}
 if(action==='archive-preview'){await rrPreviewArchive(el);return;}
 if(action==='assessment-preview'){
  const index=rr.detail?.poses.findIndex(pose=>pose.pose_id===el.dataset.pose);
  if(index>=0){rr.tab='poses';rr.pose=el.dataset.pose;rr.page=Math.floor(index/3);rrPaint();}
  return;
 }
 if(action==='selection'){rrSelection();return;}if(action==='reload'){await rrLoad();return;}if(action==='overview-preview'){if($('#modal').open)$('#modal').close();rr.preview=true;rr.tab='overview';await rrLoadRun(el.dataset.run);return;}if(action==='tab'){rr.preview=false;rr.tab=el.dataset.tab;if(rr.tab==='overview'){
  const task=rrTask(),run=rrDefaultRun(task);
  rr.preview=!!run&&run.run_id!==task.primary_run_id;
  if(run&&rr.run!==run.run_id){await rrLoadRun(run.run_id);return;}
 }rrPaint();}
 if(action==='history'||action==='support'){rr.tab=action;rrPaint();}if(action==='engine'){rr.engine=el.dataset.engine;rr.run=null;rr.detail=null;rrPaint();}if(action==='inspect'){if($('#modal').open)$('#modal').close();rr.tab='poses';rr.engine=rrTask().runs.find(r=>r.run_id===el.dataset.run)?.engine_id||'all';await rrLoadRun(el.dataset.run);}if(action==='pose-page'){rr.page=Number(el.dataset.page);rr.pose=null;rrPaint();}if(action==='history-page'){rr.historyPage=Number(el.dataset.page);rrPaint();}if(action==='preview'){rr.pose=el.dataset.pose;rrSaveView();await rrPreview(rr.pose);}if(action==='pose-detail')await showMolecule(rr.detail.analysis_id,el.dataset.pose);
 }catch(e){toast(e.message,'error');el.disabled=false;}});
