'use strict';
pages.home='研究工作台';pages.new='新建对接';pages.research='深度分析';
const researchLabels={short:'短链抗菌肽',medium:'中链抗菌肽',long:'长链抗菌蛋白',invalid:'输入待检查'};
const researchTypes={unknown:'待确认',linear:'线性',alpha:'α螺旋',beta:'β折叠',disulfide:'富含二硫键',cyclic:'环状',disordered:'无序 / 高柔性',multidomain:'多结构域'};
const researchStates={NOT_INSTALLED:'待安装',AVAILABLE_UNVERIFIED:'可调用 · 待实测',HISTORICALLY_INSTALLED:'已有安装记录',SERVICE_UNAVAILABLE:'服务故障',EXTERNAL_HANDOFF:'外部交接',COMPLETED:'已完成',FAILED:'运行失败',PREPARED_NOT_RUN:'方案已准备 · 未运行',PREPARED_NOT_SUBMITTED:'交接已准备 · 未提交'};
var researchPlan=null,researchTab='conformation',researchRecords=[],researchTools=[],researchLength='all';
const originalScopeApi=scopeApi;scopeApi=function(url){if(store.studyId&&['/api/research-tools','/api/research-records'].includes(url.split('?')[0]))return url+(url.includes('?')?'&':'?')+'study='+encodeURIComponent(store.studyId);return originalScopeApi(url);};
function researchTaskTable(rows){
 if(!rows.length)return researchLength==='all'?empty('还没有研究任务','','sequence','<a href="#new" class="button primary">新建对接</a>'):empty('当前长度范围内没有任务','','sequence');
 return '<div class="table-wrap"><table><thead><tr><th>任务名称</th><th>研究对象</th><th>状态</th><th>已有结果</th><th>操作</th></tr></thead><tbody>'+
  rows.map(row=>{
   const ready=hasStudyResults(row),targets=row.target_names||[],lengths=(row.lengths||[]).join(' / ');
   const targetList=targets.length>2?'<details><summary>'+E(targets.length)+' 个靶标</summary>'+E(targets.join('、'))+'</details>':E(targets.join('、'));
   return '<tr><td><strong>'+E(row.name)+'</strong><small class="research-sub">'+E(dateTime(row.updated_at))+'</small></td>'+
    '<td>'+E(row.candidate_count)+' 条候选'+(lengths?' · '+E(lengths)+' aa':'')+'<div class="task-targets">'+targetList+'</div></td>'+
    '<td>'+pill(studyDisplayStatus(row),ready&&!['ERROR','PROCESSING','RUNNING'].includes(row.status)?'green':'')+'</td>'+
    '<td>'+E(studyEvidence(row))+'</td><td><a class="button small" href="'+studyRoute(row.study_id,ready?'results':'prepare')+'">'+(ready?'查看结果':'继续准备')+'</a></td></tr>';
  }).join('')+'</tbody></table></div>';
}
home=function(){
 const all=store.history.filter(r=>!r.deleted_at);
 const rows=all.filter(r=>researchLength==='all'||(r.length_classes||[]).includes(researchLength));
 const pending=all.filter(r=>!hasStudyResults(r)&&['DRAFT','NEEDS_PREPARATION','ERROR'].includes(r.status));
 return header('研究工作台','','<a class="button primary" href="#new">＋ 新建对接</a>')+
  '<div class="metrics">'+metric('研究任务',all.length,'项','','folder')+metric('已有结果',all.filter(hasStudyResults).length,'项','','structure')+
  metric('待处理任务',pending.length,'项','','clock')+metric('结构质控已通过',all.filter(r=>r.qc_passed).length,'项','','check')+'</div>'+
  '<section class="panel"><div class="panel-header"><h2>研究任务</h2><a href="#history">全部历史</a></div><div class="research-filters">'+
  [['all','全部'],['short','短链'],['medium','中链'],['long','长链']].map(([key,label])=>'<button class="button small '+(researchLength===key?'primary':'')+'" aria-pressed="'+(researchLength===key)+'" data-action="research-length" data-length="'+key+'">'+label+'</button>').join('')+
  '</div>'+researchTaskTable(rows.slice(0,8))+'</section>';
};
function researchInput(){
 return '<form id="research-plan-form"><div class="research-grid"><section class="panel research-span6">'+
  '<div class="panel-header"><h2>抗菌肽</h2>'+inputExample('candidate-example.fasta','下载 FASTA 示例')+'</div>'+
  '<div class="research-fields"><label>序列或多条 FASTA<textarea name="sequence" rows="5" required placeholder=">candidate_id&#10;输入完整氨基酸序列"></textarea></label>'+
  '<details class="target-advanced"><summary>结构与修饰（选填）</summary><div class="research-fieldrow">'+
  '<label>结构类型<select name="structure_type">'+Object.entries(researchTypes).map(([k,v])=>'<option value="'+k+'">'+v+'</option>').join('')+'</select></label>'+
  '<label>特殊修饰<input name="modifications" placeholder="D-氨基酸、端基修饰等"></label></div>'+
  '<label class="checkbox-label"><input type="checkbox" name="has_structure"> 已有经确认的肽结构 / 构象集合</label></details></div></section>'+
  '<section class="panel research-span6"><div class="panel-header"><h2>靶蛋白</h2></div><div class="research-fields">'+
  '<label>靶蛋白名称（选填）<input name="target_name" placeholder="例如 DNA gyrase subunit B"></label>'+
  '<details class="target-advanced"><summary>靶点资料与位点（选填）</summary><div class="research-fieldrow">'+
  '<label>物种<input name="organism" placeholder="物种全名"></label><label>菌株<input name="strain"></label></div>'+
  '<label>数据库编号<input name="accession" placeholder="UniProt / NCBI accession"></label>'+
  '<label>靶蛋白完整参考序列<textarea name="target_sequence" rows="3"></textarea></label>'+
  '<label class="checkbox-label"><input type="checkbox" name="known_site"> 有可信的结合位点或残基约束</label>'+
  '<label class="checkbox-label"><input type="checkbox" name="membrane_action"> 可能主要通过细菌膜作用</label></details></div></section></div>'+
  '<div class="research-confirm"><span>只需先填序列，结构准备时再补齐靶点资料。</span><button class="button primary" type="submit">检查并推荐流程</button></div>'+
  '</form><div id="research-plan-output" aria-live="polite"></div>';
}
function researchNew(){return header('新建对接','','','NEW RESEARCH')+'<div class="research-steps"><b>1 输入数据</b><span>2 结构检查与计算准备</span><span>3 确认后启动计算</span></div>'+researchInput();}
function researchPlanHtml(plan){return '<section class="panel"><div class="panel-header"><div><h2 tabindex="-1">流程推荐与输入检查</h2>'+pill(plan.classification_scope)+'</div><button class="button primary" data-action="research-create">保存输入并创建研究</button></div>'+plan.candidates.map(c=>'<article class="research-candidate"><div class="research-candidate-head"><h3>'+E(c.id)+'</h3>'+pill(c.length+' aa · '+researchLabels[c.length_class],'green')+pill(researchTypes[c.structure_type])+'</div><p>'+E(c.workflow)+'</p>'+c.blockers.map(x=>'<p class="inline-note warning">'+E(x)+'</p>').join('')+c.warnings.map(x=>'<p class="research-footnote">'+E(x)+'</p>').join('')+(plan.candidates.length>1?'<details><summary>引擎建议与输入要求</summary>':'')+'<div class="table-wrap"><table><thead><tr><th>引擎</th><th>建议</th><th>依据与范围</th><th>输入要求</th></tr></thead><tbody>'+c.engines.map(e=>'<tr><td><strong>'+E(e.id)+'</strong></td><td>'+E({recommended:'优先考虑',comparison:'交叉比较',conditional:'需满足条件',experimental:'实验性评估',unsuitable:'不适用'}[e.recommendation])+'</td><td>'+E(e.reason)+'</td><td>'+E(e.input_requirements)+'</td></tr>').join('')+'</tbody></table></div>'+(plan.candidates.length>1?'</details>':'')+'<details><summary>氨基酸组成与原始输入</summary><pre>'+E(JSON.stringify({composition:c.composition,raw_sequence:c.raw_sequence,features:c.features},null,2))+'</pre></details></article>').join('')+'</section>';}
function resultHeading(){return header('结果与分析')+'<nav class="scope-switch result-navigation" aria-label="结果与分析视图">'+[['results','任务结果'],['research','分析工具']].map(([key,label])=>'<a href="'+studyRoute(store.studyId,key)+'" '+(store.page===key?'aria-current="page"':'')+'>'+label+'</a>').join('')+'</nav>';}
function researchDeep(){const remembered=readStudyView('research-tab');researchTab=['conformation','interface','affinity','qc','md'].includes(remembered)?remembered:'conformation';return resultHeading()+'<div class="research-tabs">'+[['conformation','构象分析'],['interface','界面相互作用'],['affinity','结合能评价'],['qc','结构质控'],['md','MD 分析']].map(([key,label])=>'<button class="button '+(researchTab===key?'primary':'')+'" data-action="research-tab" data-tab="'+key+'">'+label+'</button>').join('')+'</div><div class="research-grid"><section class="panel research-span8"><div class="panel-header"><h2>'+E({conformation:'构象与证据',interface:'Arpeggio 界面分析',affinity:'PRODIGY 亲和力预测',qc:'结构质量控制',md:'GROMACS + MM/GBSA 后续验证'}[researchTab])+'</h2>'+'</div><div class="research-fields">'+(researchTab==='conformation'?'<p>按引擎分别查看原始评分、聚类、结合位置和几何初筛。短肽重点核查多构象覆盖，长链重点核查结构域和界面。</p><a class="button primary" href="'+studyRoute(store.studyId,'results')+'">打开构象列表与三维结构</a>':researchTab==='qc'?'<p>未检查、检查中、部分完成、通过、未通过和失败分别记录。Reduce 加氢不能替代 MolProbity 完整质控。</p><a class="button primary" href="'+studyRoute(store.studyId,'workspace')+'">打开结构准备与质控</a>':researchTab==='md'?'<p>为优选复合物生成后续审核方案。模拟时长由柔性、体系大小和收敛情况决定。</p><form id="research-md-form"><label>复合物 PDB 路径<input name="file" required placeholder="results/.../complex.pdb"></label><label>抗菌肽完整序列<textarea name="sequence" required rows="2"></textarea></label><div class="research-fieldrow"><label>力场<input name="forcefield" required placeholder="确认所用力场及水模型"></label><label>计划时长（ns）<input name="duration_ns" required type="number" min="0.01" step="any"></label></div><label class="checkbox-label"><input name="topology_reviewed" type="checkbox" required> 已核查拓扑、端基及力场兼容性</label><button class="button primary">生成审核方案</button></form>':'<form id="research-analysis-form"><label>复合物结构路径<textarea name="file" required rows="3" placeholder="results/.../complex.pdb"></textarea></label><p class="analysis-input-hint">填写当前任务内的 PDB/CIF 路径。单个填一行，批量最多 50 行，且共用下方的链标识。</p><div class="header-actions">'+inputExample('analysis-paths-template.txt','下载路径清单模板')+'<button class="button small" type="button" data-action="research-import-paths">导入 TXT 路径清单</button><input type="file" id="research-path-file" accept=".txt" hidden></div><div class="research-fieldrow"><label>受体链<input name="receptor" value="A" required></label><label>肽链<input name="peptide" value="B" required></label></div>'+(researchTab==='affinity'?'<details class="target-advanced"><summary>温度（默认 25 °C）</summary><label>温度（°C）<input name="temperature_c" type="number" value="25" min="0" max="100" step="any"></label></details>':'')+'<label class="checkbox-label"><input type="checkbox" name="confirm_run" required> 确认所选复合物并启动本地分析</label><button class="button primary">运行 '+(researchTab==='interface'?'Arpeggio':'PRODIGY')+'</button></form>')+'<div id="research-analysis-status" role="status"></div></div></section><section class="panel research-span4"><details class="research-fields"><summary>如何解读评分</summary><p>同一引擎内比较原始评分，不混合不同引擎的分值。</p><p>PRODIGY ΔG 与 Kd 是预测值；短肽适用性需核查，不能只按 ΔG 跨长度排序。</p><p>PDBePISA ΔiG 表示界面溶剂化自由能变化，CSS 为界面显著性指标；二者不能标为 ΔG_bind。</p></details><details class="research-fields"><summary>当前软件状态</summary><div id="research-tool-status">正在读取…</div></details></section></div>';}
function recordTitle(record){return record.tool||record.engine||'MD 方案';}
function recordState(record){return researchStates[record.status]||record.status||'待核实';}

async function loadAnalysisSummary(host){
 if(!host)return;
 const id=store.studyId;
 try{
  const {records}=await api('/api/research-records');
  if(id!==store.studyId||!host.isConnected)return;
  if(!records.length){host.hidden=true;return;}
  const latest=[...records].sort((a,b)=>String(b.ended_at||b.created_at||'').localeCompare(String(a.ended_at||a.created_at||'')))[0];
  host.hidden=false;
  host.innerHTML='<div class="analysis-summary"><div><span>已登记的分析</span><strong>'+E(recordTitle(latest))+'</strong></div>'+
    pill(recordState(latest),latest.status==='COMPLETED'?'green':'')+
    '<a class="button small" href="'+studyRoute(id,'results')+'">查看结果与文件</a></div>';
 }catch(error){if(id===store.studyId&&host.isConnected){host.hidden=false;host.textContent='分析记录读取失败：'+error.message;}}
}
function researchRecord(record){
 const files=record.files||[], candidates=record.metrics?.candidates;
 const representativeFiles=new Set();
 const links=list=>list.map(f=>dl(f,shortFile(f))).join('');
 const note=record.error||record.caution||record.instructions||record.strategy;
 let metrics='';
 if(Array.isArray(candidates)&&candidates.length&&candidates.every(c=>c&&typeof c==='object'&&'refined_models' in c)){
  const number=v=>v==null?'—':E(v);
  metrics='<div class="table-wrap" tabindex="0" role="region" aria-label="代表构象与几何检查"><table><thead><tr><th>候选</th><th>精修构象数</th><th>代表构象重叠原子对</th><th>代表构象 &lt; 2 Å 原子对</th><th>代表构象</th></tr></thead><tbody>'+
   candidates.map(c=>{
    const representative = c.representative && files.find(file =>
     shortFile(file)===c.id+'_'+shortFile(c.representative)
    );
    if(representative)representativeFiles.add(representative);
    return '<tr><td><strong>'+E(c.id)+'</strong>'+
     (c.sequence?'<small class="research-sub">'+E(c.sequence)+'</small>':'')+
     '</td><td>'+number(c.refined_models)+'</td><td>'+number(c.vdw_overlap_pairs)+'</td>'+
     '<td>'+number(c.severe_pairs_below_2_angstrom)+'</td><td>'+
     (representative?dl(representative,'下载 PDB'):'—')+'</td></tr>';
   }).join('')+'</tbody></table></div>';
 }
 const remainingFiles=files.filter(f=>!representativeFiles.has(f));
 const mainFiles=remainingFiles.filter(f=>/\.(csv|tsv|pdb|cif)(\.gz)?$/i.test(f));
 const otherFiles=remainingFiles.filter(f=>!mainFiles.includes(f));
 return '<article class="research-record"><div class="record-title"><strong>'+E(recordTitle(record))+'</strong>'+pill(recordState(record),record.status==='COMPLETED'?'green':'')+'</div>'+
  (note?'<p>'+E(note)+'</p>':'')+metrics+
  (mainFiles.length?'<div class="record-files">'+links(mainFiles)+'</div>':'')+
  (record.metrics?'<details><summary>原始指标</summary><pre>'+E(JSON.stringify(record.metrics,null,2))+'</pre></details>':'')+
  (otherFiles.length?'<details><summary>其他文件（'+otherFiles.length+'）</summary><div class="record-files">'+links(otherFiles)+'</div></details>':'')+'</article>';
}
async function researchLoad(){
 const el=$('#research-tool-status');
 if(!el)return;
 try{
  const {tools}=await api('/api/research-tools');
  if(!el.isConnected)return;
  researchTools=tools;
  el.innerHTML=tools.map(t=>'<p><strong>'+E(t.id)+'</strong> · '+E(t.version||'版本未核实')+'<br>'+E(researchStates[t.status]||t.status)+'</p>').join('');
 }catch(error){if(el.isConnected)el.textContent='工具状态读取失败：'+error.message;}
}
const researchOriginalRender=render;
render=function(){researchOriginalRender();if(store.page==='research')researchLoad();};
function analysisPaths(value){
 return value.split(/\r?\n/).map(line=>line.trim()).filter(line=>line&&!line.startsWith('#'));
}
document.addEventListener('change',async event=>{
 const input=event.target;
 if(input.id!=='research-path-file')return;
 const file=input.files[0];
 input.value='';
 if(!file)return;
 try{
  if(!/\.txt$/i.test(file.name)||file.size>65536)throw Error('请选择不超过 64 KiB 的 TXT 路径清单。');
  const paths=analysisPaths(await file.text());
  if(paths.length<1||paths.length>50)throw Error('路径清单须包含 1–50 条路径。');
  const text=input.form?.elements.file;
  if(!text||!input.isConnected)return;
  text.value=paths.join('\n');
  text.dispatchEvent(new Event('input',{bubbles:true}));
  text.focus();
 }catch(error){toast(error.message,'error');}
});
document.addEventListener('input',event=>{
 if(event.target.form?.id!=='research-plan-form')return;
 researchPlan=null;
 $('#research-plan-output').replaceChildren();
});
document.addEventListener('submit',async event=>{const form=event.target;if(!['research-plan-form','research-analysis-form','research-md-form'].includes(form.id))return;event.preventDefault();const values=Object.fromEntries(new FormData(form));try{if(form.id==='research-plan-form'){const draft={...values,known_site:!!values.known_site,has_structure:!!values.has_structure,membrane_action:!!values.membrane_action,modifications:values.modifications?[values.modifications]:[]};researchPlan=draft;const output=$('#research-plan-output');output.textContent='正在检查序列…';const result=await api('/api/recommend',{method:'POST',body:JSON.stringify(draft)});if(!output.isConnected||researchPlan!==draft)return;output.innerHTML=researchPlanHtml(result);output.querySelector('h2').focus();}else{const paths=form.id==='research-analysis-form'?analysisPaths(values.file):[];if(form.id==='research-analysis-form'&&(paths.length<1||paths.length>50))throw Error('请填写 1–50 条复合物结构路径。');const payload=form.id==='research-md-form'?{...values,duration_ns:Number(values.duration_ns),topology_reviewed:!!values.topology_reviewed}:{file:paths[0],chains:[values.receptor,values.peptide],...(researchTab==='affinity'&&values.temperature_c?{temperature_c:Number(values.temperature_c)}:{}),confirm_run:!!values.confirm_run,tool:researchTab==='interface'?'arpeggio':'prodigy'};const job=await api('/api/actions',{method:'POST',body:JSON.stringify({action:form.id==='research-md-form'?'research_md':paths.length>1?'research_analyze_batch':'research_analyze',payload:form.id==='research-md-form'?payload:{...payload,files:paths}})});store.watch.add(job.job_id);poll();$('#research-analysis-status').textContent='已提交：'+job.job_id;}}catch(e){const output=$('#research-plan-output');if(form.id==='research-plan-form'&&output&&output.textContent==='正在检查序列…')output.replaceChildren();toast(e.message,'error');}});
document.addEventListener('click',async event=>{const el=event.target.closest('[data-action]');if(!el)return;try{if(el.dataset.action==='research-length'){researchLength=el.dataset.length;render();}if(el.dataset.action==='research-tab'){researchTab=el.dataset.tab;writeStudyView('research-tab',researchTab);render();}if(el.dataset.action==='research-refresh')researchLoad();if(el.dataset.action==='research-import-paths')$('#research-path-file').click();if(el.dataset.action==='research-create'&&researchPlan){el.disabled=true;const plan=researchPlan;const id=await api('/api/studies',{method:'POST',body:JSON.stringify({name:(plan.target_name||'抗菌肽')+' · 多长度对接研究',request_id:crypto.randomUUID()})});await api('/api/actions?study='+id.study_id,{method:'POST',body:JSON.stringify({action:'paste',payload:{text:plan.sequence}})});if(plan.target_name)await api('/api/actions?study='+id.study_id,{method:'POST',body:JSON.stringify({action:'target_save',payload:{target:{target_name:plan.target_name,organism:plan.organism,strain:plan.strain,accession:plan.accession,target_sequence:plan.target_sequence,target_class:'PROTEIN'}}})});await api('/api/draft?study='+id.study_id,{method:'POST',body:JSON.stringify({revision:0,data:{research_conditions:plan}})});location.hash=studyRoute(id.study_id,'prepare');}}catch(e){toast(e.message,'error');el.disabled=false;}});

