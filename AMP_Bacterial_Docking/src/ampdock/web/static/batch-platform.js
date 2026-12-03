'use strict';
pages.batchdock='批量一对一对接';
actions.ppi_upload_batch='批量登记结构';
actions.standard_batch_run='批量计算';
actions.ppi_input_mature_qc='单体 MolProbity 质控';
const bp={data:null,selected:new Set(),filter:'all',page:0,epoch:0,timer:null,study:null,view:'study',campaign:null,candidate:'',target:'',settings:{},eligible:[],starting:false};
const bpStates={READY:'已准入',SCIENTIFIC_REVIEW:'科学审查待处理',NOT_EXECUTED:'未执行',REJECT:'构象不采用',REVIEW:'需复核',ELIGIBLE_FOR_FURTHER_VALIDATION:'可进一步验证',MISSING:'待补结构',SPECIAL:'专门方案',NEEDS_SELECTION:'选择模型',PENDING:'等待计算',RUNNING:'正在计算',COMPLETED:'计算完成',FAILED:'计算失败',INTERRUPTED:'中断待核查',CANCELLED:'已取消'};
const bpScope=scopeApi;
scopeApi=function(url){
 const endpoints=['/api/batch-platform','/api/batch-inventory','/api/batch-cancel','/api/batch-summary','/api/batch-pairing','/api/batch-results.csv','/api/batch-review'];
 if(store.studyId&&endpoints.includes(url.split('?')[0]))return url+(url.includes('?')?'&':'?')+'study='+encodeURIComponent(store.studyId);
 return bpScope(url);
};
const batchCreateButton='<button class="button primary" data-action="study-create" data-destination="batchdock">'+icon('plus')+'新建批量任务</button>';
function batchIntakeLanding(){
 return header('批量一对一对接')+
  '<section class="panel batch-intake"><div class="panel-header"><h2>新建批量对接</h2></div>'+
  '<div class="batch-intake-start"><p>导入候选、靶点和配对 CSV，登记结构后，在同一页检查准备状态、启动计算和查看结果。</p>'+
  '<div class="header-actions">'+batchCreateButton+'<a class="button" href="#history">打开已有任务</a>'+
  inputExample('candidate-example.fasta','下载 FASTA 示例')+inputExample('candidate-template.csv','下载候选 CSV 模板')+'</div></div></section>';
}
function batchIntake(){
 return '<section class="panel batch-intake"><div class="panel-header"><h2>导入到当前任务</h2><strong>'+E(store.study.name)+'</strong></div>'+
  '<div class="batch-intake-grid">'+
  '<div><h3>候选序列</h3><p>FASTA 或候选 CSV，可多选。</p>'+
  '<div class="header-actions"><button class="button primary" data-action="upload">'+icon('upload')+'上传候选序列文件</button></div><div class="batch-input-links">'+
  inputExample('candidate-example.fasta','FASTA 示例')+inputExample('candidate-template.csv','候选 CSV 模板')+'</div></div>'+
  '<div><h3>靶点清单</h3><p>上传靶点名称或编号、完整序列和类型。</p>'+
  '<div class="header-actions"><button class="button" data-action="target-upload">'+icon('upload')+'上传靶点 CSV</button></div><div class="batch-input-links">'+
  inputExample('target_manifest_required.csv','靶点 CSV 模板（含示例）')+'</div></div>'+
  '<div><h3>配对清单</h3><p>每行指定一组候选和受体，支持导入原始配对 CSV。</p>'+
  '<div class="header-actions"><button class="button" data-bp="pairing">'+icon('upload')+'导入配对 CSV</button></div><div class="batch-input-links">'+bpPairingTemplate()+'</div></div>'+
  '<div><h3>三维结构</h3><p>分别上传候选和受体 PDB，按序列匹配已登记的对象。</p>'+
  '<div class="header-actions"><button class="button" data-action="bp-import-structures">'+icon('upload')+'批量上传 PDB</button></div>'+
  '<div class="batch-input-links"><button class="button text small" data-action="ppi-import-candidate">上传候选结构</button>'+
  '<button class="button text small" data-action="ppi-import-receptor">上传受体结构</button>'+
  inputExample('structure-input-guide.txt','结构填写说明')+'</div></div>'+
  '</div></section>';
}
function batchPlatform(){
 if(bp.study!==store.studyId){
  const saved=readStudyView('batch');
  Object.assign(bp,{study:store.studyId,data:null,campaign:null,view:saved?.view==='campaign'?'campaign':'study',
   filter:saved?.filter==='completed'?'COMPLETED':saved?.filter||'all',page:0,candidate:saved?.candidate||'',target:saved?.target||'',settings:{},eligible:[],starting:false});
  bp.selected.clear();
 }
 return header('批量一对一对接','',batchCreateButton+'<button class="button" data-bp="refresh">刷新状态</button>')+
  batchIntake()+bpStructureReport()+
  '<div class="scope-switch" role="group" aria-label="数据范围"><button type="button" data-bp-view="study">当前任务</button><button type="button" data-bp-view="campaign">全项目总览</button></div>'+
  '<div id="bp-study">'+
  '<div id="batch-platform">正在读取任务队列…</div><div id="bp-analysis-summary" aria-live="polite"></div></div>'+
  '<div id="bp-campaign" hidden>正在读取项目总览…</div>';
}

function bpPairingTemplate(){
 const csv='candidate_id,target_id\r\ncandidate_01,receptor_01\r\n';
 return '<a class="button small" href="data:text/csv;charset=utf-8,'+encodeURIComponent(csv)+'" download="pairing-template.csv">'+icon('download')+'配对 CSV 模板</a>';
}
const bpPairingPreviews=new WeakMap();
function bpPairingDialog(){
 const saved=bp.data?.pairing;
 modal('导入配对 CSV','每行一组，填写登记时使用的候选和受体编号。请先导入候选序列和靶点清单。',
  `<form id="bp-pairing-form" class="modal-body">
   ${saved?`<p class="quiet">当前清单 ${E(saved.name)} · ${saved.total} 组</p>`:''}
   <div class="field"><label for="bp-pairing-file">配对 CSV 文件</label>
   <input id="bp-pairing-file" type="file" accept=".csv,text/csv" required></div>
   <p class="quiet">识别 candidate_id / target_id 或候选ID / 受体ID。按 CSV 顺序显示，重复和无法匹配的行会标出。</p>
   <div class="header-actions"><button type="button" class="button" data-bp="pairing-preview">检查并预览</button>${bpPairingTemplate()}</div>
   <div id="bp-pairing-feedback" class="bp-structure-preview" aria-live="polite"></div></form>`,
  `<div class="modal-footer">${saved?'<button type="button" class="button" data-bp="pairing-clear">改用全部交叉组合</button>':''}
    <button type="submit" form="bp-pairing-form" class="button primary" id="bp-pairing-save" disabled>保存配对清单</button></div>`,true);
}
function bpPairingPreviewHtml(result){
 const rows=result.rows.slice(0,40).map(row=>`<tr><td>${E(row.candidate_name)}</td><td>${E(row.target_name)}</td></tr>`).join('');
 const errors=result.errors.slice(0,40).map(error=>`<li>第 ${error.line} 行 · ${E(error.message)}</li>`).join('');
 return `<p><strong>已匹配 ${result.rows.length} / ${result.total} 组</strong>${errors?' · 修正有问题的行后重新预览':''}</p>
  ${errors?`<ul class="bp-import-errors">${errors}</ul>`:''}
  ${result.errors.length>40?`<p>还有 ${result.errors.length-40} 条问题</p>`:''}
  ${rows?`<div class="table-wrap"><table><thead><tr><th>候选</th><th>受体</th></tr></thead><tbody>${rows}</tbody></table></div>`:''}
  ${result.rows.length>40?'<p>预览前 40 组，保存时应用全部匹配组合。</p>':''}`;
}
async function bpPairingAction(operation,button){
 const form=$('#bp-pairing-form');
 if(!form)return;
 const input=$('#bp-pairing-file'),status=$('#bp-pairing-feedback'),save=$('#bp-pairing-save');
 const study=store.studyId,file=input.files[0],current=()=>form.isConnected&&store.studyId===study;
 const preview=bpPairingPreviews.get(form);
 if(operation==='preview'&&!input.reportValidity())return;
 if(operation==='save'&&(!preview||preview.file!==file))return;
 if(operation==='clear'&&!window.confirm('改用全部交叉组合？已提交的批次和运行记录会保留。'))return;
 button.disabled=true;
 if(operation==='preview')save.disabled=true;
 try{
  let payload={operation};
  if(operation==='preview'){
   if(file.size>2*1024*1024)throw Error('配对 CSV 最大为 2 MiB');
   const bytes=await file.arrayBuffer();
   try{payload.csv=new TextDecoder('utf-8',{fatal:true}).decode(bytes)}
   catch{payload.csv=new TextDecoder('gb18030').decode(bytes)}
  }else if(operation==='save')payload={operation,csv:preview.csv,name:file.name};
  if(!current())return;
  const result=await api('/api/batch-pairing',{method:'POST',body:JSON.stringify(payload)});
  if(!current()||(operation==='preview'&&input.files[0]!==file))return;
  if(operation==='preview'){
   status.innerHTML=bpPairingPreviewHtml(result);
   if(!result.errors.length){bpPairingPreviews.set(form,{file,csv:payload.csv});save.disabled=false;}
  }else{
   $('#modal').close();bp.selected.clear();bp.page=0;bp.filter='all';saveBatchView();
   toast(operation==='clear'?'已显示全部交叉组合':`已保存 ${result.total} 组指定配对`);
   await bpLoad();
  }
 }catch(error){if(current())status.textContent=error.message;}
 finally{if(current())button.disabled=false;}
}

const bpStructurePreviews=new WeakMap();
function bpStructureDialog(role='candidate'){
 modal('批量上传 PDB','按角色选择一批单体 PDB。每批最多 50 个，合计最多 20 MiB。',
  '<form id="study-bp-structures" class="modal-body"><div class="form-grid">'+
  '<div class="field"><label for="bp-structure-role">结构角色</label><select name="role" id="bp-structure-role">'+
  bpOptions([['candidate','候选结构'],['receptor','受体结构']],role)+'</select></div>'+
  '<div class="field"><label for="bp-structure-files">PDB 文件（可多选）</label><input id="bp-structure-files" type="file" accept=".pdb" multiple></div>'+
  '</div><div class="header-actions"><button type="button" class="button" data-action="bp-preview-structures">识别并匹配</button></div>'+
  '<div id="bp-structure-preview" class="bp-structure-preview" aria-live="polite"></div></form>',
  '<div class="modal-footer"><button type="submit" class="button primary" form="study-bp-structures" id="bp-structure-save" disabled>导入已选结构</button></div>',true);
}
function bpStructureReport(){
 const record=(store.data.jobs||[]).find(item=>item.action==='ppi_upload_batch');
 if(!record)return '';
 const labels={IMPORTED:'已导入',REUSED:'已复用',FAILED:'未导入'};
 const report=record.result;
 return '<details class="panel rr-technical bp-structure-report"><summary>最近一次结构导入 · '+
  E(report?.summary||({QUEUED:'排队中',RUNNING:'处理中',ERROR:'需要检查'}[record.status]||record.status))+'</summary>'+
  (record.error?'<p>'+E(record.error)+'</p>':'')+
  (report?.files?.length?'<ul>'+report.files.map(file=>'<li><strong>'+E(file.name)+'</strong> · '+E(labels[file.status]||file.status)+
   (file.message?' · '+E(file.message):'')+'</li>').join('')+'</ul>':'')+'</details>';
}
function bpSelectedStructures(form){
 const data=bpStructurePreviews.get(form);
 if(!data?.files)return [];
 return [...form.querySelectorAll('select[data-structure-index]')].filter(select=>select.value).map(select=>({
  ...data.files[Number(select.dataset.structureIndex)], linked_id:select.value
 }));
}
function bpStructureOptions(file,index){
 const available=file.matches.filter(match=>!match.blocker);
 const roleInfo=file.chains?.length?'链 '+file.chains.join(' / ')+' · '+file.residues+' 个残基':'';
 const choices=available.length?'<label><span class="sr-only">关联 '+E(file.name)+'</span>'+
  '<select data-structure-index="'+index+'"><option value="">'+(available.length>1?'请选择关联对象':'跳过')+'</option>'+
  available.map(match=>'<option value="'+E(match.id)+'"'+(available.length===1?' selected':'')+'>'+E(match.label)+'</option>').join('')+'</select></label>':'';
 const issue=file.message||file.matches.map(match=>match.blocker).filter(Boolean).join('；');
 return '<tr><td>'+E(file.name)+'</td><td>'+E(roleInfo||'—')+'</td><td>'+choices+
  (issue?'<p class="bp-structure-issue">'+E(issue)+'</p>':'')+'</td></tr>';
}
async function bpPreviewStructures(form,button){
 const files=[...form.querySelector('#bp-structure-files').files];
 const view=form.querySelector('#bp-structure-preview');
 const save=$('#bp-structure-save');
 if(!files.length||files.length>50||files.some(file=>!file.name.toLowerCase().endsWith('.pdb'))||
    files.reduce((total,file)=>total+file.size,0)>20*1024*1024){
  view.textContent='请选择 1–50 个 PDB 文件，总大小不超过 20 MiB。';
  return;
 }
 const state={study:store.studyId,role:form.elements.role.value,files:null};
 bpStructurePreviews.set(form,state);
 button.disabled=true;save.disabled=true;
 view.textContent='正在检查并匹配 '+files.length+' 个文件…';
 const current=()=>form.isConnected&&state.study===store.studyId&&bpStructurePreviews.get(form)===state;
 try{
  const encoded=[];
  for(const file of files){
   const bytes=new Uint8Array(await file.arrayBuffer());
   let binary='';
   for(let i=0;i<bytes.length;i+=8192)binary+=String.fromCharCode(...bytes.subarray(i,i+8192));
   encoded.push({name:file.name,content_base64:btoa(binary)});
  }
  if(!current())return;
  const result=await api('/api/ppi-batch-preview?study='+encodeURIComponent(state.study),{
   method:'POST',body:JSON.stringify({role:state.role,files:encoded})
  });
  if(!current())return;
  state.files=encoded;
  const matched=result.files.filter(file=>file.matches.some(match=>!match.blocker)).length;
  view.innerHTML='<p>'+matched+' 个文件可关联。遇到多个匹配时，请在对应行选择对象。</p>'+
   '<div class="table-wrap" tabindex="0" role="region" aria-label="PDB 匹配结果"><table><thead>'+
   '<tr><th scope="col">文件</th><th scope="col">结构</th><th scope="col">关联对象 / 问题</th></tr></thead><tbody>'+
   result.files.map(bpStructureOptions).join('')+'</tbody></table></div>';
  save.disabled=bpSelectedStructures(form).length===0;
 }catch(error){
  if(current())view.textContent='无法识别文件：'+error.message;
 }finally{
  if(current())button.disabled=false;
 }
}
document.addEventListener('click',event=>{
 const button=event.target.closest('[data-action="bp-import-structures"],[data-action="bp-preview-structures"]');
 if(!button||button.disabled)return;
 if(button.dataset.action==='bp-import-structures')bpStructureDialog();
 else bpPreviewStructures(button.form,button);
});
document.addEventListener('change',event=>{
 const form=event.target.form;
 if(form?.id!=='study-bp-structures')return;
 if(event.target.matches('[data-structure-index]')){
  $('#bp-structure-save').disabled=bpSelectedStructures(form).length===0;
 }else if(['bp-structure-files','bp-structure-role'].includes(event.target.id)){
  bpStructurePreviews.delete(form);
  form.querySelector('#bp-structure-preview').replaceChildren();
  form.querySelector('[data-action="bp-preview-structures"]').disabled=false;
  $('#bp-structure-save').disabled=true;
 }
});
document.addEventListener('submit',async event=>{
 const form=event.target;
 if(form.id!=='study-bp-structures')return;
 event.preventDefault();
 const state=bpStructurePreviews.get(form);
 const files=bpSelectedStructures(form);
 if(!files.length||state.study!==store.studyId)return;
 const save=$('#bp-structure-save');
 save.disabled=true;
 const ok=await submit('ppi_upload_batch',{role:state.role,files,
  reviewer:'本地网页上传（未署名）',reason:'批量上传的本地 PDB，登记前核对完整参考序列。'});
 if(!form.isConnected)return;
 if(ok)$('#modal').close();else save.disabled=false;
});
function saveBatchView(){
 writeStudyView('batch',{view:bp.view,filter:bp.filter,candidate:bp.candidate,target:bp.target});
}
function bpShowView(){
 const local=bp.view==='study';
 $('#bp-study').hidden=!local;
 $('#bp-campaign').hidden=local;
 for(const button of $$('[data-bp-view]'))button.setAttribute('aria-pressed',String(button.dataset.bpView===bp.view));
}
async function bpLoad(){
 clearTimeout(bp.timer);
 const epoch=++bp.epoch,study=store.studyId,local=bp.view==='study';
 const host=$(local?'#batch-platform':'#bp-campaign');
 if(!host)return;
 bpShowView();
 if(local)loadAnalysisSummary($('#bp-analysis-summary'));
 const current=()=>bp.epoch===epoch&&store.studyId===study&&host.isConnected;
 try{
  const data=await api(local?'/api/batch-platform':'/api/research-campaign');
  if(!current())return;
  const key=local?'data':'campaign';
  if(host.dataset.loaded!=='true'||JSON.stringify(bp[key])!==JSON.stringify(data)){
   bp[key]=data;
   if(local)bpPaint();
   else bpPaintCampaign(host,data);
   host.dataset.loaded='true';
  }
  const busy=local?data.jobs.some(j=>['RUNNING','PENDING','QUEUED'].includes(j.status))||
   data.exploratory_runs?.some(run=>run.status==='RUNNING'):data.pairs?.some(p=>['RUNNING','QUEUED'].includes(p.execution_status));
  if(busy)bp.timer=setTimeout(bpLoad,5000);
 }catch(error){
  if(current()){host.textContent='读取失败：'+error.message;delete host.dataset.loaded;}
 }
}
function bpFindings(data){const done=data.pairs.filter(p=>p.docking_status==='COMPLETED');if(!done.length)return '';return '<details class="panel rr-technical bp-findings"><summary>已有计算结果（'+done.length+' 个组合）</summary>'+done.map(p=>'<article class="bp-batch"><strong>'+E(p.candidate_name+' × '+p.target_name)+'</strong>'+(p.independent_audits?.length?'<p><strong>独立审计：'+E(bpStates[p.scientific_quality]||p.scientific_quality)+'</strong> · '+p.independent_audits.reduce((n,a)=>n+a.audited_model_count,0)+' 个已审计构象；原始计算状态保留。</p>':'')+'<p>'+E(p.conclusion||'真实计算完成，证据尚待评价。')+'</p><small>已检查 '+(p.counters?.geometry_assessed??'未评估')+' 个构象 · 几何候选 '+(p.counters?.geometry_candidates??'未评估')+' · 成熟质控完成 '+(p.counters?.qc_complete??'未评估')+' / '+(p.counters?.qc_total??'未评估')+'</small></article>').join('')+'</details>';}

function bpExploratoryRuns(runs=[]){
 if(!runs.length)return '';
 const stages={setup:'准备初始构象',simulation:'LightDock 正在对接',EXPORTED:'正在校验构象'};
 const conformations={alpha:'α 螺旋',extended:'伸展',polyproline_II:'聚脯氨酸 II 型'};
 const download=(file,label)=>file?'<a class="button small" href="'+
  E(scopeApi('/api/download?file='+encodeURIComponent(file)))+'">'+E(label)+'</a>':'';
 return '<section class="panel"><div class="panel-header"><h2>探索性对接试算</h2></div>'+runs.map(run=>{
  const status=run.status==='RUNNING'?(stages[run.stage]||(String(run.stage).startsWith('model_export')?'正在导出构象':'正在启动')):
   bpStates[run.status]||run.status;
  const coverage=run.all_surface_complete?'全表面区域 '+run.sampled_regions+' / '+run.generated_regions:
   run.sampled_regions+' 个采样区域';
  const counts=run.status==='COMPLETED'?
   '<p>'+E(coverage)+' · '+E(run.raw_scores)+' 条原始评分 · '+E(run.model_count)+
    ' 个导出构象 · '+E(run.geometry_screened)+' 个有接触且无严重近距离碰撞</p>':
   run.status==='RUNNING'&&run.search_scope==='ALL_SURFACE'?
    '<p>全表面盲对接'+(run.generated_regions?' · 已写出末步结果 '+
     E(run.regions_with_output??0)+' / '+E(run.generated_regions)+' 个区域':'')+'</p>':'';
  const poses=(run.poses||[]).map((pose,index)=>download(pose.file,'构象 '+(index+1)+
   ' · 严重碰撞 '+pose.severe_pairs_below_2_angstrom)).join('');
  const conformation=conformations[run.peptide_conformation];
  return '<article class="bp-batch"><div><strong>第 '+E(run.pairing_index)+' 组 · '+E(run.candidate_name)+' × '+E(run.target_name)+
   (conformation?' · '+E(conformation):'')+
   (run.steps?' · '+E(run.steps)+' 步':'')+
   '</strong><span>'+E(status)+'</span></div><p>'+E(run.engine)+' · '+E(run.limitations)+'</p>'+
   counts+(run.error?'<p class="bp-batch-error">'+E(run.error)+'</p>':'')+
   '<div class="header-actions">'+download(run.regional_scores_file,'下载全部区域评分 CSV')+
   download(run.table_file,'下载构象评分 CSV')+download(run.report_file,'下载运行报告')+
   download(run.log_file,'下载运行日志')+poses+'</div></article>';
 }).join('')+'</section>';
}
function bpPairReason(pair){
 const labels={CANDIDATE_IDENTITY_REVIEW_MISSING:'候选身份待核实',RECEPTOR_IDENTITY_REVIEW_MISSING:'受体身份待核实',
  CANDIDATE_STRUCTURE_REVIEW_MISSING:'候选结构待审查',RECEPTOR_STRUCTURE_REVIEW_MISSING:'受体结构待审查',
  HYPOTHESIS_AND_RECEPTOR_STATE_REVIEW_MISSING:'缺少配对依据与受体状态记录',SEARCH_SCOPE_NOT_REVIEWED:'当前搜索范围尚未审查',
  CANDIDATE_IDENTITY_UNRESOLVED:'候选身份未确认',RECEPTOR_IDENTITY_UNRESOLVED:'受体身份未确认',
  CANDIDATE_STRUCTURE_HOLD:'候选结构需复核',RECEPTOR_STRUCTURE_HOLD:'受体结构需复核',HYPOTHESIS_HOLD:'配对尚待复核',
  METHOD_FULL_SURFACE_PROTOCOL_NOT_VALIDATED:'此引擎尚未接入全表面方案'};
 const reason=String(pair.reason||'').split('；').map(part=>labels[part]||part).join('；');
 if(!reason)return '—';
 if(reason.length<=48)return E(reason);
 const candidate=reason.includes('候选结构需复核');
 const receptor=reason.includes('受体结构需复核');
 let summary=reason.split(/[；。]/,1)[0];
 if(candidate&&receptor)summary='候选与受体结构待复核';
 else if(candidate)summary='候选结构待复核';
 else if(receptor)summary='受体结构待复核';
 else if(pair.preparation_status==='SPECIAL')summary='需采用专门方案';
 if(summary.length>35)summary=summary.slice(0,35)+'…';
 return '<details><summary>'+E(summary)+'</summary><p>'+E(reason)+'</p></details>';
}
function bpBatchCard(batch,allJobs,pairs=[]){
 const jobs=allJobs.filter(job=>batch.job_ids.includes(job.job_id));
 const pairNames=new Map(pairs.map(pair=>[pair.pair_id,pair.candidate_name+' × '+pair.target_name]));
 const totals=new Map();
 for(const job of jobs)totals.set(job.status,(totals.get(job.status)||0)+1);
 const summary=[...totals].map(([status,count])=>E(bpStates[status]||status)+' '+count).join(' · ');
 const active=jobs.some(job=>['RUNNING','PENDING'].includes(job.status));
 const retryable=jobs.some(job=>['FAILED','CANCELLED'].includes(job.status));
 const resumable=!batch.cancelled&&jobs.some(job=>job.status==='PENDING')&&!jobs.some(job=>job.status==='RUNNING');
 const complete=totals.get('COMPLETED')||0;
 const id=E(batch.batch_id);
 return '<article class="bp-batch"><div><strong>'+E(bpEngineLabel(batch.engine))+(batch.purpose==='SMOKE'?' · 试运行':' · 批量计算')+
  '</strong><time>'+E(dateTime(batch.created_at))+'</time></div><p>'+(summary||'暂无队列记录')+'</p>'+
  (jobs.length?'<progress value="'+complete+'" max="'+jobs.length+'" aria-label="完成 '+complete+' / '+jobs.length+' 个子任务"></progress>':'')+
  '<div class="header-actions">'+(resumable?'<button class="button small" data-bp="resume" data-batch="'+id+'">继续未完成</button>':'')+
   (retryable?'<button class="button small" data-bp="retry" data-batch="'+id+'">重试失败或取消项</button>':'')+
   (active?'<button class="button small" data-bp="cancel" data-batch="'+id+'">取消批次</button>':'')+'</div>'+
  '<details><summary>运行明细与参数</summary><ul>'+jobs.map(job=>{
   const detail=job.result?.error||job.result?.progress?.message||job.result?.progress?.stage;
   const run=job.run_id||job.result?.run_id;
   return '<li><strong>'+E(pairNames.get(job.pair_id)||job.pair_id)+'</strong> · '+E(bpStates[job.status]||job.status)+
    (detail?' · '+E(detail):'')+(run?' <button class="button text small" data-bp="inspect" data-run="'+E(run)+'">查看运行</button>':'')+'</li>';
  }).join('')+'</ul><pre>'+E(batch.parameters)+'</pre><small>'+id+'</small></details></article>';
}
function bpExecutionSettings(){
 return {engine_id:'lightdock_wsl',search_scope:'LOCAL',steps:'100',replicates:'1',
  seed:'20261103',swarm_count:'3',cpu_limit:'4',memory_gb:'16',...bp.settings};
}
function bpOptions(items,selected){
 return items.map(([value,label])=>`<option value="${E(value)}" ${value===selected?'selected':''}>${E(label)}</option>`).join('');
}
function bpRunnable(pair,settings,active){
 if(pair.preparation_status!=='READY'||active.has(pair.pair_id))return false;
 if(store.data?.ppi_engines?.[settings.engine_id]?.available===false)return false;
 if(!pair.recommended_engines.includes(settings.engine_id))return false;
 const scope=settings.engine_id==='haddock3_wsl'?'LOCAL':settings.search_scope;
 return !pair.admission_by_method||pair.admission_by_method[settings.engine_id]?.[scope]?.status==='ADMITTED';
}
function bpConfiguration(){
 const settings=bpExecutionSettings();
 const select=(name,label,items,extra='')=>'<label class="'+extra+'">'+label+
  '<select name="'+name+'">'+bpOptions(items,settings[name])+'</select></label>';
 const number=(name,label,min,max='')=>'<label>'+label+'<input type="number" name="'+name+
  '" min="'+min+'" '+(max?'max="'+max+'"':'')+' value="'+E(settings[name])+'" required></label>';
 const list=(...items)=>items.map(item=>[String(item),String(item)]);
 return '<section class="panel bp-config" id="bp-config"><form id="bp-start-form">'+
  '<div class="bp-config-main">'+select('engine_id','对接引擎',[
   ['lightdock_wsl','LightDock'],['haddock3_wsl','HADDOCK3']])+
  select('search_scope','LightDock 搜索范围',[['LOCAL','局部区域'],['ALL_SURFACE','全部自动表面中心']],'batch-lightdock-only')+
  '<span class="bp-run-note" id="bp-run-note" aria-live="polite"></span></div>'+
  '<details class="batch-advanced target-advanced"><summary>计算参数与资源</summary><div class="batch-advanced-grid">'+
  select('steps','步数',list(10,100,200),'batch-lightdock-only')+
  select('swarm_count','局部区域数',list(1,3,8),'batch-lightdock-only')+
  select('replicates','独立起点重复',list(1,3))+
  number('seed','基础种子',0,2145000000)+number('cpu_limit','CPU 预算',1,12)+number('memory_gb','内存预算 / GiB',4)+
  '</div><p class="bp-note">队列按组运行。相同结构和参数可复用已保存的计算，内存值用于预算检查。</p></details>'+
  '<div class="bp-run-footer"><label class="checkbox-label"><input type="checkbox" name="confirm_run" required>'+
  '确认启动探索性对接</label><button class="button primary" id="bp-run-button" type="submit" disabled>启动所选组合</button></div></form></section>';
}
function bpRow(pair,job,canSelect,status,settings){
 const pairLabel=pair.candidate_name+' × '+pair.target_name;
 const decision=pair.admission_by_method?.[settings.engine_id]?.[settings.engine_id==='haddock3_wsl'?'LOCAL':settings.search_scope];
 let effective=pair;
 if(pair.preparation_status==='READY'&&decision?.status==='REVIEW')effective={...pair,reason:decision.blockers.join('；')};
 else if(pair.preparation_status==='READY'&&!pair.recommended_engines.includes(settings.engine_id)){
   effective={...pair,reason:'请选择支持此组合的引擎'};
 }
 const runId=job?.run_id||job?.result?.run_id||pair.run_id;
 return '<tr><td class="bp-pair-select">'+(pair.pairing_index?'<span>'+pair.pairing_index+'</span>':'')+
  '<input type="checkbox" data-bp-pair="'+E(pair.pair_id)+'" '+(bp.selected.has(pair.pair_id)?'checked':'')+
  ' '+(canSelect?'':'disabled')+' aria-label="选择 '+E(pairLabel)+'"></td>'+
  '<td data-bp-label="候选">'+E(pair.candidate_name)+'<small class="research-sub">'+E(pair.length)+' aa</small></td>'+
   '<td data-bp-label="受体">'+E(pair.target_name)+
   ([pair.organism,pair.strain].some(Boolean)?'<small class="research-sub">'+E([pair.organism,pair.strain].filter(Boolean).join(' · '))+'</small>':'')+'</td>'+
   '<td data-bp-label="准备">'+pill(pair.preparation_status==='READY'?'可探索性计算':bpStates[pair.preparation_status]||pair.preparation_status)+
  '<small class="research-sub">'+E(pair.recommended_engines.map(bpEngineLabel).join(' / '))+'</small></td>'+
  '<td data-bp-label="运行">'+E(bpStates[status]||'尚未运行')+
  (runId?'<button class="button small bp-result-link" data-bp="inspect" data-run="'+E(runId)+'">查看运行</button>':'')+
  (pair.counters?'<small class="research-sub">几何候选 '+(pair.counters.geometry_candidates??'未评估')+
   ' / '+(pair.counters.geometry_assessed??'未评估')+'</small>':'')+'</td>'+
  '<td class="bp-reason" data-bp-label="缺项">'+bpPairReason(effective)+
   '<button class="button text small" data-bp="review" data-pair="'+E(pair.pair_id)+'">查看输入</button></td></tr>';
}
function bpEngineLabel(engine){
 return {lightdock_wsl:'LightDock',haddock3_wsl:'HADDOCK3'}[engine]||engine;
}
function bpPaint(){
 const host=$('#batch-platform'),data=bp.data;
 if(!host||!data)return;
 const pairs=data.pairs,settings=bpExecutionSettings();
 const production=new Set(data.batches.filter(b=>b.purpose!=='SMOKE').flatMap(b=>b.job_ids||[]));
 const jobs=data.jobs.filter(job=>production.has(job.job_id));
 const latest=new Map();
 for(const job of jobs)if(!latest.has(job.pair_id))latest.set(job.pair_id,job);
 const active=new Set(jobs.filter(j=>['RUNNING','PENDING','QUEUED'].includes(j.status)).map(j=>j.pair_id));
 const running=new Set(jobs.filter(j=>j.status==='RUNNING').map(j=>j.pair_id));
 const state=pair=>active.has(pair.pair_id)?(running.has(pair.pair_id)?'RUNNING':'PENDING'):
  latest.get(pair.pair_id)?.status||pair.docking_status||'NOT_STARTED';
 bp.eligible=pairs.filter(pair=>bpRunnable(pair,settings,active)).map(pair=>pair.pair_id);
 const eligible=new Set(bp.eligible);
 bp.selected=new Set([...bp.selected].filter(id=>eligible.has(id)));
 const filtered=pairs.filter(pair=>bp.filter==='all'||(bp.filter==='runnable'?eligible.has(pair.pair_id):
  ['COMPLETED','FAILED','RUNNING','PENDING'].includes(bp.filter)?state(pair)===bp.filter:pair.preparation_status===bp.filter));
 bp.page=Math.min(bp.page,Math.max(0,Math.ceil(filtered.length/20)-1));
 const start=bp.page*20,counts=store.data?.counts||{};
 const previous=host.querySelector('.table-wrap[aria-label="候选与靶标组合"]');
 const config=host.querySelector('.bp-config'),oldDetails=config?.querySelector('.batch-advanced');
 const confirm=config?.querySelector('[name="confirm_run"]')?.checked||false;
 const pageKey=bp.filter+':'+bp.page,top=previous?.dataset.pageKey===pageKey?previous.scrollTop:0,left=previous?.scrollLeft||0;
 const statusChoices=[['all','全部'],['runnable','当前设置可运行'],['SCIENTIFIC_REVIEW','科学审查待处理'],['MISSING','待补结构'],
  ['SPECIAL','专门方案'],['NEEDS_SELECTION','选择模型'],['PENDING','排队中'],['RUNNING','正在计算'],['COMPLETED','计算完成'],['FAILED','计算失败']];
 const metrics=[['本批组合',pairs.length],['当前设置可运行',eligible.size],['排队或运行中',pairs.filter(p=>active.has(p.pair_id)).length],
  ['计算完成',pairs.filter(p=>state(p)==='COMPLETED').length],['计算失败',pairs.filter(p=>state(p)==='FAILED').length]];
 const pairing=data.pairing;
 const emptyPairs=!counts.candidates?'请先上传候选序列。':!counts.targets?'请再导入靶点 CSV。':'当前筛选条件下没有组合。';
 const latestRequest=(store.data?.jobs||[]).find(j=>j.action==='standard_batch_run');
 const error=latestRequest?.status==='ERROR'?latestRequest.error:null;
 const readyToSelect=bp.eligible.filter(id=>!latest.get(id)||latest.get(id).status!=='COMPLETED');
 host.innerHTML='<div class="bp-metrics">'+metrics.map(([label,count])=>'<div><span>'+label+'</span><strong>'+count+'</strong></div>').join('')+'</div>'+
  '<section class="panel bp-pairs-panel"><div class="panel-header"><div><h2>核对本批组合</h2>'+
  '<p class="bp-scope-note">'+(pairing?E(pairing.name)+' · 按清单指定 '+pairing.total+' 组'+
   (pairing.unavailable?' · '+pairing.unavailable+' 组需重新匹配':''):'当前为全部交叉组合 · 导入配对 CSV 可指定范围')+'</p></div>'+
  '<div class="header-actions"><button class="button small" data-bp="pairing">'+(pairing?'更换配对清单':'导入配对 CSV')+'</button>'+
  '<button class="button small" data-bp="select-ready" '+(readyToSelect.length?'':'disabled')+'>选中尚未完成的可运行组合</button>'+
  '<button class="button small" data-bp="clear" '+(bp.selected.size?'':'disabled')+'>清空选择</button></div></div>'+
  '<div class="bp-toolbar"><label>状态 <select id="bp-filter">'+bpOptions(statusChoices,bp.filter)+'</select></label>'+
  (typeof predictionButton==='function'?predictionButton('paired'):'')+
   '<span aria-live="polite">显示 '+filtered.length+' 组 · 已选 <b id="bp-selected-count">'+bp.selected.size+'</b> 组</span></div>'+
   (typeof predictionJobPanel==='function'?predictionJobPanel('paired'):'')+
  '<div class="table-wrap" tabindex="0" role="region" aria-label="候选与靶标组合"><table><thead><tr>'+
  '<th>选择</th><th>候选</th><th>受体</th><th>准备状态</th><th>运行状态</th><th>缺项 / 依据</th></tr></thead><tbody>'+
  (filtered.slice(start,start+20).map(pair=>bpRow(pair,latest.get(pair.pair_id),eligible.has(pair.pair_id),state(pair),settings)).join('')||
   '<tr><td colspan="6">'+E(emptyPairs)+'</td></tr>')+'</tbody></table></div>'+
  '<div class="rr-pagination" '+(filtered.length<=20?'hidden':'')+'><button class="button small" data-bp="prev" '+(!bp.page?'disabled':'')+
  '>上一页</button><span>'+(bp.page+1)+' / '+Math.max(1,Math.ceil(filtered.length/20))+'</span>'+
  '<button class="button small" data-bp="next" '+((bp.page+1)*20>=filtered.length?'disabled':'')+'>下一页</button></div>'+
  bpConfiguration()+'</section>'+
  '<section class="panel" id="bp-progress"><div class="panel-header"><h2>批次进度与结果</h2><div class="header-actions">'+
  '<a class="button small" href="'+E(scopeApi('/api/batch-results.csv'))+'">导出 CSV</a>'+
  '<a class="button small" href="'+E(scopeApi('/api/batch-summary'))+'">导出详细 JSON</a></div></div>'+
  (error?'<p class="bp-batch-error" role="status">'+E(error)+'</p>':'')+
  '<div class="bp-batches">'+data.batches.map(batch=>bpBatchCard(batch,data.jobs,pairs)).join('')+
  (!data.batches.length?'<div class="bp-toolbar">尚未创建计算批次</div>':'')+'</div></section>'+
  bpExploratoryRuns(data.exploratory_runs)+bpFindings(data);
 const advanced=host.querySelector('.batch-advanced');
 if(advanced&&oldDetails)advanced.open=oldDetails.open;
 if(confirm)host.querySelector('[name="confirm_run"]').checked=true;
 const table=host.querySelector('.table-wrap[aria-label="候选与靶标组合"]');
 table.dataset.pageKey=pageKey;
 if(previous)table.style.height=previous.style.height;
 table.scrollTop=top;table.scrollLeft=left;
 bpSyncSelection();
}
const bpRender=render;
render=function(){
 bpRender();
 if(store.page==='batchdock')bpLoad();
 else{clearTimeout(bp.timer);bp.epoch++;}
};
document.addEventListener('change',event=>{
 const el=event.target;
 if(el.dataset.bpPair){
  if(el.checked&&bp.eligible.includes(el.dataset.bpPair))bp.selected.add(el.dataset.bpPair);
  else bp.selected.delete(el.dataset.bpPair);
  bpSyncSelection();
 }else if(el.id==='bp-filter'){
  bp.filter=el.value;bp.page=0;saveBatchView();bpPaint();$('#bp-filter')?.focus();
 }else if(el.form?.id==='bp-start-form'&&el.name!=='confirm_run'){
  bp.settings[el.name]=el.value;
  if(['engine_id','search_scope'].includes(el.name)){
   bpPaint();$('#bp-start-form')?.elements[el.name]?.focus();
  }
 }else if(el.id==='bp-pairing-file'){
  bpPairingPreviews.delete(el.form);
  $('#bp-pairing-save').disabled=true;
  $('#bp-pairing-feedback').textContent='';
 }
});
document.addEventListener('click',async event=>{
 const el=event.target.closest('[data-bp]');
 if(!el||el.disabled)return;
 const op=el.dataset.bp;
 try{
  if(op==='inspect'){
   rr.pending={study:store.studyId,run:el.dataset.run};
   location.hash=studyRoute(store.studyId,'results').replace(/^#/,'');return;
  }
  if(op==='pairing')bpPairingDialog();
  if(op==='pairing-preview'||op==='pairing-clear')await bpPairingAction(op.split('-')[1],el);
  if(op==='review')bpReviewDialog(el.dataset.pair);
  if(op==='review-fields')bpReviewDialog(el.dataset.pair,el.dataset.review,el.dataset.role);
  if(op==='structures')bpStructureDialog(el.dataset.role);
  if(op==='mature-qc'){
   el.disabled=true;
   if(!await submit('ppi_input_mature_qc',{input_id:el.dataset.input}))el.disabled=false;
  }
  if(op==='refresh')await bpLoad();
  if(op==='select-ready'){
   const complete=new Set(bp.data.pairs.filter(pair=>pair.docking_status==='COMPLETED').map(pair=>pair.pair_id));
   bp.selected=new Set(bp.eligible.filter(id=>!complete.has(id)));bpSyncSelection();
  }
  if(op==='clear'){bp.selected.clear();bpSyncSelection();}
  if(op==='prev'){bp.page--;bpPaint();}
  if(op==='next'){bp.page++;bpPaint();}
  if(op==='cancel'){
   if(!window.confirm('取消此批次尚未完成的计算？'))return;
   await api('/api/batch-cancel',{method:'POST',body:JSON.stringify({batch_id:el.dataset.batch})});
   await bpLoad();
  }
  if(['resume','retry'].includes(op)){
   el.disabled=true;
   try{if(await submit('standard_batch_run',{operation:op,batch_id:el.dataset.batch,confirm_run:true}))await bpLoad();}
   finally{el.disabled=false;}
  }
 }catch(error){toast(error.message,'error');}
});
document.addEventListener('submit',async event=>{
 const form=event.target;
 if(form.id==='bp-pairing-form'){
  event.preventDefault();
  await bpPairingAction('save',$('#bp-pairing-save'));return;
 }
 if(form.id==='bp-review-form'){
  event.preventDefault();
  await bpSaveReview(form);return;
 }
 if(form.id==='bp-model-form'){
  event.preventDefault();
  await bpSaveModels(form);return;
 }
 if(form.id!=='bp-start-form')return;
 event.preventDefault();
 const v=Object.fromEntries(new FormData(form));
 const selected=bp.eligible.filter(id=>bp.selected.has(id));
 if(!selected.length||!v.confirm_run||bp.starting)return;
 const params=v.engine_id==='lightdock_wsl'?
  {steps:Number(v.steps),swarm_count:Number(v.swarm_count),search_scope:v.search_scope,replicates:Number(v.replicates),
   seed:Number(v.seed),starting_points_seed:Number(v.seed),sampling_design:'INDEPENDENT_STARTS'}:
  {sampling:200,select:20,ncores:Math.min(4,Number(v.cpu_limit)),seed:Number(v.seed),replicates:Number(v.replicates)};
 const study=store.studyId;
 bp.starting=true;bpSyncSelection();
 try{
  const ok=await submit('standard_batch_run',{operation:'start',confirm_run:true,pair_ids:selected,engine_id:v.engine_id,
   parameters:params,resources:{workers:1,cpu_limit:Number(v.cpu_limit),memory_gb:Number(v.memory_gb),threads_per_task:1,per_task_memory_gb:4}});
  if(ok&&store.studyId===study){
   bp.selected.clear();
   if(form.isConnected)form.elements.confirm_run.checked=false;
   await bpLoad();
   $('#bp-progress')?.scrollIntoView({block:'nearest'});
  }
 }finally{
  if(store.studyId===study){bp.starting=false;bpSyncSelection();}
 }
});

// The global scientific campaign is a separate, explicitly labelled projection.
// It reads the same exported native state as CLI; study registrations stay below.
function bpSyncSelection(){
 for(const box of $$('[data-bp-pair]'))box.checked=bp.selected.has(box.dataset.bpPair);
 const count=$('#bp-selected-count'),clear=$('[data-bp="clear"]'),run=$('#bp-run-button'),note=$('#bp-run-note');
 if(count)count.textContent=bp.selected.size;
 if(clear)clear.disabled=bp.selected.size===0;
 if(run){
  run.disabled=!bp.selected.size||bp.starting;
  run.textContent=bp.starting?'正在提交…':bp.selected.size?'启动 '+bp.selected.size+' 组':'启动所选组合';
 }
 const engineId=bpExecutionSettings().engine_id,engine=store.data?.ppi_engines?.[engineId];
 if(note)note.textContent=engine?.available===false?bpEngineLabel(engineId)+' 环境未通过验收 · '+(engine.message||'请检查本机引擎'):
  bp.eligible.length?bp.eligible.length+' 组可运行 · '+bp.selected.size+' 组已选':'当前设置下没有可运行组合，请查看上表的缺项。';
}

function bpReviewDialog(id,operation,role){
 const pair=bp.data?.pairs.find(row=>row.pair_id===id);
 if(!pair)return;
 const title=pair.candidate_name+' × '+pair.target_name;
 const reviewButton=(label,kind,side='')=>`<button type="button" class="button small" data-bp="review-fields" data-pair="${E(id)}" data-review="${kind}" data-role="${side}">${label}</button>`;
 if(!operation){
  const roleCards=[['candidate','候选'],['receptor','受体']].map(([side,label])=>{
   const input=pair[side+'_input_id'];
   return `<div class="bp-review-role"><h3>${label}</h3><div class="header-actions">${input?
    reviewButton('核对身份','identity',side)+reviewButton('审查结构','structure',side):
    `<button type="button" class="button small" data-bp="structures" data-role="${side}">上传 ${label} PDB</button>`}
    ${side==='receptor'?`<button class="button text small" data-action="edit-target" data-id="${E(pair.target_id)}">编辑靶点资料</button>`:''}</div></div>`;
  }).join('');
  const choices=[['candidate','候选'],['receptor','受体']].filter(([side])=>pair[side+'_models']?.length);
  const models=choices.length?`<form id="bp-model-form" class="bp-review-role" data-pair="${E(id)}">
   <h3>选择此配对使用的模型</h3>${choices.map(([side,label])=>selectField(label+'模型',side,
    [['','请选择'],...pair[side+'_models'].map(model=>[model.input_id,model.name+' · '+model.input_id])],pair[side+'_input_id']||'')).join('')}
   <button type="submit" class="button primary">保存模型选择</button>
   <p class="bp-batch-error" role="status" hidden></p></form>`:'';
  const canReviewPair=pair.candidate_input_id&&pair.receptor_input_id;
  modal('输入与模型',E(title),`<div class="modal-body bp-review-home"><div class="bp-review-status">${bpPairReason(pair)}</div>${models}
   <details><summary>补充结构与来源记录</summary>${roleCards}
   <div class="bp-review-role"><h3>配对与计算方法</h3>${canReviewPair?reviewButton('登记配对依据','hypothesis'):'<p>先为双方登记结构。</p>'}</div></details></div>`,'',true);
  return;
 }
 const input=pair[role+'_input_id']||'';
 const classified=operation==='identity';
 const structure=operation==='structure';
 if((classified||structure)&&!input)return;
 const side=role==='candidate'?'候选':'受体';
 const select=(label,name,items,value='')=>selectField(label,name,items,value);
 const required=(label,name,value='',type='text',help='')=>field(label,name,value,type,help,true);
 const filenames='.txt,.md,.csv,.tsv,.json,.pdf,.docx,.pdb,.cif,.faa,.fasta';
 let fields='';
 if(classified){
  const types=role==='candidate'?[['CANDIDATE_AMP','候选抗菌肽'],['KNOWN_PROTEIN','已知蛋白'],['CONFIRMED_AMP','实验确认的抗菌肽'],['UNRESOLVED','尚未核实']]:
   [['KNOWN_PROTEIN','已核实的受体蛋白'],['UNRESOLVED','尚未核实']];
  fields=select('身份类别','classification',types,types[0][0])+
   required('来源编号','reference_accession','','text','填写可追溯的数据库、样本或原始条目编号。')+
   required('参考名称','reference_name',role==='candidate'?pair.candidate_name:pair.target_name)+
    field('物种（选填）','organism',role==='receptor'?(pair.organism||''):'')+
    (role==='receptor'?field('菌株（选填）','strain',pair.strain||''):'')+
   select('来源范围','source_scope',[['USER_SAMPLE','样本记录'],['REFERENCE_ONLY','参考条目'],['UNKNOWN','未知']],'USER_SAMPLE')+
   required('来源记录中的完整序列','reference_sequence','','textarea','将参考记录的氨基酸序列粘贴到此处。')+
   (role==='candidate'?field('活性实验方法','activity_experiment','','text','仅在填报实验确认时必填。'):'');
 }
 if(structure){
  const qc=(store.data?.jobs||[]).find(job=>job.action==='ppi_input_mature_qc'&&job.result?.input_id===input);
  fields=`<div class="header-actions"><button type="button" class="button small" data-bp="mature-qc" data-input="${E(input)}">运行单体 MolProbity 质控</button>
   <button type="button" class="button small" data-action="ppi-profile" data-id="${E(input)}">查看结构或导入 PAE</button></div>`+
   (qc?`<p class="quiet">最近质控 · ${E(qc.result.status)}${qc.result.warning?' · '+E(qc.result.warning):''}</p>`:'')+
   select('审查结论','decision',[['HOLD','待复核'],['ADMITTED','可用于探索性对接']],'HOLD')+
   select('分子形式','molecular_form',[['UNKNOWN','尚未核实'],['FULL_LENGTH_PROTEIN','完整蛋白'],['STRUCTURED_PEPTIDE','有折叠依据的肽'],['FLEXIBLE_PEPTIDE','柔性肽']],'UNKNOWN')+
   select('模型来源','model_source_type',[['UNKNOWN','尚未核实'],['EXPERIMENTAL','实验结构'],['ALPHAFOLD_MONOMER','AlphaFold 单体预测'],['OTHER_PREDICTED','其他预测模型']],'UNKNOWN')+
   required('模型状态','state','','text','填写构建体、复合状态或作为单体分析的具体状态。')+
   required('模型质量与置信度依据','confidence_assessment','','textarea')+
   field('未解决的问题（每行一项）','unresolved_issues','','textarea')+
   '<div class="field"><label for="bp-qc-file">已有单体质控 JSON（可选）</label><input id="bp-qc-file" name="qc_file" type="file" accept=".json">'+
    '<small>准备开算时，如未上传则查找此结构版本在本任务中完成的质控报告。</small></div>'+
   '<details class="target-advanced"><summary>预测模型的结构域和低置信区域依据</summary>'+
   field('结构域相对取向依据','domain_orientation_assessment','','textarea','AlphaFold 单体预测须填写，且应先导入同版本 PAE。')+
   select('处理方式','resolution_strategy',[['','不适用'],['ENSEMBLE_WITH_EVIDENCE','有证据支持的构象集合'],['EXPERIMENTAL_CONSTRAINTS','实验约束']])+
   field('低置信残基（每行一项）','resolution_residues','','textarea','填写结构检查报告中的完整残基标识。相应证据附在下方。')+'</details>';
 }
 if(operation==='hypothesis'){
  fields=select('审查结论','decision',[['HOLD','待复核'],['ADMITTED','可用于探索性对接']],'HOLD')+
   select('探索目的','scope',[['EXPLORATORY_REFERENCE_PPI','探索参考 PPI'],['AMP_ACTIVITY_EXPLORATION','探索候选肽与目标的可能相互作用']],'EXPLORATORY_REFERENCE_PPI')+
   select('对接引擎','engine',[['lightdock_wsl','LightDock'],['haddock3_wsl','HADDOCK3']],bpExecutionSettings().engine_id)+
   required('本配对的依据','statement','','textarea')+required('候选模型状态','candidate_state')+
   required('受体模型状态','receptor_state','','text','双方的模型状态应与对应结构审查一致。')+
   required('方法及搜索范围依据','method_justification','','textarea')+
   '<fieldset class="bp-scope-field"><legend>已核实的搜索范围</legend><label class="checkbox-label"><input type="checkbox" name="allowed_search_scopes" value="LOCAL" checked>局部区域</label>'+
   '<label class="checkbox-label"><input type="checkbox" name="allowed_search_scopes" value="ALL_SURFACE">全部自动表面中心（LightDock）</label></fieldset>';
 }
 modal(classified?side+'身份审查':structure?side+'结构审查':'配对与方法审查',E(title),
  `<form id="bp-review-form" class="modal-body" data-operation="${operation}" data-pair="${E(id)}" data-role="${role||''}">${fields}
    ${select('附件类别','evidence_kind',[['SOURCE','来源记录'],['DATABASE','数据库条目'],['EXPERIMENT','实验记录'],['STRUCTURE_REVIEW','结构审查记录']],'SOURCE')}
    <div class="field"><label for="bp-evidence-file">依据文件 *</label><input id="bp-evidence-file" name="evidence_file" type="file" accept="${filenames}" required></div>
    ${required('审查记录人','reviewer')}${required('本次审查依据','reason','','textarea')}
    <p class="bp-batch-error" id="bp-review-error" role="status" hidden></p></form>`,
  `<div class="modal-footer"><button type="button" class="button" data-bp="review" data-pair="${E(id)}">返回配对</button>
   <button id="bp-review-save" type="submit" class="button primary" form="bp-review-form">保存审查</button></div>`,true);
}

async function bpSaveModels(form){
 const selections=Object.fromEntries(new FormData(form));
 const button=form.querySelector('button[type="submit"]'),error=form.querySelector('[role="status"]'),study=store.studyId;
 const current=()=>form.isConnected&&store.studyId===study;
 button.disabled=true;error.hidden=true;
 try{
  if(Object.values(selections).some(value=>!value))throw Error('请为列出的对象选择模型');
  await api('/api/batch-pairing',{method:'POST',body:JSON.stringify({operation:'choose_models',pair_id:form.dataset.pair,selections})});
  if(!current())return;
  await bpLoad();
  if(current()){toast('配对模型已保存');bpReviewDialog(form.dataset.pair);}
 }catch(failure){if(current()){error.hidden=false;error.textContent=failure.message;}}
 finally{if(current())button.disabled=false;}
}

async function bpEvidenceFile(file){
 if(!file?.size)return null;
 if(file.size>8*1024*1024)throw Error('每份证据文件最大为 8 MiB');
 const data=new Uint8Array(await file.arrayBuffer());
 let binary='';
 for(let index=0;index<data.length;index+=8192)binary+=String.fromCharCode(...data.subarray(index,index+8192));
 return {name:file.name,content_base64:btoa(binary)};
}
async function bpSaveReview(form){
 const pair=bp.data?.pairs.find(row=>row.pair_id===form.dataset.pair);
 if(!pair)return;
 const operation=form.dataset.operation,role=form.dataset.role,study=store.studyId;
 const values=new FormData(form),get=key=>String(values.get(key)||'').trim();
 const fields=operation==='identity'?['classification','reference_accession','reference_name','reference_sequence','organism','strain','source_scope','activity_experiment']:
  operation==='structure'?['decision','molecular_form','model_source_type','state','confidence_assessment','domain_orientation_assessment']:
   ['decision','scope','statement','candidate_state','receptor_state','method_justification'];
 const data=Object.fromEntries(fields.map(name=>[name,get(name)]));
 const lines=key=>get(key).split(/\r?\n/).map(line=>line.trim()).filter(Boolean);
 const error=$('#bp-review-error'),button=$('#bp-review-save');
 const current=()=>form.isConnected&&study===store.studyId;
 button.disabled=true;error.hidden=true;
 try{
  if(operation==='identity')data.reference_sequence=data.reference_sequence.replace(/\s/g,'').toUpperCase();
  if(operation==='structure'){
   data.unresolved_issues=lines('unresolved_issues');
   if(get('resolution_strategy'))data.uncertainty_resolution={strategy:get('resolution_strategy'),residues:lines('resolution_residues')};
  }
  if(operation==='hypothesis'){
   data.allowed_search_scopes=values.getAll('allowed_search_scopes');
   if(get('engine')==='haddock3_wsl'&&data.allowed_search_scopes.includes('ALL_SURFACE'))throw Error('HADDOCK3 请选择局部区域');
  }
  const [evidence_file,qc_file]=await Promise.all([bpEvidenceFile(values.get('evidence_file')),bpEvidenceFile(values.get('qc_file'))]);
  if(!current())return;
  await api('/api/batch-review',{method:'POST',body:JSON.stringify({operation,role,input_id:pair[role+'_input_id'],
   candidate_input_id:pair.candidate_input_id,receptor_input_id:pair.receptor_input_id,engine:get('engine'),
   data,reviewer:get('reviewer'),reason:get('reason'),evidence_kind:get('evidence_kind'),evidence_file,qc_file})});
  if(!current())return;
  toast('审查记录已保存');
  await bpLoad();
  if(current())bpReviewDialog(pair.pair_id);
 }catch(failure){if(current()){error.hidden=false;error.textContent=failure.message;}}
 finally{if(current())button.disabled=false;}
}

document.addEventListener('click',e=>{
 const button=e.target.closest('[data-bp-view]');
 if(!button||button.dataset.bpView===bp.view)return;
 bp.view=button.dataset.bpView;
 saveBatchView();
 bpLoad();
});
function bpSearchSummary(pair){
 const preview=pair.site_preview;
 const latest=pair.runs.find(r=>r.execution_status==='RUNNING')||pair.runs.at(-1);
 const planned=pair.jobs.find(job=>job.search_scope==='SITE_GUIDED');
 const scope=latest?.search_scope==='SITE_GUIDED'||planned||preview?.status==='SITE_PREFLIGHT_OK'?'位点引导':'全表面';
 const fallback=latest||pair.jobs.length?scope:'待确定';
 let screening='';
 if(pair.screening){
  const state=pair.screening.followup[0]?.status;
  const followup=state==='DEFERRED_AFTER_SCREEN'?'未达到续跑门槛':state==='SCREEN_REVIEW'?'等待质控复核':'达标后补重复';
  screening='<small class="research-sub">'+E(scope+'初筛 · 种子 '+pair.screening.seed+' · '+followup)+'</small>';
 }
 if(preview?.status==='SITE_REVIEW'){
  const source=preview.site?.source?.pdb||'位点';
  const reason=preview.reason==='Binding site produced no usable local subset'?'预检未找到可用的局部采样中心。':preview.reason;
  return '<small class="research-sub">'+E(source)+' · 位点待复核</small>'+
    '<details><summary>位点与采样范围</summary><p>'+E(reason||'需检查位点证据和结构版本。')+'</p></details>';
 }
 const site=latest?.site||planned?.site||preview?.site;
 if(!site)return screening||'<small class="research-sub">'+E(fallback)+'</small>';
 const counts=preview?.seeds?.map(s=>s.seed+'：'+s.selected_swarms.length+' / '+s.generated).join('，');
 return screening+'<small class="research-sub">'+E(scope+' · '+(site.source.pdb||site.site_id)+' · '+site.radius_A+' Å')+'</small>'+
   '<details><summary>位点与采样范围</summary><p>'+E(site.binding_object)+'<br>'+
   E(site.residues.map(r=>r.chain+':'+r.name+r.number).join('、'))+(counts?'<br>'+E(counts):'')+'</p></details>';
}
function bpRunDetails(run){
 const end=run.completed_epoch||(run.execution_status==='RUNNING'?Date.now()/1000:run.last_update_epoch);
 return {run_id:run.run_id,seed:run.seed,status:run.execution_status,search_scope:run.search_scope,
   site_source:run.site?.source?.pdb,completed_centers:run.completed_swarms,
   planned_centers:run.planned_swarms??run.generated_swarms,generated_surface_centers:run.generated_swarms,
   region_complete:run.region_complete??run.all_surface_complete,full_surface_complete:run.all_surface_complete,
   elapsed_minutes:end&&run.started_epoch?Math.round((end-run.started_epoch)/60):undefined,
   sampled_peak_RSS_MiB:run.native_group_peak_sampled_rss_bytes?Math.round(run.native_group_peak_sampled_rss_bytes/1048576):undefined,
   input_sha256:run.input_sha256};
}
function bpCampaignHTML(c){
 if(!c?.campaign_id)return '<p>暂无项目汇总。</p>';
 const s=c.summary,counts=s.execution_counts||{},labels={PREPARED:'已准备',BLOCKED:'有待解决项',PROCESSING:'准备中',REVIEW:'待审查',ADMITTED_EXPLORATORY:'受限探索已准入',NOT_EXECUTED:'未执行',QUEUED:'排队',RUNNING:'运行中',COMPLETED:'计算完成',INTERRUPTED:'中断待核查',FAILED:'失败',UNKNOWN_REQUIRES_REFRESH:'待刷新核实',COMPUTED_NO_ELIGIBLE_POSES:'计算完成，未获合格构象',NOT_CLOSED:'未结案'};
 const label=x=>({SITE_REVIEW:'位点待复核',SCREEN_REVIEW:'初筛待复核',SCREENED:'初筛完成'})[x]||labels[x]||x;
 return '<section class="panel" id="research-campaign"><div class="panel-header"><h2>全项目 · '+s.candidate_count+'条候选 × '+s.target_count+'类靶标</h2><div><button class="button small" data-campaign-action="standard_preparation">运行统一检查</button><button class="button small" data-campaign-action="campaign_prepare">推进可执行准备项</button></div></div>'+
 '<p class="bp-snapshot">'+(c.observation_fresh?'后台状态已核实':'历史快照 · 当前运行状态待核实')+'</p>'+
 '<div class="bp-metrics">'+[['主组合',s.total_pairs],['运行中',c.observation_fresh?(counts.RUNNING||0):'待核实'],['排队',c.observation_fresh?(counts.QUEUED||0):'待核实'],['三独立运行完成',counts.COMPLETED||0],['未执行',counts.NOT_EXECUTED||0],['科研结案',s.closed_pairs],['原生评分',s.score_count],['原始构象',s.pose_count]].map(([k,v])=>'<div><span>'+E(k)+'</span><strong>'+v+'</strong></div>').join('')+'</div>'+
 bpCampaignFilters(c.pairs)+'<div class="table-wrap campaign-table" tabindex="0" role="region" aria-label="全项目组合"><table><thead><tr><th>完整候选</th><th>靶标</th><th>准备 / 准入</th><th>实际计算</th><th>独立运行</th><th>构象质量 / 下一步</th></tr></thead><tbody>'+c.pairs.map(p=>'<tr data-candidate="'+E(p.candidate_id)+'" data-target="'+E(p.target_id)+'"><td>'+E(p.candidate_id)+'<small class="research-sub">'+E(p.candidate_length)+' aa · AMP未证实</small></td><td>'+E(p.target_id)+'</td><td>'+E(label(p.preparation_status))+'<small class="research-sub">'+E(label(p.admission_status))+'</small></td><td>'+E(label(p.execution_status))+bpSearchSummary(p)+'</td><td>'+p.completed_independent_seeds.length+' / '+p.required_independent_seeds.length+(p.runs.length?'<details><summary>运行与输入版本</summary><pre>'+E(JSON.stringify(p.runs.map(bpRunDetails),null,2))+'</pre></details>':'')+'</td><td>REJECT '+(p.quality_counts.REJECT||0)+' · REVIEW '+(p.quality_counts.REVIEW||0)+' · 可进一步验证 '+(p.quality_counts.ELIGIBLE_FOR_FURTHER_VALIDATION||0)+'<small class="research-sub">'+E(label(p.closeout_status))+'</small>'+(p.blockers.length?'<details><summary>具体处理任务 '+p.blockers.length+'</summary>'+p.blockers.map(t=>'<p><strong>'+E(t.task_id)+'</strong> · '+E(label(t.status))+'<br>'+E(t.next_action||'')+'</p>').join('')+'</details>':'')+'</td></tr>').join('')+'</tbody></table></div>'+
 '<details class="bp-preparation"><summary>共享准备任务与实际处理记录（'+c.preparation_tasks.length+'项）</summary><div class="table-wrap"><table><thead><tr><th>任务</th><th>状态</th><th>实际处理 / 下一步</th></tr></thead><tbody>'+c.preparation_tasks.map(t=>'<tr><td>'+E(t.task_id)+'</td><td>'+E(label(t.status))+'</td><td>'+E(t.record?.next_action||t.next_action||'')+'</td></tr>').join('')+'</tbody></table></div></details><p><a class="button small" href="/api/research-campaign-summary">下载全量运行与准备汇总</a></p></section>';
}
function bpCampaignFilters(pairs){
 function field(key,label,value){
  const values=[...new Set(pairs.map(p=>p[key]))];
  return '<label>'+label+' <select data-campaign-filter="'+key+'"><option value="">全部</option>'+
   values.map(v=>'<option value="'+E(v)+'" '+(v===value?'selected':'')+'>'+E(v)+'</option>').join('')+'</select></label>';
 }
 return '<div class="bp-toolbar">'+field('candidate_id','候选',bp.candidate)+field('target_id','靶标',bp.target)+'<span id="bp-campaign-count" role="status"></span></div>';
}
function bpFilterCampaign(){
 let count=0;
 for(const row of $$('.campaign-table tbody tr')){
  row.hidden=Boolean((bp.candidate&&row.dataset.candidate!==bp.candidate)||(bp.target&&row.dataset.target!==bp.target));
  if(!row.hidden)count++;
 }
 $('.campaign-table').classList.toggle('short-table', count<6);
 $('#bp-campaign-count').textContent=count+' 个组合';
}
function bpPaintCampaign(host,data){
 const pairs=data.pairs||[];
 if(bp.candidate&&!pairs.some(pair=>pair.candidate_id===bp.candidate))bp.candidate='';
 if(bp.target&&!pairs.some(pair=>pair.target_id===bp.target))bp.target='';
 const previous=host.querySelector('.campaign-table');
 const top=previous?.scrollTop,height=previous?.style.height,left=previous?.scrollLeft;
 host.innerHTML=bpCampaignHTML(data);
 const table=host.querySelector('.campaign-table');
 if(table){
  bpFilterCampaign();
  if(height)table.style.height=height;
  table.scrollTop=top||0;table.scrollLeft=left||0;
 }
}
document.addEventListener('change',e=>{
 const key=e.target.dataset.campaignFilter;
 if(!key)return;
 if(key==='candidate_id')bp.candidate=e.target.value;
 else bp.target=e.target.value;
 saveBatchView();
 bpFilterCampaign();
 $('.campaign-table').scrollTop=0;
});
document.addEventListener('click',async e=>{const el=e.target.closest('[data-campaign-action]');if(!el)return;el.disabled=true;try{await submit(el.dataset.campaignAction,{});await bpLoad();}catch(err){toast(err.message,'error');}finally{el.disabled=false;}});
