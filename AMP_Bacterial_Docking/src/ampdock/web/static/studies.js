'use strict';
pages.home='新建对接';pages.history='历史记录';
store.studyId=null;store.study=null;store.history=[];store.historySearch='';store.historyDeleted=false;store.routeEpoch=0;
store.draftConflict=false;store.draftData={};store.draftRevision=0;store.draftDirty=false;store.draftSaving=null;store.saveError='';
const studyStatuses={DRAFT:'数据已保存 · 草稿',NEEDS_PREPARATION:'结构待准备',RUNNING:'正在计算',PROCESSING:'正在保存与处理数据',COMPLETED:'计算完成',ERROR:'需要检查',DELETED:'已删除 · 可恢复'};
const taskPages=['batchdock','research','prepare','workspace','docking','results','overview','sequences','targets','structures','plans','engines','reports'];
const taskShortcuts={results:'对接结果',research:'深度分析',batchdock:'批量一对一对接'};
const lastStudyKey='ampdock.last-study';
function studyRoute(id,page='prepare'){return '#task/'+encodeURIComponent(id)+'/'+(page==='research'?'tools':page);}
function readStudyView(key,id=store.studyId){
  if(!id)return null;
  try{return JSON.parse(localStorage.getItem('ampdock.view.'+id+'.'+key));}catch{return null;}
}
function writeStudyView(key,value,id=store.studyId){
  if(!id)return;
  try{localStorage.setItem('ampdock.view.'+id+'.'+key,JSON.stringify(value));}catch{}
}
function rememberStudy(id,page){
  store.lastStudyId=id;
  try{localStorage.setItem(lastStudyKey,id);}catch{}
  writeStudyView('page',page,id);
}
function preferredStudy(rows){
  let id=store.lastStudyId;
  try{id=localStorage.getItem(lastStudyKey)||id;}catch{}
  const available=rows.filter(row=>!row.deleted_at);
  return (available.find(row=>row.study_id===id)||available[0])?.study_id;
}
function scopeApi(url){
  const path=url.split('?')[0];
  if(store.studyId&&['/api/state','/api/jobs','/api/actions','/api/cancel','/api/draft','/api/study-rename','/api/download','/api/source-download','/api/structure-preview','/api/ppi-preview','/api/ppi-analysis','/api/ppi-model','/api/ppi-source','/api/ppi-profiles','/api/ppi-evidence','/api/scientific-tools','/api/ppi-benchmarks'].includes(path)&&!/[?&]study=/.test(url))return url+(url.includes('?')?'&':'?')+'study='+encodeURIComponent(store.studyId);
  return url;
}
function scopeLinks(root=document){if(!store.studyId)return;for(const link of $$('a[href^="#"]',root)){const page=link.getAttribute('href').slice(1);if(taskPages.includes(page))link.href=studyRoute(store.studyId,page);}for(const link of $$('a[href^="/api/"]',root))link.href=scopeApi(link.getAttribute('href'));}
function home(){return header('开始一次新的对接研究','输入候选序列和靶点，准备结构后开始对接。','','NEW RESEARCH')+
  '<section class="panel new-study-hero"><span class="new-study-mark">'+icon('sequence')+'</span><h2>完整单链蛋白模型的探索性对接</h2><p>使用完整候选与靶点模型开展 LightDock 或 HADDOCK3 探索性对接，分别查看评分与质量证据。</p><div class="guide-buttons"><button class="button primary" data-action="study-create">'+icon('plus')+'新建对接任务</button><a class="button" href="#history">'+icon('clock')+'查看历史记录</a></div></section>'+
  '<div class="start-flow"><div><b>01</b><strong>输入数据</strong><p>导入候选序列，选择细菌与靶点</p></div><div><b>02</b><strong>准备与计算</strong><p>补齐双方结构，检查条件后主动运行</p></div><div><b>03</b><strong>保存与查看</strong><p>草稿、结果和日志保留在同一任务中</p></div></div>';
}
function hasStudyResults(row){return row.completed_runs>0||row.completed_analyses>0;}
function studyDisplayStatus(row){
 if(row.completed_analyses>0&&['DRAFT','NEEDS_PREPARATION'].includes(row.status))return '已有分析结果';
 return studyStatuses[row.status]||row.status;
}
function studyEvidence(row){
 const labels=[];
 if(row.completed_runs)labels.push(row.completed_runs+' 次队列计算');
 if(row.completed_analyses)labels.push(row.completed_analyses+' 份分析报告');
 return labels.join(' · ')||'暂无已完成结果';
}
function historyItems(){
  const query=store.historySearch.trim().toLowerCase(),rows=store.history.filter(r=>(r.name+' '+r.study_id).toLowerCase().includes(query));
  if(!rows.length)return empty(query?'没有匹配的任务':store.historyDeleted?'没有已删除记录':'还没有研究任务',query?'可以换一个任务名称搜索。':store.historyDeleted?'删除的任务会暂存在这里，需要时可以恢复。':'新建任务后，输入与进度会自动保存到这里。','clock');
  return rows.map(r=>{
    const deleted=!!r.deleted_at,busy=['RUNNING','PROCESSING'].includes(r.status);
    const controls=deleted?'<button class="button primary" data-action="study-restore" data-id="'+E(r.study_id)+'">恢复任务</button>':
      '<a class="button primary" href="'+studyRoute(r.study_id,taskPages.includes(r.resume_page)?r.resume_page:'prepare')+'">继续编辑</a><a class="button" href="'+studyRoute(r.study_id,'results')+'">查看结果</a><button class="button text" data-action="study-rename" data-id="'+E(r.study_id)+'">重命名</button><button class="button text danger" data-action="study-delete" data-id="'+E(r.study_id)+'" '+(busy?'disabled title="请等待处理完成或停止计算后再删除"':'')+'>删除</button>';
    return '<article class="history-card"><div class="history-card-title"><div><h2>'+E(r.name)+'</h2><p>创建 '+E(dateTime(r.created_at))+' · '+(deleted?'删除 '+E(dateTime(r.deleted_at)):'更新 '+E(dateTime(r.updated_at)))+'</p></div>'+pill(studyDisplayStatus(r),r.status==='ERROR'?'orange':hasStudyResults(r)?'green':'')+'</div><div class="history-counts"><span>候选序列 <strong>'+r.candidate_count+'</strong> 条</span><span>目标靶点 <strong>'+r.target_count+'</strong> 个</span><span>'+E(studyEvidence(r))+'</span></div><div class="header-actions">'+controls+'</div>'+'</article>';
  }).join('');
}
function history(){return header('历史记录','每条记录是一项独立研究。删除后移入已删除记录，可随时恢复。','<a class="button primary" href="#new">新建对接</a>','RESEARCH HISTORY')+'<div class="history-tabs" role="group" aria-label="历史记录分类"><button class="button" data-action="study-history-view" data-deleted="0" aria-pressed="'+!store.historyDeleted+'">历史任务</button><button class="button" data-action="study-history-view" data-deleted="1" aria-pressed="'+!!store.historyDeleted+'">已删除记录</button></div><section class="panel history-panel"><div class="toolbar"><label class="search-field">'+icon('search')+'<input id="history-search" type="search" placeholder="搜索任务名称" aria-label="搜索任务名称" value="'+E(store.historySearch)+'"></label><span class="quiet">'+store.history.length+' 条'+(store.historyDeleted?'已删除记录':'任务')+'</span></div><div id="history-items">'+historyItems()+'</div></section>';}
function studySwitcher(){
  const name=E(store.study.name);
  return '<details class="study-switcher" id="study-switcher">'+
    '<summary class="current-study" aria-label="切换任务，当前任务为 '+name+'"><span>'+name+'</span></summary>'+
    '<div class="study-switcher-menu" aria-live="polite"></div></details>';
}
async function loadStudySwitcher(menu){
  const current=store.studyId,page=store.page;
  const list=menu.querySelector('.study-switcher-menu');
  list.textContent='正在读取任务…';
  try{
    const {studies}=await api('/api/studies');
    if(!menu.isConnected||!menu.open)return;
    const links=studies.filter(row=>!row.deleted_at).map(row=>{
      const selected=row.study_id===current;
      return '<a href="'+studyRoute(row.study_id,page)+'"'+(selected?' aria-current="true"':'')+'>'+E(row.name)+'</a>';
    });
    list.innerHTML=links.join('');
  }catch(error){
    if(menu.isConnected&&menu.open)list.textContent='任务列表读取失败，可重新展开。';
  }
}
function saveMessage(){return store.saveError?store.saveError:store.draftDirty?'正在保存…':'已保存';}
function updateSaveMessage(){const el=$('#study-save-status');if(el){el.textContent=saveMessage();el.classList.toggle('save-error',!!store.saveError);}const action=$('#draft-conflict-action');if(action)action.hidden=!store.draftConflict;}
function render(){
  if(store.page!=='archive'&&$('#archive-host'))$('#archive-host').controller?.dispose();
  const active=!!store.studyId&&!!store.data;$('#advanced-nav').hidden=!active;$('#study-context').hidden=!active;
  document.body.classList.toggle('study-active',active);document.body.dataset.taskPage=active?store.page:'';
  $('#demo-banner').hidden=!active||!store.data.project.synthetic;
  const shortcutStudy=active?store.studyId:preferredStudy(store.history);
  for(const link of $$('.primary-nav a')){
    const page=link.dataset.page;
    const current=page===store.page;
    link.classList.toggle('active',current);
    if(current)link.setAttribute('aria-current','page');else link.removeAttribute('aria-current');
    if(link.hasAttribute('data-task-shortcut')){
      link.href=shortcutStudy&&(active||page!=='batchdock')?studyRoute(shortcutStudy,page):'#'+page;
    }
  }
  if(active){renderTask();if(['prepare','workspace'].includes(store.page)&&store.data.candidates.length)$('#main').insertAdjacentHTML('beforeend','<details class="panel task-sources"><summary>本次任务的输入原件</summary><div class="header-actions">'+taskSources()+'</div></details>');$('#study-context').innerHTML=studySwitcher()+'<nav aria-label="当前任务步骤">'+[['prepare','输入数据'],['workspace','结构准备'],['batchdock','批量计算'],['results','结果与分析']].map(([p,label])=>'<a href="'+studyRoute(store.studyId,p)+'" '+((p===store.page||p==='workspace'&&store.page==='docking'||p==='results'&&store.page==='research')?'aria-current="step"':'')+'>'+label+'</a>').join('')+'</nav><div id="study-save-status" class="study-save-status" role="status">'+E(saveMessage())+'</div><button id="draft-conflict-action" class="button small" data-action="draft-conflict" '+(store.draftConflict?'':'hidden')+'>核对草稿冲突</button>';scopeLinks();for(const form of $$('#main form'))hydrateForm(form);return;}
  $('#breadcrumb').textContent=taskShortcuts[store.page]||pages[store.page]||pages.home;
  if(store.page==='archive'){renderArchive();return;}
  $('#job-bar').hidden=true;
  if(store.page==='batchdock'){$('#main').innerHTML=batchIntakeLanding();return;}
  if(Object.hasOwn(taskShortcuts,store.page)){
    $('#main').innerHTML=header(taskShortcuts[store.page])+empty('还没有研究任务','','folder','<a class="button primary" href="#new">新建对接</a>');
    return;
  }
  $('#main').innerHTML=store.page==='history'?history():store.page==='new'?researchNew():home();
}
function createStudyDialog(page='prepare'){
  const batch=page==='batchdock',requestId=crypto.randomUUID();
  const title=batch?'新建批量任务':'新建对接任务';
  const action=batch?'创建并导入文件':'创建并输入数据';
  modal(title,'','<form id="study-create-form" class="modal-body" data-request="'+requestId+'" data-destination="'+(batch?'batchdock':'prepare')+'">'+
    '<div class="field"><label for="study-name">任务名称 *</label><input id="study-name" name="name" maxlength="100" required></div></form>',
    footer(action,'study-create-form'));
}
function renameStudyDialog(id){const row=store.history.find(r=>r.study_id===id)||store.study;if(!row)return;modal('重命名研究任务','原始输入、准备记录和结果继续保留在同一任务中。','<form id="study-rename-form" class="modal-body" data-id="'+E(id)+'"><div class="field"><label for="study-rename">任务名称 *</label><input id="study-rename" name="name" required maxlength="100" value="'+E(row.name)+'"></div></form>',footer('保存名称','study-rename-form'));}
function deleteStudyDialog(id){
  const row=store.history.find(r=>r.study_id===id);if(!row||row.deleted_at)return;
  modal('删除这项研究任务？','任务将移入已删除记录，可恢复原有进度。',
    '<form id="study-delete-form" class="modal-body" data-id="'+E(id)+'"><p><strong>'+E(row.name)+'</strong></p><p class="quiet">创建 '+E(dateTime(row.created_at))+' · '+row.candidate_count+' 条序列 · '+row.target_count+' 个靶点</p><p>原始文件、结构、草稿和计算结果会保留。你可以在历史记录的“已删除记录”中恢复任务。已校验的本机模型仍可供相同输入复用，不会带入旧计算结果。</p></form>',
    footer('移入已删除记录','study-delete-form').replace('button primary','button danger'));
}
function formKey(form){return form.id+':'+(form.dataset.id||form.dataset.index||'new');}
function hydrateForm(form){const saved=store.draftData.forms?.[formKey(form)];if(!saved)return;for(const field of [...form.elements]){if(!field.name||field.type==='file'||(form.dataset.preserveFields||'').split(',').includes(field.name))continue;const values=saved[field.name];if(!Array.isArray(values))continue;if(['checkbox','radio'].includes(field.type))field.checked=values.includes(field.value);else field.value=values[0]??'';}}
function hydrateModal(){scopeLinks($('#modal'));if(!store.studyId)return;for(const form of $$('#modal form')){if(form.id.startsWith('study-'))continue;hydrateForm(form);if(['ppi-run-form','ppi-batch-form'].includes(form.id)&&typeof ppiUpdatePurpose==='function')ppiUpdatePurpose(form);}}
function captureForm(form){
  if(!store.studyId||!form.id||form.id.startsWith('study-'))return;
  const values=new FormData(form),fields={};for(const field of [...form.elements]){if(!field.name||['file','submit','button'].includes(field.type))continue;fields[field.name]=values.getAll(field.name).filter(v=>typeof v==='string');}
  store.draftData.forms||={};store.draftData.forms[formKey(form)]=fields;
  if(form.closest('#modal'))store.draftData.active_form={id:form.id,record:form.dataset.id||'',index:form.dataset.index||''};
}
function retainLocalDraft(){if(!store.studyId)return;try{localStorage.setItem('ampdock.draft.'+store.studyId,JSON.stringify({pending:store.draftDirty,revision:store.draftRevision,data:store.draftData}));}catch{store.saveError='本机暂存空间不足，请保留页面并检查保存状态';}}
function queueStudyDraft(){if(!store.studyId)return;store.draftData.guide=structuredClone(store.guideDraft);store.draftData.guide_step=store.guideStep;store.draftData.page=store.page;store.draftDirty=true;retainLocalDraft();updateSaveMessage();clearTimeout(store.draftTimer);store.draftTimer=setTimeout(()=>flushStudyDraft().catch(()=>{}),400);}
async function flushStudyDraft(){
  if(!store.studyId||!store.draftDirty)return;
  if(store.draftConflict)throw Error('请先核对其他窗口保存的草稿，当前输入已在本机暂存。');
  const ident=store.studyId;if(store.draftSaving){await store.draftSaving;if(store.studyId===ident&&store.draftDirty)return flushStudyDraft();return;}
  const snapshot=structuredClone(store.draftData),revision=store.draftRevision;
  const pending=(async()=>{try{const saved=await api('/api/draft?study='+encodeURIComponent(ident),{method:'POST',body:JSON.stringify({data:snapshot,revision})});
    if(store.studyId===ident){store.draftRevision=saved.revision;store.saveError='';if(JSON.stringify(store.draftData)===JSON.stringify(snapshot))store.draftDirty=false;retainLocalDraft();updateSaveMessage();}
  }catch(error){if(store.studyId===ident){store.draftConflict=error.status===409;store.saveError=error.status===409?'其他窗口已更新任务，当前输入已在本机暂存，请核对后同步。':'保存未完成，输入已在本机暂存：'+error.message;retainLocalDraft();updateSaveMessage();}throw error;}
  finally{if(store.studyId===ident)store.draftSaving=null;}})();store.draftSaving=pending;await pending;
  if(store.studyId===ident&&store.draftDirty)return flushStudyDraft();
}
function restoreDraft(value){
  store.draftRevision=value.revision;store.draftData=structuredClone(value.data||{});store.draftDirty=false;store.draftConflict=false;store.saveError='';
  try{const local=JSON.parse(localStorage.getItem('ampdock.draft.'+store.studyId)||'null');if(local?.pending){store.draftData=local.data;store.draftDirty=true;if(local.revision!==value.revision&&JSON.stringify(local.data)!==JSON.stringify(value.data)){store.draftConflict=true;store.saveError='其他窗口已更新任务，当前输入已在本机暂存，请核对后同步。';}}}
  catch{store.saveError='本机暂存草稿无法读取，已载入已保存版本。';}
  store.guideDraft=store.draftData.guide||{organism:'',strain:'',keys:[],adopt:false};store.guideStep=store.draftData.guide_step||null;
}
async function refreshStudy(resumeOnOpen=false){
  if(store.serverCompatible===false){serviceLoadError("当前端口运行的是旧版后端，请重新双击启动器。");return false;}
  try{
    if(!store.studyId){
      if(store.page==='archive'&&$('#archive-host')?.controller){
        await $('#archive-host').controller.refresh();errorBanner('');return true;
      }
      const page=store.page,shortcut=page!=='batchdock'&&Object.hasOwn(taskShortcuts,page);
      if(['home','new','history'].includes(page)||shortcut){
        const epoch=store.routeEpoch;
        const {studies}=await api(store.historyDeleted?'/api/studies?deleted=1':'/api/research-dashboard');
        if(epoch!==store.routeEpoch)return false;
        store.history=studies;
        if(shortcut||resumeOnOpen){
          const id=preferredStudy(studies);
          if(id){
            const row=studies.find(study=>study.study_id===id);
            const saved=readStudyView('page',id);
            const fallback=hasStudyResults(row)?'results':row.resume_page;
            const next=shortcut?page:taskPages.includes(saved)?saved:taskPages.includes(fallback)?fallback:'prepare';
            location.replace(studyRoute(id,next));return true;
          }
        }
      }
      errorBanner('');render();return true;
    }
    const ident=store.studyId,data=await api('/api/state?study='+encodeURIComponent(ident));if(ident!==store.studyId)return false;
    store.data=data;store.study=data.study;store.selected=new Set([...store.selected].filter(id=>data.structures.some(r=>r.pdb_id===id)));errorBanner('');render();showJobBar(data.jobs);return true;
  }catch(error){serviceLoadError(error.message);errorBanner('读取任务失败：'+error.message);return false;}
}
async function loadStudyRoute(){
  if(store.serverCompatible===false){serviceLoadError('当前端口运行的是旧版后端，请重新双击启动器。');return;}
  const epoch=++store.routeEpoch,hash=location.hash.slice(1),match=/^task\/(LEGACY|study_[A-Za-z0-9_]+)\/([a-z]+)$/.exec(hash);
  if(store.studyId&&hash!=='batchdock'&&Object.hasOwn(taskShortcuts,hash)){
    location.replace(studyRoute(store.studyId,hash));return;
  }
  const section=match?.[2]==='tools'?'research':match?.[2]==='research'?'results':match?.[2];
  const nextId=match&&taskPages.includes(section)?match[1]:null;
  const archive=/^archive(?:\/(results|pairs|tasks|runs))?$/.exec(hash);
  let nextPage='home';
  if(nextId)nextPage=section;
  else if(archive&&$('.primary-nav a[data-page="archive"]'))nextPage='archive';
  else if(['history','new'].includes(hash)||Object.hasOwn(taskShortcuts,hash))nextPage=hash;
  if(nextPage!=='history'||store.page!=='history')store.historyDeleted=false;
  if(nextPage==='archive')store.archiveView=archive[1]||'results';
  if(nextPage==='archive'&&store.page==='archive'&&!store.studyId){render();return;}
  if(store.studyId===nextId&&nextId&&store.data){store.page=nextPage;rememberStudy(nextId,nextPage);store.search='';store.filter='all';store.pageIndex=0;render();queueStudyDraft();window.scrollTo({top:0});return;}
  try{await flushStudyDraft();}catch{}if(epoch!==store.routeEpoch)return;
  clearTimeout(store.pollTimer);clearTimeout(store.draftTimer);store.pollTimer=null;store.watch.clear();store.studyId=nextId;store.study=null;store.data=null;store.selected.clear();store.page=nextPage;store.draftSaving=null;store.draftDirty=false;store.draftConflict=false;store.saveError='';store.guideStep=null;store.guideDraft={organism:'',strain:'',keys:[],adopt:false};
  store.draftData={};$('#study-context').hidden=true;$('#advanced-nav').hidden=true;$('#job-bar').hidden=true;if($('#modal').open){store.suppressModalClose=true;$('#modal').close();}$('#advanced-nav').open=false;
  if(!nextId){store.draftData={};await refreshStudy(!hash);window.scrollTo({top:0});return;}
  $('#archive-host')?.controller?.dispose();
  $('#main').innerHTML='<div class="loading-state"><span class="spinner"></span>正在打开研究任务…</div>';
  try{const data=await api('/api/state?study='+encodeURIComponent(nextId));if(epoch!==store.routeEpoch)return;store.data=data;store.study=data.study;rememberStudy(nextId,nextPage);restoreDraft(data.draft);render();errorBanner('');
    data.jobs.filter(j=>['QUEUED','RUNNING'].includes(j.status)).forEach(j=>store.watch.add(j.job_id));if(store.watch.size)poll();
    const active=store.draftData.active_form;if(nextPage==='prepare'&&active?.id==='paste-form')pasteDialog();
    if(store.draftData.page!==store.page)queueStudyDraft();
    if(store.draftDirty&&!store.saveError){try{await flushStudyDraft();}catch{}}window.scrollTo({top:0});
  }catch(error){if(epoch!==store.routeEpoch)return;store.studyId=null;store.data=null;store.page='home';render();errorBanner('打开任务失败：'+error.message);}
}
function serviceLoadError(message){
  $('#job-bar').hidden=true;
  $('#main').innerHTML=header(store.serverCompatible===false?'需要重启本地服务':'页面暂时无法加载','')+'<section class="panel"><div class="research-fields"><p>'+E(message)+'</p><p>请重新双击项目的 <strong>start_gui.cmd</strong>，启动器会打开兼容的服务。已有任务和科研结果保留，无需重新创建。</p><button class="button" data-action="service-retry">重新检查连接</button></div></section>';
}
pages.archive='项目归档';
const archiveViews={results:'归档构象',pairs:'组合状态',tasks:'批量清单',runs:'归档运行'};
async function renderArchive(){
 let host=$('#archive-host');
 if(!host){
  $('#main').innerHTML=header('项目归档')+'<nav class="scope-switch result-navigation" aria-label="项目归档视图">'+
   Object.entries(archiveViews).map(([key,label])=>'<a href="#archive/'+key+'" data-archive-view="'+key+'">'+label+'</a>').join('')+
   '</nav><div id="archive-host">正在读取项目归档…</div>';
  host=$('#archive-host');
  try{
   const {mountArchive}=await import('/repair/app.js');
   const reply=await fetch('/repair/');
   if(!reply.ok)throw Error('无法读取归档界面');
   const markup=await reply.text();
   if(!host.isConnected)return;
   host.controller=mountArchive(host,markup,store.archiveView);
  }catch(error){if(host.isConnected){host.removeAttribute('id');host.textContent='归档读取失败：'+error.message+'。可点击右上角刷新。';}return;}
 }
 if(!host.isConnected)return;
 for(const link of $$('[data-archive-view]')){
  if(link.dataset.archiveView===store.archiveView)link.setAttribute('aria-current','page');else link.removeAttribute('aria-current');
 }
 host.controller?.navigate(store.archiveView);
}
async function startStudies(){fillIcons();try{const session=await api('/api/session');
   store.token=session.token;store.serverCompatible=session.ui_protocol==='ampdock-batch-v3.5';
  if(!store.serverCompatible){const message='当前端口运行的是旧版后端，与升级后的页面不兼容。';serviceLoadError(message);errorBanner(message);return;}
  await loadStudyRoute();
}catch(error){serviceLoadError(error.message);errorBanner('无法连接本机程序：'+error.message);}}
document.addEventListener('click',event=>{if(event.target.closest('[data-action="service-retry"]'))startStudies();});
document.addEventListener('toggle',event=>{
  if(event.target.id==='study-switcher'&&event.target.open)loadStudySwitcher(event.target);
},true);
document.addEventListener('click',event=>{
  const menu=$('#study-switcher[open]');
  if(menu?.open&&(!menu.contains(event.target)||event.target.closest('.study-switcher-menu a')))menu.open=false;
});
document.addEventListener('keydown',event=>{
  if(event.key!=='Escape')return;
  const menu=event.target.closest('#study-switcher[open]');
  if(menu){menu.open=false;menu.querySelector('summary').focus();}
});
function taskSources(){const seen=new Set();return store.data.candidates.filter(c=>c.archive_path&&!seen.has(c.source_sha256)&&seen.add(c.source_sha256)).map(c=>'<a class="button small" href="'+E(scopeApi('/api/source-download?file='+encodeURIComponent(c.archive_path.replaceAll('\\','/'))+'&name='+encodeURIComponent(shortFile(c.source_file))))+'">'+icon('download')+E(shortFile(c.source_file))+'</a>').join('');}
document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');if(el?.disabled)return;if(el?.dataset.action==='study-create')createStudyDialog(el.dataset.destination);
  if(el?.dataset.action==='study-rename')renameStudyDialog(el.dataset.id);
  if(el?.dataset.action==='study-delete')deleteStudyDialog(el.dataset.id);
  try{if(el?.dataset.action==='study-history-view'){store.historyDeleted=el.dataset.deleted==='1';store.historySearch='';await refreshStudy();}
    if(el?.dataset.action==='study-restore'){el.disabled=true;await api('/api/study-restore?study='+encodeURIComponent(el.dataset.id),{method:'POST',body:'{}'});await refreshStudy();toast('任务已恢复，可在历史任务中继续。');}}
  catch(error){toast(error.message,'error');if(el)el.disabled=false;}
  const step=event.target.closest('[data-guide-step]');if(step&&!step.disabled&&store.studyId)queueStudyDraft();
});
document.addEventListener('input',event=>{if(event.target.id==='history-search'){store.historySearch=event.target.value;$('#history-items').innerHTML=historyItems();return;}const form=event.target.closest('form');if(form&&store.studyId&&!form.id.startsWith('study-')){captureForm(form);queueStudyDraft();}});
document.addEventListener('change',event=>{const form=event.target.closest('form');if(form&&store.studyId&&!form.id.startsWith('study-')&&event.target.type!=='file'){captureForm(form);queueStudyDraft();}});
document.addEventListener('submit',async event=>{
  const form=event.target;if(!['study-create-form','study-rename-form','study-delete-form'].includes(form.id))return;event.preventDefault();const name=new FormData(form).get('name'),btn=$('button[form="'+form.id+'"]');if(btn)btn.disabled=true;
  try{if(form.id==='study-create-form'){const value=await api('/api/studies',{method:'POST',body:JSON.stringify({name,request_id:form.dataset.request})});$('#modal').close();location.hash=studyRoute(value.study_id,form.dataset.destination==='batchdock'?'batchdock':'prepare');}
    else if(form.id==='study-delete-form'){await api('/api/study-delete?study='+encodeURIComponent(form.dataset.id),{method:'POST',body:'{}'});$('#modal').close();await refreshStudy();toast('任务已移入已删除记录，可随时恢复。');}
    else{await api('/api/study-rename?study='+encodeURIComponent(form.dataset.id),{method:'POST',body:JSON.stringify({name})});$('#modal').close();await refreshStudy();toast('任务名称已保存。');}}
  catch(error){toast(error.message,'error');if(btn)btn.disabled=false;}
});
$('#modal').addEventListener('close',()=>{if(store.suppressModalClose){store.suppressModalClose=false;return;}if(store.studyId&&store.draftData.active_form){delete store.draftData.active_form;queueStudyDraft();}});
window.addEventListener('pagehide',retainLocalDraft);

async function draftConflictDialog(){const ident=store.studyId,remote=await api('/api/draft?study='+encodeURIComponent(ident));if(ident!==store.studyId)return;store.conflictRemote=remote;modal('核对草稿冲突','两份输入都不会自动覆盖对方。查看后选择要继续使用的版本。','<div class="modal-body"><details><summary>当前窗口的未同步草稿</summary><pre>'+E(JSON.stringify(store.draftData,null,2))+'</pre></details><details><summary>另一窗口已保存的草稿 · 版本 '+remote.revision+'</summary><pre>'+E(JSON.stringify(remote.data,null,2))+'</pre></details><div class="header-actions"><button class="button primary" data-action="draft-use-local">将当前输入保存为新版本</button><button class="button" data-action="draft-use-remote">载入另一窗口的版本</button></div></div>');}
document.addEventListener('click',async event=>{const action=event.target.closest('[data-action]')?.dataset.action;try{if(action==='draft-conflict')await draftConflictDialog();if(action==='draft-use-local'){store.draftRevision=store.conflictRemote.revision;store.draftConflict=false;store.saveError='';store.draftDirty=true;await flushStudyDraft();$('#modal').close();render();toast('当前输入已保存为新的草稿版本。');}if(action==='draft-use-remote'){try{localStorage.setItem('ampdock.recovery.'+store.studyId+'.'+Date.now(),JSON.stringify(store.draftData));}catch{}localStorage.removeItem('ampdock.draft.'+store.studyId);restoreDraft(store.conflictRemote);store.suppressModalClose=true;$('#modal').close();render();toast('已载入另一窗口保存的草稿。');}}catch(error){toast(error.message,'error');}});

document.addEventListener('click',event=>{if(event.target.closest('.skip-link')){event.preventDefault();$('#main').focus();}});
