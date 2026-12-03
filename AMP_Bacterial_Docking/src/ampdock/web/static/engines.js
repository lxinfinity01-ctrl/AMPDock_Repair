'use strict';

pages.engines='本机计算引擎';
actions.engine_check='软件完整性检查';
actions.engine_trial='官方示例实算';
eventNames.hex_vendor_trial='完成官方软件验证任务';
const trialNames={RUNNING:'正在实算',COMPUTED_EXPORT_PENDING:'实算结束 · 模型导出待验收',FAIL:'运行失败',CANCELLED:'已停止'};

function engines(){
  const d=store.data,e=d.engine||{},trials=d.engine_trials||[];
  const active=d.jobs.find(j=>j.action==='engine_trial'&&['RUNNING','QUEUED'].includes(j.status));
  const completed=trials.filter(t=>t.status==='COMPUTED_EXPORT_PENDING');
  return header('本机计算引擎','查看本机软件和官方验证记录。完整蛋白探索性计算请进入蛋白–蛋白对接页面。',
    `<button class="button" data-action="engine_check">${icon('check')}检查软件</button><button class="button primary" data-action="engine-example" ${!e.installed||active?'disabled':''}>${icon('cpu')}运行官方示例</button>`,'LOCAL COMPUTE','engines')+
    `<p class="compact-status">${pill('Hex 坐标导出待验收','orange')} <a class="button text small" href="#docking">查看 LightDock 对接</a></p>`+
    `<div class="metrics">${metric('Windows 引擎',e.installed?1:0,'个',e.installed?'Hex 8.0.0 · CPU · 32 位':'本项目尚未部署或校验失败','cpu')}${metric('示例实算结束',completed.length,'次','保留日志；均未标记研究 PASS','check')}${metric('探索性 PPI 完成',d.counts.real_docking_runs,'次','结果见蛋白–蛋白对接页面','cpu')}${metric('Hex 示例坐标',0,'个','原有 Hex 导出仍待验证','structure',true)}</div>`+
    `<section class="panel"><div class="panel-header"><div><h2>Hex 8.0.0</h2><p>${E(e.platform||'Windows CPU')}</p></div>${pill(e.installed?'已部署 · 验证阶段':e.status||'未部署','orange')}</div><div class="engine-details"><p>${E(e.message||'未读取到软件状态')}</p><p class="mono">${E(e.path||'')}</p><p><a href="https://hex.loria.fr/licence-8.0.0.html" target="_blank" rel="noopener noreferrer">查看官方许可条件 ↗</a></p></div></section>`+
    (active?`<section class="panel"><div class="panel-header"><div><h2>官方示例正在${active.status==='QUEUED'?'排队':'运行'}</h2><p>${E(active.message||'正在准备隔离输入')}</p></div><button class="button" data-action="engine-cancel" data-id="${E(active.job_id)}">请求停止</button></div><div class="engine-details">已运行 ${E(active.progress?.seconds??0)} 秒${active.progress?.log_file?' · '+dl(active.progress.log_file,'下载当前日志'):''}</div></section>`:'')+
    `<section class="panel"><div class="panel-header"><div><h2>真实运行记录</h2><p>仅显示本项目的实际计算；历史文件保留。</p></div></div>${trials.length?`<div class="table-scroll"><table><thead><tr><th>官方示例</th><th>状态</th><th>耗时</th><th>日志评分摘录</th><th>操作</th></tr></thead><tbody>${trials.map(t=>`<tr><td><strong>${E(t.label||t.example_id)}</strong><span class="subline mono">${E(t.trial_id)}</span></td><td>${pill(trialNames[t.status]||t.status,'orange')}<span class="subline">已验收坐标：${E(t.model_count||0)}</span></td><td>${E(t.seconds==null?'—':Math.round(t.seconds*10)/10)} 秒</td><td>${E(t.score_count??0)} 行<span class="subline">厂商筛选摘要，非全部模型</span></td><td><button class="button text small" data-action="engine-details" data-id="${E(t.trial_id)}">查看结果与日志</button></td></tr>`).join('')}</tbody></table></div>`:empty('还没有官方示例记录','检查软件后，可运行一个官方示例验证本机计算。','cpu')}</section>`;
}

function engineExampleDialog(){
  const e=store.data.engine||{};
  modal('运行官方示例','使用软件自带结构，不使用你的研究序列。运行结束仍需要模型验收。',
    `<div class="modal-body"><form id="engine-example-form"><div class="field"><label for="engine-example">选择官方复对接示例</label><select id="engine-example" name="example_id">${(e.examples||[]).map(x=>`<option value="${E(x.id)}">${E(x.label)}</option>`).join('')}</select></div><p>1 个 CPU 核心，最长 600 秒。每次运行建立新目录，不覆盖历史。</p></form></div>`,footer('开始官方示例实算','engine-example-form'));
}

function engineTrialDetails(id){
  const t=store.data.engine_trials.find(x=>x.trial_id===id);
  if(!t)return;
  const rows=t.scores||[];
  modal(t.label||'官方示例记录','软件报告的参考 RMS 属于已知复合物的受约束复对接；原始形状分值不等于结合自由能。',
    `<div class="modal-body"><p>${pill(trialNames[t.status]||t.status,'orange')}</p><p>${E(t.warning||t.error||'')}</p><p>坐标模型：${E(t.model_count||0)} 个；正式对接 PASS：${t.production_pass?'是':'否'}。</p>${rows.length?`<div class="table-scroll"><table><thead><tr><th>原生编号</th><th>Etotal</th><th>Eshape</th><th>软件参考 RMS / Å</th></tr></thead><tbody>${rows.map(r=>`<tr><td>${E(r.rank)}</td><td>${E(r.Etotal)}</td><td>${E(r.Eshape)}</td><td>${E(r.vendor_reference_rms_angstrom)}</td></tr>`).join('')}</tbody></table></div><p class="quiet">显示最多 20 行。日志摘要按厂商规则筛选，编号可能不连续。</p>`:''}<div class="header-actions">${(t.files||[]).map(file=>dl(file,shortFile(file))).join('')}</div><p class="mono">${E(t.directory||t.report_file||'')}</p></div>`,'',true);
}

document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');
  if(!el||el.disabled)return;
  try{
    if(el.dataset.action==='engine-example')engineExampleDialog();
    if(el.dataset.action==='engine_check')await submit('engine_check');
    if(el.dataset.action==='engine-details')engineTrialDetails(el.dataset.id);
    if(el.dataset.action==='engine-cancel'){
      await api('/api/cancel',{method:'POST',body:JSON.stringify({job_id:el.dataset.id})});
      toast('已请求停止，正在等待引擎退出。','warning');
    }
  }catch(error){toast(error.message,'error')}
});
document.addEventListener('submit',async event=>{
  if(event.target.id!=='engine-example-form')return;
  event.preventDefault();
  const payload=Object.fromEntries(new FormData(event.target));
  const btn=$('button[type=submit][form="engine-example-form"]');
  if(btn)btn.disabled=true;
  if(await submit('engine_trial',payload))$('#modal').close();
  else if(btn)btn.disabled=false;
});
