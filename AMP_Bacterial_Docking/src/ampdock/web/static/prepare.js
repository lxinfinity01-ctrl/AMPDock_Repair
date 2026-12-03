'use strict';
pages.prepare='引导准备';
actions.target_batch='批量登记靶点';
actions.guided_search='蛋白靶点结构检索';
store.guideStep=null;
store.guideDraft={organism:'',strain:'',keys:[],adopt:false};

function guideIssues(){
  const d=store.data,protein=d.targets.filter(t=>['PROTEIN','PROTEIN_COMPLEX'].includes(t.target_class));
  const issues=[];
  const add=(count,title,text,page)=>{if(count)issues.push({count,title,text,page})};
  add(d.candidates.filter(c=>!c.identity_verified).length,'候选身份待核实','确认输入是成熟肽、前体还是完整蛋白，并记录依据。','sequences');
  add(d.candidates.filter(c=>c.qc_status==='INVALID'||c.unusual_chars).length,'序列字符需要检查','查看空序列、修饰或模糊字符；原始输入已保留。','sequences');
  add(d.candidates.filter(c=>c.sequence_length>=d.settings.protein_hint_min_length).length,'长序列结构与研究背景需核查','核对完整模型及候选身份依据。','sequences');
  add(protein.filter(t=>!t.accession&&!t.target_sequence).length,'靶蛋白缺少参考身份','可先检索结构，再核对物种、编号和目标序列；不能自动认定匹配。','targets');
  add(protein.filter(t=>!t.approval).length,'数据库结构资料待审核','核对链、序列覆盖与必要组分。','structures');
  add(d.targets.filter(t=>['RNA_PROTEIN_COMPLEX','LIPID'].includes(t.target_class)).length,'靶点需要单独计算方案','核糖体含 RNA，Lipid I/II 为脂质；本页快捷检索只处理蛋白靶点。','targets');
  add(d.targets.filter(t=>t.validation_status==='INVALID'||!t.target_class||t.target_class==='OTHER').length,'靶点资料或类型需要复核','打开靶点详情检查具体提示。','targets');
  return issues;
}

function guideStepOne(){
  const d=store.data;
  return `<section class="panel guide-content"><div class="guide-section-title"><div><h2>请导入本次研究的候选序列${helpButton('sequences')}</h2></div>${pill(d.candidates.length?'已导入 '+d.candidates.length+' 条':'等待输入',d.candidates.length?'green':'orange')}</div>
  <div class="guide-upload"><span class="guide-illustration">${icon('sequence')}</span><div><h3>${d.candidates.length?'已有序列，继续登记靶点':'准备你的候选序列文件'}</h3><p>支持 TXT、FASTA、CSV、Excel、Word 等已有格式。每次总大小至多 20 MiB。</p><div class="guide-buttons"><button class="button primary" data-action="upload">${icon('upload')}导入候选序列</button><button class="button" data-action="paste">${icon('paste')}粘贴序列</button></div></div></div>
  ${d.candidates.length?`<div class="guide-sequence-list">${d.candidates.slice(0,6).map(c=>`<div><span>${E(c.original_id||shortFile(c.source_file))}<small>${E(c.source_location)}</small></span><strong>${E(c.sequence_length)} aa</strong></div>`).join('')}</div><p class="quiet">已保存 ${d.candidates.length} 条序列</p>`:''}
  <div class="guide-footer"><a href="#sequences" class="button text">查看完整序列与审核</a><button class="button primary" data-guide-step="2" ${d.candidates.length?'':'disabled'}>登记细菌与靶点 ${icon('arrow')}</button></div></section>`;
}

function guideStepTwo(){
  const d=store.data,draft=store.guideDraft,catalog=d.target_catalog||[];
  const unassigned=d.targets.filter(t=>!t.organism).length;
  const busy=d.jobs.some(j=>j.action==='target_batch'&&['QUEUED','RUNNING'].includes(j.status));
  return `<section class="panel guide-content"><div class="guide-section-title"><div><h2>登记受体靶点${helpButton('targets')}</h2></div>${pill('已登记 '+d.targets.length+' 个',d.targets.length?'green':'')}</div>
  <div class="guide-buttons"><button class="button primary" data-action="target-upload">上传靶点 CSV</button><button class="button" data-action="new-target">登记自有靶点</button></div>
  <details class="target-advanced"><summary>按物种选用预设靶点</summary>
  <form id="guide-target-form"><div class="guide-form-row"><div class="field"><label for="guide-organism">研究哪种细菌？ *</label><input id="guide-organism" name="organism" value="${E(draft.organism)}" required maxlength="200" placeholder="填写研究对象的物种全名"></div><div class="field"><label for="guide-strain">菌株（已知时填写）</label><input id="guide-strain" name="strain" value="${E(draft.strain)}" maxlength="200" placeholder="不知道可以先留空"></div></div>
  <div class="guide-catalog-label"><strong>选择要研究的候选靶点</strong></div>
  <div class="guide-catalog">${catalog.map(t=>`<label class="guide-target-choice"><input type="checkbox" name="target_keys" value="${E(t.key)}" ${draft.keys.includes(t.key)?'checked':''}><span><strong>${E(t.label)}</strong><small>${E(t.hint)}</small></span></label>`).join('')}</div>
  ${unassigned?`<label class="checkbox-label guide-adopt"><input type="checkbox" name="adopt_unassigned" ${draft.adopt?'checked':''}><span>为已有同名、尚未填写物种的靶点补充此次细菌信息<small>当前 ${unassigned} 条记录缺少物种。仅处理本次勾选的靶点，保留 ID 与已有资料；存在同名歧义时暂停。物种更新会使旧结构批准失效。</small></span></label>`:''}
  ${!catalog.length?'<p class="inline-note warning">当前后台版本尚未提供快捷清单，请重启本地程序后刷新。</p>':''}
  
  <div class="guide-footer"><div class="guide-buttons"><a class="button text" href="#targets">查看 / 编辑已有靶点</a><button class="button text" type="button" data-action="new-target">登记其他靶点</button></div><button class="button primary" type="submit" form="guide-target-form" ${busy||!catalog.length?'disabled':''}>${busy?'正在登记…':'保存所选靶点并继续'} ${icon('arrow')}</button></div></form>
  </details>
  ${d.targets.length?`<div class="guide-saved"><strong>已登记靶点</strong>${d.targets.slice(0,8).map(t=>`<div><span>${E(t.target_name)}</span><small>${E([t.organism,t.strain].filter(Boolean).join(' · '))}</small></div>`).join('')}<button class="button small" data-guide-step="3">查看结构准备</button></div>`:''}</section>`;
}

function guideStepThree(){
  const d=store.data,issues=guideIssues(),eligible=d.guided_search_target_ids?.length||0;
  const readyPairs=(d.readiness?.rows||[]).flatMap(row=>row.cells.filter(cell=>cell.status==='READY').flatMap(cell=>cell.pairs.map(pair=>({row,pair}))));
  const canPlan=d.candidates.length&&d.targets.length;
  const searching=d.jobs.some(j=>j.action==='guided_search'&&['RUNNING','QUEUED'].includes(j.status));
  const reasonGroups=new Map();
  if(!d.plan_stale)for(const row of d.plans)for(const code of codes(row.reason_codes))reasonGroups.set(code,(reasonGroups.get(code)||0)+1);
  return `
  ${readyPairs.length?`<section class="guide-review-banner"><span class="guide-illustration">${icon('check')}</span><div><h2>已有 ${readyPairs.length} 组输入可试算</h2>${readyPairs.map(({row,pair})=>`<p>${E(row.label)} · ${E(pair.candidate_length)} aa × ${E(pair.target_name)} · ${E(pair.receptor_length)} aa</p>`).join('')}</div><a class="button primary" href="#workspace">查看具体组合与检查依据</a></section>` : ''}
  ${unifiedPreparationPanel()}<div class="guide-review-grid"><section class="panel guide-content"><div class="guide-section-title"><div><h2>需要处理的事项</h2></div></div><div class="guide-issue-list">
  ${!d.candidates.length?'<div class="guide-issue"><div><strong>还没有候选序列</strong><p>先导入序列文件或粘贴文本。</p></div><button class="button small" data-guide-step="1">去导入</button></div>':''}
  ${!d.targets.length?'<div class="guide-issue"><div><strong>还没有目标靶点</strong><p>选择研究细菌和候选靶点。</p></div><button class="button small" data-guide-step="2">去登记</button></div>':''}
  ${issues.map(i=>`<div class="guide-issue"><span class="guide-issue-count">${i.count}</span><div><strong>${E(i.title)}</strong><p>${E(i.text)}</p></div><a class="button text small" href="#${i.page}">查看 ${icon('arrow')}</a></div>`).join('')}
  <div class="guide-issue"><span class="guide-issue-count">${icon('cpu')}</span><div><strong>完整单链蛋白探索性对接</strong><p>${d.ppi_engine?.available?'LightDock 已通过执行与构象导出验证，可准备双方完整 PDB 后运行。':'LightDock 尚待安装或官方构象验证，验证完成后开放计算。'} 柔性肽及必要膜、RNA、脂质或辅因子体系需要专门方案；已准备的具体模型组合支持串行队列。</p></div><a class="button text small" href="#docking">进入对接页面</a></div></div></section>
  <aside class="panel guide-content guide-next"><h2>继续准备资料${helpButton('structures')}</h2><p>${eligible} 个蛋白靶点可检索</p><button class="button primary" data-action="guide-search" ${eligible&&!searching?'':'disabled'}>${icon('search')}${searching?'正在检索…':'检索蛋白靶点结构'+(eligible?'（'+eligible+'）':'')}</button><a class="button" href="#structures">查看结构候选与下载</a><div class="guide-divider"></div><h3>生成准备检查清单${helpButton('planning')}</h3><button class="button" data-action="guide-plan" ${canPlan?'':'disabled'}>${icon('check')}${d.plan_stale?'更新检查清单':'生成检查清单（dry-run）'}</button>${d.plan_stale?'<p class="quiet">资料已变化，旧计划需要更新。</p>':''}<a class="button text" href="#plans">查看任务计划</a></aside></div>
  ${reasonGroups.size?`<section class="panel guide-content"><h2>最新 dry-run 的暂停原因</h2><div class="guide-reasons">${[...reasonGroups].map(([code,n])=>`<span>${E(human(code))}<b>${n} 项任务</b></span>`).join('')}</div><p class="quiet">这些计数来自实际计划；详细记录保留在任务计划页。</p></section>`:''}
  <div class="guide-footer"><button class="button" data-guide-step="2">返回修改研究对象</button><a class="button text" href="#reports">查看报告与日志</a></div>`;
}

function prepare(){
  const d=store.data;
  const step=store.guideStep||(!d.candidates.length?1:!d.targets.length?2:3);
  return header('从这里准备一次对接研究','登记本次候选与靶点；结构与计算在任务顶部“准备与计算”中查看。',`<a class="button" href="#overview">项目总览 ${icon('arrow')}</a>`,'GUIDED PREPARATION','overview')+
    ({1:guideStepOne,2:guideStepTwo,3:guideStepThree})[step]();
}

document.addEventListener('click',async event=>{
  const step=event.target.closest('[data-guide-step]');
  if(step&&!step.disabled){store.guideStep=Number(step.dataset.guideStep);render();window.scrollTo({top:0});return}
  const action=event.target.closest('[data-action]');
  if(!action||action.disabled)return;
  if(action.dataset.action==='guide-search'){
    if(await submit('guided_search')){action.disabled=true;action.textContent='正在提交结构检索…'}
  }
  if(action.dataset.action==='guide-plan'){
    if(await submit('plan')){action.disabled=true;action.textContent='正在生成检查清单…'}
  }
});
document.addEventListener('input',event=>{
  if(event.target.id==='guide-organism')store.guideDraft.organism=event.target.value;
  if(event.target.id==='guide-strain')store.guideDraft.strain=event.target.value;
});
document.addEventListener('change',event=>{
  if(event.target.name==='target_keys')store.guideDraft.keys=$$('input[name="target_keys"]:checked').map(el=>el.value);
  if(event.target.name==='adopt_unassigned')store.guideDraft.adopt=event.target.checked;
});
document.addEventListener('submit',async event=>{
  if(event.target.id!=='guide-target-form')return;
  event.preventDefault();
  const value=new FormData(event.target),keys=value.getAll('target_keys');
  if(!keys.length){toast('请至少勾选一个候选靶点。','warning');return}
  const submitButton=$('button[type="submit"][form="guide-target-form"]');
  if(submitButton)submitButton.disabled=true;
  const ok=await submit('target_batch',{organism:value.get('organism'),strain:value.get('strain'),target_keys:keys,adopt_unassigned:value.has('adopt_unassigned')});
  if(!ok&&submitButton)submitButton.disabled=false;
});
