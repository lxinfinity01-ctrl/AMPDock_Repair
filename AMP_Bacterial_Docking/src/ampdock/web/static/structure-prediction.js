'use strict';

actions.structure_predict='结构预测';
actions.structure_prediction_adopt='登记预测模型';
const predictionDialogs=new WeakMap();

function predictionButton(scope){
  const paired=scope==='paired';
  return `<button type="button" class="button ${paired?'small':''}" data-action="prediction-open" data-scope="${scope}">${paired?'批量预测缺失结构':'预测缺失结构'}</button>`;
}

function predictionJobContent(jobs,scope){
  const job=jobs?.find(item=>item.action==='structure_predict');
  if(!job)return '';
  if(['QUEUED','RUNNING'].includes(job.status))
    return `<p role="status">${E(job.message||(job.status==='QUEUED'?'结构预测已排队':'正在准备结构预测'))}</p>`;
  if(job.status==='CANCELLED')return '<p>结构预测已停止。已生成的模型可继续查看。</p>';
  const count=job.result?.completed||0;
  const review=count?`<button type="button" class="button small" data-action="prediction-open" data-scope="${scope}">查看并选用模型</button>`:'';
  if(job.status==='DONE')return `<div class="header-actions"><span>已准备 ${E(count)} 条序列的预测模型</span>${review}</div>`;
  const failure=job.result?.failures?.[0];
  return `<p role="status">${E(job.error||'结构预测未完成')}</p><div class="header-actions">${review}${failure?dl(failure.log,'查看预测日志'):''}</div>`;
}

function predictionJobPanel(scope){
  return `<div data-prediction-status="${scope}">${predictionJobContent(store.data?.jobs,scope)}</div>`;
}

function updatePredictionStatus(jobs){
  if(store.data)store.data.jobs=jobs;
  for(const panel of document.querySelectorAll('[data-prediction-status]')){
    const content=predictionJobContent(jobs,panel.dataset.predictionStatus);
    if(panel.innerHTML!==content)panel.innerHTML=content;
  }
}

function predictionRefName(ref){
  return (ref.role==='candidate'?'候选 AMP':'受体')+' · '+ref.label;
}

async function predictionDialog(scope){
  const studyId=store.studyId;
  if(!studyId)return;
  const plan=await api('/api/structure-prediction?scope='+encodeURIComponent(scope)+'&study='+encodeURIComponent(studyId));
  if(studyId!==store.studyId)return;
  const pending=plan.groups.filter(group=>!group.models.length);
  const ready=plan.groups.filter(group=>group.models.length);
  const options=pending.map((group,index)=>`<label class="checkbox-label"><input type="checkbox" name="groups" value="${index}" ${scope==='paired'||pending.length===1?'checked':''}><span>${E(group.refs.map(predictionRefName).join('、'))} · ${group.length} aa</span></label>`).join('');
  const start=pending.length?`<h3>待预测序列</h3><form id="prediction-run-form">${options}<p id="prediction-count" role="status"></p><button class="button primary" type="submit">提交 CPU 预测</button></form>`:'';
  const results=ready.length?'<h3>已生成模型</h3>'+ready.map((group,index)=>
    `<div class="pair-evidence"><p>${E(group.refs.map(predictionRefName).join('、'))} · ${group.length} aa</p><button type="button" class="button small" data-action="prediction-review" data-index="${index}">查看并选用模型</button></div>`).join(''):'';
  const blocked=plan.blocked.length?`<details class="target-advanced"><summary>${plan.blocked.length} 个对象需补充资料或单独准备</summary><ul>${plan.blocked.map(ref=>`<li>${E(predictionRefName(ref))} · ${E(ref.reason)}</li>`).join('')}</ul></details>`:'';
  const title=scope==='paired'?'批量预测缺失结构':'预测缺失结构';
  const empty=pending.length||ready.length||plan.blocked.length?'':'<p>当前范围没有缺结构的对象。请检查输入和配对清单。</p>';
  modal(title,E(plan.engine)+' · 本机 CPU，以单条序列预测单体结构。',
    `<div class="modal-body" id="prediction-plan">${start}${results}${blocked}${empty}</div>`,'',true);
  predictionDialogs.set($('#prediction-plan'),{scope,pending,ready});
  const form=$('#prediction-run-form');
  if(form)updatePredictionCount(form);
}

function updatePredictionCount(form){
  const count=new FormData(form).getAll('groups').length;
  form.querySelector('#prediction-count').textContent=`将预测 ${count} 条不同序列`;
  form.querySelector('button[type="submit"]').disabled=count===0;
}

function predictionReview(group,scope){
  const rows=group.models.map(model=>`<tr><td>${model.rank}</td><td>${E(model.mean_plddt)}</td><td>${dl(model.pdb,'下载 PDB')} ${dl(model.scores,model.pae_available?'下载 pLDDT / PAE':'下载 pLDDT')}${model.input_issue?`<span class="subline">${E(model.input_issue)}</span>`:''}</td></tr>`).join('');
  const refs=group.refs.map((ref,index)=>`<option value="${index}">${E(predictionRefName(ref))}</option>`).join('');
  const models=group.models.map(model=>`<option value="${model.rank}" ${model.input_issue?'disabled':''}>模型 ${model.rank} · 平均 pLDDT ${E(model.mean_plddt)}</option>`).join('');
  modal('查看并选用模型','检查置信度和结构后，选一个模型登记到对应的 AMP 或受体。',`<form id="prediction-adopt-form" class="modal-body">
    <div class="table-scroll"><table><thead><tr><th>模型排名</th><th>平均 pLDDT</th><th>坐标与置信度</th></tr></thead><tbody>${rows}</tbody></table></div>
    <label>结构关联对象<select name="ref" required>${group.refs.length>1?'<option value="">请选择对象</option>':''}${refs}</select></label>
    <label>采用的模型<select name="rank" required><option value="">请选择模型</option>${models}</select></label>
    <label>准备记录人<input name="reviewer" required></label><label>选用依据<textarea name="reason" required rows="2"></textarea></label>
    <label class="checkbox-label"><input name="confirm_model" type="checkbox" required> 确认选用此模型作为对接准备输入</label>
    <div class="header-actions"><button type="button" class="button" data-action="prediction-open" data-scope="${scope}">返回模型列表</button><button type="submit" class="button primary">登记所选模型</button></div>
  </form>`,'',true);
  predictionDialogs.set($('#prediction-adopt-form'),group);
}

document.addEventListener('click',async event=>{
  const button=event.target.closest('[data-action="prediction-open"],[data-action="prediction-review"]');
  if(!button||button.disabled)return;
  button.disabled=true;
  try{
    if(button.dataset.action==='prediction-open')await predictionDialog(button.dataset.scope);
    else{
      const plan=predictionDialogs.get($('#prediction-plan'));
      const group=plan?.ready[Number(button.dataset.index)];
      if(group)predictionReview(group,plan.scope);
    }
  }catch(error){toast(error.message,'error');}
  finally{button.disabled=false;}
});

document.addEventListener('change',event=>{
  if(event.target.form?.id==='prediction-run-form')updatePredictionCount(event.target.form);
});

document.addEventListener('submit',async event=>{
  const form=event.target;
  if(!['prediction-run-form','prediction-adopt-form'].includes(form.id))return;
  event.preventDefault();
  const button=form.querySelector('button[type="submit"]');
  if(button.disabled)return;
  button.disabled=true;
  try{
    const fields=new FormData(form);
    let success;
    if(form.id==='prediction-run-form'){
      const plan=predictionDialogs.get(form.closest('#prediction-plan'));
      const refs=fields.getAll('groups').flatMap(index=>plan.pending[Number(index)].refs.map(({role,id})=>({role,id})));
      success=await submit('structure_predict',{scope:plan.scope,refs});
    }else{
      const group=predictionDialogs.get(form);
      const ref=group.refs[Number(fields.get('ref'))];
      success=await submit('structure_prediction_adopt',{
        role:ref.role,id:ref.id,key:group.key,reference_identity:ref.reference_identity,
        rank:Number(fields.get('rank')),reviewer:fields.get('reviewer'),reason:fields.get('reason'),confirm_model:fields.has('confirm_model')
      });
    }
    if(success&&form.isConnected)$('#modal').close();
  }catch(error){toast(error.message,'error');}
  finally{button.disabled=false;}
});
