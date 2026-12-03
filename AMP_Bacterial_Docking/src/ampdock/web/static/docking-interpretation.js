'use strict';
// Decisions come from the Python evaluator; these functions only present them.
function dockingStandardHtml(spec){
  if(!spec)return '<p class="interpretation-warning">判读标准未读取，不能据此判定通过。</p>';
  return '<details class="docking-standard"><summary>'+E(spec.name)+' · 查看判定依据</summary><div class="table-scroll"><table><thead><tr><th>当前判断</th><th>后续行动</th></tr></thead><tbody>'+spec.levels.map(l=>'<tr><td><span class="docking-badge '+E(l.tone)+'">'+E(l.label)+'</span></td><td>'+E(l.next)+'</td></tr>').join('')+'</tbody></table></div><ol>'+spec.rules.map(r=>'<li>'+E(r)+'</li>').join('')+'</ol><p>'+E(spec.scope)+'</p><p>'+E(spec.unmeasured)+'</p><p class="quiet">'+spec.sources.map(s=>'<a href="'+E(s.url)+'" target="_blank" rel="noopener noreferrer">'+E(s.label)+'</a>').join(' · ')+' · '+E(spec.version)+'</p></details>';
}
function dockingInterpretationHtml(value,spec,{title='当前结果解读',details=true,context=''}={}){
  const p=value||{code:'PENDING',label:'证据不足，待评估',tone:'gray',reasons:['尚未完成统一质量判读。'],next:'先完成构象筛选与质量评估。'};
  const reasons=p.reasons||[],extra=reasons.slice(2);
  return '<section class="docking-interpretation '+E(p.tone)+'" aria-label="'+E(title)+'"><div class="docking-verdict"><strong>'+E(title)+'</strong><span class="docking-badge '+E(p.tone)+'">'+E(p.label)+'</span></div><ul>'+reasons.slice(0,2).map(r=>'<li>'+E(r)+'</li>').join('')+'</ul><p><strong>下一步：</strong>'+E(p.next)+'</p>'+(extra.length||context?'<details class="interpretation-details"><summary>完整依据与范围</summary>'+(extra.length?'<ul>'+extra.map(r=>'<li>'+E(r)+'</li>').join('')+'</ul>':'')+(context?'<p>'+E(context)+'</p>':'')+'</details>':'')+'</section>'+(details?dockingStandardHtml(spec):'');
}
function dockingInterpretationMarkdown(value,spec){
  if(!value||!spec)return '统一解读尚未读取，请先完成质量评估。';
  return ['## 统一结果解读',spec.version,'当前判断：'+value.label,...value.reasons.map(r=>'- '+r),'','下一步：'+value.next,'','### 统一判读规则',...spec.rules.map(r=>'- '+r),'',spec.scope,spec.unmeasured,...spec.sources.map(s=>'- ['+s.label+']('+s.url+')')].join('\n');
}
let dockingStandardRequest=0;
document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');if(el?.dataset.action!=='ppi-standard')return;
  const request=++dockingStandardRequest;
  modal('对接结果统一判读标准','','<div class="modal-body" id="docking-standard-body">正在读取判读标准…</div>','',true);
  try{const spec=await api('/api/ppi-interpretation-standard');if(request===dockingStandardRequest&&$('#modal').open&&$('#docking-standard-body')){$('#docking-standard-body').innerHTML=dockingStandardHtml(spec);$('#docking-standard-body details').open=true;}}
  catch(error){if($('#docking-standard-body'))$('#docking-standard-body').textContent='判读标准读取失败：'+error.message;}
});

// Shared native score labels; no comparison between engines.
function engineName(r){return r.engine_id==='haddock3_wsl'?'HADDOCK3':'LightDock';}
function nativeScore(m){return m.native_score??m.dfire_score;}
function nativeScoreLabel(m){return m.native_score_spec?.name||'DFIRE';}
function nativeScoreText(m){const score=nativeScore(m);return Number.isFinite(score)?score.toFixed(5):'未评估';}
function engineRunSummary(r){return r.engine_id==='haddock3_wsl'?'刚体 '+(r.parameters?.sampling??'未记录')+' · 最小化 '+(r.parameters?.select??'未记录')+' · 种子 '+(r.seed??'未记录')+' · 无MD':(r.swarm_indices?.length||1)+' 个采样区域 · '+r.steps+' 步';}
