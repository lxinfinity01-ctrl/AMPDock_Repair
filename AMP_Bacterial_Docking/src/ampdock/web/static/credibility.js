'use strict';
actions.ppi_model_validate='独立构象成熟质控';actions.ppi_review_export='导出可信度报告';
const evidenceStatusLabels={RUNNING:'检查进行中',COMPLETED:'检查执行完成',PARTIAL:'部分完成',FAILED:'执行失败',TIMED_OUT:'超时',CANCELLED:'已取消',NOT_ASSESSED:'未评估',RECORDED:'已有比较记录',UNAVAILABLE:'记录不可用'};
function evidenceStatus(v){return evidenceStatusLabels[v]||v||'未评估';}
function credibilityHtml(e){
 if(!e)return '<p class="interpretation-warning">可信度证据尚未读取；不能按检查通过处理。</p>';
 const g=e.geometry,q=e.mature_qc,c=e.comparison,problem=['FAILED','TIMED_OUT','CANCELLED','PARTIAL'].includes(q.status);
 return '<section class="credibility-summary" aria-label="结果证据状态"><div class="credibility-stages">'+
 '<div><strong>几何初筛</strong><span>'+E(g.counts.CANDIDATE)+' / '+E(g.assessed)+' 个候选</span></div>'+
 '<div class="'+(problem?'evidence-problem':'')+'"><strong>成熟质控</strong><span>'+E(evidenceStatus(q.status))+'</span><span>工具完成 '+E(q.complete??'未评估')+' / '+E(q.total??'未评估')+'</span></div>'+
 '<div><strong>重复与方法比较</strong><span>'+E(evidenceStatus(c.status))+'</span></div>'+
 '<div><strong>本配对预测准确性</strong><span>'+E(evidenceStatus(e.reference_validation.status))+'</span></div></div>'+
 (problem?'<p class="interpretation-warning" role="status">成熟质控'+E(evidenceStatus(q.status))+'。'+E(q.reason||q.execution_failure?.reason||'具体失败及已完成指标见构象表与原始记录。')+'</p>':'')+
 '<p>工具执行完成与满足项目继续条件分别评价；均不证明真实结合。满足继续条件：'+E(q.eligible??'未评估')+' 个。</p>'+
 '<details><summary>比较范围与仍缺少的证据</summary><p>'+E(c.design||c.reason||'尚无可比较记录')+'</p>'+
 (c.compared_pairs!=null?'<p>比较 '+E(c.compared_pairs)+' 对代表；涉及 '+E(c.compared_runs)+' 次其他运行；最大接触对 Jaccard '+E(c.max_contact_pair_jaccard??'未评估')+'。这些数值不等于结合概率或已验证共同界面。</p>':'')+
 '<p>'+E(c.scope||'')+'</p><p>'+E(e.reference_validation.reason)+'</p>'+(e.reference_validation.method_examples||[]).map(b=>'<p>方法示例 '+E(b.benchmark_id)+'：'+E(b.scope)+'</p><p>'+ (b.top_n||[]).map(t=>'Top-'+E(t.n)+'：原生接触恢复最佳 '+E(t.best_contact_recovery?.value??'未评估')+'；评分第一模型配体主链RMSD '+E(t.top_ranked_metrics?.receptor_fit_ligand_backbone_rmsd_angstrom??'未评估')+' Å').join('；')+'</p>'+(b.download_url?'<a class="button small" href="'+E(b.download_url)+'">下载方法示例原始评价</a>':'')).join('')+'</details>'+
 (q.report_file?'<div class="header-actions">'+dl(q.report_file,'查看本次独立质控记录')+'</div>':'')+
 (e.missing_files?.length?'<p class="interpretation-warning">原归档有 '+E(e.missing_files.length)+' 个未生成或缺失文件，已停止提供其下载入口；原失败记录保留。</p>':'')+'</section>';
}
function credibilityGroupHtml(data){return data.rows.filter(x=>x.report?.evidence_summary).map(x=>'<details class="result-evidence-state" '+(['FAILED','PARTIAL','TIMED_OUT'].includes(x.report.evidence_summary.mature_qc.status)?'open':'')+'><summary>成熟质控与证据状态 · '+E(x.run.run_id)+'</summary>'+credibilityHtml(x.report.evidence_summary)+'</details>').join('');}
function poseMatureHtml(p){
 if(!p)return '<span>未评估</span>';
 const yes=p.continuation_eligible===true?'满足':p.continuation_eligible===false?'不满足':'未评估';
 const metrics=Object.entries(p.metrics||{}),labels={clashscore:'MolProbity clashscore',ramachandran_outliers_percent:'Ramachandran异常 / %',ramachandran_favored_percent:'Ramachandran有利 / %',rotamer_outliers_percent:'侧链构象异常 / %',cbeta_outliers:'Cβ异常数',rms_bonds_angstrom:'键长RMS / Å',rms_angles_degrees:'键角RMS / °',molprobity_score:'MolProbity score'};
 return '<strong>'+E(p.mature_label||evidenceStatus(p.mature_status))+'</strong><span class="subline">'+E(p.evidence_label||'')+'</span><span class="subline">项目继续条件：'+yes+'</span><details><summary>原生指标与检查范围</summary><p>'+E(p.mature_reason)+'</p>'+(metrics.length?'<dl class="qc-metrics">'+metrics.map(([k,v])=>'<div><dt>'+E(labels[k]||k)+'</dt><dd>'+E(v)+'</dd></div>').join(''):'<p>尚无完整可用指标。</p>')+'<p>继续条件沿用现有规则，不是所有质量指标合格或结合证据。</p></details>';
}
function validationIssuesHtml(){const bad=(store.data.validation_reviews||[]).filter(v=>!v.input_sha256&&v.compute_status==='UNAVAILABLE');return bad.map(v=>'<section class="panel evidence-problem"><h2>补充验证记录不可用</h2><p>'+E(v.id)+'：'+E(v.reason)+'</p><p>无法核实输入归属，暂不计入任何具体组合的验证证据。</p></section>').join('');}
document.addEventListener('click',async event=>{
 const el=event.target.closest('[data-action]');if(!el||el.disabled)return;
 if(!['ppi-model-validate','ppi-review-export'].includes(el.dataset.action))return;
 const action=el.dataset.action==='ppi-model-validate'?'ppi_model_validate':'ppi_review_export';el.disabled=true;
 try{const ok=await submit(action,{analysis_id:el.dataset.analysis});if(ok&&el.isConnected)el.textContent=action==='ppi_model_validate'?'已提交独立质控；完成后重新打开评估':'已提交导出；完成后在任务日志下载报告';}finally{if(el.isConnected)el.disabled=false;}
});
