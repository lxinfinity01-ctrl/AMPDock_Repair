'use strict';
// Read-only interpretation of existing results. Never exports or launches models.
function resultInterpretationData(run,scores){
  if(run?.status!=='COMPLETED')throw Error('本次计算尚未完成，不能按完成结果解读。');
  if(run.engine_version!=='0.9.4')throw Error('该引擎版本的评分规则尚未核对，请查看原始报告。');
  const models=Array.isArray(run.models)?run.models:[],seenModels=new Set();
  for(const m of models){if(!Number.isInteger(m.native_index)||m.native_index<0||seenModels.has(m.native_index)||!Number.isFinite(m.dfire_score))throw Error('已导出构象的编号或评分记录无效。');seenModels.add(m.native_index);}
  const exported=[...models].sort((a,b)=>b.dfire_score-a.dfire_score||a.native_index-b.native_index);
  let ranked=null;
  if(scores!==null){
    if(!Array.isArray(scores)||!scores.length||scores.length>100000)throw Error('原始评分为空或格式无效。');
    const seen=new Set();
    for(const s of scores){if(!Number.isInteger(s.pose_index)||s.pose_index<0||seen.has(s.pose_index)||!Number.isFinite(s.dfire_score))throw Error('原始评分含重复编号或无效数值。');seen.add(s.pose_index);}
    ranked=[...scores].sort((a,b)=>b.dfire_score-a.dfire_score||a.pose_index-b.pose_index);
    const scoreMap=new Map(scores.map(s=>[s.pose_index,s.dfire_score]));
    if(models.some(m=>!scoreMap.has(m.native_index)||Math.abs(m.dfire_score-scoreMap.get(m.native_index))>1e-7))throw Error('已导出构象与原始评分不一致，请核查对应运行文件。');
  }
  const known=models.filter(m=>Number.isInteger(m.ca_pairs_below_2_5_angstrom)&&m.ca_pairs_below_2_5_angstrom>=0);
  return {scored_count:ranked?.length??null,exported_count:models.length,best_scored:ranked?.[0]||null,best_exported:exported[0]||null,
    best_exported_raw_rank:ranked&&exported.length?1+ranked.filter(s=>s.dfire_score>exported[0].dfire_score).length:null,
    best_scored_exported:ranked?models.some(m=>m.native_index===ranked[0].pose_index):null,
    top_scored:ranked?.slice(0,5)||[],top_exported:exported.slice(0,3),
    bone_check:{known:known.length,zero:known.filter(m=>m.ca_pairs_below_2_5_angstrom===0).length}};
}
function resultInterpretationHtml(run,data){
  const fmt=v=>Number.isFinite(v)?v.toFixed(5):'未记录',candidate=run.inputs?.candidate||{},receptor=run.inputs?.receptor||{};
  const scoreRows=data.top_scored.map(s=>'<tr><td>'+s.pose_index+'</td><td>'+fmt(s.dfire_score)+'</td><td>'+(run.models.some(m=>m.native_index===s.pose_index)?'已导出，可查看':'尚未导出，未检查三维结构')+'</td></tr>').join('');
  const exportedRows=data.top_exported.map(m=>'<tr><td>'+m.native_index+'</td><td>'+fmt(m.dfire_score)+'</td><td><button class="button small" data-action="ppi-preview" data-id="'+E(run.run_id)+'" data-index="'+m.native_index+'">预览 '+m.native_index+'</button></td></tr>').join('');
  const note=/ul15/i.test(candidate.reason||'')?'候选参考记录提示核糖体蛋白 uL15，尚不能直接认定为成熟抗菌肽。':'候选的分子身份与抗菌活性仍需依据来源及实验核实。';
  const body=dockingInterpretationHtml(null,null,{details:false,title:'当前结果解读'})+'<div class="header-actions"><button class="button primary" data-action="ppi-analyze" data-id="'+E(run.run_id)+'">完成筛选与质量评估</button><button class="button" data-action="ppi-standard">查看统一判读标准</button></div><div class="interpretation-conclusion"><strong>计算已完成；结合能力尚未判定</strong><p>本次为候选 '+E(candidate.sequence_length??'未记录')+' aa 与受体 '+E(receptor.sequence_length??'未记录')+' aa 的结构试算。已获得 '+data.exported_count+' 个导出构象；它们提供可能的空间姿态，不能据此确认能够结合、抑制靶蛋白或产生抗菌作用。</p></div>'+
  '<h3>这张表的三列怎么看</h3><dl class="interpretation-terms"><dt>原生编号</dt><dd>软件保存构象的标识，编号 0 不是第一名，10 个构象也不是 10 次独立重复。</dd><dt>DFIRE 原始评分</dt><dd>按本版本规则，同一体系及设置下分数较高者优先比较。分值不是结合自由能，没有据此判定“结合良好”的通用合格线，也不能直接与其他软件分值比较。</dd><dt>Cα 距离小于 2.5 Å 的对数</dt><dd>粗略骨架重叠指标。0 表示这项检查没有触发，不代表全原子无碰撞、存在合理氢键或结合稳定。</dd></dl>'+
  '<h3>本次实际发现</h3><ul><li>'+E(data.scored_count===null?'原始评分未读取，不能给出全部采样结果的最高分或排名。':'原始文件有 '+data.scored_count+' 条评分，网页已导出 '+data.exported_count+' 个构象。原生编号不是得分排名，不能把导出的 '+data.exported_count+' 个文件直接当作前 '+data.exported_count+' 名。')+'</li>'+
  (data.best_exported?'<li>已导出构象中，'+data.best_exported.native_index+' 号得分最高：<strong>'+fmt(data.best_exported.dfire_score)+'</strong>'+(data.best_exported_raw_rank?'，按原始评分比较位于第 '+data.best_exported_raw_rank+' 位（并列同位）':'')+'。这是分值比较，尚未经过聚类和界面验证。</li>':'<li>没有可用于比较的导出构象评分。</li>')+
  (data.best_scored?'<li>全部原始评分中，'+data.best_scored.pose_index+' 号最高：<strong>'+fmt(data.best_scored.dfire_score)+'</strong>。'+(data.best_scored_exported?'该构象已导出，但最高分不等于真实结合构象。':'该构象尚未导出并检查坐标，不能直接宣布为最可靠模型。')+'</li>':'')+
  '<li>'+E(data.bone_check.known?data.bone_check.known+' 个构象记录了骨架检查，其中 '+data.bone_check.zero+' 个的该计数为 0。尚未完成全原子碰撞和界面质量判断。':'骨架重叠计数未记录，不能当作检查通过。')+'</li><li>'+E(note)+'</li></ul>'+
  (exportedRows?'<h3>已导出构象中得分较高的条目</h3><div class="table-scroll"><table><thead><tr><th>原生编号</th><th>本次评分</th><th>查看结构</th></tr></thead><tbody>'+exportedRows+'</tbody></table></div>':'')+
  (scoreRows?'<details class="target-advanced"><summary>查看全部原始评分中的前五项</summary><p>这里只做本次文件内的数值排序，未进行聚类或可靠性评估；未导出的条目不能直接预览。</p><div class="table-scroll"><table><thead><tr><th>原生编号</th><th>本次评分</th><th>坐标情况</th></tr></thead><tbody>'+scoreRows+'</tbody></table></div></details>':'')+
  '<h3>下一步怎样形成研究结论</h3><ol><li>核对候选分子身份、预测结构质量和具体受体的生物学背景。</li><li>按适当策略导出候选构象，检查全原子碰撞，进行去重、聚类及结合界面分析。</li><li>结合本次仅局部采样的范围，设计必要的补充采样、独立重复及对照；要判断抑制或抗菌作用仍需相应实验。</li></ol>'+
  '<details class="target-advanced"><summary>结果包中的文件分别有什么用</summary><ul><li>scores.json：原始采样评分，用于核对全部分值。</li><li>swarm_0/lightdock_*.pdb：已导出的复合物构象，用于三维结构检查。</li><li>receptor.pdb / ligand.pdb：本次受体与候选输入。</li><li>setup.json / native_commands.json / simulation.log：参数、实际命令及执行日志，用于方法复核。</li><li>report.json / report.md：本次汇总记录；其完成状态不代表完成结合机制验证。</li></ul></details>'+
  '<p class="quiet">本次解读只读取已有结果，不修改原始文件，不重新计算。评分方向依据 <a href="https://github.com/lightdock/lightdock/blob/0.9.4/lightdock/util/analysis.py" target="_blank" rel="noopener noreferrer">LightDock 0.9.4 官方排序实现</a>。</p>';
  return body;
}
async function showResultInterpretation(id){
  const studyId=store.studyId,run=store.data.ppi_runs.find(r=>r.run_id===id);if(!run)return;
  if(run.quality_analysis){await showQuality(id);return;}
  if((run.swarm_indices||[0]).length>1){modal('多区域结果需要质量评估','','<div class="modal-body"><p>本次多区域计算已完成，质量评估尚未完成。请先筛选和分析构象，再查看区域排名、聚类、碰撞及重复一致性。</p><button class="button primary" data-action="ppi-analyze" data-id="'+E(id)+'">筛选与质量评估</button></div>','',true);return;}
  const marker='interpretation-'+id;
  modal('本次结果解读','', '<div class="modal-body" id="'+E(marker)+'"><p>正在读取本次原始评分…</p></div>','',true);
  let scoreData=null,scoreWarning='';
  try{
    const file='results/ppi_runs/'+id+'/scores.json';
    if(run.files?.includes(file))scoreData=await api('/api/download?study='+encodeURIComponent(studyId)+'&file='+encodeURIComponent(file));
    else scoreWarning='未找到本次原始评分文件，仅能解读已记录的导出构象。';
  }catch(error){scoreWarning='原始评分未读取：'+error.message;}
  if(store.studyId!==studyId||!$('#modal').open||!$('#'+marker))return;
  try{
    const data=resultInterpretationData(run,scoreData);
    $('#'+marker).innerHTML=(scoreWarning?'<p class="interpretation-warning">'+E(scoreWarning)+'</p>':'')+resultInterpretationHtml(run,data);
  }catch(error){$('#'+marker).innerHTML='<p class="interpretation-warning">'+E(error.message)+'</p><p>本页不会把缺失或不一致的数据当作正常结果。请查看原始文件和运行记录。</p>';}
}
document.addEventListener('click',async event=>{const el=event.target.closest('[data-action]');if(el?.dataset.action!=='ppi-interpretation'||el.disabled)return;try{await showResultInterpretation(el.dataset.id);}catch(error){toast(error.message,'error');}});
