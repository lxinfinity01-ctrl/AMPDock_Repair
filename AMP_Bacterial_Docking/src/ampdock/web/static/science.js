'use strict';
// Scientific declarations are independent records; missing evidence stays unknown.
actions.ppi_profile='记录输入身份与体系';actions.ppi_pae='导入本机 PAE 证据';actions.ppi_validate='独立结构质控';actions.ppi_evidence='补充方法与敏感性证据';
function scientificDimensionHtml(value,title,fallback){
  const section=typeof value==='string'?{label:value}:value||{};
  const details=Array.isArray(section.details)?section.details:section.details?[section.details]:[];
  return '<div class="science-dimension"><dt>'+E(title)+'</dt><dd><strong>'+E(section.label||fallback)+'</strong>'+(details.length?'<details><summary>依据</summary>'+details.map(x=>'<p>'+E(x)+'</p>').join('')+'</details>':'')+'</dd></div>';
}
function scientificPairHtml(pair){
  const profile=pair.scientific_profile||{},blocked=profile.blockers||[],warnings=profile.warnings||[],notes=(profile.input_notes||[{role:profile.role,text:profile.input_note}]).filter(x=>x.text);
  return '<section class="science-profile" aria-label="此组合的检查维度"><dl>'+scientificDimensionHtml(profile.technical,'输入技术检查','需查看结构准备记录')+scientificDimensionHtml(profile.applicability,'体系适用性','尚未声明 · 仅限带限制的探索')+scientificDimensionHtml(profile.identity,'身份与解释依据','尚未声明 · 身份与活性未核实')+'</dl>'+(notes.length?'<details><summary>输入来源与说明</summary>'+notes.map(x=>'<p class="input-source-note"><strong>'+E(x.role==='candidate'?'此候选':'此受体')+'：</strong>'+E(x.text)+'</p>').join('')+'</details>':'')+(blocked.length?'<p class="science-blocker"><strong>必须处理才能运行：</strong>'+blocked.map(E).join('；')+'</p>':'')+(warnings.length?'<details><summary>允许探索但解释受限 · '+warnings.length+' 项</summary><ul>'+warnings.map(x=>'<li>'+E(x)+'</li>').join('')+'</ul></details>':'')+'<div class="header-actions">'+[['candidate','候选'],['receptor','受体']].map(([role,label])=>pair[role+'_input_id']?'<button class="button text small" data-action="ppi-profile" data-id="'+E(pair[role+'_input_id'])+'">核对'+label+'身份与体系</button>':'').join('')+'</div></section>';
}
function scientificSelectedPairHtml(candidateId,receptorId){
  if(!candidateId||!receptorId)return '';
  const pair=(store.data?.readiness?.rows||[]).flatMap(r=>(r.cells||[]).flatMap(c=>c.pairs||[])).find(p=>p.candidate_input_id===candidateId&&p.receptor_input_id===receptorId);
  return scientificPairHtml(pair||{candidate_input_id:candidateId,receptor_input_id:receptorId});
}
function scientificProfileHtml(profile){
  return '<p><strong>'+E(profile.role==='candidate'?'候选':'受体')+' · '+E(profile.label||profile.input_id)+'</strong> · '+E(profile.sequence_length??'未记录')+' aa</p><p class="quiet">保留已登记的完整序列与模型；不会按长度自动选择路线、截短或修复结构。</p>'+scientificPairHtml({scientific_profile:profile})+'<p>PAE：'+E(profile.pae?.label||'未提供，域间相对位置不确定性未核验')+'</p><p>模型来源：'+E(profile.model_source?.label||'见输入准备记录')+' '+E(profile.model_source?.note||'')+'</p><p class="mono">精确输入 SHA-256 '+E(profile.input_sha256||'未记录')+'</p>';
}
let scientificProfileRequest=0,scientificEvidenceRequest=0;
async function showScientificProfile(inputId){
  const studyId=store.studyId,request=++scientificProfileRequest;
  modal('核对输入身份与体系','独立记录声明与证据，保留原始输入和历史结果。','<div class="modal-body" id="science-profile-body">正在读取当前输入…</div>','',true);
  try{
    const [response,tools]=await Promise.all([api('/api/ppi-profiles'),api('/api/scientific-tools').catch(error=>({error:error.message}))]);
    if(store.studyId!==studyId||request!==scientificProfileRequest||!$('#modal').open||!$('#science-profile-body'))return;
    const profile=(response.profiles||[]).find(x=>x.input_id===inputId);if(!profile)throw Error('当前输入记录不存在，请刷新准备情况');
    const declaration=profile.declaration||{},options=(values,current)=>values.map(([v,l])=>'<option value="'+v+'" '+(v===(current||'UNKNOWN')?'selected':'')+'>'+l+'</option>').join('');
    $('#science-profile-body').innerHTML=scientificProfileHtml(profile)+'<details class="evidence-assess"><summary>成熟工具可用性与独立结构质控</summary>'+scientificToolsHtml(tools)+scientificValidationHtml(profile)+'<button class="button" data-action="ppi-validate" data-id="'+E(inputId)+'" data-role="'+E(profile.role)+'">生成此输入的独立质控记录</button><p class="quiet">按本机可用工具执行有界检查，输出另存。工具缺失时记录 NOT_ASSESSED；不会安装、上传、精修或替换输入。</p></details><form id="science-profile-form" data-id="'+E(inputId)+'" data-input="'+E(inputId)+'"><div class="form-grid"><div class="field"><label for="science-form">实际研究实体</label><select id="science-form" name="molecular_form">'+options([['UNKNOWN','尚未核实'],['FULL_LENGTH_PROTEIN','完整蛋白'],['STRUCTURED_PEPTIDE','有可靠折叠模型的肽'],['FLEXIBLE_PEPTIDE','柔性肽 · 需要专门方案']],declaration.molecular_form)+'</select></div><div class="field"><label for="science-context">必要体系条件</label><select id="science-context" name="system_context">'+options([['UNKNOWN','尚未核实'],['ISOLATED_MODEL','明确作为孤立模型探索'],['SOLUBLE_PROTEIN','可溶蛋白'],['MEMBRANE','膜体系 · 需要专门方案'],['NUCLEIC_ACID','核酸体系 · 需要专门方案'],['COFACTOR','必要辅因子 · 需要专门方案']],declaration.system_context)+'</select></div></div><div class="field"><label for="science-source">模型来源类型（需独立核对）</label><select id="science-source" name="model_source_type">'+options([['UNKNOWN','尚未核实 · 不根据备注推断'],['EXPERIMENTAL','实验结构'],['ALPHAFOLD_MONOMER','AlphaFold 单体预测 · B 因子为 pLDDT'],['OTHER_PREDICTED','其他预测 · 不假定 B 因子为 pLDDT']],declaration.model_source_type)+'</select><p class="quiet">记录原始来源与方法依据。自由文本提到 AlphaFold 不会改变 B 因子的含义。</p></div><div class="field"><label for="science-identity">身份依据</label><textarea id="science-identity" name="identity_evidence" rows="3" placeholder="样本身份、序列对应、成熟实体或片段的依据">'+E(declaration.identity_evidence||'')+'</textarea></div><div class="field"><label for="science-activity">活性依据（缺失可留空）</label><textarea id="science-activity" name="activity_evidence" rows="2" placeholder="实验或文献依据；数据库注释和结构置信度不等于抗菌活性">'+E(declaration.activity_evidence||'')+'</textarea></div><div class="field"><label for="science-reviewer">记录人</label><input id="science-reviewer" name="reviewer" required value="'+E(declaration.reviewer||'')+'"></div><div class="field"><label for="science-reason">本次声明依据与适用限制</label><textarea id="science-reason" name="reason" required rows="3">'+E(declaration.reason||'')+'</textarea></div><p class="quiet">未知身份保持未知。柔性肽或必要膜、核酸、辅因子不能经由选择单链而省略；需另行建模。</p><button class="button primary" type="submit">保存独立声明</button></form><details class="evidence-assess"><summary>导入此输入的本机 PAE JSON</summary><p>PAE 评估区域间相对位置的不确定性，不能证明对接界面。矩阵长度一致本身不能证明来源；请核对该输入的完整序列身份与残基顺序。</p><form id="science-pae-form" data-id="'+E(inputId)+'" data-preserve-fields="acknowledge_pae_mapping" data-input="'+E(inputId)+'"><div class="field"><label for="science-pae-file">本机 PAE JSON（最多 20 MiB）</label><input id="science-pae-file" name="pae_file" type="file" accept=".json" required></div><div class="field"><label for="science-pae-reviewer">记录人</label><input id="science-pae-reviewer" name="reviewer" required></div><div class="field"><label for="science-pae-reason">来源与序列映射核对依据</label><textarea id="science-pae-reason" name="reason" required rows="3"></textarea></div><label class="checkbox-label"><input type="checkbox" name="acknowledge_pae_mapping" required>我已核对 PAE 的序列身份与残基顺序，对应当前这一份完整输入；并非只按矩阵长度判断来源。</label><button class="button" type="submit">导入 PAE 并保存来源记录</button></form></details>';
  }catch(error){if(store.studyId===studyId&&request===scientificProfileRequest&&$('#science-profile-body'))$('#science-profile-body').textContent='输入声明读取失败：'+error.message;}
}
function scientificPaePayload(inputId,file,base64,values){
  if(!values.acknowledge_pae_mapping)throw Error('请先核对 PAE 的序列身份与残基顺序，并明确确认映射');
  if(!file||!file.size||file.size>20*1024*1024||!file.name.toLowerCase().endsWith('.json'))throw Error('请选择不超过 20 MiB 的 PAE JSON 文件');
  if(!String(values.reviewer||'').trim()||!String(values.reason||'').trim())throw Error('请记录核对人和 PAE 来源映射依据');
  return {input_id:inputId,file:{name:file.name,content_base64:base64},reviewer:values.reviewer,reason:values.reason,acknowledge_pae_mapping:true};
}
function scientificToolsHtml(capabilities){
  const tools=capabilities.tools||{},modules=capabilities.python_modules||{};
  return '<p><strong>全原子结构验证：'+E(capabilities.all_atom_validation?.status||'NOT_ASSESSED')+'</strong>。工具可用性探测本身未验证任何输入。</p>'+(capabilities.error?'<p>'+E(capabilities.error)+'</p>':'')+'<div class="table-scroll"><table><thead><tr><th>本机能力</th><th>可用性</th><th>范围</th></tr></thead><tbody>'+[['phenix.molprobity','完整原生报告'],['oneline-analysis','完整原生报告'],['clashscore','碰撞分项'],['mp_geometry','键长与键角分项'],['reduce','加氢输出，非完整验证'],['pdbfixer','缺失组分检查，非精修']].map(([name,scope])=>{const item=tools[name]||modules[name];return '<tr><td>'+E(name)+'</td><td>'+(!item?'未探测':item.available?'可调用 · '+E(item.environment||'local'):'未安装或不可调用')+'</td><td>'+scope+'</td></tr>';}).join('')+'</tbody></table></div>';
}
function scientificSensitivityHtml(value){
  const rows=value?.scenarios;if(!Array.isArray(rows)||!rows.length)return '<p>敏感性检查尚未评估（NOT_ASSESSED）。</p>';
  return '<div class="table-scroll"><table><thead><tr><th>全局 top-N</th><th>RMSD 阈值 / Å</th><th>已评估构象</th><th>缺少导出坐标</th><th>簇数</th><th>平均接触 Jaccard</th></tr></thead><tbody>'+rows.map(r=>'<tr>'+[r.top_n,r.cluster_rmsd_angstrom,r.assessed_poses,r.unavailable_top_n_poses,r.cluster_count,r.mean_contact_jaccard].map(v=>'<td>'+E(v??'未评估')+'</td>').join('')+'</tr>').join('')+'</tbody></table></div><p class="quiet">这些统计只覆盖实际可用坐标；参数间相近不证明真实结合。</p>';
}
function scientificPaeSummary(value){
  return ['receptor','candidate'].map(role=>{const item=value?.[role];return '<p><strong>'+(role==='receptor'?'受体':'候选')+' PAE：</strong>'+E(item?.status||'未提供')+(item?.matrix_size?' · 矩阵 '+E(item.matrix_size)+' × '+E(item.matrix_size):'')+(Number.isFinite(item?.mean_pae_angstrom)?' · 平均 '+E(item.mean_pae_angstrom)+' Å':'')+(Number.isFinite(item?.max_pae_angstrom)?' · 最大 '+E(item.max_pae_angstrom)+' Å':'')+(Number.isFinite(item?.long_range_mean_pae_angstrom)?' · 长程平均 '+E(item.long_range_mean_pae_angstrom)+' Å':'')+(item?.reason?' · '+E(item.reason):'')+'</p>';}).join('');
}
function scientificValidationHtml(profile){
  const records=(store.data?.jobs||[]).filter(j=>j.action==='ppi_validate'&&profile.input_sha256&&j.result?.input_sha256===profile.input_sha256).map(j=>j.result);
  return records.length?records.map(r=>'<section class="evidence-assess"><h3>近期独立质控记录 · '+E(r.tool||'无可用工具')+'</h3><p>执行状态 '+E(r.status)+'；全原子验证 '+E(r.all_atom_validation?.status||'NOT_ASSESSED')+'。</p><p>'+E(r.scope||r.reason||'请检查原始工具报告')+'</p>'+[r.report_file,r.stdout_file,r.hydrogen_output_file].filter(Boolean).map(file=>typeof dl==='function'?dl(file,'下载 '+String(file).split('/').pop()):'').join('')+'<details><summary>输入哈希、命令和解释限制</summary><pre class="quality-json">'+E(JSON.stringify(r,null,2))+'</pre></details></section>').join(''):'<p>当前列表尚无此精确输入哈希的独立质控记录；全原子验证保持 NOT_ASSESSED。</p>';
}
function scientificRunIdentityHtml(analysisId){
  const run=(store.data?.ppi_runs||[]).find(r=>r.quality_analysis?.analysis_id===analysisId);if(!run)return '<p class="quiet">运行与精确输入身份请核对完整分析来源记录。</p>';
  return '<section class="evidence-assess"><h3>本次分析的输入与运行范围</h3><p>'+E(run.steps??'未记录')+' 步 · 实际采样区域 '+E((run.swarm_indices||[]).join(', ')||'未记录')+'；步数不是收敛证据，区域比例不是表面积覆盖率。</p>'+['candidate','receptor'].map(role=>{const input=run.inputs?.[role]||{};return '<p><strong>'+(role==='candidate'?'候选':'受体')+'：</strong>'+E(input.label||input.name||'未记录')+' · '+E(input.sequence_length??'未记录')+' aa</p><p class="mono">模型 SHA-256 '+E(run.input_sha256?.[role]||input.sha256||'未记录')+'</p>';}).join('')+'</section>';
}
let scientificBenchmarkRequest=0;
async function showScientificBenchmarks(){
  const studyId=store.studyId,request=++scientificBenchmarkRequest;
  modal('已知参考基准报告','本页读取已保存的基准；执行成功与对接准确率分别评价。','<div class="modal-body" id="science-benchmarks-body">正在读取本任务参考基准…</div>','',true);
  try{const value=await api('/api/ppi-benchmarks');if(store.studyId!==studyId||request!==scientificBenchmarkRequest||!$('#modal').open||!$('#science-benchmarks-body'))return;
    $('#science-benchmarks-body').innerHTML='<p>没有已知天然复合物时，未知姿态之间的 RMSD 不能代替对接准确率。DockQ 不可用时保持未评估，独立几何指标不冒充 DockQ。</p>'+((value.benchmarks||[]).length?value.benchmarks.map(r=>'<section class="evidence-assess"><h3>'+E(r.benchmark_id)+'</h3><p>状态：'+E(r.status)+'。'+E(r.reason||r.scope||'基准适用范围与分子来源见原始报告。')+'</p>'+(r.report_file&&typeof dl==='function'?dl(r.report_file,'下载完整基准报告'):'')+'<details><summary>天然参考、模型来源与具体指标</summary><pre class="quality-json">'+E(JSON.stringify(r,null,2))+'</pre></details></section>').join(''):'<p>本任务尚无已保存的已知参考基准；对接准确率 NOT_ASSESSED。</p>');
  }catch(error){if(store.studyId===studyId&&request===scientificBenchmarkRequest&&$('#science-benchmarks-body'))$('#science-benchmarks-body').textContent='参考基准读取失败：'+error.message;}
}
function scientificRobustnessHtml(value){
  const dims=value?.dimensions||{};
  return '<p>检查已有记录中是否存在可比设计；存在比较不等于结果稳健。当前不会自动扩大计算。</p><div class="table-scroll"><table><thead><tr><th>改变因素</th><th>已保存的可比比较</th><th>受其他变化限制</th><th>状态</th></tr></thead><tbody>'+[['search_seed','搜索随机种子'],['initial_starts','实际起始构象'],['steps','采样步数'],['model_inputs','输入模型构象']].map(([k,l])=>'<tr><td>'+l+'</td><td>'+E(dims[k]?.eligible_comparisons??0)+'</td><td>'+E(dims[k]?.partial_comparisons??0)+'</td><td>'+E(dims[k]?.status||'NOT_ASSESSED')+'</td></tr>').join('')+'</tbody></table></div><p class="quiet">缺少可比记录时保持未评估；同一起点的搜索种子重复不覆盖模型与起点不确定性。</p>';
}
function scientificEvidenceHtml(evidence){
  const e=evidence?.scientific_evidence||evidence||{};
  const values={...e,sampling:e.sampling||e.sampling_design,validation:e.validation||e.external_validation||e.geometry?.external_validation};
  const sections=[['scoring','评分来源与方向'],['pae','预测结构与 PAE'],['geometry','结构几何补充检查'],['sampling','采样设计与覆盖'],['robustness','不同初始条件与模型的比较'],['sensitivity','筛选与聚类敏感性'],['validation','参考验证与外部工具']];
  const text=v=>typeof v==='string'?v:typeof v==='number'?String(v):v?.label||v?.summary||v?.scope||v?.status||'';
  return (typeof credibilityHtml==='function'&&e.credibility?credibilityHtml(e.credibility):'')+'<p>此处独立展示方法与补充证据。原始 DFIRE 分数不等于结合自由能、Kd 或抗菌活性；几何检查也不验证结合。</p><div class="evidence-sections">'+sections.map(([key,label])=>{const value=values[key];const summary=key==='scoring'&&value?[['RECORDED','CONFIRMED'].includes(value.status)?'已记录引擎参数':'来源状态 '+(value.status||'未知'),value.function?'评分函数 '+value.function:'评分函数未明确记录',value.direction?'排序 '+value.direction:'排序方向未知'].join(' · '):key==='pae'&&value?['receptor','candidate'].map(role=>(role==='receptor'?'受体':'候选')+'：'+(value[role]?.status||'未提供')+(value[role]?.reason?' · '+value[role].reason:'')).join('；'):key==='sampling'&&value?(value.design||'采样设计未记录')+' · 实际区域 '+(value.run_regions?.length??value.run_regions??'未知')+' / 生成 '+(value.generated_regions??'未知')+'；区域数比例不等于表面积覆盖率':text(value);return '<section><h3>'+label+'</h3><p>'+E(summary||'未提供 · 当前证据未知')+'</p>'+(key==='pae'?scientificPaeSummary(value):key==='sensitivity'?scientificSensitivityHtml(value):key==='robustness'?scientificRobustnessHtml(value):key==='sampling'?'<p class="quiet">起点种子 '+E(value?.starting_points_seed??'未记录')+' · 搜索种子 '+E(value?.search_seed??'未记录')+'。固定起点只隔离搜索随机性，不能证明不同初始取向或模型下稳健。</p><p class="mono">实际起点指纹 '+E(value?.actual_start_fingerprint||'未记录')+'</p>':'')+(value&&typeof value==='object'?'<details><summary>查看证据与限制</summary><pre class="quality-json">'+E(JSON.stringify(value,null,2))+'</pre></details>':'')+'</section>';}).join('')+'</div>'+(e.latest_assessment?'<section class="evidence-assess"><h3>最近独立补充记录</h3><p>'+E(e.latest_assessment.evidence_id)+' · '+E(e.latest_assessment.created_at)+'</p>'+(e.latest_assessment.files||[]).map(file=>typeof dl==='function'?dl(file,'下载 '+String(file).split('/').pop()):'').join('')+scientificSensitivityHtml(e.latest_assessment.sensitivity)+'<details><summary>补充检查参数、结果与未覆盖范围</summary><pre class="quality-json">'+E(JSON.stringify(e.latest_assessment,null,2))+'</pre></details></section>':'')+(e.limitations?'<p class="interpretation-warning">'+E(Array.isArray(e.limitations)?e.limitations.join('；'):e.limitations)+'</p>':'')+'<details><summary>完整方法证据与来源记录</summary><pre class="quality-json">'+E(JSON.stringify(e,null,2))+'</pre></details>';
}
async function showScientificEvidence(analysisId){
  const studyId=store.studyId,request=++scientificEvidenceRequest;
  modal('方法与补充证据','只读展示已有证据；补充检查需主动提交，结果另存。','<div class="modal-body" id="science-evidence-body">正在读取方法证据…</div>','',true);
  try{
    const evidence=await api('/api/ppi-evidence?analysis='+encodeURIComponent(analysisId));
    if(store.studyId!==studyId||request!==scientificEvidenceRequest||!$('#modal').open||!$('#science-evidence-body'))return;
    $('#science-evidence-body').innerHTML=scientificRunIdentityHtml(analysisId)+scientificEvidenceHtml(evidence)+'<div class="header-actions"><button class="button" data-action="ppi-benchmarks">查看已知参考基准报告</button></div><section class="evidence-assess"><h3>补充有界敏感性检查</h3><p>比较全局 top-N 20 / 40 / 80 与聚类阈值 2 / 4 / 6 Å。只使用本次已存评分及可用坐标；未导出姿态不可据此宣称完成几何验证。检查记录写入独立目录，保留历史分析。</p><button class="button" data-action="ppi-evidence-assess" data-analysis="'+E(analysisId)+'">生成独立补充检查记录</button><p class="quiet">这不会启动新的对接或更改筛查阈值来放行结果。完成后重新打开本页查看证据。</p></section>';
  }catch(error){if(store.studyId===studyId&&request===scientificEvidenceRequest&&$('#science-evidence-body'))$('#science-evidence-body').textContent='方法证据读取失败：'+error.message;}
}
document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');if(!el||el.disabled)return;
  if(el.dataset.action==='ppi-benchmarks')showScientificBenchmarks();
  if(el.dataset.action==='ppi-validate'){el.disabled=true;try{const ok=await submit('ppi_validate',{input_id:el.dataset.id,role:el.dataset.role,tool:'auto'});if(ok&&el.isConnected)el.textContent='已提交独立质控 · 完成后查看任务日志与数据报告';}finally{if(el.isConnected)el.disabled=false;}}
  if(el.dataset.action==='ppi-profile')showScientificProfile(el.dataset.id);
  if(el.dataset.action==='ppi-evidence')showScientificEvidence(el.dataset.analysis);
  if(el.dataset.action==='ppi-evidence-assess'){el.disabled=true;const studyId=store.studyId;const ok=await submit('ppi_evidence',{analysis_id:el.dataset.analysis,top_n_values:[20,40,80],cluster_thresholds:[2,4,6]});if(store.studyId===studyId&&el.isConnected){el.disabled=false;if(ok)el.textContent='已提交 · 完成后重新打开方法证据';}}
});
document.addEventListener('submit',async event=>{
  const form=event.target;if(form.id!=='science-profile-form')return;event.preventDefault();const fields=Object.fromEntries(new FormData(form)),button=form.querySelector('button[type="submit"]');button.disabled=true;
  if(await submit('ppi_profile',{input_id:form.dataset.input,...fields}))$('#modal').close();else if(form.isConnected)button.disabled=false;
});

document.addEventListener('submit',async event=>{
  const form=event.target;if(form.id!=='science-pae-form')return;event.preventDefault();const studyId=store.studyId,fields=new FormData(form),file=fields.get('pae_file'),values={reviewer:fields.get('reviewer'),reason:fields.get('reason'),acknowledge_pae_mapping:fields.has('acknowledge_pae_mapping')},button=form.querySelector('button[type="submit"]');
  try{scientificPaePayload(form.dataset.input,file,'',values);button.disabled=true;const base64=await new Promise((resolve,reject)=>{const reader=new FileReader();reader.onload=()=>resolve(String(reader.result).split(',')[1]);reader.onerror=()=>reject(Error('本机 PAE 文件读取失败'));reader.readAsDataURL(file);});if(store.studyId!==studyId)return;if(await submit('ppi_pae',scientificPaePayload(form.dataset.input,file,base64,values)))$('#modal').close();}catch(error){toast(error.message,'error');}finally{if(store.studyId===studyId&&form.isConnected)button.disabled=false;}
});
