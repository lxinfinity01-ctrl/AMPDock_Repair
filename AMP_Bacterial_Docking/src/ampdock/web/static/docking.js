'use strict';
pages.docking='对接计算';
actions.ppi_upload='完整结构准备'; actions.ppi_check='对接引擎检查'; actions.ppi_run='蛋白对接计算'; actions.ppi_batch='组合串行计算';

function ppiCurrentEngineId(){return store.ppiEngineId||'lightdock_wsl';}
function ppiCurrentEngine(){return store.data.ppi_engines?.[ppiCurrentEngineId()]||store.data.ppi_engine||{};}
function ppiEngineOptions(current){return ['lightdock_wsl','haddock3_wsl'].map(id=>{const e=store.data.ppi_engines?.[id]||(id==='lightdock_wsl'?store.data.ppi_engine:{});return '<option value="'+id+'" '+(id===current?'selected':'')+'>'+ (id==='lightdock_wsl'?'LightDock':'HADDOCK3')+(e?.available?' · 就绪':' · 待验收')+'</option>';}).join('');}
function ppiEngineSelector(){const e=ppiCurrentEngine();return '<div class="field"><label for="ppi-engine-current">计算方法</label><select id="ppi-engine-current">'+ppiEngineOptions(ppiCurrentEngineId())+'</select></div>'+(store.data.external_calculation?'<p class="interpretation-warning">'+E(store.data.external_calculation.message)+'</p>':'');}
function ppiMethodFields(id){if(id!=='haddock3_wsl')return lightdockPurposeFields();return '<p id="ppi-haddock-summary">刚体盲对接200个模型 · 最小化20个 · 无MD</p><div class="form-grid"><div class="field"><label>刚体模型数<input type="number" name="sampling" min="1" max="2000" value="200" required></label></div><div class="field"><label>最小化模型数<input type="number" name="select" min="1" max="100" value="20" required></label></div></div><details class="target-advanced"><summary>种子、核心与重复</summary><div class="form-grid"><div class="field"><label>基础随机种子<input type="number" name="seed" min="0" max="2147480000" value="917" required></label></div><div class="field"><label>CPU核心<input type="number" name="ncores" min="1" max="4" value="4" required></label></div><div class="field"><label>不同种子运行次数<input type="number" name="replicates" min="1" max="3" value="1" required></label></div></div><div class="field"><label>端基假设<select name="terminal_state"><option value="FREE_CHARGED">游离带电端基 NH3+ / COO−</option><option value="NEUTRAL">中性端基 NH / CO</option></select></label></div><p>重复种子依次增加1000；单次最长24小时。端基为建模假设，须与实际样品核对。</p></details><label class="checkbox-label"><input type="checkbox" name="acknowledge_exploratory" required>本次为探索性计算，结果不能证明结合或抗菌活性。</label>';}
function ppiPurposeFields(){const id=ppiCurrentEngineId();return '<div class="field"><label for="ppi-method">计算方法</label><select id="ppi-method" name="engine_id">'+ppiEngineOptions(id)+'</select></div><div id="ppi-method-fields">'+ppiMethodFields(id)+'</div>';}

const ppiStatus={RUNNING:'计算中',COMPLETED:'计算与构象导出完成',FAIL:'失败',TIMED_OUT:'超时，保留部分输出',CANCELLED:'已停止'};

function docking(){
  const d=store.data,e=ppiCurrentEngine(),inputs=d.ppi_inputs||[],runs=d.ppi_runs||[];
  const running=runs.find(r=>r.status==='RUNNING');
  const active=d.jobs.find(j=>['engine_trial','ppi_run','ppi_batch','ppi_analyze','ppi_figure'].includes(j.action)&&['QUEUED','RUNNING'].includes(j.status))||(running?{status:'RUNNING',external:true,run_id:running.run_id,engine_id:running.engine_id,message:'本机对接计算中 · '+(typeof resultRunLabel==='function'?resultRunLabel(running):running.run_id),progress:{seconds:Math.max(0,Math.round((Date.now()-Date.parse(running.started_at))/1000)),log_file:'results/ppi_runs/'+running.run_id+'/runner.log'}}:null);
  return header('蛋白–蛋白对接','准备双方完整三维结构，运行本机探索性计算，查看并下载真实构象。',
    `<button class="button" data-action="ppi-check">检查引擎</button><button class="button" data-action="ppi-example" ${!e.installed||active?'disabled':''}>运行官方验证</button><button class="button primary" data-action="ppi-start" ${!e.available||active?'disabled':''}>选择单组计算</button>${d.readiness?.batch_execution_available?`<button class="button" data-action="ppi-batch" ${!e.available||active?'disabled':''}>勾选组合，串行计算</button>`:''}`,'LOCAL PROTEIN DOCKING','docking')+
    ppiEngineSelector()+unifiedPreparationPanel()+
    `<p class="compact-status">${pill(e.available?(e.name||'LightDock')+' · 探索性可用':e.message||'等待引擎验收',e.available?'green':'orange')}</p>`+
    `<div class="metrics">${metric('候选完整结构',inputs.filter(x=>x.role==='candidate').length,'个','与导入序列逐残基核对','sequence')}${metric('受体完整结构',inputs.filter(x=>x.role==='receptor').length,'个','与靶点参考序列核对','target')}${metric('研究计算完成',runs.filter(x=>x.status==='COMPLETED'&&x.mode==='EXPLORATORY_PPI').length,'次','官方验证单独记录','cpu')}${metric('真实构象',runs.reduce((n,r)=>n+(r.quality_analysis?.selected_count||r.model_count||0),0),'个','仅统计已导出并校验的坐标','structure',true)}</div>`+
    `<section class="panel"><div class="panel-header"><div><h2>已登记的完整结构${helpButton('docking')}</h2></div><div class="header-actions"><button class="button" data-action="ppi-import-candidate">准备候选 PDB</button><button class="button" data-action="ppi-import-receptor">准备受体 PDB</button></div></div><div class="engine-details">${inputs.length?`<details><summary>模型与准备记录 · ${inputs.length}</summary><div class="table-scroll"><table><thead><tr><th>角色 / 关联对象</th><th>完整长度</th><th>结构与来源</th><th>准备记录</th></tr></thead><tbody>${inputs.map(x=>`<tr><td><strong>${x.role==='candidate'?'候选':'受体'}</strong><span class="subline">${E(x.label)}</span></td><td>${E(x.sequence_length)} aa<span class="subline">完整序列一致</span></td><td>${dl(x.path,x.name)}<span class="subline">${E(x.source)}</span></td><td>${E(x.reviewer)} ${helpButton('input_record',x.input_id)}<button class="button text small" data-action="ppi-profile" data-id="${E(x.input_id)}">核对身份与体系</button></td></tr>`).join('')}</tbody></table></div></details>`:empty('还没有已准备的完整 PDB','候选和受体各准备一个结构后，即可选择双方运行。','structure')}</div></section>`+
    (active?`<section class="panel"><div class="panel-header"><div><h2>计算任务${active.status==='QUEUED'?'排队中':'运行中'}</h2><p>${E(active.message||'正在启动本机计算')}</p></div>${active.external?(active.engine_id==='haddock3_wsl'?'<button class="button" data-action="ppi-stop-run" data-id="'+E(active.run_id)+'">请求停止</button>':''):`<button class="button" data-action="engine-cancel" data-id="${E(active.job_id)}">请求停止</button>`}</div><div class="engine-details">${active.progress?.pair_count?`串行队列 · 第 ${E(active.progress.pair_index)} / ${E(active.progress.pair_count)} 组。`:""}当前阶段已运行 ${E(active.progress?.seconds||0)} 秒；使用 ${E(active.progress?.ncores||1)} 个 CPU 核心。${active.progress?.log_file?dl(active.progress.log_file,'下载当前日志'):''}</div></section>`:'')+
    `<section class="panel"><div class="panel-header"><div><h2>结果与真实构象${helpButton('results')}</h2></div></div>${runs.length?`<div class="table-scroll"><table><thead><tr><th>运行</th><th>状态</th><th>输入</th><th>坐标 / 耗时</th><th>操作</th></tr></thead><tbody>${runs.map(r=>`<tr><td><strong>${r.mode==='OFFICIAL_EXAMPLE'?engineName(r)+' 官方流程验证':engineName(r)+' 探索性蛋白对接'}</strong><span class="subline mono">${E(r.run_id)}</span></td><td>${pill(ppiStatus[r.status]||r.status,r.status==='COMPLETED'?'green':'orange')}<span class="subline">${E(r.error||engineRunSummary(r))}</span></td><td>${E(r.inputs?.candidate?.label)}<span class="subline">受体：${E(r.inputs?.receptor?.label)}</span></td><td>${E(r.model_count||0)} 个<span class="subline">${E(r.seconds??'—')} 秒</span></td><td><button class="button text small" data-action="ppi-results" data-id="${E(r.run_id)}">查看构象与日志</button></td></tr>`).join('')}</tbody></table></div>`:empty('等待第一次真实计算','先运行官方验证，再使用已准备的研究结构。','cpu')}</section>`;
}

function ppiImportDialog(role,linkedId=''){
  const candidate=role==='candidate',rows=candidate?(store.data.candidates||[]):(store.data.targets||[]).filter(r=>r.target_class==='PROTEIN');
  const key=candidate?'candidate_id':'target_id';
  const selectedId=linkedId||(rows.length===1?rows[0][key]:'');
  const sources=[...new Map((store.data.structures||[]).filter(x=>x.file).map(x=>[x.file,x])).values()];
  if(!rows.length){modal('先登记'+(candidate?'候选序列':'具体靶点'),'结构必须关联到当前任务的完整序列。','<div class="modal-body"><p>'+(candidate?'请先导入完整候选序列。':'请先登记靶点名称或编号、蛋白类型及受体自身的完整序列。')+'</p><a class="button primary" href="#'+(candidate?'sequences':'targets')+'" data-action="close-readiness">前往登记</a></div>');return;}
  modal(candidate?'准备候选完整结构':'准备受体完整结构','保存前重新核对全长序列、原子完整性与体系条件；不自动预测或修复。',
    '<div class="modal-body"><form id="ppi-import-form" data-id="'+role+'" data-preserve-fields="role'+(selectedId?',linked_id':'')+'"><input type="hidden" name="role" value="'+role+'"><div class="field"><label for="ppi-link">'+(candidate?'关联候选序列':'关联靶点')+'</label><select id="ppi-link" name="linked_id" required><option value="">请选择具体对象</option>'+rows.map(r=>{const id=r[key];return '<option value="'+E(id)+'" '+(id===selectedId?'selected':'')+'>'+E(candidate?((store.data.readiness?.rows||[]).find(x=>x.candidate_id===id)?.label||r.original_id||id)+' · '+r.sequence_length+' aa':r.target_name+' · '+(r.organism||'物种未登记')+' · '+(r.strain||'菌株未登记'))+'</option>';}).join('')+'</select></div>'+(!candidate?'<p class="inline-note">受体参考序列应填写靶蛋白自身的完整序列。缺少时请先到<a href="#targets" data-action="close-readiness">靶点登记</a>补充，候选序列不能代替受体序列。</p>':'')+
    '<div class="field"><label for="ppi-file">上传完整结构（PDB / mmCIF）</label><input type="file" id="ppi-file" name="file" accept=".pdb,.cif,.mmcif"><p>选择含原子坐标的结构文件。mmCIF 需核对链和组分。</p>'+inputExample('structure-input-guide.txt','下载结构填写说明')+'</div>'+
    (sources.length?'<details class="target-advanced"><summary>使用当前任务已下载的数据库结构</summary><div class="field"><label for="ppi-source">选择原始结构文件（与上传二选一）</label><select id="ppi-source" name="source_path"><option value="">请选择已下载文件</option>'+sources.map(x=>'<option value="'+E(x.file)+'">'+E(x.pdb_id)+' · '+E(x.file)+'</option>').join('')+'</select></div></details>':'')+
    '<button type="button" class="button" data-action="ppi-inspect-source">查看所选文件的链与组分</button><p class="quiet">mmCIF 可先只读查看各条链及缺失残基；查看不会登记输入或启动计算。</p><div id="ppi-source-inspection" aria-live="polite"></div>'+
    '<details class="target-advanced" id="ppi-chain-settings"><summary>mmCIF 链选择与组分确认（mmCIF 必填）</summary><div class="field"><label for="ppi-chain">原始文件中的 label 链编号</label><input id="ppi-chain" name="chain_id" placeholder="例如 A；按原文件核对，不自动选第一条链"></div><p>先查看数据库结构的链、序列覆盖和非蛋白组分，再填写明确的链编号。选择单链不能省略必要的膜、RNA、脂质或辅因子；存在需保留组分、缺失原子或残基时需另行准备。</p><label class="checkbox-label"><input type="checkbox" name="acknowledge_chain_selection">我已核对所选链身份及原文件组分，确认此单链入口适用，并在依据中记录处理理由。</label></details>'+
    field('准备记录人','reviewer','','text','',true)+field('结构来源与准备依据','reason','','textarea','说明数据库编号、链身份、完整性及单体结构的适用限制。',true)+'</form></div>',footer('检查结构并保存输入','ppi-import-form'));
}
function ppiPurposePreset(key){
  const presets={QUICK:{steps:10,swarm_count:1,replicates:1,sampling_design:'REGION_EXPLORATION'},EXPLORE:{steps:100,swarm_count:3,replicates:1,sampling_design:'REGION_EXPLORATION'},REPEAT:{steps:100,swarm_count:3,replicates:3,sampling_design:'FIXED_START_REPEATS'}};
  return {...(presets[key]||presets.EXPLORE)};
}
function ppiPurposeDescription(v){
  return (v.sampling_design==='FIXED_START_REPEATS'?'固定起点重复':'有限区域探索')+' · '+v.steps+' 步 × '+v.swarm_count+' 个区域 × '+v.replicates+' 次运行';
}

function lightdockPurposeFields(){
  const v=ppiPurposePreset('EXPLORE'),options=(values,current)=>values.map(([value,label])=>'<option value="'+value+'" '+(value===current?'selected':'')+'>'+label+'</option>').join('');
  return '<div class="field"><label for="ppi-purpose">这次计算的目的</label><select id="ppi-purpose" name="purpose"><option value="QUICK">检查能否运行 · 很小范围，仅检查流程</option><option value="EXPLORE" selected>初步探索 · 有限表面采样，寻找待检查姿态</option><option value="REPEAT">重复核查 · 固定起点，检查搜索随机性的影响</option></select></div><p id="ppi-purpose-summary" class="sampling-summary">'+E(ppiPurposeDescription(v))+'</p><details class="target-advanced"><summary>高级设置：步数、区域、重复与种子</summary><div class="form-grid"><div class="field"><label for="ppi-design">采样设计</label><select id="ppi-design" name="sampling_design">'+options([['REGION_EXPLORATION','有限区域探索'],['FIXED_START_REPEATS','固定区域与起点重复']],'REGION_EXPLORATION')+'</select></div><div class="field"><label for="ppi-steps">每次的采样步数</label><select id="ppi-steps" name="steps">'+options([10,20,50,100,200,500].map(n=>[n,n+' 步']),100)+'</select></div><div class="field"><label for="ppi-swarms">每次的表面采样区域</label><select id="ppi-swarms" name="swarm_count">'+options([1,3,8].map(n=>[n,n+' 个区域']),3)+'</select></div><div class="field"><label for="ppi-replicates">每组的运行次数</label><select id="ppi-replicates" name="replicates">'+options([1,2,3].map(n=>[n,n+' 次']),1)+'</select></div><div class="field"><label for="ppi-seed">基础搜索种子（留空自动生成）</label><input id="ppi-seed" name="seed" type="number" min="0" max="2147169459" step="1"></div></div></details><label class="checkbox-label"><input type="checkbox" name="acknowledge_exploratory" required>我确认本次为探索性结构计算，有限采样和原始评分不能证明结合或抗菌活性。</label>';
}
function ppiInputDisplayName(input){
  if(input.role==='candidate'){
    const ready=store.data.readiness?.rows?.find(x=>x.candidate_id===input.candidate_id),candidate=(store.data.candidates||[]).find(x=>x.candidate_id===input.candidate_id);
    return ready?.label||candidate?.original_id||(input.label&&!/^C_[a-f0-9]+$/i.test(input.label)?input.label:'候选序列');
  }
  return (store.data.targets||[]).find(x=>x.target_id===input.target_id)?.target_name||input.label||'受体';
}
function ppiSelectedInputsText(candidateId,receptorId){
  const inputs=store.data.ppi_inputs||[],c=inputs.find(x=>x.input_id===candidateId),r=inputs.find(x=>x.input_id===receptorId);
  if(!c||!r)return '请选择双方模型，再核对完整长度与模型版本。';
  const target=(store.data.targets||[]).find(x=>x.target_id===r.target_id);
  return '候选 '+ppiInputDisplayName(c)+' · '+c.sequence_length+' aa · '+c.name+'；受体 '+ppiInputDisplayName(r)+' · '+r.sequence_length+' aa · '+r.name+(target?'。'+(target.organism||'物种未登记')+' · '+(target.strain||'菌株未登记'):'')+'。';
}
function ppiInputProvenanceText(candidateId,receptorId){
  const inputs=store.data.ppi_inputs||[];return [['candidate',candidateId],['receptor',receptorId]].map(([role,id])=>{const input=inputs.find(x=>x.input_id===id);return (role==='candidate'?'候选':'受体')+'输入编号：'+(id||'未选择')+(input?.source?'；来源：'+input.source:'');}).join('\n');
}
function ppiModelOption(x,selected){return '<option value="'+E(x.input_id)+'" '+(x.input_id===selected?'selected':'')+'>'+E(ppiInputDisplayName(x))+' · '+E(x.sequence_length)+' aa · '+E(x.name)+'</option>';}
function ppiComputeBusy(){return (store.data.jobs||[]).some(j=>['engine_trial','ppi_run','ppi_batch','ppi_analyze'].includes(j.action)&&['QUEUED','RUNNING'].includes(j.status))||(store.data.ppi_runs||[]).some(r=>r.status==='RUNNING');}
function ppiShowBusy(){modal('计算任务尚未结束','本机按串行队列运行计算。','<div class="modal-body"><p>请等待当前计算或分析完成，或到计算页请求停止，再启动新的组合。</p><a class="button primary" href="#docking" data-action="close-readiness">查看当前任务</a></div>');}
function ppiStartDialog(selection={}){
  if(ppiComputeBusy()){ppiShowBusy();return;}
  const rows=store.data.ppi_inputs||[],candidate=rows.filter(x=>x.role==='candidate'),receptor=rows.filter(x=>x.role==='receptor');
  if(!candidate.length||!receptor.length){modal('还需要准备结构','双方模型均通过检查后才能设置计算。','<div class="modal-body"><p>缺少：'+(!candidate.length?'候选完整结构；':'')+(!receptor.length?'受体完整结构。':'')+' 受体需先登记其自身完整参考序列。</p><div class="header-actions"><button class="button" data-action="ppi-import-candidate">准备候选结构</button><button class="button" data-action="ppi-import-receptor">准备受体结构</button><a class="button" href="#targets" data-action="close-readiness">补充受体参考序列</a></div></div>');return;}
  if(selection.candidate_input_id&&(!candidate.some(x=>x.input_id===selection.candidate_input_id)||!receptor.some(x=>x.input_id===selection.receptor_input_id))){toast('所选模型已变化，请重新检查并选择具体组合。','warning');return;}
  modal('设置探索性蛋白对接','','<div class="modal-body"><form id="ppi-run-form"'+(selection.candidate_input_id?' data-preserve-fields="candidate_input_id,receptor_input_id"':'')+'>'+'<div class="form-grid ppi-input-choices"><div class="field"><label for="ppi-candidate">候选完整结构</label><select id="ppi-candidate" name="candidate_input_id" required><option value="">请选择候选具体模型</option>'+candidate.map(x=>ppiModelOption(x,selection.candidate_input_id)).join('')+'</select></div><div class="field"><label for="ppi-receptor">受体完整结构</label><select id="ppi-receptor" name="receptor_input_id" required><option value="">请选择受体具体模型</option>'+receptor.map(x=>ppiModelOption(x,selection.receptor_input_id)).join('')+'</select></div></div><p id="ppi-selected-inputs" class="selected-pair-summary" aria-live="polite">'+E(ppiSelectedInputsText(selection.candidate_input_id,selection.receptor_input_id))+'</p><div id="ppi-scientific-inputs">'+(typeof scientificSelectedPairHtml==='function'?scientificSelectedPairHtml(selection.candidate_input_id,selection.receptor_input_id):'')+'</div>'+ppiPurposeFields()+'<details class="target-advanced"><summary>输入记录与来源</summary><pre id="ppi-input-provenance" class="quality-json">'+E(ppiInputProvenanceText(selection.candidate_input_id,selection.receptor_input_id))+'</pre></details></form></div>',footer('开始本机计算','ppi-run-form'));
}
function ppiRetryDialog(id){
  const run=(store.data.ppi_runs||[]).find(r=>r.run_id===id);if(!run?.inputs?.candidate?.input_id||!run?.inputs?.receptor?.input_id){toast('此记录缺少可追溯的具体输入，请从准备列表重新选择。','warning');return;}
  ppiStartDialog({candidate_input_id:run.inputs.candidate.input_id,receptor_input_id:run.inputs.receptor.input_id,identity:run.inputs.candidate.label+' × '+run.inputs.receptor.label+'；来自失败或停止的记录，请重新核对计算目的与参数。'});
}
function ppiBatchRetryDialog(batchId,index){
  const batch=(store.data.ppi_batches||[]).find(b=>b.batch_id===batchId),pair=batch?.pairs?.[index];
  if(!pair){toast('队列组合记录已变化，请重新查看清单。','warning');return;}
  ppiStartDialog({candidate_input_id:pair.candidate_input_id,receptor_input_id:pair.receptor_input_id,identity:(pair.candidate_label||pair.candidate_input_id)+' × '+(pair.receptor_label||pair.receptor_input_id)+'；来自队列 '+batchId+' 第 '+(index+1)+' 组。请先处理原错误，并重新核对用途与参数。'});
}
function ppiBatchDialog(){
  if(ppiComputeBusy()){ppiShowBusy();return;}
  const ready=readinessPairs();if(!ready.length){toast('当前没有通过检查的具体模型组合。','warning');return;}
  const seen=new Set(),pairs=ready.filter(x=>{const key=x.pair.candidate_input_id+'|'+x.pair.receptor_input_id;if(seen.has(key))return false;seen.add(key);return true;});
  modal('勾选组合，串行计算','每次只计算一个组合，失败项保留原因后继续；最多选择 20 个组合。','<form id="ppi-batch-form" class="modal-body"><p>按清单顺序逐组执行，各组使用所选方法的核心预算。默认不并发；可请求停止。</p><div class="batch-pair-list">'+pairs.map(x=>'<label class="batch-pair-option"><input type="checkbox" name="pair" value="'+E(JSON.stringify({candidate_input_id:x.pair.candidate_input_id,receptor_input_id:x.pair.receptor_input_id}))+'"><span><strong>'+E(x.row.label)+' × '+E(x.pair.target_name)+'</strong><small>'+E(x.pair.organism)+' · '+E(x.pair.strain||'菌株未登记')+'</small><small>'+E(readinessPairIdentity(x.pair))+'</small></span></label>').join('')+'</div>'+ppiPurposeFields()+'<p id="ppi-batch-scale" class="quiet">请勾选具体模型组合；方案中的运行次数按每个组合计算。</p></form>',footer('按顺序开始选中组合','ppi-batch-form'),true);
}
let ppiSourceInspectionRequest=0;
function ppiSourceInspectionHtml(report){
  const flags={NO_PROTEIN_CHAIN:'未找到蛋白链',MULTICHAIN_COMPLEX:'包含多条链，需核对天然组装',RNA_PRESENT_PRESERVE_COMPONENTS:'含 RNA，不能省略必要组分',MISSING_RESIDUES:'存在缺失残基',PROTEIN_SEQUENCE_UNAVAILABLE:'蛋白完整序列不可用',LIGANDS_OR_COFACTORS_PRESENT:'含配体或辅因子，需核对是否必需'};
  const polymer=value=>/polypeptide/.test(value)?'蛋白质':/polydeoxyribonucleotide/.test(value)?'DNA':/polyribonucleotide/.test(value)?'RNA':value||'聚合物类型未记录';
  return '<div class="source-inspection"><h4>原始文件：链与组分</h4><p>仅供核查。请在下方填写明确的 label 链编号，系统不自动选第一条链。</p><ul>'+(report.chains||[]).map(c=>{const missing=c.missing_positions||[];return '<li><strong>链 '+E(c.chain_id)+' · '+E(polymer(c.polymer_type||''))+'</strong>'+(c.auth_chain_ids?'（作者链 '+E(c.auth_chain_ids)+'）':'')+'<br>完整序列 '+E(c.sequence_length)+' aa · 有坐标 '+E(c.observed_residues??'未记录')+' 个残基'+(missing.length?'；缺失 '+missing.length+' 个，位置 '+E(missing.slice(0,20).join(', '))+(missing.length>20?'…':''):'；未列出缺失残基')+'</li>';}).join('')+'</ul><p>配体 / 辅因子：'+E((report.ligands||[]).join('、')||'未列出')+'</p>'+((report.flags||[]).length?'<ul class="inspection-flags">'+report.flags.map(flag=>'<li>'+E(flags[flag]||flag)+'</li>').join('')+'</ul>':'')+'<p class="quiet">此处尚未检查所选链的全部原子，也不判断是否可以省略其他组分；保存输入时会再次执行完整检查。</p></div>';
}
async function ppiInspectSource(){
  const source=$('#ppi-source')?.value||'',file=$('#ppi-file')?.files?.[0]||null,studyId=store.studyId,node=$('#ppi-source-inspection'),request=++ppiSourceInspectionRequest;
  if(!node)return;
  if(source&&file){node.textContent='上传文件与已下载文件请选择其一，再查看链与组分。';return;}
  if(!source&&!file){node.textContent='请先选择 mmCIF 文件或已下载的原始结构。';return;}
  if(file&&(!/\.(cif|mmcif)$/i.test(file.name)||!file.size||file.size>20*1024*1024)){node.textContent='此只读检查支持不超过 20 MiB 的 mmCIF 文件；完整单链 PDB 可直接使用下方保存检查。';return;}
  const current=()=>store.studyId===studyId&&request===ppiSourceInspectionRequest&&$('#ppi-source-inspection')===node&&($('#ppi-source')?.value||'')===source&&($('#ppi-file')?.files?.[0]||null)===file;
  node.textContent='正在读取链与组分…';
  try{
    let report;
    if(file){
      const base64=await new Promise((resolve,reject)=>{const reader=new FileReader();reader.onload=()=>resolve(String(reader.result).split(',')[1]);reader.onerror=()=>reject(Error('文件读取失败'));reader.readAsDataURL(file);});
      if(!current())return;
      report=await api('/api/ppi-source',{method:'POST',body:JSON.stringify({file:{name:file.name,content_base64:base64}})});
    }else report=await api('/api/ppi-source?file='+encodeURIComponent(source));
    if(!current())return;
    node.innerHTML=ppiSourceInspectionHtml(report);
  }catch(error){if(current())node.textContent='原文件读取失败：'+error.message;}
}
function ppiUpdatePurpose(form,applyPreset=false){
  if(!form)return;
  if(form.elements.engine_id?.value==='haddock3_wsl'){const summary=form.querySelector('#ppi-haddock-summary');if(summary)summary.textContent='刚体盲对接 '+form.elements.sampling.value+' 个模型 · 最小化 '+form.elements.select.value+' 个 · '+form.elements.replicates.value+' 次 · 无MD';return;}
  const v=applyPreset?ppiPurposePreset(form.elements.purpose.value):{steps:Number(form.elements.steps.value),swarm_count:Number(form.elements.swarm_count.value),replicates:Number(form.elements.replicates.value),sampling_design:form.elements.sampling_design.value};
  if(applyPreset)for(const [key,value] of Object.entries(v))form.elements[key].value=value;
  const provenance=form.querySelector('#ppi-input-provenance');if(provenance)provenance.textContent=ppiInputProvenanceText(form.elements.candidate_input_id?.value,form.elements.receptor_input_id?.value);
  const inputSummary=form.querySelector('#ppi-selected-inputs');if(inputSummary)inputSummary.textContent=ppiSelectedInputsText(form.elements.candidate_input_id?.value,form.elements.receptor_input_id?.value);
  const science=form.querySelector('#ppi-scientific-inputs');if(science&&typeof scientificSelectedPairHtml==='function')science.innerHTML=scientificSelectedPairHtml(form.elements.candidate_input_id?.value,form.elements.receptor_input_id?.value);
  const summary=form.querySelector('#ppi-purpose-summary');if(summary)summary.textContent=ppiPurposeDescription(v);
  const scale=form.querySelector('#ppi-batch-scale');if(scale){const count=form.querySelectorAll('input[name="pair"]:checked').length;scale.textContent='已选 '+count+' 个组合，共 '+count*v.replicates+' 次串行运行；采样量指标 '+count*v.steps*v.swarm_count*v.replicates+' 个步·区域，不预测耗时。';}
}

function ppiResults(id){
  const r=store.data.ppi_runs.find(x=>x.run_id===id);if(!r)return;
  const label=typeof resultRunLabel==='function'?resultRunLabel(r):'';
  modal((label?label+' · ':'')+'运行记录与原始文件',r.mode==='OFFICIAL_EXAMPLE'?'官方示例仅验证执行与坐标导出，不代表研究准确性。':'探索性单体相互作用假设，须结合生物学背景和实验验证。',
    `<div class="modal-body"><p>${pill(ppiStatus[r.status]||r.status,r.status==='COMPLETED'?'green':'orange')}</p><p>${E(r.error||(r.status==='COMPLETED'?'双方完整序列与有限坐标已校验。':'计算或坐标检查未完成。'))}</p><div class="header-actions">${r.status==='COMPLETED'?'<button class="button primary" data-action="ppi-analyze" data-id="'+E(id)+'">'+(r.quality_analysis?'重新筛选与分析':'筛选与质量评估')+'</button>':''}${r.quality_analysis?'<button class="button primary" data-action="ppi-quality" data-id="'+E(id)+'">查看质量评估与出图</button>':''}${r.mode==='EXPLORATORY_PPI'&&r.status==='COMPLETED'?'<button class="button primary" data-action="ppi-interpretation" data-id="'+E(id)+'">结果解读</button>':''}${r.bundle_file?dl(r.bundle_file,'一次下载结果包','button primary'):''}${r.summary_file?dl(r.summary_file,'下载中文报告'):''}</div><details class="target-advanced"><summary>运行阶段的范围与限制</summary><ul>${(r.limitations||[]).map(x=>`<li>${E(x)}</li>`).join('')}</ul></details>${r.models?.length?`<div class="table-scroll"><table><thead><tr><th>区域 / 原生编号</th><th>${E(r.native_score_spec?.name||'DFIRE')} 原始评分</th><th>Cα 间距 &lt; 2.5 Å 的跨分子对数</th><th>构象</th></tr></thead><tbody>${r.models.map(m=>`<tr><td>${m.swarm??0} / ${m.native_index}</td><td>${E(nativeScore(m))}</td><td>${E(m.ca_pairs_below_2_5_angstrom)}</td><td><button class="button small" data-action="ppi-preview" data-id="${E(id)}" data-index="${m.native_index}" data-swarm="${m.swarm??0}">预览构象 ${m.native_index}</button>${dl(m.file,'PDB')}</td></tr>`).join('')}</tbody></table></div><p>该距离计数仅作骨架重叠提示，未替代全原子几何质量或能量分析。本表为运行阶段的导出记录；筛选排名、聚类和重原子检查请查看独立质量评估。</p>`:''}<details class="target-advanced"><summary>命令与原始日志（高级）</summary><div class="header-actions">${(r.files||[]).map(f=>dl(f,shortFile(f))).join('')}</div></details></div>`,'',true);
}

async function ppiPreview(id,index,swarm=0){
  const data=await api('/api/ppi-preview?run='+encodeURIComponent(id)+'&index='+index+'&swarm='+swarm);
  modal('骨架检查 · 构象 '+index,'当前为 Cα 坐标检查预览，不是论文成图；坐标源自已校验的引擎 PDB。',`<div class="modal-body"><canvas id="structure-canvas" tabindex="0" aria-label="真实对接构象骨架，拖动旋转" style="width:100%;height:420px;background:#10231d;border-radius:12px"></canvas><p>受体：${data.chains[0].sequence_length} aa；候选：${data.chains[1].sequence_length} aa。拖动旋转，滚轮缩放。</p><button class="button" data-action="ppi-reset">重置视角</button><button class="button" data-action="ppi-results" data-id="${E(id)}">返回结果</button></div>`,'',true);
  drawStructure(data);
}

document.addEventListener('click',async event=>{
  const el=event.target.closest('[data-action]');if(!el||el.disabled)return;
  try{
    const action=el.dataset.action;
    if(action==='ppi-stop-run')await submit('ppi_stop_run',{run_id:el.dataset.id});
    if(action==='ppi-check')await submit('ppi_check',{engine_id:ppiCurrentEngineId()});
    if(action==='ppi-example')await submit('ppi_run',ppiCurrentEngineId()==='haddock3_wsl'?{engine_id:'haddock3_wsl',mode:'OFFICIAL_EXAMPLE',sampling:8,select:4,seed:917,ncores:4}:{mode:'OFFICIAL_EXAMPLE',steps:100});
    if(action==='ppi-import-candidate')ppiImportDialog('candidate',el.dataset.linked||'');
    if(action==='ppi-import-receptor')ppiImportDialog('receptor',el.dataset.linked||'');
    if(action==='ppi-start')ppiStartDialog();
    if(action==='ppi-batch')ppiBatchDialog();
    if(action==='ppi-retry')ppiRetryDialog(el.dataset.id);
    if(action==='ppi-batch-retry')ppiBatchRetryDialog(el.dataset.batch,Number(el.dataset.index));
    if(action==='ppi-inspect-source')await ppiInspectSource();
    if(action==='ppi-results')ppiResults(el.dataset.id);
    if(action==='ppi-preview')await ppiPreview(el.dataset.id,Number(el.dataset.index),Number(el.dataset.swarm||0));
    if(action==='ppi-reset')resetPreview();
  }catch(error){toast(error.message,'error')}
});
document.addEventListener('submit',async event=>{
  const id=event.target.id;if(!['ppi-import-form','ppi-run-form','ppi-batch-form'].includes(id))return;
  event.preventDefault();const studyId=store.studyId;const values=new FormData(event.target),btn=$('button[type=submit][form="'+id+'"]');if(btn)btn.disabled=true;
  try{
    let action,payload;
    if(id==='ppi-run-form'||id==='ppi-batch-form'){
      action=id==='ppi-batch-form'?'ppi_batch':'ppi_run';payload={mode:'EXPLORATORY_PPI',candidate_input_id:values.get('candidate_input_id'),receptor_input_id:values.get('receptor_input_id'),steps:Number(values.get('steps')),swarm_count:Number(values.get('swarm_count')),replicates:Number(values.get('replicates')),sampling_design:values.get('sampling_design'),acknowledge_exploratory:values.has('acknowledge_exploratory'),...(String(values.get('seed')||'').trim()?{seed:Number(values.get('seed'))}:{})};
      if(values.get('engine_id')==='haddock3_wsl')payload={mode:'EXPLORATORY_PPI',engine_id:'haddock3_wsl',candidate_input_id:values.get('candidate_input_id'),receptor_input_id:values.get('receptor_input_id'),terminal_state:values.get('terminal_state')||'FREE_CHARGED',sampling:Number(values.get('sampling')),select:Number(values.get('select')),seed:Number(values.get('seed')),ncores:Number(values.get('ncores')),replicates:Number(values.get('replicates')),acknowledge_exploratory:values.has('acknowledge_exploratory')};
      if(id==='ppi-batch-form'){
        const pairs=values.getAll('pair').map(x=>JSON.parse(x));if(!pairs.length||pairs.length>20)throw Error('请选择 1–20 个具体组合');
        payload.pairs=pairs;delete payload.candidate_input_id;delete payload.receptor_input_id;delete payload.mode;
      }else if(!payload.candidate_input_id||!payload.receptor_input_id)throw Error('请明确选择候选与受体的具体模型');
    }else{
      action='ppi_upload';const file=values.get('file'),sourcePath=String(values.get('source_path')||'');
      if(file?.size&&sourcePath)throw Error('上传文件与已下载文件请选择其一');
      if(!file?.size&&!sourcePath)throw Error('请选择结构文件或已下载的原始结构');
      if(file?.size>20*1024*1024)throw Error('请选择不超过 20 MiB 的结构文件');
      const cif=/\.(cif|mmcif)$/i.test(sourcePath||file?.name||''),chain=String(values.get('chain_id')||'').trim();
      if(cif&&(!chain||!values.has('acknowledge_chain_selection')))throw Error('mmCIF 需要填写具体 label 链编号，并确认链身份与组分适用性');
      const base64=file?.size?await new Promise((resolve,reject)=>{const reader=new FileReader();reader.onload=()=>resolve(String(reader.result).split(',')[1]);reader.onerror=()=>reject(Error('文件读取失败'));reader.readAsDataURL(file)}):null;
      payload={role:values.get('role'),linked_id:values.get('linked_id'),reviewer:values.get('reviewer'),reason:values.get('reason'),...(sourcePath?{source_path:sourcePath}:{file:{name:file.name,content_base64:base64}}),...(chain?{chain_id:chain}:{}),acknowledge_chain_selection:values.has('acknowledge_chain_selection')};
    }
    if(studyId!==store.studyId)throw Error('已切换任务，请在目标任务中重新准备输入');if(await submit(action,payload))$('#modal').close();else if(btn)btn.disabled=false;
  }catch(error){toast(error.message,'error');if(btn)btn.disabled=false}
});

document.addEventListener('change',event=>{
  if(event.target.id==='ppi-engine-current'){store.ppiEngineId=event.target.value;renderTask();return;}
  const form=event.target.closest?.('#ppi-run-form,#ppi-batch-form');if(form&&event.target.id==='ppi-method'){store.ppiEngineId=event.target.value;form.querySelector('#ppi-method-fields').innerHTML=ppiMethodFields(event.target.value);}
  if(form)ppiUpdatePurpose(form,event.target.id==='ppi-purpose');
  if(['ppi-file','ppi-source'].includes(event.target.id)){ppiSourceInspectionRequest++;const node=$('#ppi-source-inspection'),chain=$('#ppi-chain'),confirmed=$('input[name="acknowledge_chain_selection"]');if(node)node.textContent='已更换结构文件，请重新查看链与组分。';if(chain)chain.value='';if(confirmed)confirmed.checked=false;}
  if(event.target.id==='ppi-file'&&/\.(cif|mmcif)$/i.test(event.target.files?.[0]?.name||'')){const details=$('#ppi-chain-settings');if(details)details.open=true;}
});
