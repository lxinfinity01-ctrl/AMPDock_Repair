'use strict';
// Help has its own dialog so opening it never replaces an unsaved task form.
const contextHelpTopics={
  results:{title:'怎样理解对接结果',paragraphs:['结果首页同时显示最近一次计算状态与最近完成评估的结论。新的失败或已停止批次不会替换旧的完整评估。计算完成表示引擎已执行并导出构象，不代表已证明结合或抗菌活性。','构象原生编号不是排名。请查看本次实际采样区域与种子记录。质量评估可对全部评分筛选候选、补导出、聚类并检查重原子碰撞与界面。','质量评估中的三维与出图支持 cartoon、表面、重原子和界面显示、接触与碰撞标记、高清 PNG 及视角记录。渲染不替代研究验证。','可下载真实 PDB 坐标、原始评分、中文报告和日志，保留完整追溯资料。']},
  preparation:{title:'本机结构如何准备与复用',paragraphs:['导入序列、保存靶点后自动检查本机已校验的完整模型。候选按完整规范化序列匹配，受体按明确的物种、菌株、基因及参考资料匹配，任务名称不参与匹配。','每次复用重新检查文件哈希与全长序列，并复制到当前任务的独立输入目录。多个模型版本需要明确选择；找不到的模型仍需上传完整结构，不自动截短或预测。','准备模型、检索结构和查看页面都不会启动对接。历史计算结果不带入新任务；可恢复删除历史记录不会清空保留的已校验本机模型。','膜、RNA、脂质与含辅因子体系需要单独准备和验收。']},
  overview:{title:'当前研究流程与计算范围',paragraphs:['导入完整候选序列，登记具体细菌与靶点，准备双方三维结构，再选择具体模型组合设置计算。就绪组合可以勾选并按队列串行执行。登记名称或下载结构不等于已准备好引擎输入。','当前支持通过统一检查的完整单链蛋白探索性试算。组合队列逐组运行，每次使用 1 个 CPU 核心；dry-run 仍仅生成计划。','任务数据、参数和结果独立保存。长度提示和数据库序列匹配不能单独证明样本身份或抗菌活性。']},
  readiness:{title:'如何理解准备状态',paragraphs:['可试算表示存在当前入口接受的具体候选和受体完整结构，不代表已证实结合或抗菌活性。缺项与需要专门方案的原因可点击对应状态查看。','主列表按当前任务实际登记的具体靶点显示，物种、菌株和模型版本分别核对。多个版本需先明确选择，进入设置后会带入双方 input ID；不会静默取第一组。']},
  research:{title:'后续研究与论文出图',paragraphs:['补齐其余候选的完整结构，审核铁硫簇、膜、RNA 和脂质等体系条件。','确定研究物种和具体受体，建立适合体系的采样、重复运行、聚类与排序流程。','检查全原子几何和界面，结合对照与实验验证，再使用专业分子可视化工具制作图片。当前骨架预览可用于核对坐标，不能作为已验证的论文结果。']},
  sequences:{title:'候选序列导入与身份说明',paragraphs:['支持 TXT、FASTA、FA、FAA、CSV、TSV、XLSX、DOCX 和 Markdown，每次上传总大小至多 20 MiB。程序归档原件、规范化序列并检查重复，保留全部来源。','身份注释不会自动淘汰候选。长度只作分流提示，不能代替成熟肽、前体或完整蛋白身份判断；长序列不会自动截短。启发式文档抽取需要人工复核。']},
  targets:{title:'细菌与靶点怎样填写',paragraphs:['候选序列是对接的一方；这里登记细菌中的目标分子，无需再次粘贴候选序列。名称可先登记，再逐步补齐数据库编号、完整参考序列和位点证据。','按实际研究对象填写物种全名；中文名或简称需核对规范名称。一次提交对应一种细菌及菌株，其他研究对象另行登记。未知菌株可暂留空，但自动参考复用需要明确菌株。','快捷清单只是候选名称，不表示适用于所有菌种或已证明直接结合。核糖体、膜蛋白和脂质需单独方案。','修改物种或参考资料后需重新核对结构。补充已有同名、缺少物种的记录会保留 ID 和原资料，有歧义时暂停，旧结构批准可能失效。']},
  structures:{title:'结构检索、下载与审核',paragraphs:['检索结果仅为候选，需核对目标物种、菌株、链身份、缺失片段、序列覆盖和必要组分，再人工批准。下载或批准不等于已制备可计算受体。','RCSB 访问取决于本机网络；检索或下载失败会保留具体错误记录。核糖体的 RNA、膜、脂质与辅因子组分不能在普通单链入口中自行省略。']},
  planning:{title:'dry-run 计划是什么',paragraphs:['按候选 × 靶点 × 规划重复数列出任务、暂停原因与输入快照，不调用对接引擎。此批量规划器尚未接入实际批量执行。','完整单链蛋白的实际计算需进入蛋白–蛋白对接页面，准备输入后明确点击开始。当前就绪组合可从准备总览勾选后顺序运行；膜、RNA、脂质及必要辅因子体系仍需独立方案。','输入、审核或设置变化后需要重新生成计划；旧快照继续保留。']},
  docking:{title:'完整蛋白探索性对接',paragraphs:['候选与受体各需一个通过检查的完整单链结构；PDB 可直接校验，mmCIF 需明确选择原文件的 label 链并确认组分。残基序列必须与关联对象的完整参考序列一致；受体填写靶蛋白自身序列。程序不自动截短、补原子或删除必要组分。','默认串行使用 1 个 CPU 核心。普通入口提供流程检查（10 步、1 区域、1 次）、初步探索（100 步、3 区域、1 次）和固定起点复核（100 步、3 区域、3 次）。高级设置可调整 1、3、8 个区域、10–500 步及最多 3 次运行；采样量指标不是耗时预测。固定起点重复保持区域和初始姿态，只改变搜索种子并校验实际起点；区域探索另行解释覆盖，不作为同一区域重复验证。有限区域不代表完整表面，步数不等于收敛；可请求停止。','膜蛋白、核糖体、Lipid I/II 及含辅因子体系不适用普通单链入口。研究身份尚待核实的候选仅可用于明确标注的探索性计算。','官方验证用于检查软件执行与坐标导出，研究结果需单独分析，原始评分不能证明结合或抗菌活性。']},
  engines:{title:'本机引擎与官方验证',paragraphs:['本页保留 Hex 的安装与示例验证记录。LightDock 完整蛋白对接的可用状态和研究计算入口在蛋白–蛋白对接页面。','Hex 示例坐标导出仍未完成验收，评分表和退出码不能代替模型检查。示例使用 1 个 CPU 核心，最多 600 秒，可请求停止。','Hex 官方受约束复对接示例使用已知结合构象及参考 RMS 验证运行链路，不能据此推断盲对接性能或抗菌活性；灵活短肽、核糖体与 Lipid I/II 尚未接入该研究路线。']}
};
function contextHelpEntry(key,recordId){
  if(key==='input_record'){
    const row=store.data?.ppi_inputs?.find(r=>r.input_id===recordId);if(!row)return null;
    return {title:'结构准备依据',paragraphs:[row.name+' · '+row.sequence_length+' aa','关联对象：'+row.label,'来源：'+row.source,'准备记录人：'+row.reviewer,'准备依据：'+row.reason,'文件 SHA-256：'+row.sha256]};
  }
  return Object.hasOwn(contextHelpTopics,key)?contextHelpTopics[key]:null;
}
function helpButton(key,recordId=''){
  const topic=key==='input_record'?{title:'结构准备依据'}:contextHelpEntry(key);if(!topic)return '';
  return '<button type="button" class="context-help-button" data-help="'+E(key)+'"'+(recordId?' data-help-record="'+E(recordId)+'"':'')+' aria-label="'+E(topic.title)+'说明" aria-haspopup="dialog" aria-controls="context-help" title="'+E(topic.title)+'说明">?</button>';
}
let contextHelpTrigger=null;
function showContextHelp(key,recordId='',trigger=null){
  const topic=contextHelpEntry(key,recordId);if(!topic)return;
  contextHelpTrigger=trigger;
  $('#context-help-content').innerHTML='<div class="modal-head"><h2 id="context-help-title">'+E(topic.title)+'</h2><button type="button" class="icon-button" data-help-close aria-label="关闭说明">×</button></div><div class="modal-body">'+topic.paragraphs.map(p=>'<p>'+E(p)+'</p>').join('')+'</div><div class="modal-footer"><button type="button" class="button primary" data-help-close>知道了</button></div>';
  if(!$('#context-help').open)$('#context-help').showModal();
}
function closeContextHelp(){if($('#context-help').open)$('#context-help').close();contextHelpTrigger?.focus();contextHelpTrigger=null;}
document.addEventListener('click',event=>{
  const trigger=event.target.closest('[data-help]');if(trigger&&!trigger.disabled){event.preventDefault();showContextHelp(trigger.dataset.help,trigger.dataset.helpRecord||'',trigger);return;}
  if(event.target.closest('[data-help-close]')){event.preventDefault();closeContextHelp();}
});
document.addEventListener('keydown',event=>{if(event.key==='Escape'&&$('#context-help').open){event.preventDefault();closeContextHelp();}});
