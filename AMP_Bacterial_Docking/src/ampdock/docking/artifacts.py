"""Readable local reports and a portable bundle of genuine engine outputs."""
import json
import zipfile
from pathlib import Path
from ..utils.core import atomic_view

def report_bundle(root, report):
    root=Path(root).resolve()
    if report.get('status')!='COMPLETED': raise ValueError('Only completed, coordinate-validated runs can be bundled')
    directory=(root/report['report_file']).resolve().parent
    if not directory.is_relative_to(root/'results/ppi_runs'): raise ValueError('Report directory outside PPI results')
    def cell(value):return str(value).replace('|','\\|').replace('\n',' ')
    def local_file(relative):
        path=(root/relative).resolve()
        if not path.is_relative_to(directory) or not path.is_file(): raise ValueError('Bundle file outside this run')
        return path
    # Validate every member before reading or creating the bundle.
    sources=[local_file(p) for p in report.get('files',[]) if not p.endswith(('/results.zip','/report.md'))]
    models=[local_file(m['file']) for m in report['models']]
    lines=['# 本地蛋白对接运行报告','',
           '- 运行编号：'+report['run_id'],
           '- 类型：'+('官方执行与导出验证' if report['mode']=='OFFICIAL_EXAMPLE' else '探索性完整蛋白单体对接'),
           '- 引擎：LightDock '+report['engine_version'],
           '- 采样区域：'+str(report.get('swarm_indices',[0]))+'；'+str(report['steps'])+' 步，1 个 CPU 核心',
           '- 采样设计：'+str(report.get('sampling_design','历史区域探索；受控重复未验证')),
           '- 区域与起点种子：'+str(report.get('starting_points_seed','未记录'))+'；GSO 搜索种子：'+str(report.get('gso_seed','未记录')),
           '- 实际起点指纹：'+str(report.get('sampling_provenance',{}).get('fixed_start_sha256','未记录')),
           '- 构象选择：'+str(report.get('model_selection','历史原生编号 0–9')),
           '- 耗时：'+str(report['seconds'])+' 秒',
           '- 结果：'+str(report['model_count'])+' 个已校验真实构象；'+str(report.get('score_count',0))+' 行原始评分','',
           '## 输入与适用范围','',
           '- 候选：'+cell(report['inputs']['candidate'].get('label','')),
           '- 受体：'+cell(report['inputs']['receptor'].get('label',''))]
    for role in ['candidate','receptor']:
        reason=report['inputs'][role].get('reason')
        if reason:lines.append('- '+('候选' if role=='candidate' else '受体')+'依据：'+cell(reason))
    lines+=['','## 构象','',
            '原生编号不是排名；请依据本次构象选择策略与独立质量评估报告查看评分排名、聚类及几何筛查。DFIRE 原始评分不能解释为结合自由能或抗菌活性。','',
            '| 原生编号 | 受体/候选残基数 | DFIRE 原始评分 | Cα < 2.5 Å 对数 | PDB |',
            '| --- | --- | --- | --- | --- |']
    for m,file in zip(report['models'],models):
        relative=file.relative_to(directory).as_posix()
        lines.append(f"| {m['native_index']} | {m['receptor_residues']}/{m['candidate_residues']} | {m['dfire_score']} | {m['ca_pairs_below_2_5_angstrom']} | [构象 {m['native_index']}]({relative}) |")
    lines+=['','## 验证与限制','',
            '已检查双方全长残基序列和有限坐标。Cα 距离只提示严重骨架重叠，不替代全原子几何或实验验证。','']
    lines+=['- '+cell(v) for v in report['limitations']]
    lines+=['','## 原始文件','',
            '本结果包包含原始双方 PDB、计算命令、日志、评分、报告和已导出构象。JSON 报告记录输入与构象 SHA-256；原始 PDB 保留。','']
    summary=directory/'report.md';archive=directory/'results.zip'
    atomic_view(summary,'\n'.join(lines))
    report['summary_file']=str(summary.relative_to(root)).replace('\\','/')
    report['bundle_file']=str(archive.relative_to(root)).replace('\\','/')
    report['files']=list(dict.fromkeys([*report['files'],report['summary_file'],report['bundle_file']]))
    atomic_view(directory/'report.json',json.dumps(report,ensure_ascii=False,indent=2))
    required=[directory/'report.json',directory/'receptor.pdb',directory/'ligand.pdb',directory/'swarm_0'/f"gso_{int(report['steps'])}.out"]
    for file in required:local_file(str(file.relative_to(root)))
    members=set([*sources,*models,summary,*required])
    for swarm in report.get('swarm_indices',[0]):
        file=directory/f'swarm_{swarm}'/f"gso_{int(report['steps'])}.out"
        local_file(file.relative_to(root));members.add(file)
    temporary=directory/'results.zip.tmp'
    with zipfile.ZipFile(temporary,'w',compression=zipfile.ZIP_DEFLATED) as bundle:
        for file in sorted(members):
            if file.is_file():bundle.write(file,file.relative_to(directory).as_posix())
    temporary.replace(archive)
    return report
