"""Versioned, conservative interpretation of docking evidence for every input pair."""
import copy
import math

VERSION = 'ampdock-interpretation-v1'
LEVELS = {
    'PENDING': ('证据不足，待评估', 'gray', '先完成构象导出、输入检查与重原子界面评估，再判断是否值得继续。'),
    'REJECT': ('当前构象暂不采用', 'red', '定位严重重叠或无接触的原因，核查输入和采样；修正后重新筛选。'),
    'REVIEW': ('存在问题，需复核', 'amber', '先检查原子重叠、输入完整性和低置信区域；必要时修正或精修，再重新评估。'),
    'CANDIDATE': ('初筛候选，可继续验证', 'teal', '保留为后续验证候选，继续核查不同初始条件下的重复、界面化学与位点证据，并设计对照。'),
}


def standard():
    return {'version': VERSION, 'name': '对接结果统一判读标准 v1',
        'levels': [{'code': code, 'label': label, 'tone': tone, 'next': next_step}
            for code, (label, tone, next_step) in LEVELS.items()],
        'rules': [
            '证据不足：构象、输入检查或关键几何字段缺失；未知不按零处理。',
            '暂不采用：有跨分子重原子距离 <2 Å，或在报告接触阈值内无接触。这只针对当前姿态，不排除分子在其他姿态下结合。',
            '需复核：存在报告阈值以上的范德华重叠、输入缺重原子或异常连接，或界面涉及已声明预测模型的 pLDDT <50 残基。',
            '初筛候选：有接触，未触发上述重叠和输入问题，且关键检查齐全；仍需完整立体化学和生物学验证。',
            '重复性单独标注：只有输入与实际区域/起点一致、步数与 RMSD 阈值一致且搜索种子不同的比较，才作为固定起点受控重复。两两相近不等于三次共同姿态；固定起点不检验不同初始取向。',
            '评分仅在已核对的同一引擎、体系和设置内排序。LightDock 0.9.4 DFIRE 按降序；不存在本程序通用的“结合好”分数线。',
            '距离并非越短越好，接触线不是已验证氢键；接触残基数和簇大小也不是亲和力或成功率。'],
        'scope': '这是本程序的保守筛查与后续行动规则，不是通用亲和力评级；任何等级都不证明稳定结合、靶点抑制或抗菌活性。',
        'unmeasured': '尚未完成加氢后立体化学、氢键角度、溶剂化、埋藏面积、结合自由能及功能实验验证。重原子球重叠计数不是 MolProbity clashscore。',
        'sources': [
            {'label': 'LightDock 0.9.4 官方排序实现', 'url': 'https://github.com/lightdock/lightdock/blob/0.9.4/lightdock/util/analysis.py'},
            {'label': 'MolProbity 全原子接触与几何验证', 'url': 'https://www.phenix-online.org/documentation/tutorials/molprobity.html'}]}


def _result(code, reasons, **extra):
    label, tone, next_step = LEVELS[code]
    return {'version': VERSION, 'code': code, 'label': label, 'tone': tone,
        'reasons': reasons, 'next': next_step, **extra}


def _count(value):
    return type(value) is int and value >= 0


def model_interpretation(model, report):
    g = model.get('interface') or {}
    keys = ('heavy_atom_contacts', 'residue_contact_count', 'vdw_overlap_pairs', 'severe_pairs_below_2_angstrom')
    missing = [key for key in keys if not _count(g.get(key))]
    for key in ('contact_cutoff_angstrom', 'vdw_overlap_cutoff_angstrom'):
        value = g.get(key)
        if type(value) not in (int, float) or not math.isfinite(value) or value <= 0: missing.append(key)
    if missing:
        return _result('PENDING', ['关键几何指标未记录或无效，不能按检查通过处理。'], missing=missing)
    if (not g['severe_pairs_below_2_angstrom'] <= g['vdw_overlap_pairs'] <= g['heavy_atom_contacts'] or
            g['residue_contact_count'] > g['heavy_atom_contacts'] or
            bool(g['heavy_atom_contacts']) != bool(g['residue_contact_count'])):
        return _result('PENDING', ['几何计数互相矛盾，需重新核查分析记录。'])
    distance = g.get('minimum_contact_distance')
    if g['heavy_atom_contacts'] and (type(distance) not in (int, float) or not math.isfinite(distance) or
            distance < 0 or distance > g['contact_cutoff_angstrom'] + .0005):
        return _result('PENDING', ['最近接触距离缺失或无效，需重新核查分析记录。'])
    facts = {key: g[key] for key in keys}
    facts.update(minimum_contact_distance=g.get('minimum_contact_distance'),
        contact_cutoff_angstrom=g['contact_cutoff_angstrom'], vdw_overlap_cutoff_angstrom=g['vdw_overlap_cutoff_angstrom'])
    reasons = [f"重原子接触 {g['heavy_atom_contacts']} 对、接触残基 {g['residue_contact_count']} 对；范德华重叠 {g['vdw_overlap_pairs']} 对，其中 <2 Å {g['severe_pairs_below_2_angstrom']} 对。"]
    # A known failure remains a failure even when another check is unavailable.
    if g['severe_pairs_below_2_angstrom'] > 0:
        return _result('REJECT', reasons + ['存在过近的跨分子重原子，当前姿态不适合直接作为结合模型。'], facts=facts)
    if g['heavy_atom_contacts'] == 0:
        return _result('REJECT', reasons + [f"未见 {g['contact_cutoff_angstrom']:g} Å 内接触，当前姿态缺少界面接触证据。"], facts=facts)
    input_missing = []; issues = []
    for role, title, residues_key in [('receptor', '受体', 'receptor_residues'), ('candidate', '候选', 'candidate_residues')]:
        q = (report.get('input_quality') or {}).get(role)
        if not isinstance(q, dict) or any(not isinstance(q.get(k), list) for k in ('missing_heavy_atoms', 'ca_chain_breaks', 'residues_plddt_below_50')):
            input_missing.append(title + '输入检查'); continue
        if q['missing_heavy_atoms']: issues.append(f"{title}有 {len(q['missing_heavy_atoms'])} 个残基缺重原子。")
        if q['ca_chain_breaks']: issues.append(f"{title}有 {len(q['ca_chain_breaks'])} 处 Cα 异常连接。")
        if not isinstance(g.get(residues_key), list):
            input_missing.append(title + '界面残基列表'); continue
        low = sorted(set(g[residues_key]) & set(q['residues_plddt_below_50']))
        if low: issues.append(f"{title}界面有 {len(low)} 个 pLDDT <50 的残基：" + '、'.join(low[:6]) + '。')
    if g['vdw_overlap_pairs'] > 0: issues.insert(0, '存在达到本报告阈值的重原子范德华球重叠，需逐对核查。')
    if issues:
        return _result('REVIEW', reasons + issues + (["另缺少：" + '、'.join(input_missing)] if input_missing else []), facts=facts)
    if input_missing:
        return _result('PENDING', reasons + ['输入或界面检查缺失，尚不能列为初筛候选。'], facts=facts, missing=input_missing)
    return _result('CANDIDATE', reasons + ['已通过本程序当前重原子与输入问题筛查；仍未验证界面化学与真实结合。'], facts=facts)


def interpret_report(report):
    poses = {m['pose_id']: model_interpretation(m, report) for m in report.get('models', [])}
    counts = {code: sum(p['code'] == code for p in poses.values()) for code in LEVELS}
    if report.get('status') != 'COMPLETED' or not poses: code = 'PENDING'
    elif counts['CANDIDATE']: code = 'CANDIDATE'
    elif counts['REVIEW']: code = 'REVIEW'
    elif counts['PENDING']: code = 'PENDING'
    else: code = 'REJECT'
    reasons = [f"本次已评估 {len(poses)} 个筛选构象：初筛候选 {counts['CANDIDATE']}，需复核 {counts['REVIEW']}，暂不采用 {counts['REJECT']}，证据不足 {counts['PENDING']}。",
        '结论范围仅限已筛选并检查的构象，未导出姿态不计为通过或失败。']
    sampling = report.get('sampling') or {}
    scope = '已运行全部生成区域，仍不等于充分采样或收敛。' if sampling.get('full_surface_sampled') else '采样覆盖有限或未记录，不能排除其他位置与姿态。'
    eligible = [m['pose_id'] for m in report.get('models', []) if poses[m['pose_id']]['code'] == 'CANDIDATE']
    return {'standard': standard(), 'summary': _result(code, reasons, counts=counts, eligible_pose_ids=eligible),
        'poses': poses, 'sampling': scope,
        'repeat': '重复支持须在本轮综合评估中核对实际设计及共同姿态；单次初筛候选不代表重复验证通过。'}


def interpreted_report(report):
    """Enrich historic reports in memory without rewriting archived evidence."""
    result = copy.deepcopy(report)
    result['interpretation'] = interpret_report(report)
    return result


def interpretation_markdown(report):
    data = interpret_report(report); summary = data['summary']; spec = data['standard']
    lines = ['## 统一结果解读', '', f"判读标准：{spec['version']}", f"当前判断：{summary['label']}",
        *['- ' + r for r in summary['reasons']], '', '下一步：' + summary['next'],
        data['sampling'], data['repeat'], '', '| 构象 | 当前判断 | 依据 | 下一步 |', '| --- | --- | --- | --- |']
    for ident, p in data['poses'].items():
        lines.append('| ' + ' | '.join([ident, p['label'], '；'.join(p['reasons']), p['next']]).replace('\n', ' ') + ' |')
    lines += ['', '### 统一判读规则', '', *['- ' + rule for rule in spec['rules']], '', spec['scope'], spec['unmeasured'],
        *[f"- [{s['label']}]({s['url']})" for s in spec['sources']]]
    return '\n'.join(lines)
