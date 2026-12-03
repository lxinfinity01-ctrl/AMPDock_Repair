"""Evidence for reading docking results from native runs and the independent batch archive."""
import json
import math
import re

from ..docking.ppi import pdb_ca, scores
from ..utils.core import digest


ARCHIVE = 'results/groupA_top11_独立分析'
ARCHIVE_RUN = re.compile(r'archive_group_(\d{2})')


def read_json(file):
    return json.loads(file.read_text(encoding='utf-8-sig'))


def archive_file(root, name):
    directory = (root / ARCHIVE).resolve()
    file = (directory / name).resolve()
    if not directory.is_relative_to(root) or not file.is_relative_to(directory):
        raise ValueError('归档文件路径无效')
    return file


def archive_pairs(root):
    file = archive_file(root, 'Top11_逐组结果.json')
    if not file.is_file():
        return []
    return [
        {'run_id': 'archive_group_' + pair['group'], 'group': pair['group'],
         'candidate_name': pair['amp'], 'target_name': pair['receptor']}
        for pair in read_json(file)['pairs'] if re.fullmatch(r'\d{2}', pair['group'])
    ]


def numeric(value):
    return type(value) in (float, int) and math.isfinite(value)


def rank(value, values, descending):
    if not numeric(value) or value not in values or not all(map(numeric, values)):
        return None
    better = (lambda other: other > value) if descending else (lambda other: other < value)
    return {'rank': 1 + sum(map(better, values)), 'total': len(values)}


def affinity_record(records, file, sha256):
    if not file or not sha256:
        return None
    return next((record for record in records
                 if record.get('tool') == 'prodigy' and record.get('status') == 'COMPLETED'
                 and record.get('input') == file and record.get('input_sha256') == sha256
                 and numeric((record.get('metrics') or {}).get('delta_g_kcal_mol'))), None)


def assessment(has_candidate, assessed, comparisons):
    if not has_candidate:
        return {'label': '本轮初筛未筛得候选' if assessed else '初筛证据不足',
                'summary': '判读范围为已评估的导出构象。' if assessed else '尚无完整初筛结果。'}
    if not comparisons:
        return {'label': '已筛得候选，界面复现待评估', 'summary': '尚无同口径的跨起始构象比较。'}
    if not any(row['shared'] for row in comparisons):
        return {'label': '已筛得候选，界面支持有限',
                'summary': '本轮在其他起始构象的已评估候选中未观察到该界面复现。'}
    label = ('已有受体接触残基集合一致的构象' if any(row['jaccard'] == 1 for row in comparisons)
             else '已筛得候选，界面有部分重合')
    return {'label': label, 'summary': '详见残基重合程度，结合姿态仍需复核。'}


def standard_assessment(root, report, analysis, evidence, records, score_spec):
    rows = (evidence or {}).get('poses', [])
    candidates = [row for row in rows if row['geometry_code'] == 'CANDIDATE']
    selected = next(iter(candidates or rows), None)
    assessed = bool(rows) and all(row['geometry_code'] != 'PENDING' for row in rows)
    if report.get('status') not in ('COMPLETED', 'PARTIAL'):
        candidates, selected, assessed = [], None, False
    result = assessment(bool(candidates), assessed, [])
    if not selected:
        return result
    models = report.get('models', [])
    descending = score_spec.get('direction') == 'descending'
    value = selected['score']
    exported = [m.get('native_score', m.get('dfire_score')) for m in models]
    raw_rank = None
    if (report.get('engine_id', 'lightdock_wsl') == 'lightdock_wsl'
            and report.get('status') == 'COMPLETED' and report.get('score_count')):
        raw_file = (root / 'results/ppi_runs' / report['run_id'] / 'scores.json').resolve()
        try:
            model = next(m for m in models if m['pose_id'] == selected['pose_id'])
            if raw_file.is_relative_to(root):
                raw = {(row['swarm'], row['pose_index']): row['dfire_score'] for row in read_json(raw_file)}
                if (len(raw) == report['score_count']
                        and raw.get((model['swarm'], model['native_index'])) == value):
                    raw_rank = rank(value, list(raw.values()), descending)
        except (OSError, ValueError, KeyError, TypeError, StopIteration):
            pass
    result['representative'] = {'pose_id': selected['pose_id'], 'score': value,
                                 'raw_rank': raw_rank, 'export_rank': rank(value, exported, descending),
                                 'is_candidate': bool(candidates)}
    result['affinity'] = affinity_record(records, selected.get('file'), selected.get('sha256'))
    scored = [(m, score) for m, score in zip(models, exported) if numeric(score)]
    if scored:
        choose = max if descending else min
        best, score = choose(scored, key=lambda item: item[1])
        result['highest_export'] = {'pose_id': best['pose_id'], 'score': score}
        geometries = {m['pose_id']: m.get('interface') or {} for m in analysis.get('models', [])}
        result['highest_comparison'] = contact_overlap(geometries.get(selected['pose_id'], {}),
                                                       geometries.get(best['pose_id'], {}))
    return result


def pose_key(pose):
    return pose['conformer'], pose['swarm'], pose['native_index']


def archive_stage(root, name):
    directory = archive_file(root, f'LightDock/{name}')
    settings = read_json(directory / 'sampling.json')
    progress = read_json(directory / 'progress.json')
    steps = progress['steps']
    swarms = progress['swarm_indices']
    receptor = digest((directory / 'receptor.pdb').read_bytes())
    sequence = ''.join(atom['aa'] for atom in pdb_ca((directory / 'ligand.pdb').read_bytes(), strict=False))
    if not sequence or progress['stage'] != 'EXPORTED':
        raise ValueError('独立分析的起始构象记录不完整')
    options = {key: value for key, value in settings.items()
               if key not in {'seed', 'anm_seed', 'starting_points_seed',
                              'max_export_models', 'export_global_top', 'export_per_swarm'}}
    return {'input': (receptor, sequence), 'settings': (steps, options),
            'swarms': swarms, 'steps': steps, 'glowworms': settings['glowworms']}


def archive_scores(root, stages, conformers):
    result = {}
    for conformer in conformers:
        name = conformer['conformer']
        stage = stages[name]
        count = 0
        for swarm in stage['swarms']:
            raw = archive_file(root, f'LightDock/{name}/swarm_{swarm}/gso_{stage["steps"]}.out')
            rows = scores(raw.read_text(encoding='utf-8'))
            if len(rows) != stage['glowworms']:
                return {}
            for row in rows:
                result[(name, swarm, row['pose_index'])] = row['dfire_score']
            count += len(rows)
        if count != conformer['native_scores']:
            return {}
    return result


def archive_pose(pose):
    name, swarm, index = pose_key(pose)
    return {'pose_id': f'{name} / 区域 {swarm} / 构象 {index}', 'conformer': name,
            'score': pose['fastdfire'], 'file': pose['model']}


def contact_overlap(a, b):
    cutoff = a.get('contact_cutoff_angstrom')
    if not numeric(cutoff) or cutoff <= 0 or cutoff != b.get('contact_cutoff_angstrom'):
        return None
    left, right = set(a.get('receptor_residues') or []), set(b.get('receptor_residues') or [])
    if not left or not right:
        return None
    shared = left & right
    return {'contact_cutoff_angstrom': cutoff,
            'reference_residues': len(left), 'compared_residues': len(right),
            'shared': len(shared), 'shared_residues': sorted(shared),
            'jaccard': len(shared) / len(left | right)}


def archive_detail(root, run_id):
    pair = next((pair for pair in archive_pairs(root) if pair['run_id'] == run_id), None)
    if pair is None:
        raise ValueError('当前研究没有此独立分析结果')
    group = pair['group']
    report_file = archive_file(root, f'group_{group}_lightdock_analysis.json')
    result = {'run': pair, 'assessment': assessment(False, False, [])}
    if not report_file.is_file():
        return result
    data = read_json(report_file)
    if data['group'] != group:
        raise ValueError('独立分析组号与报告不一致')
    result['report_file'] = report_file.relative_to(root).as_posix()
    result['structure_scope'] = data['structure_scope']
    conformers = data['conformers']
    poses = {}
    stages = {}
    for conformer in conformers:
        name = conformer['conformer']
        if not re.fullmatch(group + r'_conformer_\d+', name):
            raise ValueError('独立分析起始构象编号无效')
        for pose in conformer['poses']:
            key = pose_key(pose)
            if key[0] != name or key in poses:
                raise ValueError('独立分析的构象身份无效或重复')
            poses[key] = pose
        try:
            stages[name] = archive_stage(root, name)
        except (OSError, ValueError, KeyError, TypeError):
            continue
    review = data['review']
    has_candidate = review['zero_overlap'] > 0
    selected = review['representative']
    representative = poses.get(pose_key(selected)) if selected else None
    if representative is None:
        result['assessment'] = assessment(False, bool(poses), [])
        return result
    name = representative['conformer']
    inputs = stages.get(name, {}).get('input')
    comparable = {stage for stage in stages if inputs and stages[stage]['input'] == inputs}
    comparisons = []
    for pose in poses.values():
        geometry = pose['geometry']
        if (pose['conformer'] != name and pose['conformer'] in comparable
                and geometry['severe_pairs_below_2_angstrom'] == 0 and geometry['residue_contact_count'] > 0):
            comparison = contact_overlap(representative['geometry'], geometry)
            if comparison:
                comparisons.append({**archive_pose(pose), **comparison})
    values = [pose['fastdfire'] for pose in poses.values()]
    raw = {}
    if (len(stages) == len(conformers) == len(comparable)
            and all(stage['settings'] == stages[name]['settings'] for stage in stages.values())):
        try:
            raw = archive_scores(root, stages, conformers)
        except (OSError, ValueError, KeyError, TypeError):
            pass
    score = representative['fastdfire']
    full_rank = (rank(score, list(raw.values()), True)
                 if len(raw) == sum(conformer['native_scores'] for conformer in conformers)
                 and raw.get(pose_key(representative)) == score else None)
    best = max((pose for pose in poses.values() if numeric(pose['fastdfire'])),
               key=lambda pose: pose['fastdfire'], default=None)
    best_overlap = (contact_overlap(representative['geometry'], best['geometry'])
                    if best and (best['conformer'] == name or best['conformer'] in comparable) else None)
    mixed_settings = any(stage['input'] != stages[name]['input'] or stage['settings'] != stages[name]['settings']
                         for stage in stages.values()) if name in stages else False
    summary = assessment(has_candidate, bool(poses), comparisons)
    summary.update(representative={**archive_pose(representative), 'is_candidate': has_candidate,
                                    'raw_rank': full_rank, 'export_rank': None if mixed_settings else rank(score, values, True)},
                   comparisons=comparisons, highest_export=archive_pose(best) if best and not mixed_settings else None,
                   highest_comparison=None if mixed_settings else best_overlap)
    relative = representative['model']
    file = (root / relative).resolve()
    if file.is_relative_to(archive_file(root, 'LightDock')) and file.is_file():
        records = []
        for path in sorted((root / 'results/research_analysis').glob('*/report.json'), reverse=True):
            try:
                records.append(read_json(path))
            except (OSError, ValueError):
                continue
        summary['affinity'] = affinity_record(records, relative, digest(file.read_bytes()))
    else:
        summary['representative'].pop('file')
    result['assessment'] = summary
    return result
