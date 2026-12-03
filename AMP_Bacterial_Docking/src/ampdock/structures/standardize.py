"""Reusable input diagnosis and bounded geometry preparation, separate from admission.

One entity is prepared once and shared by its pairs. Neither a repaired geometry
nor an installed engine establishes a molecular state, activity, or valid pose.
"""
import json
import math
import os
import subprocess
from collections import Counter
from pathlib import Path

from ..analysis.quality import atoms, input_quality
from ..analysis.profile import confidence_source
from ..analysis.model_qc import METRICS
from ..docking.ppi import pdb_ca
from ..utils.core import digest, now, uid, write_new

VERSION = 'standard-preparation-v1'
SPECIAL = {
    'MEMBRANE': ('MEMBRANE_PPI', '膜取向、天然装配、占位及物理可及表面；验证膜对接协议'),
    'RNA': ('RNA_COMPLEX', '保留必要RNA/蛋白/离子，检查修饰核苷酸、拓扑和RNA兼容评分'),
    'LIPID': ('PROTEIN_LIPID', '确认化学型、立体化学、质子化、锚链、完整拓扑和膜兼容方法'),
    'COFACTOR': ('COFACTOR_AWARE', '确认辅因子种类、配位、氧化/质子化及完整参数；不能静默删除'),
}


def checked_file(root, reference):
    if not isinstance(reference, dict) or not reference.get('file') or not reference.get('sha256'):
        raise ValueError('文件必须有file及SHA256绑定')
    file = (Path(root) / reference['file']).resolve()
    if not file.is_relative_to(Path(root).resolve()):
        raise ValueError('输入或证据文件必须在项目目录内')
    raw = file.read_bytes()
    if digest(raw) != reference['sha256']:
        raise ValueError('SHA256不符：' + reference['file'])
    return file, raw


def native_qc(root, ref, sha):
    _, raw = checked_file(root, ref)
    data = json.loads(raw)
    metrics = data.get('metrics', {})
    if (data.get('status') != 'COMPLETED' or data.get('input_sha256') != sha
            or data.get('input_unchanged') is not True
            or any(type(metrics.get(k)) not in (int, float) or not math.isfinite(metrics[k]) or metrics[k] < 0 for k in METRICS)
            or any(metrics[k] > 100 for k in METRICS if k.endswith('_percent'))):
        raise ValueError('原生MolProbity未完整完成或与结构不绑定')
    # Retain the existing full-length preparation limits. This is not pose QC.
    clean = (metrics['cbeta_outliers'] == 0 and metrics['ramachandran_outliers_percent'] == 0
             and metrics['rotamer_outliers_percent'] <= 1.5 and metrics['clashscore'] < 10)
    return {'status': 'COMPLETED', 'geometry_eligible': clean, 'metrics': metrics, 'evidence': ref}


def compare_derivative(parent_raw, derived_raw, predicted):
    """No residue/atom deletion, terminal remodeling, or silent confidence change."""
    parent, derived = atoms(parent_raw), atoms(derived_raw)
    def indexed(data):
        rows = {(a['chain'], a['residue'], a['resname'], a['name']): a for a in data}
        if len(rows) != len(data):
            raise ValueError('重复原子或未决替代构象')
        return rows
    left, right = indexed(parent), indexed(derived)
    if left.keys() != right.keys():
        raise ValueError('派生结构改变原子身份；本流程不自动裁剪、补残基或去辅因子')
    if ''.join(a['aa'] for a in pdb_ca(parent_raw)) != ''.join(a['aa'] for a in pdb_ca(derived_raw)):
        raise ValueError('派生结构改变了序列')
    all_ca, core = [], []
    for key, a in left.items():
        b = right[key]
        if a['bfactor'] != b['bfactor']:
            raise ValueError('派生结构改变母模型B因子/置信度注释')
        if a['name'] == 'CA':
            distance = math.dist(a['xyz'], b['xyz'])
            all_ca.append(distance)
            if not predicted or (a['bfactor'] is not None and a['bfactor'] >= 70):
                core.append(distance)
    if not core:
        raise ValueError('没有可作为受约束参考的可靠Cα核心；需构象集合/结构依据')
    result = {'CA_RMS_A': math.sqrt(sum(x*x for x in all_ca)/len(all_ca)),
              'core_CA_RMS_A': math.sqrt(sum(x*x for x in core)/len(core)), 'core_CA_max_A': max(core)}
    if result['core_CA_RMS_A'] > .5 or result['core_CA_max_A'] > 1:
        raise ValueError('超过既定可靠核心位移限制')
    return result


def diagnose(root, entity):
    ident = entity['id']
    issues, warnings, actions = [], [], []
    result = {'id': ident, 'role': entity['role'], 'identity_classification': entity.get('identity_classification', 'UNRESOLVED'),
              'activity_status': entity.get('activity_status', 'UNVERIFIED'), 'issues': issues, 'warnings': warnings,
              'actions': actions, 'geometry': None, 'selected_structure': None, 'repair_candidate': False,
              'preparation_status': 'BLOCKED', 'scientific_admission': 'NOT_REASSESSED', 'execution_status': 'NOT_EXECUTED'}
    def issue(code, category, action):
        issues.append({'code': code, 'owner': entity['role'], 'category': category})
        actions.append(action)
    form = entity.get('molecular_form', 'UNKNOWN')
    required = entity.get('required_components', [])
    if not isinstance(required, list) or any(x not in SPECIAL for x in required):
        raise ValueError('required_components应为MEMBRANE/RNA/LIPID/COFACTOR数组')
    result['method_requirements'] = sorted(set(required))
    for component in sorted(set(required)):
        issue(component + '_PROTOCOL_REQUIRED', 'SYSTEM_METHOD', SPECIAL[component][1])
    if form in ('FLEXIBLE_PEPTIDE', 'CYCLIC_PEPTIDE', 'DISULFIDE_PEPTIDE', 'MATURE_PEPTIDE_UNRESOLVED'):
        issue('FORM_SPECIFIC_PREPARATION_REQUIRED', 'MOLECULAR_FORM', '确定成熟实体、连接拓扑及构象集合，使用已验证的肽路线')
    elif form not in ('FULL_LENGTH_PROTEIN', 'STRUCTURED_PEPTIDE', 'LIPID', 'RNA_COMPLEX'):
        issue('MOLECULAR_FORM_UNRESOLVED', 'IDENTITY', '核实分子形态；不能由长度判定AMP或成熟肽')
    inferred_identity=False
    if entity.get('exploratory_identity_review'):
        try:
            _,audit_raw=checked_file(root,entity['exploratory_identity_review']);audit=json.loads(audit_raw)
            inferred_identity=(audit.get('status')=='INFERRED_RBB_SUPPORTED' and audit.get('reciprocal_best_hit') is True
                and audit.get('unique_best_hits') is True and audit.get('taxonomy_and_sequence_matched') is True
                and audit.get('sequence')==entity.get('sequence') and audit.get('target_accession')==entity.get('reference_accession')
                and audit.get('identity_over_paired_residues',0)>=.25 and min(audit.get('query_coverage',0),audit.get('reference_coverage',0))>=.8
                and bool(audit.get('domain_annotations')))
            if inferred_identity:
                for key in ('PAO1_reference_proteome','Ecoli_reference_proteome','Ecoli_YejM_record'):checked_file(root,audit[key])
                result['identity_evidence_level']='INFERRED_PUTATIVE_ORTHOLOG'
                warnings.append('推定同源身份仅用于明确标注的探索性计算；功能和直接结合仍未证实')
        except (ValueError,OSError,KeyError,TypeError):
            inferred_identity=False
    if (entity.get('identity_classification', 'UNRESOLVED') == 'UNRESOLVED' or entity.get('target_identity_verified') is False) and not inferred_identity:
        issue('IDENTITY_REVIEW_REQUIRED', 'IDENTITY', '核实目标身份、物种菌株与建模实体的对应')
    if entity.get('activity_status', 'UNVERIFIED') != 'CONFIRMED':
        warnings.append('抗菌活性未证实；已知蛋白仅可按明确假说开展探索性PPI')
    if entity.get('native_context'):
        warnings.append(entity['native_context'])
    for reference in entity.get('reference_files', []):
        try:
            checked_file(root, reference)
        except (ValueError, OSError) as exc:
            issue('REFERENCE_FILE_INVALID', 'PROVENANCE', str(exc))
    if entity.get('prior_scientific_review'):
        try:
            checked_file(root, entity['prior_scientific_review'])
            result['prior_scientific_review'] = entity['prior_scientific_review']
            warnings.append('保留已有特定范围的探索性审查；本次标准准备不修改其准入或任务状态')
        except (ValueError, OSError) as exc:
            issue('PRIOR_REVIEW_BINDING_INVALID', 'PROVENANCE', str(exc))
    if not entity.get('structure'):
        code = 'SPECIAL_INPUT_NOT_PREPARED' if entity.get('reference_files') else 'STRUCTURE_MISSING'
        issue(code, 'INPUT', '已有原始参考，需准备专用计算输入' if entity.get('reference_files') else '按分子形态获取结构或有依据的构象集合；复用已有数据')
        return result
    try:
        _, parent_raw = checked_file(root, entity['structure'])
        if parent_raw.count(b'MODEL ') > 1:
            raise ValueError('多模型集合需逐构象登记，不自动选第一个')
        original_atoms = atoms(parent_raw)
        if len({(a['chain'], a['residue'], a['name']) for a in original_atoms}) != len(original_atoms):
            raise ValueError('重复原子或未决替代构象')
        sequence = ''.join(a['aa'] for a in pdb_ca(parent_raw))
        if sequence != entity.get('sequence'):
            raise ValueError('完整序列不匹配；成熟肽/结构域必须独立登记')
        source = confidence_source({'scientific_declaration': {'model_source_type': entity.get('model_source_type', 'UNKNOWN')}}, parent_raw)
        predicted = source['interpret_as_plddt']
        selected_raw = parent_raw
        selected = entity['structure']
        qc_ref = entity.get('native_qc')
        derivative = entity.get('derivative')
        if derivative:
            _, derived_raw = checked_file(root, derivative['structure'])
            result['displacement'] = compare_derivative(parent_raw, derived_raw, predicted)
            selected_raw, selected, qc_ref = derived_raw, derivative['structure'], derivative.get('native_qc')
            result['derivative_reused'] = True
        result['selected_structure'] = selected
        result['parent_structure'] = entity['structure']
        q = input_quality(selected_raw, predicted)
        result['geometry'] = q
        if q['missing_heavy_atoms'] or q['ca_chain_breaks']:
            issue('INCOMPLETE_STRUCTURE', 'INPUT_GEOMETRY', '核实缺失区与断链；需要有依据的重建，不自动裁剪或盲目补齐')
        result['confidence'] = source
        if source['source_type'] == 'UNKNOWN':
            issue('MODEL_SOURCE_UNKNOWN', 'CONFIDENCE', '核实模型来源；不把实验B因子当作pLDDT')
        elif source['source_type'] in ('ALPHAFOLD_MONOMER', 'OTHER_PREDICTED'):
            if predicted and q['plddt_status'] != 'ASSESSED':
                issue('CONFIDENCE_INVALID', 'CONFIDENCE', '核实逐残基置信度来源与取值')
            warnings.append('几何修复不提高pLDDT、不解决PAE或天然结构域取向；须重新审查界面')
            result['uncertainty_review_required'] = True
        try:
            qc = native_qc(root, qc_ref, selected['sha256'])
            result['native_qc'] = qc
            if not qc['geometry_eligible']:
                issue('GEOMETRY_OUTLIERS', 'INPUT_GEOMETRY', '仅尝试一次固定参数的受约束几何修复，再进行完整独立MolProbity检查')
        except (ValueError, OSError, TypeError, KeyError) as exc:
            issue('NATIVE_QC_UNVERIFIED', 'INPUT_GEOMETRY', '补齐或重新绑定完整原生MolProbity结果：' + str(exc))
        has_hetero = any(line.startswith(b'HETATM') for line in parent_raw.splitlines())
        if has_hetero:
            issue('HETERO_COMPONENT_REVIEW_REQUIRED', 'SYSTEM_METHOD', '逐项核实水、离子、配体和辅因子；不静默删去HETATM')
        if len({a['chain'] for a in original_atoms}) != 1:
            issue('ASSEMBLY_REVIEW_REQUIRED', 'SYSTEM_METHOD', '多链装配需显式映射，不通过合并链绕过体系审查')
        # A membrane context alone does not prevent protein-only internal geometry
        # preparation. Its method blocker remains after repair. Chemical/RNA/lipid
        # components still require their own complete topology before any repair.
        result['repair_candidate'] = (not (set(required)-{'MEMBRANE'}) and not derivative and form in ('FULL_LENGTH_PROTEIN', 'STRUCTURED_PEPTIDE')
            and source['source_type'] in ('EXPERIMENTAL', 'ALPHAFOLD_MONOMER')
            and not has_hetero and len({a['chain'] for a in original_atoms}) == 1
            and not q['missing_heavy_atoms'] and not q['ca_chain_breaks']
            and any(x['code'] == 'GEOMETRY_OUTLIERS' for x in issues)
            and not any(x['category'] in ('IDENTITY', 'MOLECULAR_FORM', 'CONFIDENCE') for x in issues))
    except (ValueError, OSError, KeyError, TypeError, UnicodeError) as exc:
        issue('INPUT_VERIFICATION_FAILED', 'INPUT', '修复文件/序列/SHA绑定问题：' + str(exc))
    result['preparation_status'] = 'BLOCKED' if issues else 'PREPARED_PENDING_SCIENTIFIC_REVIEW'
    return result


def process(root, manifest_file, repair=False):
    root = Path(root).resolve()
    raw = Path(manifest_file).read_bytes()
    request = json.loads(raw)
    entities = request['entities']
    if not entities or len({x['id'] for x in entities}) != len(entities) or any(x.get('role') not in ('candidate', 'receptor') for x in entities):
        raise ValueError('实体ID必须唯一，角色为candidate或receptor')
    folder = root/'results/standard_preparation'/uid('prep')
    folder.mkdir(parents=True)
    write_new(folder/'request.json', raw)
    assessed = []
    for entity in entities:
        try:
            row = diagnose(root, entity)
        except (ValueError, TypeError, KeyError, OSError) as exc:
            row = {'id': entity['id'], 'role': entity['role'], 'issues': [{'code': 'ENTITY_CONFIGURATION_INVALID', 'owner': entity['role'], 'category': 'INPUT'}],
                   'actions': [str(exc)], 'repair_candidate': False, 'preparation_status': 'BLOCKED'}
        if repair and row['repair_candidate']:
            try:
                row['repair'] = run_regularization(root, folder, entity, request.get('toolchain', {}))
                if row['repair'].get('derivative'):
                    row = {**diagnose(root, {**entity, 'derivative': row['repair']['derivative']}), 'repair': row['repair']}
            except (ValueError, OSError, KeyError, TypeError) as exc:
                row['repair'] = {'status': 'FAILED', 'error': str(exc), 'derivative': None}
        assessed.append(row)
    by_id = {x['id']: x for x in assessed}
    candidates = [x['id'] for x in entities if x['role'] == 'candidate']
    targets = [x['id'] for x in entities if x['role'] == 'receptor']
    pairs = []
    for c in candidates:
        for t in targets:
            rows = (by_id[c], by_id[t])
            requirements = sorted(set(rows[0].get('method_requirements', []) + rows[1].get('method_requirements', [])))
            pairs.append({'candidate_id': c, 'target_id': t,
                'method_routes': [SPECIAL[x][0] for x in requirements] or ['FORM_AWARE_PPI_REVIEW'],
                'issues': [{'entity_id': row['id'], **issue} for row in rows for issue in row['issues']],
                'preparation_status': 'BLOCKED' if any(row['issues'] for row in rows) else 'PREPARED_PENDING_SCIENTIFIC_REVIEW',
                'scientific_admission': 'NOT_REASSESSED', 'execution_status': 'NOT_EXECUTED'})
    result = {'version': VERSION, 'created_at': now(), 'manifest_sha256': digest(raw), 'entities': assessed, 'pairs': pairs,
              'pair_count': len(pairs), 'entity_status_counts': dict(Counter(x['preparation_status'] for x in assessed)),
              'pair_status_counts': dict(Counter(x['preparation_status'] for x in pairs)),
              'formal_admission_changed': False, 'docking_started': False,
              'scope': 'Input preparation only. Pose clashes require separate pose validation/refinement; no activity or binding inference.',
              'report_file': (folder/'report.json').relative_to(root).as_posix()}
    write_new(folder/'report.json', json.dumps(result, ensure_ascii=False, indent=2))
    return result


def run_regularization(root, folder, entity, tools):
    """One bounded attempt in an isolated subprocess; no relaxed retry ladder."""
    script = Path(__file__).resolve().parents[3]/'scripts/standardize_geometry.py'
    key = digest({'version': VERSION, 'entity': entity, 'tools': tools,
                  'worker_sha256': digest(script.read_bytes()), 'workflow_sha256': digest(Path(__file__).read_bytes())})
    cache = root/'state/standard_preparation'/(key+'.json')
    if cache.exists():
        try:
            cached = json.loads(cache.read_text(encoding='utf-8'))
            if cached['cache_key'] != key:
                raise ValueError('缓存绑定不符')
            _, raw = checked_file(root, cached['worker_result'])
            result = json.loads(raw)
            if result.get('derivative'):
                reused = diagnose(root, {**entity, 'derivative': result['derivative']})
                if any(x['category'] in ('INPUT', 'INPUT_GEOMETRY') for x in reused['issues']):
                    raise ValueError('缓存结构/质控复核未通过')
            return {**result, 'cache_reused': True}
        except (OSError, ValueError, KeyError, TypeError) as exc:
            return {'status': 'FAILED', 'error': '缓存不可验证，不重复执行：'+str(exc), 'derivative': None}
    lock = cache.with_suffix('.lock')
    lock.parent.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return {'status': 'WAITING_EXISTING_PREPARATION', 'error': '已有同输入准备锁，先核查既有任务，不重复运行', 'derivative': None}
    try:
        os.write(fd, json.dumps({'pid': os.getpid(), 'created_at': now(), 'cache_key': key}).encode())
        if cache.exists():
            return run_regularization(root, folder, entity, tools)
        return _execute_regularization(root, folder, entity, tools, script, cache, key)
    finally:
        os.close(fd)
        lock.unlink()


def _execute_regularization(root, folder, entity, tools, script, cache, key):
    destination = folder/('geometry_' + digest(entity['id'])[:16])
    destination.mkdir()
    request = {'entity': entity, 'project_root': str(root), 'output_directory': str(destination), 'toolchain': tools}
    write_new(destination/'request.json', json.dumps(request, ensure_ascii=False, indent=2))
    command = [tools.get('python', '/home/ampdock/.venvs/amp-qc_20261029/bin/python'), '-B', str(script), str(destination/'request.json')]
    if os.name == 'nt':
        from ..docking.engines.haddock_wsl import linux_path
        command = ['wsl.exe', '-d', tools.get('distro', 'AMP_Docking_Ubuntu_2204'), '--exec', command[0], '-B', linux_path(script), linux_path(destination/'request.json')]
    write_new(destination/'launch.json', json.dumps({'argv': command, 'timeout_seconds': 600}, indent=2))
    try:
        with (destination/'worker.log').open('wb') as log:
            run = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=600,
                                 creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        result = json.loads((destination/'result.json').read_text(encoding='utf-8'))
        if run.returncode:
            result.update(status='FAILED', derivative=None)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        result = {'status': 'FAILED', 'error': str(exc), 'derivative': None}
    receipt = destination/'validated_result.json'
    write_new(receipt, json.dumps(result, ensure_ascii=False, indent=2))
    write_new(cache, json.dumps({'cache_key': key, 'worker_result': {
        'file': receipt.relative_to(root).as_posix(), 'sha256': digest(receipt.read_bytes())}}, indent=2))
    return result
