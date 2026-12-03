"""Queue local AlphaFold2 single-chain predictions and explicitly register selected models."""

import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

from ..batch.pairing import load as load_pairing
from ..docking.engines.lightdock_wsl import DISTRO, linux_path
from ..docking.input_checks import applicability
from ..docking.ppi import checked_input, input_rows, pdb_ca, reference_identity, reference_rows, register_input
from ..utils.core import atomic_view, digest, uid, write_new


ENGINE = 'ColabFold 1.6.3 / AlphaFold2 pTM'
PROFILE = {'engine': ENGINE, 'msa_mode': 'single_sequence', 'models': 5, 'recycles': 3, 'seed': 0}
FOLDER = Path('results/structure_prediction')
ROLES = {'candidate': ('candidate_id', 'sequence_normalized', 'original_id'),
         'receptor': ('target_id', 'target_sequence', 'target_name')}
MODEL_FILE = re.compile(r'structure_unrelaxed_rank_(\d+)_([A-Za-z0-9_]+)\.pdb')
RUNTIME = '/home/ampdock/.local/share/ampdock/alphafold2-cpu'


def _references(root, scope):
    if scope not in ('study', 'paired'):
        raise ValueError('结构预测范围无效')
    tables = {role: reference_rows(root, role) for role in ROLES}
    if scope == 'paired':
        pairing = load_pairing(root)
        if pairing is not None:
            lookup = {role: {row[fields[0]] for row in tables[role]} for role, fields in ROLES.items()}
            pairs = [row for row in pairing['rows'] if all(row[fields[0]] in lookup[role]
                                                          for role, fields in ROLES.items())]
            for role, fields in ROLES.items():
                ids = {pair[fields[0]] for pair in pairs}
                tables[role] = [row for row in tables[role] if row[fields[0]] in ids]
        elif not all(tables.values()):
            return {}
    return {(role, row[ROLES[role][0]]): row for role, rows in tables.items() for row in rows}


def _prepared(root):
    prepared = set()
    for item in input_rows(root):
        role = item.get('role')
        if role not in ROLES:
            continue
        ref = (role, item.get(ROLES[role][0]))
        if ref in prepared:
            continue
        try:
            checked_input(root, item['input_id'], role)
        except (ValueError, OSError, KeyError):
            continue
        prepared.add(ref)
    return prepared


def _scope(root, scope):
    refs = _references(root, scope)
    return refs, _prepared(root) if refs else set()


def _sequence(row, role):
    value = row.get(ROLES[role][1]) or ''
    reasons = applicability(row, role)['reasons']
    if reasons:
        raise ValueError('；'.join(reasons))
    if not re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]{2,}', value):
        raise ValueError('请先登记由标准氨基酸组成的完整序列（至少 2 个残基）')
    if len(value) > 3000:
        raise ValueError('完整序列超过结构登记入口的 3000 残基上限')
    return value


def _key(sequence):
    return digest({'sequence_sha256': digest(sequence), 'profile': PROFILE})


def _report(root, key):
    folder = (root / FOLDER / key).resolve()
    if not folder.is_relative_to((root / FOLDER).resolve()):
        return None
    try:
        report = json.loads((folder / 'prediction.json').read_text(encoding='utf-8'))
        if report['key'] == key and report['profile'] == PROFILE:
            models = [model for model in report['models']
                      if all((root / model[field]).resolve().is_relative_to(folder) and
                             (root / model[field]).is_file() for field in ('pdb', 'scores'))]
            if models:
                return {**report, 'models': models}
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def preview(root, scope):
    refs, prepared = _scope(root, scope)
    groups = {}
    blocked = []
    for (role, ident), row in refs.items():
        if (role, ident) in prepared:
            continue
        ref = {'role': role, 'id': ident, 'label': row.get(ROLES[role][2]) or ident}
        ref['reference_identity'] = reference_identity(row) if role == 'receptor' else None
        try:
            sequence = _sequence(row, role)
        except ValueError as error:
            blocked.append({**ref, 'reason': str(error)})
            continue
        key = _key(sequence)
        if key not in groups:
            report = _report(root, key)
            groups[key] = {'key': key, 'length': len(sequence), 'refs': [],
                           'models': report['models'] if report else []}
        groups[key]['refs'].append(ref)
    return {'engine': ENGINE, 'groups': list(groups.values()), 'blocked': blocked}


def _selected(root, payload):
    refs, prepared = _scope(root, payload.get('scope'))
    items = payload.get('refs')
    if not isinstance(items, list) or not items:
        raise ValueError('请选择需要预测的候选或受体')
    grouped = {}
    for item in items:
        if not isinstance(item, dict) or not all(isinstance(item.get(k), str) for k in ('role', 'id')):
            raise ValueError('预测对象无效')
        ref = item['role'], item['id']
        if ref not in refs:
            raise ValueError('所选对象已不在本任务的配对范围，请重新选择')
        if ref not in prepared:
            sequence = _sequence(refs[ref], ref[0])
            grouped[_key(sequence)] = sequence
    if not grouped:
        raise ValueError('所选对象均已有经过检查的结构')
    return grouped


def _compute(runtime_root, work, cancel, heartbeat):
    script = runtime_root / 'tools/structure_prediction_worker.py'
    if os.name == 'nt':
        command = ['C:/Windows/System32/wsl.exe', '-d', DISTRO, '-u', 'ampdock', '--exec',
                   '/usr/bin/python3', linux_path(script), linux_path(work), RUNTIME]
    else:
        command = ['/usr/bin/python3', str(script), str(work), RUNTIME]
    marker = work / 'heartbeat'
    marker.touch()
    with (work / 'worker.log').open('wb') as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                   creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        try:
            while process.poll() is None:
                if cancel and cancel.is_set():
                    raise InterruptedError('已停止结构预测')
                marker.touch()
                heartbeat()
                time.sleep(1)
        finally:
            if process.poll() is None:
                (work / 'cancel.requested').touch()
                try:
                    process.wait(timeout=20)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
    if process.returncode:
        error_file = work / 'worker-error.txt'
        detail = error_file.read_text(encoding='utf-8').strip() if error_file.exists() else ''
        raise ValueError(detail or '本地 ColabFold 启动或计算失败（退出码 '+str(process.returncode)+'），请查看预测日志')


def _collect(root, work, sequence):
    models = []
    for file in sorted((work / 'models').glob('structure_unrelaxed_rank_*.pdb')):
        match = MODEL_FILE.fullmatch(file.name)
        if not match:
            continue
        rank, suffix = match.groups()
        scores = file.with_name(f'structure_scores_rank_{rank}_{suffix}.json')
        try:
            raw = file.read_bytes()
            scores_raw = scores.read_bytes()
            values = json.loads(scores_raw)
            confidence = values['plddt']
            if (len(confidence) != len(sequence) or
                    not all(isinstance(x, (int, float)) and math.isfinite(x) and 0 <= x <= 100 for x in confidence)):
                continue
        except (OSError, ValueError, KeyError, TypeError):
            continue
        try:
            actual = ''.join(point['aa'] for point in pdb_ca(raw, strict=False))
        except ValueError:
            continue
        if actual != sequence:
            continue
        try:
            pdb_ca(raw)
            issue = ''
        except ValueError as error:
            issue = str(error)
        models.append({'rank': int(rank), 'pdb': file.relative_to(root).as_posix(),
                       'scores': scores.relative_to(root).as_posix(), 'sha256': digest(raw),
                       'scores_sha256': digest(scores_raw), 'mean_plddt': round(sum(confidence) / len(confidence), 2),
                       'pae_available': 'pae' in values, 'input_issue': issue})
    if not models:
        raise ValueError('ColabFold 未生成与完整序列一致且包含置信度结果的模型')
    return models


def run(root, runtime_root, payload, cancel, progress):
    groups = _selected(root, payload)
    completed = 0
    errors = []
    start = time.monotonic()
    for index, (key, sequence) in enumerate(groups.items(), 1):
        if cancel and cancel.is_set():
            raise InterruptedError('已停止结构预测')
        if _report(root, key):
            completed += 1
            continue
        work = root / FOLDER / key / uid('run')
        write_new(work / 'structure.fasta', '>structure\n'+sequence+'\n')
        write_new(work / 'profile.json', json.dumps(PROFILE))
        message = f'正在预测 {index}/{len(groups)} 条 · {len(sequence)} aa'

        def heartbeat():
            progress({'message': message, 'seconds': int(time.monotonic()-start)})

        heartbeat()
        try:
            _compute(runtime_root, work, cancel, heartbeat)
            models = _collect(root, work, sequence)
            report = {'key': key, 'profile': PROFILE, 'sequence_sha256': digest(sequence), 'models': models}
            atomic_view(work.parent / 'prediction.json', json.dumps(report, ensure_ascii=False, indent=2))
            completed += 1
        except (ValueError, OSError) as error:
            errors.append({'key': key, 'error': str(error), 'log': (work / 'worker.log').relative_to(root).as_posix()})
            if not (work / 'worker-error.txt').exists():
                write_new(work / 'worker-error.txt', str(error))
    status = ('PARTIAL' if completed else 'FAILED') if errors else 'COMPLETED'
    return {'status': status, 'completed': completed, 'total': len(groups), 'failures': errors,
            'error': f'{len(errors)} 条预测失败。'+errors[0]['error'] if errors else ''}


def adopt(root, payload):
    role, ident, rank = (payload.get(key) for key in ('role', 'id', 'rank'))
    if not isinstance(role, str) or role not in ROLES or not isinstance(ident, str) or type(rank) is not int:
        raise ValueError('请选择具体对象和模型')
    if payload.get('confirm_model') is not True:
        raise ValueError('请先确认所选模型')
    reviewer, reason = (payload.get(k) for k in ('reviewer', 'reason'))
    if not all(isinstance(value, str) and value.strip() for value in (reviewer, reason)):
        raise ValueError('请填写准备记录人和结构依据')
    refs = _references(root, 'study')
    row = refs.get((role, ident))
    if row is None:
        raise ValueError('候选或受体已不存在')
    sequence = _sequence(row, role)
    key = _key(sequence)
    identity = reference_identity(row) if role == 'receptor' else None
    if payload.get('key') != key or payload.get('reference_identity') != identity:
        raise ValueError('参考对象的序列或身份已变化，请重新查看模型')
    report = _report(root, key)
    model = next((m for m in report['models'] if m['rank'] == rank), None) if report else None
    if model is None:
        raise ValueError('未找到这个预测模型')
    if model.get('input_issue'):
        raise ValueError(model['input_issue'])
    file = (root / model['pdb']).resolve()
    raw = file.read_bytes()
    scores = (root / model['scores']).read_bytes()
    if digest(raw) != model['sha256'] or digest(scores) != model['scores_sha256']:
        raise ValueError('预测模型或置信度文件发生变化，请重新检查')
    source = f'{ENGINE} · {key} · rank {rank}'
    for existing in input_rows(root):
        if (existing.get('role') == role and existing.get(ROLES[role][0]) == ident and
                existing.get('source') == source and existing.get('sha256') == model['sha256']):
            try:
                checked_input(root, existing['input_id'], role)
                return {'input_id': existing['input_id'], 'reused': True}
            except (ValueError, OSError, KeyError):
                pass
    record = register_input(root, raw, file.name, role, ident, reviewer.strip(), reason.strip(), source=source,
                            prediction={**model, 'profile': PROFILE, 'sequence_sha256': report['sequence_sha256']})
    return {'input_id': record['input_id']}
