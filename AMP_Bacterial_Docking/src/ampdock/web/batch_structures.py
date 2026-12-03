"""Inspect and register local PDB uploads against current study references."""

import base64
import binascii
from collections import defaultdict
from pathlib import Path

from ..docking.input_checks import require_applicable
from ..docking.ppi import checked_input, input_rows, pdb_ca, reference_rows, register_input
from ..utils.core import digest


MAX_FILES = 50


def decoded_files(files, size_limit):
    if not isinstance(files, list) or not 1 <= len(files) <= MAX_FILES:
        raise ValueError('每批请选择 1–50 个 PDB 文件')
    decoded = []
    total = 0
    for item in files:
        if not isinstance(item, dict):
            raise ValueError('结构文件记录无效')
        name = item.get('name')
        if not isinstance(name, str) or Path(name).name != name or any(c in name for c in '/\\:\r\n\x00') or Path(name).suffix.lower() != '.pdb':
            raise ValueError('请选择有效的 .pdb 文件')
        try:
            raw = base64.b64decode(item.get('content_base64', ''), validate=True)
        except (binascii.Error, TypeError, ValueError):
            raise ValueError('结构文件编码无效') from None
        total += len(raw)
        if total > size_limit:
            raise ValueError('每批文件合计最多 20 MiB，请拆分上传')
        decoded.append((item, name, raw))
    return decoded


def preview(root, role, files, size_limit):
    if role not in {'candidate', 'receptor'}:
        raise ValueError('请选择候选结构或受体结构')
    by_sequence = defaultdict(list)
    key = 'candidate_id' if role == 'candidate' else 'target_id'
    for row in reference_rows(root, role):
        sequence = row.get('sequence_normalized' if role == 'candidate' else 'target_sequence')
        if sequence:
            by_sequence[sequence].append(row)
    output = []
    for _, name, raw in decoded_files(files, size_limit):
        result = {'name': name, 'matches': []}
        output.append(result)
        try:
            points = pdb_ca(raw, strict=False)
            chains = sorted({point['chain'] for point in points})
            result.update(chains=chains, residues=len(points))
            if len(chains) != 1:
                raise ValueError('检测到多条链，请用单体结构登记或复合物分析流程')
            points = pdb_ca(raw)
            sequence = ''.join(point['aa'] for point in points)
        except (ValueError, UnicodeError) as error:
            result.update(status='INVALID', message=str(error))
            continue
        for row in by_sequence[sequence]:
            try:
                require_applicable(row, role)
                blocker = ''
            except ValueError as error:
                blocker = str(error)
            label = row.get('original_id') if role == 'candidate' else row.get('target_name')
            if role == 'receptor':
                label = ' · '.join(part for part in (label, row.get('organism'), row.get('strain')) if part)
            result['matches'].append({'id': row[key], 'label': label or row[key], 'blocker': blocker})
        if result['matches']:
            result.update(status='MATCHED')
        else:
            result.update(status='UNMATCHED', message='当前任务没有序列一致的登记对象，请先补充对应参考序列。')
    return {'files': output}


def register_batch(root, payload, size_limit):
    role = payload.get('role')
    reviewer, reason = payload.get('reviewer'), payload.get('reason')
    if role not in {'candidate', 'receptor'}:
        raise ValueError('请选择候选结构或受体结构')
    if not all(isinstance(value, str) and value.strip() for value in (reviewer, reason)):
        raise ValueError('请为本批填写准备记录人和结构依据')
    key = 'candidate_id' if role == 'candidate' else 'target_id'
    existing = defaultdict(list)
    for row in input_rows(root):
        if row.get('role') == role:
            existing[(row.get(key), row.get('sha256'))].append(row['input_id'])
    results = []
    for item, name, raw in decoded_files(payload.get('files'), size_limit):
        linked_id = item.get('linked_id')
        result = {'name': name, 'linked_id': linked_id}
        results.append(result)
        if not isinstance(linked_id, str) or not linked_id:
            result.update(status='FAILED', message='尚未选择关联对象')
            continue
        identity = (linked_id, digest(raw))
        for old_id in existing[identity]:
            try:
                checked_input(root, old_id, role)
            except (ValueError, KeyError, OSError):
                continue
            result.update(status='REUSED', input_id=old_id)
            break
        else:
            try:
                row = register_input(root, raw, name, role, linked_id, reviewer, reason)
            except (ValueError, OSError) as error:
                result.update(status='FAILED', message=str(error))
            else:
                result.update(status='IMPORTED', input_id=row['input_id'])
                existing[identity].append(row['input_id'])
    counts = {status.lower(): sum(row['status'] == status for row in results)
              for status in ('IMPORTED', 'REUSED', 'FAILED')}
    summary = f"新增 {counts['imported']}，复用 {counts['reused']}，失败 {counts['failed']}"
    return {'files': results, 'counts': counts, 'summary': summary,
            **({'warning': summary} if counts['failed'] else {})}
