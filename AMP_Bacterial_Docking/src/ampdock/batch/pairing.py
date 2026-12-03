"""Study-local CSV mapping for user-selected candidate and target pairs."""
import csv
import io
import json
from collections import defaultdict
from pathlib import Path

from ..docking.ppi import reference_rows
from ..utils.core import atomic_view, now


ID_COLUMNS = (('candidate_id', '候选id'), ('target_id', 'receptor_id', '受体id', '靶点id'))
MAX_ROWS = 5000
MAX_BYTES = 2 * 1024 * 1024


def pairing_file(root):
    return Path(root) / 'state' / 'batch_pairing.json'


def load(root):
    try:
        return json.loads(pairing_file(root).read_text(encoding='utf-8'))
    except FileNotFoundError:
        return None


def model_choices(root):
    folder = Path(root) / 'state' / 'batch_model_choices'
    return {file.stem: json.loads(file.read_text(encoding='utf-8')) for file in folder.glob('pair_*.json')}


def choose_models(root, ids, selections):
    from .inventory import matrix

    pair = next((row for row in matrix(root, load(root)) if row['pair_id'] == ids), None)
    if pair is None or not isinstance(selections, dict) or not selections:
        raise ValueError('找不到当前配对或未选择模型')
    saved = model_choices(root).get(ids, {})
    for role, input_id in selections.items():
        models = {model['input_id'] for model in pair.get(role + '_models', [])} if role in {'candidate', 'receptor'} else set()
        if not isinstance(input_id, str) or input_id not in models:
            raise ValueError('所选结构不在此配对的有效模型列表中')
        saved[role] = input_id
    file = Path(root) / 'state' / 'batch_model_choices' / (ids + '.json')
    atomic_view(file, json.dumps(saved, ensure_ascii=False))
    return {'status': 'SAVED'}


def _index(rows, key, alias):
    ids = {row[key]: row for row in rows}
    names = defaultdict(list)
    for row in rows:
        if row.get(alias):
            names[row[alias]].append(row)
    return ids, names


def _resolve(value, ids, names):
    return [ids[value]] if value in ids else names.get(value, [])


def preview(root, content):
    if not isinstance(content, str) or not content.strip():
        raise ValueError('请选择有内容的配对 CSV')
    if len(content.encode('utf-8')) > MAX_BYTES:
        raise ValueError('配对 CSV 最大为 2 MiB')
    reader = csv.reader(io.StringIO(content.lstrip('\ufeff'), newline=''), strict=True)
    candidates, targets = (_index(reference_rows(root, role), key, alias) for role, key, alias in (
        ('candidate', 'candidate_id', 'original_id'), ('receptor', 'target_id', 'target_name')))
    try:
        header = [value.strip().casefold() for value in next(reader, [])]
        matches = [[i for i, value in enumerate(header) if value in aliases] for aliases in ID_COLUMNS]
        if any(len(columns) != 1 for columns in matches):
            raise ValueError('配对 CSV 需各有一列 candidate_id（候选ID）和 target_id（受体ID）')
        ci, ti = (columns[0] for columns in matches)
        rows, errors, seen = [], [], set()
        count = 0
        for row in reader:
            if not any(value.strip() for value in row):
                continue
            count += 1
            if count > MAX_ROWS:
                raise ValueError(f'配对 CSV 最多支持 {MAX_ROWS} 行')
            line = reader.line_num
            if len(row) != len(header):
                errors.append({'line': line, 'message': '列数与表头不一致'})
                continue
            candidate, target = row[ci].strip(), row[ti].strip()
            resolved = []
            for value, label, index in [(candidate, '候选', candidates), (target, '受体', targets)]:
                choices = _resolve(value, *index)
                if len(choices) == 1:
                    resolved.append(choices[0])
                else:
                    reason = '匹配到多个对象，请使用工作台内部 ID' if choices else '未登记，请检查编号或先导入'
                    errors.append({'line': line, 'message': f'{label} {value or "（空）"}：{reason}'})
            if len(resolved) != 2:
                continue
            c, t = resolved
            key = c['candidate_id'], t['target_id']
            if key in seen:
                errors.append({'line': line, 'message': '该候选和受体组合已在表中出现'})
                continue
            seen.add(key)
            rows.append({'candidate_id': key[0], 'target_id': key[1],
                         'candidate_name': c.get('original_id') or key[0],
                         'target_name': t.get('target_name') or key[1]})
    except csv.Error as error:
        raise ValueError(f'配对 CSV 第 {reader.line_num} 行格式无效') from error
    if not count:
        raise ValueError('配对 CSV 至少需要一行数据')
    return {'rows': rows, 'errors': errors, 'total': count}


def update(root, payload):
    operation = payload.get('operation')
    if operation == 'clear':
        pairing_file(root).unlink(missing_ok=True)
        return {'pairing': None}
    if operation == 'choose_models':
        return choose_models(root, payload.get('pair_id'), payload.get('selections'))
    if operation not in {'preview', 'save'}:
        raise ValueError('配对表操作无效')
    result = preview(root, payload.get('csv'))
    if operation == 'save':
        if result['errors']:
            raise ValueError('配对表存在错误，请预览并修正后再保存')
        name = str(payload.get('name') or '配对表.csv').replace('\\', '/').split('/')[-1][:160]
        saved = {'name': name, 'saved_at': now(), 'rows': result['rows']}
        atomic_view(pairing_file(root), json.dumps(saved, ensure_ascii=False))
    return result
