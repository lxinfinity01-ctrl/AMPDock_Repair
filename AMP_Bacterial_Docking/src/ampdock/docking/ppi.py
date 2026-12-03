"""Full-length, single-chain protein inputs for explicitly exploratory docking."""
import json
import math
import re
from pathlib import Path
from .input_checks import complete_atoms, require_applicable
from ..utils.core import database, records, digest, uid, now, write_new, audit

AA = dict(zip(
    'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
    'ARNDCQEGHILKMFPSTWYV'))

def pdb_ca(raw, strict=True):
    """Return ordered C-alpha atoms; never remove residues or guess missing atoms."""
    text = raw.decode('ascii')
    if len(raw) > 20 * 1024 * 1024: raise ValueError('PDB 超过 20 MiB')
    if sum(line.startswith('MODEL ') for line in text.splitlines()) > 1:
        raise ValueError('请提供单一构象 PDB，多模型文件需要先明确选择')
    residues = {}; coordinates = {}; ca = []; chains = set(); seen = set(); atom_ids = set(); serials = set()
    for line in text.splitlines():
        if line.startswith('HETATM') and strict:
            raise ValueError('存在配体、辅因子或非标准残基；本入口不自动删除，需单独准备方案')
        if not line.startswith('ATOM  '): continue
        if len(line) < 54: raise ValueError('PDB 原子行不完整')
        if strict:
            try: serial=int(line[6:11])
            except ValueError: raise ValueError('PDB原子编号无效')
            if serial<=0 or serial in serials: raise ValueError('PDB原子编号重复或无效，无法唯一选择原子')
            serials.add(serial)
        if line[16:17].strip() not in {'', 'A'}: raise ValueError('存在未选择的替代构象，需要先明确选择')
        res = line[17:20].strip()
        if res not in AA: raise ValueError('不支持的蛋白残基：' + res)
        chain = line[21:22]; key = (chain, line[22:27])
        atom_key = (key, line[12:16].strip())
        if strict and atom_key in atom_ids: raise ValueError('同一残基存在重复原子或未明确选择的替代构象')
        atom_ids.add(atom_key)
        if strict and key in residues and residues[key] != res: raise ValueError('同一位置存在不同残基')
        residues[key] = res; chains.add(chain)
        xyz = [float(line[start:start+8]) for start in (30, 38, 46)]
        if not all(math.isfinite(x) for x in xyz): raise ValueError('坐标含非有限数值')
        coordinates.setdefault(key, {})[line[12:16].strip()] = xyz
        if line[12:16].strip() == 'CA':
            if strict and key in seen: raise ValueError('存在重复 Cα 残基')
            seen.add(key); ca.append({'aa': AA[res], 'chain': chain.strip() or '_', 'residue': line[22:27].strip(), 'xyz': xyz})
    if strict and len(chains) > 1:
        raise ValueError('本入口要求完整单链蛋白，每个残基均须有 Cα；复合物需独立方案')
    if strict: complete_atoms(residues, coordinates)
    if not ca: raise ValueError('没有蛋白质 Cα 坐标')
    if len(ca) > 3000: raise ValueError('单个输入超过本入口 3000 残基资源上限')
    return ca

def input_rows(root):
    folder = Path(root)/'state/ppi_inputs'
    rows = []
    for file in sorted(folder.glob('*.json')):
        try: rows.append(json.loads(file.read_text(encoding='utf-8')))
        except (ValueError, OSError): continue
    return rows

def reference_rows(root, role):
    """Read current references including audited candidate annotations."""
    with database(root) as con:
        rows = records(con, 'candidates' if role == 'candidate' else 'targets')
        if role == 'candidate':
            annotations = {r['candidate_id']: r for r in records(con, 'annotations')}
            rows = [{**row, **annotations.get(row['candidate_id'], {})} for row in rows]
    return rows

def reference_identity(row):
    """Bind new receptor preparations to the concrete reference, never its display name."""
    return {key: str(row.get(key) or '').strip().casefold()
            for key in ('organism', 'strain', 'gene_name', 'accession', 'target_class')}

def register_input(root, raw, name, role, linked_id, reviewer, reason, source='本地 PDB 导入',
                   structure_selection=None, prediction=None):
    root = Path(root)
    if role not in {'candidate', 'receptor'}: raise ValueError('请选择候选或受体角色')
    if not reviewer.strip() or not reason.strip(): raise ValueError('请填写准备记录人和结构依据')
    if Path(name).name != name or not name.lower().endswith('.pdb') or '/' in name or '\\' in name or ':' in name:
        raise ValueError('请提供有效的 PDB 文件名')
    points = pdb_ca(raw); sequence = ''.join(p['aa'] for p in points)
    table = reference_rows(root, role)
    key = 'candidate_id' if role == 'candidate' else 'target_id'
    row = next((r for r in table if r.get(key) == linked_id), None)
    if row is None: raise ValueError('关联的候选或靶点不存在')
    reference = row.get('sequence_normalized', '') if role == 'candidate' else row.get('target_sequence', '')
    context = require_applicable(row, role)
    if not reference: raise ValueError('请先为关联对象填写完整参考序列，才能核对全长结构')
    if sequence != reference: raise ValueError('PDB 残基序列与完整参考序列不一致；不会自动截短或替换')
    ident = uid('PPIINPUT')
    path = write_new(root/'data/structures/ppi_inputs'/ident/name, raw)
    record = {'input_id': ident, 'role': role, key: linked_id, 'name': name,
              'label': row.get('original_id') or row.get('target_name') or linked_id,
              'path': str(path.relative_to(root)).replace('\\', '/'), 'sha256': digest(raw),
              'sequence': sequence, 'sequence_length': len(sequence), 'full_length_match': True,
              'reviewer': reviewer, 'reason': reason, 'source': source, 'created_at': now(),
              'scope': 'EXPLORATORY_PPI', 'identity_or_activity_proven': False,
              'reference_sha256': digest(reference), 'applicability': context}
    if role == 'receptor': record['reference_identity'] = reference_identity(row)
    if structure_selection is not None: record['structure_selection'] = structure_selection
    if prediction is not None: record['prediction'] = prediction
    write_new(root/'state/ppi_inputs'/(ident+'.json'), json.dumps(record, ensure_ascii=False, indent=2))
    audit(root, 'ppi_input_registered', {k:v for k,v in record.items() if k != 'sequence'})
    return record

def checked_input(root, ident, role):
    if not isinstance(ident, str) or not re.fullmatch(r'PPIINPUT_[A-Za-z0-9_]+', ident): raise ValueError('输入编号无效')
    row = next((r for r in input_rows(root) if r['input_id'] == ident and r['role'] == role), None)
    if row is None: raise ValueError('未找到已准备的完整结构')
    file = (Path(root)/row['path']).resolve()
    if not file.is_relative_to((Path(root)/'data/structures/ppi_inputs').resolve()): raise ValueError('结构路径超出输入目录')
    raw = file.read_bytes()
    if digest(raw) != row['sha256']: raise ValueError('已准备结构的校验和变化，请重新导入')
    points = pdb_ca(raw)
    if ''.join(p['aa'] for p in points) != row['sequence']: raise ValueError('输入结构序列发生变化')
    table = reference_rows(root, role)
    key = 'candidate_id' if role == 'candidate' else 'target_id'
    current = next((r for r in table if r.get(key) == row[key]), {})
    if role == 'receptor':
        if row.get('reference_identity') is not None and row['reference_identity'] != reference_identity(current):
            raise ValueError('受体参考身份已变化，请重新审核准备结构')
    require_applicable(current, role)
    reference = current.get('sequence_normalized', '') if role == 'candidate' else current.get('target_sequence', '')
    if digest(reference) != row['reference_sha256']: raise ValueError('参考序列已变化，请重新准备结构')
    from ..analysis.profile import enforce_input_declaration, latest_declaration, pae_binding
    enforce_input_declaration(root, row)
    enriched=dict(row)
    declaration=latest_declaration(root,row)
    if declaration: enriched['scientific_declaration']=declaration
    pae=pae_binding(root,row)
    if pae: enriched['pae']=pae
    return enriched, file

def scores(raw):
    result = []
    for line in raw.splitlines():
        if not line.strip() or line.lstrip().startswith('#'): continue
        if not line.lstrip().startswith('(') or ')' not in line: raise ValueError('LightDock 评分行格式异常')
        tail = line.split(')', 1)[1].split()
        if len(tail) != 6: raise ValueError('LightDock 评分列数异常')
        value = float(tail[-1])
        if not math.isfinite(value): raise ValueError('LightDock 得分不是有限数值')
        result.append({'pose_index': len(result), 'dfire_score': value})
    if not result: raise ValueError('没有真实引擎评分')
    return result
