"""Read-only overview of actual registered inputs; never approves docking."""
from .guided import TARGET_CATALOG
from ..docking.ppi import input_rows, checked_input, reference_rows
from ..docking.input_checks import applicability
from ..analysis.profile import input_profile, pair_profile, DeclarationError


def category_key(target):
    gene = str(target.get('gene_name', '')).casefold().strip()
    name = str(target.get('target_name', '')).casefold().strip()
    for item in TARGET_CATALOG:
        if item['gene_name'] and gene == item['gene_name'].casefold(): return item['key']
        if name == item['target_name'].casefold() or name.startswith(item['target_name'].casefold() + ' ·'):
            return item['key']
    return None


def readiness(root, candidates, targets, engine_available=False):
    valid = {'candidate': {}, 'receptor': {}}
    rejected = []; profiles = {}
    references = {'candidate': {r['candidate_id']:r for r in reference_rows(root,'candidate')},
                  'receptor': {r['target_id']:r for r in reference_rows(root,'receptor')}}
    for row in input_rows(root):
        role = row.get('role')
        if role not in valid: continue
        key_name = 'candidate_id' if role == 'candidate' else 'target_id'
        current_ref = references[role].get(row.get(key_name),{})
        try:
            checked, _ = checked_input(root, row.get('input_id'), role)
            profiles[row['input_id']] = input_profile(root,checked,current_ref)
            key = checked.get('candidate_id' if role == 'candidate' else 'target_id')
            valid[role].setdefault(key, []).append(checked)
        except (ValueError, OSError, KeyError, UnicodeError, TypeError) as error:
            rejected.append({'input_id': row.get('input_id'), 'reason': str(error)})
            profiles[row['input_id']] = input_profile(root,row,current_ref,None if isinstance(error,DeclarationError) else str(error))
    # The catalog supplies optional category labels; only registered targets
    # create columns. Custom targets retain a distinct concrete identity.
    catalog = {item['key']: item for item in TARGET_CATALOG}
    groups = {}
    for target in targets:
        key = category_key(target) or 'target:' + target['target_id']
        groups.setdefault(key, []).append(target)
    columns = []
    for key, members in groups.items():
        checks = [(target, applicability(target, 'receptor')) for target in members]
        unsupported = [reason for _, check in checks for reason in check['reasons']]
        special = '；'.join(dict.fromkeys(unsupported)) if all(not check['allowed'] for _, check in checks) else ''
        columns.append({'key': key, 'label': catalog[key]['label'] if key in catalog else members[0].get('target_name') or members[0]['target_id'],
                        'target_ids': [target['target_id'] for target in members], 'registered_count': len(members),
                        'special_reason': special,
                        'target_checks': [{'target_id': target['target_id'], **check} for target, check in checks]})
    def input_reasons(role,object_ids):
        key='candidate_id' if role=='candidate' else 'target_id'
        return list(dict.fromkeys(reason for row in input_rows(root) if row.get('role')==role and row.get(key) in object_ids
                                 for reason in profiles.get(row['input_id'],{}).get('blockers',[])))
    candidate_references = {row['candidate_id']: row for row in reference_rows(root, 'candidate')}
    rows = []; ready_cells = 0; ready_pairs = 0
    for index, candidate in enumerate(candidates, 1):
        cid = candidate['candidate_id']; prepared = valid['candidate'].get(cid, [])
        current = {**candidate, **candidate_references.get(cid, {})}
        context = applicability(current, 'candidate')
        annotation = str(current.get('identity_annotation', ''))
        candidate_blocks=input_reasons('candidate',{cid})
        note = ('；'.join(context['reasons']) if not context['allowed'] else
                '完整候选模型已核对；仅作探索性蛋白计算，天然体系背景未验证。' if prepared else '；'.join(candidate_blocks) if candidate_blocks else '缺少已校验并关联的完整候选 PDB，不自动截短。')
        cells = []
        for column in columns:
            members = groups[column['key']]
            receptors = [(target, r) for target in members if applicability(target, 'receptor')['allowed']
                         for r in valid['receptor'].get(target['target_id'], [])]
            reasons = []
            if not prepared: reasons.extend(candidate_blocks or ['候选缺少已准备的完整 PDB。'])
            reasons.extend(context['reasons'])
            if not receptors: reasons.extend(input_reasons('receptor',set(column['target_ids'])) or ['此类目标缺少通过校验的具体受体 PDB；登记名称或下载结构不等于已准备。'])
            if column['special_reason']: reasons.append(column['special_reason'])
            if not engine_available: reasons.append('本机引擎尚未通过执行及坐标导出验收。')
            pairs = []
            if not reasons:
                for cp in prepared:
                    for target, rp in receptors:
                        pairs.append({'candidate_input_id': cp['input_id'], 'receptor_input_id': rp['input_id'],
                                      'candidate_name': cp.get('name'), 'receptor_name': rp.get('name'),
                                      'target_id': target['target_id'], 'target_name': target.get('target_name'),
                                      'organism': target.get('organism'), 'strain': target.get('strain'),
                                      'accession': target.get('accession'), 'candidate_length': cp.get('sequence_length'),
                                      'receptor_length': rp.get('sequence_length'), 'source': rp.get('source'),
                                      'preparation_note': rp.get('reason'),
                                      'scientific_profile':pair_profile(profiles[cp['input_id']],profiles[rp['input_id']])})
            status = ('SPECIAL' if column['special_reason'] else 'CONTEXT' if not context['allowed'] else
                      'READY' if pairs else 'MISSING')
            if pairs: ready_cells += 1; ready_pairs += len(pairs)
            cells.append({'key': column['key'], 'status': status, 'reasons': reasons, 'pairs': pairs})
        rows.append({'candidate_id': cid, 'label': candidate.get('original_id') or '序列 ' + str(index),
                     'sequence_length': candidate.get('sequence_length'), 'note': note,
                     'identity_annotation': annotation, 'applicability': context, 'cells': cells})
    return {'columns': columns, 'rows': rows, 'ready_cells': ready_cells, 'ready_input_pairs': ready_pairs,
            'category_combinations': len(rows) * len(columns), 'registered_targets': len(targets),
            'scientific_profiles':list(profiles.values()),
            'uncategorized_targets': sum(category_key(t) is None for t in targets), 'invalid_inputs': rejected,
            'batch_execution_available': True, 'publication_ready': False,
            'scope': '按实际登记靶点汇总，预设目录仅用于分组。可试算仅指具体模型已通过当前入口校验；天然体系背景、可溶性及活性未验证。'}
