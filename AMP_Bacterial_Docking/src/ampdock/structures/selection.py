"""Explicit single-chain mmCIF conversion; no inferred repair or component cleanup."""
import json
import math
from pathlib import Path
from .cif import category,inspect_cif,parse_cif
from ..docking.ppi import pdb_ca,register_input
from ..utils.core import digest,write_new,atomic_view


def selected_pdb(raw,chain,acknowledged):
    if acknowledged is not True or not isinstance(chain,str) or not chain.strip():
        raise ValueError('mmCIF需明确label链编号，并确认链身份与体系组分')
    text=raw.decode('utf-8');report=inspect_cif(text);data=parse_cif(text)
    chosen=next((r for r in report['chains'] if r['chain_id']==chain),None)
    if not chosen or not chosen['polymer_type'].startswith('polypeptide'):
        raise ValueError('未找到所选蛋白label链；请查看原文件的链与组分')
    if any(not r['polymer_type'].startswith('polypeptide') for r in report['chains']):
        raise ValueError('原文件含非蛋白组分，需核对RNA等必要组分的专门方案，不自动删除')
    if chosen['missing_positions'] or not chosen['sequence']:
        raise ValueError('所选链缺失残基或参考序列未知，请先准备完整模型')
    rows=category(data,'_atom_site')
    if any(a.get('group_pdb','').upper()!='ATOM' for a in rows):
        raise ValueError('原文件含水、配体、辅因子或其他组分；不自动删除，请先明确准备适用的单链模型')
    classified={r['chain_id'] for r in report['chains']}
    if any(a.get('label_asym_id') not in classified for a in rows):
        raise ValueError('原文件含未分类原子链或组分元数据缺失，不自动丢弃')
    selected=[a for a in rows if a.get('label_asym_id')==chain]
    if len({a.get('pdbx_pdb_model_num','1') for a in selected})!=1:
        raise ValueError('所选链有多个构象模型，需先明确选择单一模型')
    lines=[]
    for i,a in enumerate(selected,1):
        alt=a.get('label_alt_id','.')
        if alt not in {'.','?',''}:raise ValueError('所选链存在替代构象，需先明确选择，不自动取A')
        atom=a.get('label_atom_id','');res=a.get('label_comp_id','');number=a.get('label_seq_id','')
        if not number.isdigit() or not 1<=int(number)<=9999 or len(atom)>4 or len(res)!=3 or i>99999:
            raise ValueError('所选链无法无歧义转换为PDB原子或残基编号')
        xyz=[float(a['cartn_'+x]) for x in 'xyz']
        if not all(math.isfinite(v) and len(f'{v:8.3f}')==8 for v in xyz):
            raise ValueError('坐标超出PDB字段范围，不能转换')
        element=a.get('type_symbol','').strip().upper()
        if not element or len(element)>2:raise ValueError('原子元素标记无效')
        occupancy=float(a.get('occupancy','1')) if a.get('occupancy','1') not in {'.','?'} else 1.
        bfactor=float(a.get('b_iso_or_equiv','0')) if a.get('b_iso_or_equiv','0') not in {'.','?'} else 0.
        if not all(math.isfinite(v) and len(f'{v:6.2f}')==6 for v in (occupancy,bfactor)):
            raise ValueError('占有率或B因子无法转换为PDB字段')
        lines.append(f'ATOM  {i:5d} {atom:^4s} {res} A{int(number):4d}    '+''.join(f'{v:8.3f}' for v in xyz)+f'{occupancy:6.2f}{bfactor:6.2f}          {element:>2s}  ')
    converted=('\n'.join(lines)+'\nEND\n').encode('ascii')
    points=pdb_ca(converted)
    if ''.join(p['aa'] for p in points)!=chosen['sequence']:
        raise ValueError('所选链的实际坐标序列与mmCIF完整参考不一致')
    details={'label_chain':chain,'output_chain':'A','source_sha256':digest(raw),'source_format':'mmCIF',
      'omitted_protein_chains':[r['chain_id'] for r in report['chains'] if r['chain_id']!=chain],
      'coordinate_precision_angstrom':0.001,'atom_count':len(selected),
      'policy':'explicit isolated chain; no missing-atom repair; PDB rounding only'}
    return converted,details


def register_selected(root,raw,name,role,linked_id,reviewer,reason,chain,acknowledged):
    if not isinstance(name,str) or Path(name).name!=name or any(c in name for c in '/\\:'):
        raise ValueError('原始结构文件名无效')
    pdb,selection=selected_pdb(raw,chain,acknowledged)
    original=Path(root)/'data/raw/structure_sources'/digest(raw)/name
    if original.exists():
        if digest(original.read_bytes())!=digest(raw):raise ValueError('原始结构留存校验失败')
    else:write_new(original,raw)
    selection['source_file']=original.relative_to(root).as_posix()
    return register_input(root,pdb,Path(name).stem+'-selected.pdb',role,linked_id,reviewer,reason,
                          source='mmCIF明确选链 · '+name+' · label '+chain,structure_selection=selection)
