"""Conservative input checks shared by preparation, overview and execution.

These checks describe the declared model and context. They do not establish a
protein's biological solubility, binding activity, or a repaired structure.
"""
import math
import re

SIDE = {
    'ALA':'CB','ARG':'CB CG CD NE CZ NH1 NH2','ASN':'CB CG OD1 ND2','ASP':'CB CG OD1 OD2',
    'CYS':'CB SG','GLN':'CB CG CD OE1 NE2','GLU':'CB CG CD OE1 OE2','GLY':'',
    'HIS':'CB CG ND1 CD2 CE1 NE2','ILE':'CB CG1 CG2 CD1','LEU':'CB CG CD1 CD2',
    'LYS':'CB CG CD CE NZ','MET':'CB CG SD CE','PHE':'CB CG CD1 CD2 CE1 CE2 CZ',
    'PRO':'CB CG CD','SER':'CB OG','THR':'CB OG1 CG2','TRP':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2',
    'TYR':'CB CG CD1 CD2 CE1 CE2 CZ OH','VAL':'CB CG1 CG2'}


def complete_atoms(residues, coordinates):
    """Reject missing required heavy atoms and obvious broken peptide links.

    Terminal OXT and hydrogens are optional. C-N 0.8–2.0 Å and Cα 2.5–4.5 Å
    are deliberately broad screening bounds, not stereochemical refinement.
    Residue numbering is not used to infer a break; coordinates are unchanged.
    """
    missing=[]
    for key,resname in residues.items():
        expected=('N CA C O '+SIDE[resname]).split()
        absent=[name for name in expected if name not in coordinates[key]]
        if absent: missing.append(_residue(key,resname)+' 缺少 '+', '.join(absent))
    if missing:
        raise ValueError('结构缺少必需重原子（仅 Cα 结构不能计算）：'+'；'.join(missing))
    previous=None
    for key,resname in residues.items():
        if previous:
            left,leftname=previous
            if left[0]==key[0]:
                cn=math.dist(coordinates[left]['C'],coordinates[key]['N'])
                ca=math.dist(coordinates[left]['CA'],coordinates[key]['CA'])
                if not .8 <= cn <= 2.0 or not 2.5 <= ca <= 4.5:
                    raise ValueError('相邻残基连接异常：'+_residue(left,leftname)+' → '+_residue(key,resname)
                                     +f'，C–N {cn:.3f} Å，Cα–Cα {ca:.3f} Å；请检查断链或坐标，不自动修复')
        previous=(key,resname)


def _residue(key, name):
    return (key[0].strip() or '_')+':'+name+key[1].strip()


def _text(value):
    if isinstance(value,dict):
        return ' '.join(str(k)+' '+_text(v) for k,v in value.items() if v not in (None,False,'',[],{}))
    if isinstance(value,(list,tuple,set)):
        return ' '.join(_text(v) for v in value)
    return str(value or '').strip().casefold()


def applicability(row, role):
    """One route decision using current reference fields, never a name approval.

    Missing context is explicitly unverified. The existing audited preparation
    record allows an exploratory isolated model, without declaring the natural
    system soluble. Any declared unsupported component overrides that review.
    """
    reasons=[]
    if role=='receptor' and (row.get('validation_status')=='INVALID' or
                            row.get('target_class')!='PROTEIN'):
        reasons.append('本入口需要有效的单链蛋白靶点登记；其他体系需要专门方案。')
    fields=('system_type','system_context','context_type','components','required_components',
            'subcellular_location','membrane_context','rna_context','lipid_context','cofactor_context')
    context=' '.join((field+' '+_text(row[field])) if field.endswith('_context') and field!='system_context' else _text(row.get(field))
                     for field in fields if _text(row.get(field)) not in {'','false','none','no','unknown','未知','无'})
    contexts=row.get('context')
    if isinstance(contexts,dict): context+=' '+_text(contexts)
    if any(word in context for word in ('membrane','transmembrane','膜')):
        reasons.append('已登记膜环境背景，需要专门方案，不能使用当前普通蛋白入口。')
    if re.search(r'(?<![a-z])rna(?![a-z])|ribonucle|核糖核酸',context):
        reasons.append('已登记 RNA 组分背景，需要保留组分的专门方案。')
    if any(word in context for word in ('lipid','脂质','脂膜')):
        reasons.append('已登记脂质背景，需要专门方案。')
    cofactors=_text(row.get('cofactors') or row.get('cofactor'))
    if cofactors and cofactors not in {'none','no','false','无','无辅因子','not required','unknown','未知'}:
        reasons.append('已登记辅因子背景，需要专门方案。')
    if (any(word in context for word in ('cofactor','iron-sulfur','iron sulfur','fe-s','heme','辅因子','铁硫'))
            or re.search(r'(?<![a-z])(?:fad|fmn|nadp?|nadph|nadh|hem|sf4|fes)(?![a-z])', context)):
        reasons.append('已登记辅因子背景，需要专门方案。')
    annotation=_text(row.get('identity_annotation'))
    if any(word in annotation for word in ('iron-sulfur','iron sulfur','fe-s','铁硫')):
        reasons.append('候选注释提示铁硫辅因子及天然复合物背景，需要专门方案。')
    # Known hazardous contexts remain a fallback when structured fields are absent.
    name=_text(row.get('target_name'))+' '+_text(row.get('gene_name'))
    if role=='receptor' and any(word in name for word in ('mexb','bama','yejm','ribosom','lipid')):
        reasons.append('该靶点涉及膜、RNA或脂质环境，需要专门方案，不能使用普通可溶蛋白入口。')
    reasons=list(dict.fromkeys(reasons))
    declared=bool(context.strip() or cofactors)
    return {'allowed':not reasons,'status':'UNSUPPORTED' if reasons else 'DECLARED_MODEL_CONTEXT' if declared else 'UNVERIFIED_CONTEXT',
            'reasons':reasons,'context_verified':False,
            'note':'仅支持经准备记录审核的孤立单链蛋白模型；天然体系背景与可溶性未由名称或 PDB 推断。'}


def require_applicable(row, role):
    result=applicability(row,role)
    if not result['allowed']: raise ValueError('；'.join(result['reasons']))
    return result
