"""Append-only scientific declarations, separate from technical input validation.

No molecule type is inferred from length; a declaration never proves activity.
"""
import json
import re
from pathlib import Path
from ..utils.core import digest, uid, now, write_new

FORMS = {'UNKNOWN':'活性实体未明确','FULL_LENGTH_PROTEIN':'完整蛋白模型',
         'STRUCTURED_PEPTIDE':'有明确折叠依据的肽模型','FLEXIBLE_PEPTIDE':'短柔性肽 / 需构象集合'}
SOURCE_TYPES = {'UNKNOWN','EXPERIMENTAL','ALPHAFOLD_MONOMER','OTHER_PREDICTED'}

CONTEXTS = {'UNKNOWN':'天然体系未核实','ISOLATED_MODEL':'仅研究孤立模型',
            'SOLUBLE_PROTEIN':'已声明可溶蛋白背景','MEMBRANE':'膜环境',
            'NUCLEIC_ACID':'核酸/天然复合物','COFACTOR':'必要辅因子体系'}

def _ident(value):
    if not isinstance(value,str) or not re.fullmatch(r'PPIINPUT_[A-Za-z0-9_]+',value):
        raise ValueError('输入编号无效')
    return value

def _directory(root, name, ident):
    root=Path(root).resolve(); path=root/'state'/name/_ident(ident)
    if not path.resolve().is_relative_to(root/'state'/name): raise ValueError('科学记录路径异常')
    return path

def checked_structure_bytes(root, ident):
    from ..docking.ppi import input_rows, pdb_ca
    ident=_ident(ident);root=Path(root).resolve()
    row=next((r for r in input_rows(root) if r.get('input_id')==ident),None)
    if row is None: raise ValueError('未找到当前任务的输入')
    path=(root/row.get('path','')).resolve()
    if not path.is_relative_to(root/'data/structures/ppi_inputs'): raise ValueError('结构路径异常')
    raw=path.read_bytes()
    if digest(raw)!=row.get('sha256'): raise ValueError('输入结构校验失败')
    points=pdb_ca(raw)
    if ''.join(p['aa'] for p in points)!=row.get('sequence'):raise ValueError('输入序列校验失败')
    return row,raw

def latest_declaration(root, row):
    # Reimporting identical bytes for the same registered object must not erase
    # its route restrictions. A correction is another dated record.
    from ..docking.ppi import input_rows
    key='candidate_id' if row.get('role')=='candidate' else 'target_id'
    owners=[r for r in input_rows(root) if r.get('role')==row.get('role')
            and r.get(key)==row.get(key) and r.get('sha256')==row.get('sha256')
            and r.get('reference_sha256')==row.get('reference_sha256')]
    if not any(r['input_id']==row['input_id'] for r in owners):owners.append(row)
    values=[]
    try:
        for owner in owners:
            for file in _directory(root,'scientific_profiles',owner['input_id']).glob('profile_*.json'):
                value=json.loads(file.read_text(encoding='utf-8'))
                if (not isinstance(value.get('created_at'),str) or value.get('record_id')!=file.stem
                        or value['input_id']!=owner['input_id'] or value['input_sha256']!=owner['sha256']
                        or value['molecular_form'] not in FORMS or value['system_context'] not in CONTEXTS
                        or value.get('model_source_type','UNKNOWN') not in SOURCE_TYPES
                        or not value['reviewer'].strip() or not value['reason'].strip()):
                    raise ValueError('invalid history or binding')
                values.append(value)
        if not values:return None
        value=max(values,key=lambda v:(v['created_at'],v['record_id']))
        return {**value,**({'inherited_from_input_id':value['input_id']} if value['input_id']!=row['input_id'] else {})}
    except (ValueError,KeyError,TypeError,AttributeError) as error:
        raise ValueError('科学声明记录损坏或与当前输入不一致，请检查记录') from error

def save_declaration(root,input_id,molecular_form='UNKNOWN',system_context='UNKNOWN',reviewer='',reason='',identity_evidence='',activity_evidence='',model_source_type='UNKNOWN'):
    if molecular_form not in FORMS or system_context not in CONTEXTS:raise ValueError('请选择有效的分子类型与体系背景')
    if model_source_type not in SOURCE_TYPES:raise ValueError('请选择有效的模型来源类型')
    for field in (reviewer,reason,identity_evidence,activity_evidence):
        if not isinstance(field,str) or len(field)>10000:raise ValueError('科学声明字段格式无效')
    if not reviewer.strip() or not reason.strip():raise ValueError('请填写记录人和声明依据')
    row,_=checked_structure_bytes(root,input_id)
    record={'record_id':uid('profile'),'input_id':input_id,'input_sha256':row['sha256'],
            'created_at':now(),'model_source_type':model_source_type,'molecular_form':molecular_form,'system_context':system_context,
            'reviewer':reviewer.strip(),'reason':reason.strip(),
            'identity_evidence':identity_evidence.strip(),'activity_evidence':activity_evidence.strip(),
            'activity_proven':False,'scope':'用户声明及证据记录，不是自动身份鉴定或活性确认'}
    path=_directory(root,'scientific_profiles',input_id)/(record['record_id']+'.json')
    record['file']=path.relative_to(Path(root).resolve()).as_posix()
    write_new(path,json.dumps(record,ensure_ascii=False,indent=2))
    return record

class DeclarationError(ValueError):
    """Scientific route restriction, not a failed coordinate check."""

def enforce_input_declaration(root,row):
    value=latest_declaration(root,row)
    if not value:return
    if value['molecular_form']=='FLEXIBLE_PEPTIDE':
        raise DeclarationError('已声明柔性肽，需要构象集合与专门肽对接路线；当前完整蛋白入口不适用')
    if value['system_context'] in {'MEMBRANE','NUCLEIC_ACID','COFACTOR'}:
        raise DeclarationError('已声明'+CONTEXTS[value['system_context']]+'，需要保留相应组分的专门方案')

def pae_binding(root,row):
    directory=_directory(root,'pae_inputs',row['input_id'])
    files=sorted(directory.glob('pae_*/binding.json'))
    if not files:return None
    try:
        values=[json.loads(item.read_text(encoding='utf-8')) for item in files]
        value=max(values,key=lambda v:(v['created_at'],v.get('file','')))
        if value['input_id']!=row['input_id'] or value['structure_sha256']!=row['sha256']:
            raise ValueError('PAE与输入不一致')
        file=(Path(root)/value['file']).resolve()
        if not file.is_relative_to(directory.resolve()) or digest(file.read_bytes())!=value['sha256']:
            raise ValueError('PAE原件校验失败')
        binding_file=file.parent/'binding.json'
        return {**value,'binding_file':binding_file.relative_to(Path(root).resolve()).as_posix(),'binding_sha256':digest(binding_file.read_bytes())}
    except (ValueError,KeyError,TypeError,OSError) as error:
        raise ValueError('PAE记录损坏或与当前输入不一致') from error

def save_pae(root,input_id,name,raw,reviewer,reason):
    from .evidence import validate_pae
    from .quality import atoms, residue_key
    if not isinstance(name,str) or Path(name).name!=name or '/' in name or '\\' in name or ':' in name or not name.lower().endswith('.json'):
        raise ValueError('请选择有效的PAE JSON文件名')
    if not isinstance(raw,bytes) or len(raw)>20*1024*1024:raise ValueError('PAE原件超过20 MiB或内容无效')
    if not isinstance(reviewer,str) or not isinstance(reason,str) or not reviewer.strip() or not reason.strip() or len(reviewer)>10000 or len(reason)>10000:
        raise ValueError('请填写PAE来源记录人和依据')
    row,structure=checked_structure_bytes(root,input_id)
    keys=[residue_key(a) for a in atoms(structure) if a['name']=='CA']
    try:payload=json.loads(raw.decode('utf-8'))
    except (ValueError,UnicodeError) as error:raise ValueError('PAE JSON无法解析') from error
    binding={'input_id':input_id,'structure_sha256':row['sha256'],'residue_keys':keys,'sha256':digest(raw)}
    summary=validate_pae(payload,binding)
    directory=_directory(root,'pae_inputs',input_id)/uid('pae')
    file=directory/'source.json'
    binding.update(file=file.relative_to(Path(root).resolve()).as_posix(),source_name=name,created_at=now(),reviewer=reviewer.strip(),reason=reason.strip(),
                   summary=summary,sequence_sha256=digest(row['sequence']),
                   scope='记录人声明PAE与完整原件残基顺序对应；矩阵本身不提供序列身份鉴定')
    write_new(file,raw);write_new(directory/'binding.json',json.dumps(binding,ensure_ascii=False,indent=2))
    return binding

def confidence_source(metadata, raw):
    """Only a structured declaration or original AF header licenses pLDDT.

    Free-text reasons, filenames and unrelated annotations are never evidence.
    B-factor range alone cannot distinguish experimental displacement factors.
    """
    kind=(metadata.get('scientific_declaration') or {}).get('model_source_type','UNKNOWN')
    basis='USER_DECLARATION' if kind!='UNKNOWN' else 'NOT_ESTABLISHED'
    if kind=='UNKNOWN' and metadata.get('prediction'):
        kind='ALPHAFOLD_MONOMER';basis='LOCAL_PREDICTION'
    if kind=='UNKNOWN' and re.search(r'^TITLE\s+ALPHAFOLD MONOMER V[0-9.]+ PREDICTION FOR ',raw.decode('utf-8',errors='replace'),re.M):
        kind='ALPHAFOLD_MONOMER';basis='ORIGINAL_PDB_TITLE'
    return {'source_type':kind,'basis':basis,'interpret_as_plddt':kind=='ALPHAFOLD_MONOMER',
            'scope':'来源声明需独立核实；B因子只有在来源支持时才解释为pLDDT。数据库模型版本不等于AlphaFold软件代际；单体预测不验证对接界面。'}

def input_profile(root,row,current=None,technical_error=None):
    current=current or {};blockers=[];warnings=[]
    try:decl=latest_declaration(root,row)
    except ValueError as error:decl=None;blockers.append(str(error))
    form=(decl or {}).get('molecular_form','UNKNOWN');context=(decl or {}).get('system_context','UNKNOWN')
    if technical_error:blockers.append(str(technical_error))
    if form=='FLEXIBLE_PEPTIDE':blockers.append('柔性肽需要构象集合与专门对接方法，当前路线尚未接入。')
    if context in {'MEMBRANE','NUCLEIC_ACID','COFACTOR'}:blockers.append(CONTEXTS[context]+'需要专门方案。')
    if form=='UNKNOWN':warnings.append('活性实体未明确；长度和全长序列匹配不会自动确认完整蛋白或成熟肽身份。')
    if context in {'UNKNOWN','ISOLATED_MODEL'}:warnings.append('仅探索孤立模型；天然装配、必要组分及功能环境尚未验证。')
    verified=current.get('identity_verified') is True
    if not verified:warnings.append('样本身份和活性实体仍需独立证据核实；数据库注释不证明抗菌活性。')
    try:
        _,raw=checked_structure_bytes(root,row['input_id'])
        source=confidence_source({**row,'scientific_declaration':decl},raw)
    except (ValueError,OSError,KeyError):source=confidence_source({**row,'scientific_declaration':decl},b'')
    is_predicted=source['source_type'] in {'ALPHAFOLD_MONOMER','OTHER_PREDICTED'}
    note=source['scope']
    try:
        pae=pae_binding(root,row)
        pae_state={'status':'AVAILABLE' if pae else 'NOT_ASSESSED','label':'已关联PAE；查看分析中的矩阵检查' if pae else 'PAE未评估；平均pLDDT不能替代域间位置检查'}
    except ValueError as error:pae_state={'status':'INVALID','label':str(error)};warnings.append(str(error))
    return {'input_id':row['input_id'],'role':row.get('role'),'label':row.get('label') or row.get('name'),
            'sequence_length':row.get('sequence_length'),'input_sha256':row.get('sha256'),
            'molecular_form':form,'system_context':context,'declaration':decl,
            'technical':{'status':'BLOCKED' if technical_error else 'PASSED','label':'输入技术检查需处理' if technical_error else '当前入口的序列和重原子检查通过',
                         'details':[str(technical_error)] if technical_error else ['不是完整立体化学验证，也不确认真实结合。']},
            'applicability':{'status':'BLOCKED' if blockers else 'LIMITED','label':'必须处理后才能运行' if blockers else '仅允许有限探索；科学解释受限',
                             'details':blockers or [FORMS[form],CONTEXTS[context]]},
            'identity':{'status':'REVIEW_RECORDED' if verified else 'UNVERIFIED','label':'已记录身份审核；活性未确认' if verified else '身份/活性实体待核实',
                        'details':[str(current.get('identity_annotation') or ''),(decl or {}).get('identity_evidence',''),(decl or {}).get('activity_evidence','')]},
            'input_note':re.sub(r'^统一本机参考准备；来源 \{.*?\}。','',str(row.get('reason',''))),
            'warnings':list(dict.fromkeys(warnings)),'blockers':list(dict.fromkeys(blockers)),
            'activity_proven':False,'pae':pae_state,'model_source':{**source,'label':'预测单体模型' if is_predicted else '来源属性待核对','note':note,'preparation_note':row.get('reason','')}}

def pair_profile(candidate,receptor):
    blockers=list(dict.fromkeys(candidate['blockers']+receptor['blockers']))
    warnings=list(dict.fromkeys(candidate['warnings']+receptor['warnings']))
    return {'technical':{'status':'PASSED' if all(p['technical']['status']=='PASSED' for p in (candidate,receptor)) else 'BLOCKED',
                         'label':'双方当前入口技术检查通过，不等于科学验证通过','details':[]},
            'applicability':{'status':'BLOCKED' if blockers else 'LIMITED','label':'必须处理后运行' if blockers else '允许孤立模型探索，解释受限','details':blockers},
            'identity':{'status':'REVIEW_RECORDED' if all(p['identity']['status']=='REVIEW_RECORDED' for p in (candidate,receptor)) else 'UNVERIFIED',
                        'label':'身份与功能证据需分别核实','details':[]},
            'input_notes':[{'role':p['role'],'text':p['input_note']} for p in (candidate,receptor) if p.get('input_note')],
            'warnings':warnings,'blockers':blockers,'candidate':candidate,'receptor':receptor,'activity_proven':False}
