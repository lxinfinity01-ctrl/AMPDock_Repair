"""Length-aware research routing. Recommendations never launch a calculation."""
from collections import Counter
import json
from pathlib import Path

STANDARD=set('ACDEFGHIKLMNPQRSTVWY')
TYPES={'unknown','linear','alpha','beta','disulfide','cyclic','disordered','multidomain'}
DEFAULT={'minimum':2,'short_max':30,'medium_max':100}

def limits(root=None):
    file=Path(root)/'config/amp_workflows.json' if root else None
    value=json.loads(file.read_text(encoding='utf-8'))['length_classes'] if file and file.exists() else dict(DEFAULT)
    if any(type(value.get(k)) is not int for k in DEFAULT) or not 2<=value['minimum']<=value['short_max']<value['medium_max']:
        raise ValueError('长度阈值必须为整数且 2 ≤ minimum ≤ short_max < medium_max')
    return value

def classify(length,config=None):
    c=config or DEFAULT
    return 'invalid' if length<c['minimum'] else 'short' if length<=c['short_max'] else 'medium' if length<=c['medium_max'] else 'long'

def fasta(text):
    if not isinstance(text,str) or len(text)>200000:raise ValueError('FASTA 输入必须是至多200000字符的文本')
    rows=[];name='candidate_1';parts=[];header=False
    for line in text.splitlines():
        if line.startswith('>'):
            if parts or header:rows.append((name,''.join(parts)))
            name=line[1:].strip() or 'candidate_'+str(len(rows)+1);parts=[];header=True
        else:parts.append(''.join(line.split()))
    if parts or header:rows.append((name,''.join(parts)))
    if not rows:raise ValueError('请输入序列或FASTA')
    return rows

def recommend(payload,root=None):
    c=limits(root);kind=payload.get('structure_type','unknown')
    if kind not in TYPES:raise ValueError('未知的结构类型')
    modifications=payload.get('modifications',[])
    if not isinstance(modifications,list) or any(not isinstance(x,str) for x in modifications):raise ValueError('modifications 必须为字符串数组')
    results=[]
    for name,raw in fasta(payload.get('sequence','')):
        # Lowercase is retained as a stereochemistry ambiguity, never silently normalized.
        seq=raw.upper();unusual=sorted(set(seq)-STANDARD);group=classify(len(seq),c)
        blockers=[];warnings=[];features=[]
        if group=='invalid':blockers.append('序列少于最小长度')
        if unusual:blockers.append('非标准残基或修饰标记：'+','.join(unusual)+'；需要明确残基映射')
        if any(x.islower() for x in raw):blockers.append('包含小写残基；请确认是否表示D-氨基酸后提供标准映射')
        if modifications:blockers.append('特殊修饰需要引擎和力场兼容性审核：'+'、'.join(modifications))
        if kind in {'cyclic','disulfide'}:blockers.append('需要确认环化/二硫键连接及拓扑，不得按普通线性肽运行')
        if seq.count('C')>=4:features.append('富含Cys：仅提示核查二硫键，不能从序列确定连接')
        if kind=='unknown':warnings.append('序列不能可靠确定二级结构、环化、柔性或多结构域；请结合结构人工确认')
        if payload.get('membrane_action'):warnings.append('可溶性蛋白对接不能完整解释膜破坏机制，需要单独建立膜环境方案')
        if group=='short':
            sampling='多构象柔性肽采样；比较结合位置、聚类一致性与构象质量'
            engines=[('cabsdock','recommended','无位点的柔性盲对接；网页通常≤30 aa，当前官网服务故障'),('hpepdock','recommended','专用肽盲对接；推荐<30 aa，30 aa处于建议边界'),('lightdock_wsl','comparison','使用多个经质控的肽构象进行独立搜索')]
        elif group=='medium':
            sampling='检查二级结构及柔性区域；按结构选择构象集合和柔性精修'
            engines=[('lightdock_wsl','recommended','蛋白–肽结构搜索；柔性区域需另行采样'),('cabsdock','experimental' if len(seq)<=50 else 'unsuitable','独立版本31–50 aa适用范围未验证'),('hpepdock','experimental' if len(seq)<=50 else 'unsuitable','超出推荐短肽范围；接受输入不等于可靠')]
        else:
            sampling='完整结构及多结构域检查；分析无序区、置信度、界面和跨引擎一致性'
            engines=[('lightdock_wsl','recommended','完整蛋白–蛋白搜索'),('cabsdock','unsuitable','不能使用短肽构象参数处理长链蛋白'),('hpepdock','unsuitable','超出推荐的短肽适用范围')]
        engines.append(('haddock3_wsl','recommended' if payload.get('known_site') else 'conditional','使用可信位点约束进行肽柔性对接' if payload.get('known_site') else '现有ranair为探索性盲搜索；标准约束肽示例不能作为盲对接证明'))
        if not payload.get('has_structure'):warnings.append('LightDock/HADDOCK3需要完整结构；短肽应准备构象集合')
        if kind=='disordered':warnings.append('高度柔性体系必须增加构象采样并评估结合前后变化')
        results.append({'id':name,'sequence':seq,'raw_sequence':raw,'length':len(seq),'length_class':group,'composition':dict(sorted(Counter(seq).items())),
          'structure_type':kind,'structure_type_source':'user_confirmed' if kind!='unknown' else 'unconfirmed','sequence_source':payload.get('source','user_input'),
          'structure_source':payload.get('structure_source'),'structure_confidence':None,'nonstandard_residues':unusual,'special_processing_required':bool(blockers),
          'features':features,'blockers':blockers,'warnings':warnings,'workflow':sampling,'qc_status':'NOT_CHECKED',
          'engines':[{'id':i,'recommendation':r,'reason':why,'input_requirements':'受体结构；肽序列/结构及拓扑' if i in {'cabsdock','hpepdock'} else '双方完整原子结构；构象集合及质控','execution':'BLOCKED' if blockers or group=='invalid' else 'USER_CONFIRMATION_REQUIRED'} for i,r,why in engines],
          'auxiliary':['Reduce / MolProbity / geometry','Arpeggio','PRODIGY（短肽外推需审查）','优选复合物 GROMACS + gmx_MMPBSA']})
    return {'length_classes':c,'classification_scope':'工程流程分类，不是生物学定义','candidates':results,'auto_run':False}
