"""Validated finite sampling choices shared by API and local calculation."""
import secrets
import hashlib
import json
from pathlib import Path
from ..utils.core import uid

FIXED = 'FIXED_START_REPEATS'
EXPLORE = 'REGION_EXPLORATION'

INDEPENDENT='INDEPENDENT_STARTS'

def sampling_parameters(payload):
    steps=payload.get('steps',100);scope=payload.get('search_scope','LOCAL');replicates=payload.get('replicates',1)
    seed=payload.get('seed',secrets.randbelow(2**30));count=payload.get('swarm_count',3)
    if type(steps) is not int or steps not in {10,20,50,100,200,500}:raise ValueError('步数请选择 10、20、50、100、200、500')
    if scope not in {'LOCAL','ALL_SURFACE'}:raise ValueError('采样覆盖范围无效')
    if scope=='LOCAL' and (type(count) is not int or not 1<=count<=2048):raise ValueError('局部swarm数量须为1–2048')
    if scope=='ALL_SURFACE':count=None
    if type(replicates) is not int or not 1<=replicates<=20:raise ValueError('独立重复数应为1–20')
    design=payload.get('sampling_design',INDEPENDENT if scope=='ALL_SURFACE' else FIXED)
    if design not in {FIXED,EXPLORE,INDEPENDENT}:raise ValueError('采样重复设计无效')
    points=payload.get('starting_points_seed',seed);anm=payload.get('anm_seed',324324)
    for value in [seed,points,anm]:
        if type(value) is not int or not 0<=value<2**31-(replicates-1)*104729:raise ValueError('随机种子范围无效')
    result={'steps':steps,'search_scope':scope,'swarm_count':count,'replicates':replicates,'seed':seed,'starting_points_seed':points,'anm_seed':anm,'sampling_design':design,'replicate_group':payload.get('replicate_group') or uid('sampling')}
    for key,default,lo,hi in [('glowworms',200,1,1000),('max_swarms',2048,1,10000),('timeout_seconds',86400 if scope=='ALL_SURFACE' else 36000,1,604800),('max_export_models',200,1,1000),('export_global_top',40,1,1000),('export_per_swarm',1 if scope=='ALL_SURFACE' else 10,1,1000)]:
        value=payload.get(key,default)
        if type(value) is not int or not lo<=value<=hi:raise ValueError('采样资源参数无效：'+key)
        result[key]=value
    for key,default,lo,hi in [('surface_density',50,1,1000),('swarm_radius',10,1,100)]:
        value=payload.get(key,default)
        if type(value) not in (int,float) or not __import__('math').isfinite(value) or not lo<=value<=hi:raise ValueError('表面布点参数无效：'+key)
        result[key]=value
    if scope=='LOCAL' and count>result['max_swarms']:raise ValueError('局部swarm数量超过资源上限')
    return result

def repeat_parameters(params,index):
    if type(index) is not int or not 0<=index<params['replicates']:raise ValueError('重复编号无效')
    offset=index*104729
    return {**params,'replicates':1,'seed':params['seed']+offset,'starting_points_seed':params['starting_points_seed']+(offset if params['sampling_design'] in {EXPLORE,INDEPENDENT} else 0),'anm_seed':params.get('anm_seed',324324)+(offset if params['sampling_design']==INDEPENDENT else 0),'replicate_index':index+1,'replicate_count':params['replicates']}

def select_swarms(centers,options):
    if not centers or len(centers)>options.get('max_swarms',2048):raise ValueError('自动布点数量超出已指定资源上限；不静默截取')
    if options.get('search_scope','LOCAL')=='ALL_SURFACE':return list(range(len(centers)))
    count=options.get('swarm_count',1)
    if count>len(centers):raise ValueError('局部请求超过实际生成中心数')
    selected=[0]
    while len(selected)<count:
        remaining=[i for i in range(len(centers)) if i not in selected]
        selected.append(max(remaining,key=lambda i:min(sum((centers[i][k]-centers[j][k])**2 for k in range(3)) for j in selected)))
    return selected

def select_exports(scores,options):
    ranked=sorted(scores,key=lambda r:(-r['score'],r['swarm'],r['native_index']));limit=options.get('max_export_models',200);chosen={}
    for r in ranked[:min(options.get('export_global_top',40),limit)]:chosen[(r['swarm'],r['native_index'])]=r
    groups={}
    for r in ranked:groups.setdefault(r['swarm'],[]).append(r)
    groups=dict(sorted(groups.items()))
    for index in range(options.get('export_per_swarm',10)):
        for group in groups.values():
            if len(group)>index and len(chosen)<limit:r=group[index];chosen[(r['swarm'],r['native_index'])]=r
    return sorted(chosen.values(),key=lambda r:(r['swarm'],-r['score'],r['native_index']))

def _hash(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def sampling_provenance(work,selected,design):
    """Fingerprint actual coordinates and native starting files before simulation."""
    work=Path(work)
    setup=json.loads((work/'setup.json').read_text())
    centers=[]
    for line in (work/'init/swarm_centers.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            centers.append([float(line[i:i+8]) for i in (30,38,46)])
    if len(centers)!=setup['swarms'] or not selected or len(set(selected))!=len(selected) or any(type(s) is not int or not 0<=s<len(centers) for s in selected):raise ValueError('采样中心记录异常')
    names=['setup.json','lightdock_receptor.pdb','lightdock_ligand.pdb']
    if setup.get('use_anm'):names+=['lightdock_rec.nm.npy','lightdock_lig.nm.npy']
    names+=['init/swarm_centers.pdb']+[f'init/initial_positions_{s}.dat' for s in selected]
    hashes={n:hashlib.sha256((work/n).read_bytes()).hexdigest() for n in names}
    rows=[{'swarm':s,'xyz':centers[s],'initial_positions_sha256':hashes[f'init/initial_positions_{s}.dat']} for s in selected]
    geometry={'prepared':{n:hashes[n] for n in ['lightdock_receptor.pdb','lightdock_ligand.pdb']},
      'centers':sorted(r['xyz'] for r in rows)}
    return {'version':1,'sampling_design':design,'selected_centers':rows,'source_files':hashes,
      'generated_swarms':len(centers),'executed_swarms':len(selected),'full_surface_sampled':sorted(selected)==list(range(len(centers))),
      'region_sha256':_hash(geometry),'fixed_start_sha256':_hash(hashes),
      'scope':'固定区域与全部初始姿态，仅改变 GSO 搜索种子；不检验不同初始取向的稳健性' if design==FIXED else '不同初始化与GSO/ANM种子的独立采样设计；需核对实际起点与覆盖' if design==INDEPENDENT else '区域探索，不用于同一区域受控重复结论'}

def verify_fixed_reference(current,reference):
    if current.get('sampling_design')!=FIXED or reference.get('sampling_design')!=FIXED:
        raise ValueError('固定起点参考的设计不一致')
    if not current.get('fixed_start_sha256') or current['fixed_start_sha256']!=reference.get('fixed_start_sha256'):
        raise ValueError('固定区域/初始姿态校验失败，已在模拟前停止')

def comparison_design(a,b):
    """Historical/unknown provenance never counts as controlled repetition."""
    pa=a.get('provenance') or {};pb=b.get('provenance') or {}
    same_start=bool(pa.get('fixed_start_sha256') and pa.get('fixed_start_sha256')==pb.get('fixed_start_sha256'))
    same_regions=bool(pa.get('region_sha256') and pa.get('region_sha256')==pb.get('region_sha256'))
    controlled=(a.get('sampling_design')==b.get('sampling_design')==FIXED and same_start and same_regions)
    return {'comparison_design':FIXED if controlled else 'EXPLORATORY_OR_UNKNOWN',
      'same_actual_regions':same_regions,'same_initial_conditions':same_start}


SCORING_FUNCTION = 'fastdfire'

def simulation_arguments(steps, seed, selected, search_scope='LOCAL'):
    """Native arguments with the historical DFIRE family now explicitly pinned."""
    args=['lightdock3.py','setup.json',str(steps),'-s',SCORING_FUNCTION,'-c','1','-sg',str(seed)]
    return args if search_scope=='ALL_SURFACE' else args+['-l',*map(str,selected)]

def scoring_provenance(report, commands=None):
    commands = commands or []
    simulation = [c.get('argv', []) for c in commands if c.get('stage') == 'simulation']
    functions=[]
    for argv in simulation:
        function=None
        for flag in ('-s', '--scoring'):
            if flag in argv and argv.index(flag)+1<len(argv): function=argv[argv.index(flag)+1]
        if function: functions.append(function)
    explicit=bool(simulation and len(functions)==len(simulation) and len(set(functions))==1)
    function=functions[0] if explicit else report.get('scoring_function')
    mismatch=explicit and report.get('scoring_function') not in (None,function)
    return {'status':'CONFLICT' if mismatch else ('EXPLICIT' if explicit else
              ('DECLARED_NOT_COMMAND_VERIFIED' if function else 'LEGACY_DEFAULT_UNVERIFIED')),
            'function':function, 'historical_expected_default':'fastdfire / DFIRE (LightDock 0.9.4)' if not function else None,
            'engine_version':report.get('engine_version'),
            'direction':'descending' if function in {'dfire','fastdfire'} or not function else 'NOT_ASSESSED',
            'simulation_argv':simulation,
            'meaning':'Raw ranking score; not binding free energy, Kd or antimicrobial activity.'}
