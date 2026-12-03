"""HADDOCK-only parameters and reversible, strict heavy-atom normalization."""
import math
from ...analysis.quality import atoms, prepared
from ...utils.core import digest

ENGINE_ID='haddock3_wsl'
VERSION='2026.10.1'
SCORE={'name':'HADDOCK score','direction':'ascending','unit':'arbitrary units'}

def parameters(payload):
    values={key:payload.get(key,default) for key,default in [('sampling',200),('select',20),('seed',917),('ncores',4),('replicates',1),('timeout_seconds',86400)]}
    for key,value in values.items():
        if type(value) is not int:raise ValueError(key+' must be an integer')
    if not 1<=values['sampling']<=2000 or not 1<=values['select']<=min(values['sampling'],100):raise ValueError('HADDOCK模型数范围：1–2000，最小化数量1–100且不超过采样数')
    if not 0<=values['seed']<=2147480000 or not 1<=values['ncores']<=4 or not 1<=values['replicates']<=3 or not 1<=values['timeout_seconds']<=86400:raise ValueError('HADDOCK种子、核心、重复或时限无效')
    for key in ('flexref','mdref','mdscoring','cmrest','surfrest','ambig_fname','unambig_fname'):
        if payload.get(key):raise ValueError('本入口仅支持无外部界面约束的ranair盲对接和能量最小化')
    values["terminal_state"]=payload.get("terminal_state","FREE_CHARGED")
    if values["terminal_state"] not in {"FREE_CHARGED","NEUTRAL"}:raise ValueError("端基状态无效")
    return values

def stage_input(raw,role):
    data=prepared(atoms(raw));chain='A' if role=='receptor' else 'B';groups={};mapping=[];lines=[]
    for atom in data:
        key=(atom['chain'],atom['residue'])
        if key not in groups:
            groups[key]=len(groups)+1
            mapping.append({'sequence_index':groups[key],'original_chain':key[0],'original_residue':key[1],'resname':atom['resname'],'chain':chain})
        line=atom['line'].ljust(80)
        lines.append(line[:21]+chain+f'{groups[key]:4d}'+' '+line[27:72]+chain.ljust(4)+line[76:])
    return ('\n'.join(lines)+'\nEND\n').encode('ascii'),mapping

def normalize_model(raw,staged):
    """CNS adds H/OXT and may rename terminal atoms; never infer identity by atom count."""
    terminals={(a['chain'],a['residue']) for data in staged.values() for a in atoms(data)[-1:]}
    lookup={};aliases={'HSD':'HIS','HSE':'HIS','HIP':'HIS','HID':'HIS','HIE':'HIS'}
    native=raw.decode('ascii').splitlines()
    for line in native:
        if not line.startswith('ATOM  '):continue
        name=line[12:16].strip();res=aliases.get(line[17:20].strip(),line[17:20].strip())
        chain=line[21:22].strip() or line[72:76].strip()
        if name.startswith(('H','D')) or name.lstrip('0123456789').startswith(('H','D')):continue
        if name=='OT1':name='O'
        elif name=='OT2':name='OXT'
        if res=='ILE' and name=='CD':name='CD1'
        if name=='OXT':
            if (chain,line[22:27].strip()) not in terminals:raise ValueError('Unexpected nonterminal OXT')
            continue
        key=(chain,line[22:27].strip(),res,name)
        if key in lookup:raise ValueError('Duplicate CNS heavy atom '+str(key))
        xyz=[float(line[i:i+8]) for i in (30,38,46)]
        if not all(math.isfinite(x) for x in xyz):raise ValueError('Non-finite CNS coordinate')
        lookup[key]=(xyz,line)
    expected=[];out=[]
    for role in ('receptor','candidate'):
        for atom in atoms(staged[role]):
            key=(atom['chain'],atom['residue'],atom['resname'],atom['name']);expected.append(key)
            if key not in lookup:raise ValueError('Missing/mismatched CNS atom '+str(key))
            xyz,_=lookup[key];line=atom['line'].ljust(80)
            out.append(f'ATOM  {len(out)+1:5d}'+line[11:30]+''.join(f'{v:8.3f}' for v in xyz)+line[54:])
    if set(expected)!=set(lookup):raise ValueError('Unexpected CNS heavy atoms '+str(set(lookup)-set(expected)))
    return ('\n'.join(out)+'\nEND\n').encode('ascii')

def config(work,params):
    # All omitted parameters are captured in the native expanded parameters files.
    return '\n'.join(['run_dir = "native"','molecules = ["staged_receptor.pdb", "staged_candidate.pdb"]',
        'mode = "local"',f'ncores = {params["ncores"]}','clean = false','[topoaa]',
        '[topoaa.mol1]', 'charged_nter = '+str(params.get('terminal_state','FREE_CHARGED')=='FREE_CHARGED').lower(),'charged_cter = '+str(params.get('terminal_state','FREE_CHARGED')=='FREE_CHARGED').lower(),
        '[topoaa.mol2]', 'charged_nter = '+str(params.get('terminal_state','FREE_CHARGED')=='FREE_CHARGED').lower(),'charged_cter = '+str(params.get('terminal_state','FREE_CHARGED')=='FREE_CHARGED').lower(),
        '[rigidbody]',f'sampling = {params["sampling"]}',f'iniseed = {params["seed"]}',
        'ranair = true','cmrest = false','surfrest = false','randrot = true','separate = true',
        '[seletop]',f'select = {params["select"]}','[emref]','contactairs = true','nemsteps = 200',
        '[clustfcc]','clust_cutoff = 0.6','min_population = 4',''])
