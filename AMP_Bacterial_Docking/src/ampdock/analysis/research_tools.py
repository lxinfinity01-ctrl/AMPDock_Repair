"""Traceable local analysis runners and explicit external peptide handoffs."""
import csv
import hashlib
import io
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path
from ..utils.core import uid, now
from .routing import recommend

SOURCES={'cabsdock':'https://biocomp.chem.uw.edu.pl/CABSdock/','hpepdock':'http://huanglab.phys.hust.edu.cn/hpepdock/',
 'arpeggio':'https://github.com/PDBeurope/arpeggio','prodigy':'https://github.com/haddocking/prodigy',
 'gmx_MMPBSA':'https://valdes-tresanco-ms.github.io/gmx_MMPBSA/'}

def capabilities(runtime):
    rows=[]
    for name,exe in [('prodigy','prodigy'),('arpeggio','pdbe-arpeggio'),('gromacs','gmx'),('gmx_MMPBSA','gmx_MMPBSA')]:
        local=Path(runtime)/'tools/research-python/Scripts'/ (exe+'.exe')
        command=str(local) if local.exists() else shutil.which(exe)
        if name=='prodigy' and (Path(runtime)/'tools/prodigy-site/prodigy_prot/predict_IC.py').is_file():
            from ..docking.engines.lightdock_wsl import DISTRO,linux_path
            command=['C:/Windows/System32/wsl.exe','-d',DISTRO,'-u','ampdock','--exec','/opt/ampdock-lightdock/bin/python',linux_path(Path(runtime)/'tools/prodigy_runner.py')]
        rows.append({'id':name,'command':command,'status':'AVAILABLE_UNVERIFIED' if command else 'NOT_INSTALLED','version':None,'source':SOURCES.get(name,'https://www.gromacs.org/')})
    for engine in ['lightdock_wsl','haddock3_wsl']:
        file=Path(runtime)/'state/engines'/(engine+'.json')
        data=json.loads(file.read_text(encoding='utf-8')) if file.exists() else {}
        rows.append({'id':engine,'status':'HISTORICALLY_INSTALLED' if data else 'NOT_INSTALLED','version':data.get('version'),'execution_verified_this_session':False})
    rows.extend([{'id':'cabsdock','status':'SERVICE_UNAVAILABLE','version':None,'source':SOURCES['cabsdock'],'reason':'官方页面2026-10-02服务故障通知；本轮核查仍重定向到恢复公告'},
      {'id':'hpepdock','status':'EXTERNAL_HANDOFF','version':None,'source':SOURCES['hpepdock'],'reason':'未验证自动提交API；二硫键环肽应核查HPEPDOCK2.0'}])
    return {'tools':rows,'checked_at':now(),'qc_statuses':['NOT_CHECKED','RUNNING','PARTIAL','PASSED','NOT_PASSED','FAILED']}

def folder(root,prefix):
    dest=Path(root)/'results/research_analysis'/uid(prefix);dest.mkdir(parents=True,exist_ok=False);return dest

def save(dest,value):
    (dest/'report.json').write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    return value

def checked(root,value,suffixes):
    if not isinstance(value,str) or not value:raise ValueError('请选择项目内结构文件')
    f=(Path(root)/value).resolve();base=Path(root).resolve()
    if not f.is_relative_to(base) or not any(f.is_relative_to(base/x) for x in ['data','results','runs']) or not f.is_file() or f.suffix.lower() not in suffixes:raise ValueError('只允许当前项目数据/结果中的结构文件')
    return f

def chain_groups(value):
    if not isinstance(value,list) or len(value)!=2 or any(not isinstance(g,str) or not re.fullmatch(r'[A-Za-z0-9](?:,[A-Za-z0-9])*',g) for g in value):raise ValueError('请指定双方链，例如 ["A", "B"] 或 ["A,B", "C"]')
    if set(value[0].split(','))&set(value[1].split(',')):raise ValueError('受体和肽链不能重叠')
    return value

def validate_complex(file,groups):
    from Bio.PDB import PDBParser, MMCIFParser
    from Bio.Data.PDBData import protein_letters_3to1
    parser=MMCIFParser(QUIET=True) if file.suffix.lower() in {'.cif','.mmcif'} else PDBParser(QUIET=True)
    structure=parser.get_structure('complex',str(file))
    if len(structure)!=1:raise ValueError('请先选择单个MODEL')
    model=structure[0];required=set(','.join(groups).split(','))
    if not required<=set(c.id for c in model):raise ValueError('所选链不存在')
    for c in model:
        if c.id not in required:continue
        if not list(c.get_residues()):raise ValueError('空链')
        for res in c:
            if res.resname not in protein_letters_3to1:raise ValueError('存在非标准残基、修饰或水/辅因子，需显式准备兼容结构')
            if not {'N','CA','C','O'}<=set(a.name for a in res):raise ValueError('主链原子不完整')
            for atom in res:
                if atom.is_disordered():raise ValueError('请先确认alternate location')
                if not all(math.isfinite(float(x)) for x in atom.coord):raise ValueError('非法坐标')
    return structure

def parse_prodigy(text):
    def number(pattern):
        match=re.search(pattern,text,re.I)
        if not match:raise ValueError('PRODIGY输出缺少必要字段')
        v=float(match.group(1))
        if not math.isfinite(v):raise ValueError('PRODIGY输出不是有限数值')
        return v
    dg=number(r'Predicted binding affinity.*?:\s*([-+\d.eE]+)')
    kd=number(r'Predicted dissociation constant.*?:\s*([-+\d.eE]+)')
    if kd<=0:raise ValueError('Kd必须为正值')
    contacts={}
    for key,count in re.findall(r'No\. of ([^:\n]+):\s*(\d+)',text):contacts[key.strip()]=int(count)
    return {'delta_g_kcal_mol':dg,'kd_molar':kd,'contacts':contacts}

def normalize_contacts(items,groups):
    if not isinstance(items,list):raise ValueError('Arpeggio输出应为JSON数组')
    left=set(groups[0].split(','));right=set(groups[1].split(','));rows=[]
    for item in items:
        a=item.get('bgn',{});b=item.get('end',{})
        if a.get('auth_asym_id') in right and b.get('auth_asym_id') in left:a,b=b,a
        if a.get('auth_asym_id') not in left or b.get('auth_asym_id') not in right:continue
        distance=item.get('distance')
        if distance is None:continue # ring contacts without an atom-distance must not invent one
        distance=float(distance)
        if not math.isfinite(distance) or distance<0:raise ValueError('相互作用距离无效')
        for contact in item.get('contact',[]):
            rows.append({'receptor_chain':a['auth_asym_id'],'receptor_residue':str(a.get('auth_seq_id',''))+str(a.get('pdbx_PDB_ins_code','') or ''),
              'peptide_chain':b['auth_asym_id'],'peptide_residue':str(b.get('auth_seq_id',''))+str(b.get('pdbx_PDB_ins_code','') or ''),
              'receptor_atom':a.get('auth_atom_id'),'peptide_atom':b.get('auth_atom_id'),'interaction':contact,'distance_angstrom':distance})
    return rows

def run_analysis(root,runtime,payload,cancel=None):
    if payload.get('confirm_run') is not True:raise ValueError('请确认启动分析')
    tool=payload.get('tool');groups=chain_groups(payload.get('chains'))
    if tool not in {'prodigy','arpeggio'}:raise ValueError('未知分析工具')
    source=checked(root,payload.get('file'),{'.pdb','.cif','.mmcif'})
    from ..science.audits import require_model_eligibility
    eligibility=require_model_eligibility(root,source) if tool=='prodigy' else None
    cap=next(t for t in capabilities(runtime)['tools'] if t['id']==tool)
    if not cap.get('command'):raise ValueError(tool+'尚未安装；未运行分析')
    structure=validate_complex(source,groups)
    temperature=payload.get('temperature_c',25)
    if isinstance(temperature,bool) or not isinstance(temperature,(float,int)) or not math.isfinite(temperature) or not 0<=temperature<=100:raise ValueError('温度须为0–100摄氏度')
    dest=folder(root,tool);raw=source.read_bytes();staged=dest/('complex'+source.suffix);staged.write_bytes(raw)
    if tool=='arpeggio' and source.suffix.lower()=='.pdb':
        from Bio.PDB import MMCIFIO
        staged=dest/'complex.cif';writer=MMCIFIO();writer.set_structure(structure);writer.save(str(staged))
    if isinstance(cap['command'],list):
        from ..docking.engines.lightdock_wsl import linux_path
        command=[*cap['command'],linux_path(staged)]
    else:command=[cap['command'],str(staged)]
    if tool=='prodigy':command+=['--selection',*groups,'--temperature',str(temperature),'--contact_list']
    else:command+=['-o',str(dest)]
    value={'analysis_id':dest.name,'tool':tool,'status':'RUNNING','created_at':now(),'input':str(source.relative_to(Path(root))),
      'input_sha256':hashlib.sha256(raw).hexdigest(),'chains':groups,'command':command,'tool_version':cap['version'],'source':cap['source'],
      'caution':'预测值不能作为跨长度候选唯一排名依据；短肽适用性需独立核查','temperature_c':temperature}
    save(dest,value)
    try:
        import time
        process=subprocess.Popen(command,cwd=dest,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,encoding='utf-8',errors='replace',shell=False)
        deadline=time.monotonic()+600
        while True:
            if (cancel is not None and cancel.is_set()) or time.monotonic()>deadline:
                process.terminate()
                try:stdout,stderr=process.communicate(timeout=5)
                except subprocess.TimeoutExpired:process.kill();stdout,stderr=process.communicate()
                (dest/'stdout.log').write_text(stdout,encoding='utf-8');(dest/'stderr.log').write_text(stderr,encoding='utf-8')
                if cancel is not None and cancel.is_set():raise InterruptedError('用户取消分析')
                raise TimeoutError('分析超过600秒上限')
            try:
                stdout,stderr=process.communicate(timeout=1);break
            except subprocess.TimeoutExpired:continue
        result=subprocess.CompletedProcess(command,process.returncode,stdout,stderr)
        (dest/'stdout.log').write_text(result.stdout,encoding='utf-8');(dest/'stderr.log').write_text(result.stderr,encoding='utf-8')
        value['returncode']=result.returncode
        if result.returncode:raise ValueError(tool+'执行失败，详见stderr.log')
        if tool=='prodigy':value['metrics']=parse_prodigy(result.stdout)
        else:
            output=dest/'complex.json'
            if not output.exists():raise ValueError('Arpeggio未输出预期complex.json')
            rows=normalize_contacts(json.loads(output.read_text()),groups)
            (dest/'interactions.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
            fields=['receptor_chain','receptor_residue','peptide_chain','peptide_residue','receptor_atom','peptide_atom','interaction','distance_angstrom']
            with (dest/'interactions.csv').open('w',newline='',encoding='utf-8-sig') as handle:
                writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader();writer.writerows(rows)
            selections=sorted(set((r['receptor_chain'],r['receptor_residue']) for r in rows)|set((r['peptide_chain'],r['peptide_residue']) for r in rows))
            (dest/'interface.pml').write_text('load complex.cif\nselect interface, '+(' or '.join('(chain '+c+' and resi '+r+')' for c,r in selections) or 'none')+'\nshow sticks, interface\n',encoding='utf-8')
            value['metrics']={'atom_interactions':len(rows),'residue_pairs':len(set((r['receptor_chain'],r['receptor_residue'],r['peptide_chain'],r['peptide_residue']) for r in rows))}
        value['status']='COMPLETED'
    except InterruptedError as exc:value.update(status='CANCELLED',error=str(exc))
    except Exception as exc:value.update(status='FAILED',error=str(exc))
    value['ended_at']=now();value['files']=[str(f.relative_to(root)).replace('\\','/') for f in dest.iterdir() if f.is_file()]+[str((dest/'report.json').relative_to(root)).replace('\\','/')]
    return save(dest,value)

def handoff(root,payload):
    plan=recommend(payload,root);engine=payload.get('engine')
    if engine not in {'cabsdock','hpepdock'}:raise ValueError('请选择短肽专用引擎')
    if any(c['blockers'] or c['length']>30 for c in plan['candidates']):raise ValueError('当前外部交接只允许2–30 aa普通肽；特殊拓扑需独立验证')
    dest=folder(root,'handoff');(dest/'peptides.fasta').write_text(''.join('>'+c['id']+'\n'+c['sequence']+'\n' for c in plan['candidates']),encoding='utf-8')
    return save(dest,{'status':'PREPARED_NOT_SUBMITTED','engine':engine,'source':SOURCES[engine],'created_at':now(),'plan':plan,'directory':str(dest.relative_to(root)),
      'instructions':'在官网核查输入、受体、链选择及使用条款后人工提交；不自动上传研究结构。下载原始构象后由现有PDB批量入口导入，保留外部任务ID及原始评分。CABS-dock服务当前故障。'})


def run_batch(root,runtime,payload,cancel=None):
    files=payload.get('files')
    if payload.get('confirm_run') is not True or not isinstance(files,list) or not 1<=len(files)<=50 or any(not isinstance(f,str) for f in files):raise ValueError('请确认1–50个复合物结构文件')
    # Validate every path before beginning any calculation.
    for file in files:checked(root,file,{'.pdb','.cif','.mmcif'})
    rows=[]
    for file in files:
        if cancel is not None and cancel.is_set():return {'status':'CANCELLED','records':rows}
        try:rows.append(run_analysis(root,runtime,{**payload,'file':file},cancel))
        except (ValueError,ImportError) as exc:rows.append({'status':'NOT_RUN','input':file,'reason':str(exc)})
    return {'status':'COMPLETED' if all(r['status']=='COMPLETED' for r in rows) else 'PARTIAL','records':rows}
