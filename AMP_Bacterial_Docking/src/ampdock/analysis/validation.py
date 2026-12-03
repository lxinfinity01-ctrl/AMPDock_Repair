"""Local mature-tool capability probes and bounded, non-destructive validation.

A probe is not a validation; Reduce and PDBFixer inspection are not MolProbity.
No software installation, remote upload, minimization, or repair is performed.
"""
from __future__ import annotations
import importlib.metadata
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime,timezone
from pathlib import Path
from .benchmark import checked_path,new_report_dir,sha256,write_json

TOOLS=('DockQ','phenix.molprobity','oneline-analysis','clashscore','mp_geometry','reduce')
MODULES=('numpy','Bio','DockQ','openmm','pdbfixer')
QC_TOOLS=('phenix.molprobity','oneline-analysis','clashscore','mp_geometry','pdbfixer','reduce')
WSL_PROBE=r'''
import importlib.util,json,shutil,os
names=['DockQ','phenix.molprobity','oneline-analysis','clashscore','mp_geometry','reduce']
paths=os.environ.get('PATH','').split(os.pathsep)+['/opt/ampdock-lightdock/bin','/opt/MolProbity/cmdline','/opt/molprobity/cmdline']
print(json.dumps({'tools':{n:shutil.which(n,path=os.pathsep.join(paths)) for n in names},'modules':{n:bool(importlib.util.find_spec(n)) for n in ['numpy','Bio','DockQ','openmm','pdbfixer']}}))
'''
PDBFIXER_INSPECT=r'''
import json,sys
from pdbfixer import PDBFixer
f=PDBFixer(filename=sys.argv[1]);f.findMissingResidues();f.findNonstandardResidues();f.findMissingAtoms()
print(json.dumps({'missing_residues':[{'chain_index':k[0],'before_residue_index':k[1],'residues':v} for k,v in f.missingResidues.items()],
'nonstandard_residues':[{'chain':r.chain.id,'residue':r.id,'name':r.name,'suggested_standard':n} for r,n in f.nonstandardResidues],
'missing_atoms':[{'chain':r.chain.id,'residue':r.id,'name':r.name,'atoms':[a.name for a in a_list]} for r,a_list in f.missingAtoms.items()],
'missing_terminals':[{'chain':r.chain.id,'residue':r.id,'atoms':a_list} for r,a_list in f.missingTerminals.items()]}))
'''


def probe_capabilities(include_wsl=True,root=None):
    """Bounded PATH/module discovery; WSL startup failures remain explicit."""
    tools={n:{'available':bool(shutil.which(n)),'command':[shutil.which(n)] if shutil.which(n) else None,'environment':'native'} for n in TOOLS}
    modules={}
    for name in MODULES:
        try:available=importlib.util.find_spec(name) is not None
        except (ValueError,ImportError):available=False
        try:version=importlib.metadata.version('biopython' if name=='Bio' else name) if available else None
        except importlib.metadata.PackageNotFoundError:version=None
        modules[name]={'available':available,'version':version,'environment':'native'}
    if not tools['DockQ']['available'] and modules['DockQ']['available']:
        tools['DockQ']={'available':True,'command':[sys.executable,'-m','DockQ'],'environment':'native'}
    wsl={'status':'NOT_PROBED' if not include_wsl else 'UNAVAILABLE'}
    if include_wsl:
        distro='AMP_Docking_Ubuntu_2204';python='/opt/ampdock-lightdock/bin/python'
        if root:
            state=Path(root)/'state/engines/lightdock_wsl.json'
            if state.is_file():
                try:
                    config=json.loads(state.read_text(encoding='utf-8'));distro=config.get('distro',distro);python=config.get('python',python)
                except (ValueError,OSError):pass
        prefix=['wsl.exe','-d',distro,'--exec']
        try:
            result=subprocess.run([*prefix,python,'-c',"exec(bytes.fromhex('"+WSL_PROBE.encode('utf-8').hex()+"'))"],capture_output=True,timeout=12,text=True,encoding='utf-8',errors='replace',shell=False)
            if result.returncode:
                wsl={'status':'UNAVAILABLE','returncode':result.returncode,'reason':(result.stderr or result.stdout)[-2000:]}
            else:
                data=json.loads(result.stdout.strip());wsl={'status':'PROBED','distro':distro,'python':python,'modules':data['modules'],'tools':data['tools']}
                for name,executable in data['tools'].items():
                    if executable and not tools[name]['available']:
                        tools[name]={'available':True,'command':[*prefix,executable],'environment':'wsl','distro':distro}
                for name,available in data['modules'].items():
                    if available and not modules[name]['available']:
                        modules[name]={'available':True,'version':None,'environment':'wsl','command':[*prefix,python]}
                if not tools['DockQ']['available'] and data['modules']['DockQ']:
                    tools['DockQ']={'available':True,'command':[*prefix,python,'-m','DockQ'],'environment':'wsl','distro':distro}
        except (OSError,subprocess.TimeoutExpired,ValueError,KeyError) as exc:wsl={'status':'UNAVAILABLE','reason':str(exc)}
    return {'tools':tools,'python_modules':modules,'wsl':wsl,'checked_at':datetime.now(timezone.utc).isoformat(),
      'all_atom_validation':{'status':'NOT_ASSESSED','reason':'Executable discovery does not validate any structure'},
      'scope':'Local capability discovery only; no installation, upload, refinement or validation performed'}


def _tool_path(file,environment):
    if environment!='wsl':return str(file)
    value=str(Path(file).resolve()).replace('\\','/')
    if not re.match(r'^[A-Za-z]:/',value):raise ValueError('WSL adapter requires a Windows drive path')
    return '/mnt/'+value[0].lower()+value[2:]


def _check_pdb(raw):
    """Validate parseability while leaving chemical defects for the mature tool."""
    try:lines=raw.decode('ascii').splitlines()
    except UnicodeDecodeError as exc:raise ValueError('PDB must be ASCII') from exc
    count=0;alternates=0;models=0;seen=set()
    for line in lines:
        if line.startswith('MODEL '):
            models+=1
            if models>1:raise ValueError('Select one MODEL before validation')
        if not line.startswith(('ATOM  ','HETATM')):continue
        if len(line)<54:raise ValueError('Incomplete atom coordinates')
        try:xyz=[float(line[i:i+8]) for i in (30,38,46)]
        except ValueError as exc:raise ValueError('Invalid atom coordinate') from exc
        if not all(math.isfinite(x) for x in xyz):raise ValueError('Nonfinite atom coordinate')
        identity=(line[21:27],line[17:20],line[12:17])
        if identity in seen:raise ValueError('Duplicate atom identity including alternate-location code')
        seen.add(identity);count+=1;alternates+=bool(line[16:17].strip())
    if not count:raise ValueError('No PDB ATOM/HETATM coordinates')
    return {'status':'PARSEABLE','atom_count':count,'alternate_atom_sites':alternates,
            'scope':'Coordinates finite and unique including alternate site; no chemical repair, atom removal or stereochemical clearance'}


def validate_structure(root,input_path,tool='auto',timeout=60):
    """Run a mature local tool on a staged copy; preserve original input bytes."""
    if tool not in ('auto',*QC_TOOLS):raise ValueError('Unsupported validation tool; refinement is not implemented')
    if type(timeout) is not int or not 1<=timeout<=120:raise ValueError('Validation timeout must be 1..120 seconds')
    root=Path(root).resolve();file=checked_path(root,input_path);raw=file.read_bytes();input_check=_check_pdb(raw)
    capabilities=probe_capabilities(root=root)
    chosen=tool
    def available(name):
        if name=='pdbfixer':return capabilities.get('python_modules',{}).get(name,{}).get('available',False)
        return capabilities.get('tools',{}).get(name,{}).get('available',False)
    if chosen=='auto':chosen=next((n for n in QC_TOOLS if available(n)),None)
    folder,identifier=new_report_dir(root,'structure_validation','validation')
    report={'validation_id':identifier,'status':'NOT_ASSESSED','input_path':input_path,'input_sha256':sha256(raw),
      'requested_tool':tool,'tool':chosen,'capabilities':capabilities,'input_check':input_check,
      'all_atom_validation':{'status':'NOT_ASSESSED','reason':'No successful full all-atom validation result'},
      'refinement':{'status':'NOT_ASSESSED','reason':'No refinement or automatic repair is performed'},
      'report_file':(folder/'report.json').relative_to(root).as_posix(),
      'limitations':['Mature-tool outputs require interpretation; successful command execution does not prove a docking pose or biological interaction.',
       'PDBFixer inspection detects missing components only; OpenMM presence is not a MolProbity validation.',
       'Reduce hydrogen generation, if selected, is a separate diagnostic output and does not certify complete structure quality.']}
    if not chosen or not available(chosen):
        report['reason']='Requested mature validation capability unavailable; no substitute score generated'
        write_json(folder/'report.json',report);return report
    inputs=folder/'input';inputs.mkdir();staged=inputs/'structure.pdb';staged.write_bytes(raw)
    report['staged_input_file']=staged.relative_to(root).as_posix()
    if chosen=='pdbfixer':
        config=capabilities['python_modules']['pdbfixer'];environment=config.get('environment','native')
        command=[*config.get('command',[sys.executable]),'-c',PDBFIXER_INSPECT,_tool_path(staged,environment)]
    else:
        config=capabilities['tools'][chosen];environment=config.get('environment','native')
        command=[*config['command']]
        if chosen=='oneline-analysis':command.append(_tool_path(inputs,environment))
        elif chosen=='reduce':command.extend(['-NOFLIP','-BUILD',_tool_path(staged,environment)])
        else:command.append(_tool_path(staged,environment))
    report['stdout_file']=(folder/'stdout.txt').relative_to(root).as_posix();report['stderr_file']=(folder/'stderr.txt').relative_to(root).as_posix()
    stdout='';stderr=''
    try:
        result=subprocess.run(command,cwd=folder,capture_output=True,timeout=timeout,text=True,encoding='utf-8',errors='replace',shell=False)
        stdout=result.stdout;stderr=result.stderr
        report['command_result']={'command':command,'returncode':result.returncode,'timeout_seconds':timeout,'environment':environment}
        if result.returncode or not stdout.strip():
            report['status']='FAILED';report['reason']='Validation command failed or produced no inspectable stdout'
        elif chosen=='pdbfixer':
            report['inspection']=json.loads(stdout);report['status']='COMPLETED';report['scope']='PDBFixer missing-component inspection only; coordinates unchanged'
        elif chosen=='reduce':
            # Keep the native tool output separate; never replace source coordinates.
            if not any(line.startswith('ATOM  ') for line in stdout.splitlines()):raise ValueError('Reduce produced no PDB ATOM output')
            (folder/'reduce_output.pdb').write_text(stdout,encoding='utf-8')
            report['hydrogen_output_file']=(folder/'reduce_output.pdb').relative_to(root).as_posix()
            report['status']='COMPLETED';report['scope']='Reduce hydrogen generation only; full all-atom validation NOT_ASSESSED'
        else:
            report['status']='COMPLETED';report['scope']='Mature tool native validation output retained; numerical metrics not reinterpreted by AMPDock'
            report['all_atom_validation' if chosen in ('phenix.molprobity','oneline-analysis') else 'component_validation']={'status':'TOOL_OUTPUT_AVAILABLE','tool':chosen,'metrics_status':'NATIVE_OUTPUT_REQUIRES_REVIEW',
              'scope':'Full tool report' if chosen in ('phenix.molprobity','oneline-analysis') else 'Clashscore only' if chosen=='clashscore' else 'Bond/angle geometry only',
              'stdout_file':report['stdout_file']}
    except (OSError,subprocess.TimeoutExpired,ValueError) as exc:
        report['status']='FAILED';report['reason']=str(exc);report['command_result']={'command':command,'returncode':None,'timeout_seconds':timeout,'environment':environment}
        if isinstance(exc,subprocess.TimeoutExpired):
            stdout=(exc.stdout or b'').decode('utf-8','replace') if isinstance(exc.stdout,bytes) else exc.stdout or ''
            stderr=(exc.stderr or b'').decode('utf-8','replace') if isinstance(exc.stderr,bytes) else exc.stderr or ''
    (folder/'stdout.txt').write_text(stdout,encoding='utf-8');(folder/'stderr.txt').write_text(stderr,encoding='utf-8')
    report['source_unchanged']=sha256(file.read_bytes())==report['input_sha256']
    report['staged_input_unchanged']=sha256(staged.read_bytes())==report['input_sha256']
    if not report['source_unchanged']:
        report['status']='FAILED';report['reason']='Source input changed during validation'
    write_json(folder/'report.json',report);return report
