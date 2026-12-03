"""Exact-mapping native-complex comparisons; no de novo accuracy claims.

These independent backbone/contact metrics are not DockQ. DockQ is only reported
when the installed official executable/module successfully evaluates the pair.
"""
from __future__ import annotations
import hashlib
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import uuid
from collections import defaultdict
from datetime import datetime, timezone
from itertools import product
from pathlib import Path
from .quality import fit_transform, rmsd

AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
BACKBONE={'N','CA','C','O'}
METHODS={
 'receptor_fit_ligand_backbone_rmsd_angstrom':'Least-squares fit model receptor N,CA,C,O to native receptor; apply same transform to model ligand N,CA,C,O; RMSD to native ligand.',
 'native_interface_backbone_rmsd_angstrom':'Define native interface residues by any interchain heavy-atom distance <=10 A; jointly fit corresponding N,CA,C,O of both native interface partners; RMSD after that joint fit.',
 'native_contact_recovery':'Number of native residue pairs recovered at <=5 A heavy-atom distance divided by number of native residue pairs at <=5 A.',
 'mapping':'Exact residue number + insertion code + residue name + heavy-atom name after explicit two-chain mapping; no sequence alignment, silent truncation or best-chain permutation.',
 'references':['https://github.com/wallnerlab/DockQ','https://doi.org/10.1371/journal.pone.0161879'],
}


def checked_path(root, value):
    """Accept only project-relative structure/result files inside this root."""
    root=Path(root).resolve()
    if not isinstance(value,str) or not value or '\\' in value:
        raise ValueError('Use a project-relative path with forward slashes')
    relative=Path(value)
    if relative.is_absolute() or '..' in relative.parts or relative.parts[0] not in {'data','results'}:
        raise ValueError('Path must stay inside scoped data/structures or results')
    if relative.parts[0]=='data' and relative.parts[:2]!=('data','structures'):
        raise ValueError('Only data/structures and results inputs are supported')
    file=(root/relative).resolve()
    if not file.is_relative_to(root) or not file.is_file():
        raise ValueError('Input missing or path escapes project scope')
    if file.stat().st_size>20_000_000:
        raise ValueError('Structure exceeds bounded evaluation size (20 MB)')
    return file


def new_report_dir(root, category, prefix):
    root=Path(root).resolve(); parent=(root/'results'/category).resolve()
    if not parent.is_relative_to(root): raise ValueError('Report path escapes project scope')
    parent.mkdir(parents=True,exist_ok=True)
    identifier=prefix+'_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')+'_'+uuid.uuid4().hex[:12]
    folder=parent/identifier;folder.mkdir(exist_ok=False)
    return folder,identifier


def sha256(raw): return hashlib.sha256(raw).hexdigest()


def write_json(file, value):
    with Path(file).open('x',encoding='utf-8') as stream:
        json.dump(value,stream,ensure_ascii=False,indent=2,allow_nan=False)


def parse_pdb(raw):
    """Reject ambiguous ATOM identities; do not repair or select alternate sites."""
    result={}; model_records=0
    try: lines=raw.decode('ascii').splitlines()
    except UnicodeDecodeError as exc: raise ValueError('PDB must be ASCII') from exc
    for line in lines:
        if line.startswith('MODEL '):
            model_records+=1
            if model_records>1: raise ValueError('Multiple MODEL records require explicit prior selection')
        if not line.startswith('ATOM  '): continue
        if len(line)<54: raise ValueError('Incomplete PDB ATOM record')
        if line[16:17].strip(): raise ValueError('Alternate locations require explicit prior selection')
        chain=line[21:22]
        if not chain.strip(): raise ValueError('Explicit nonblank chain IDs are required')
        name=line[12:16].strip();resname=line[17:20].strip();residue=line[22:27]
        if resname not in AA: raise ValueError('Only standard protein ATOM residues are supported')
        try:
            int(line[22:26]);xyz=tuple(float(line[i:i+8]) for i in (30,38,46))
            occupancy=float(line[54:60].strip() or 1) if len(line)>=60 else 1
        except ValueError as exc: raise ValueError('Invalid residue identifier or coordinate') from exc
        if not all(math.isfinite(v) for v in xyz) or not math.isfinite(occupancy) or occupancy<=0:
            raise ValueError('Nonfinite coordinates or nonpositive occupancy')
        element=line[76:78].strip().upper() if len(line)>=78 else ''
        if not element: element=name.lstrip('0123456789')[:1]
        key=(chain,residue,resname,name)
        if key in result: raise ValueError('Duplicate atom identity')
        # Hydrogen/OXT differences between heavy-atom docking preparations are
        # explicitly excluded; all remaining atom identities must match exactly.
        if element in {'H','D'} or name=='OXT': continue
        if element not in {'C','N','O','S','SE'}: raise ValueError('Unsupported protein atom element')
        result[key]=xyz
    if not result: raise ValueError('No standard protein heavy atoms')
    if len(result)>40000: raise ValueError('Too many atoms for bounded benchmark')
    residues=defaultdict(set)
    for chain,residue,resname,name in result: residues[(chain,residue,resname)].add(name)
    if any(not BACKBONE<=names for names in residues.values()):
        raise ValueError('Every mapped residue requires N, CA, C and O')
    return result


def _chain(data, chain):
    return {(residue,resname,name):xyz for (c,residue,resname,name),xyz in data.items() if c==chain}


def _noncollinear(coords):
    if len(coords)<3: return False
    origin=coords[0]
    vectors=[[p[i]-origin[i] for i in range(3)] for p in coords[1:]]
    longest=max(vectors,key=lambda v:sum(x*x for x in v))
    norm=sum(x*x for x in longest)
    if norm<1e-12: return False
    return any(sum(x*x for x in [longest[1]*v[2]-longest[2]*v[1],longest[2]*v[0]-longest[0]*v[2],longest[0]*v[1]-longest[1]*v[0]])>1e-12*norm for v in vectors)


def _contacts(a,b,cutoff):
    grid=defaultdict(list)
    for key,xyz in a.items():grid[tuple(math.floor(v/cutoff) for v in xyz)].append((key,xyz))
    pairs=set()
    for keyb,p in b.items():
        cell=tuple(math.floor(v/cutoff) for v in p)
        for off in product((-1,0,1),repeat=3):
            for keya,q in grid.get(tuple(cell[i]+off[i] for i in range(3)),()):
                if sum((p[i]-q[i])**2 for i in range(3))<=cutoff*cutoff:
                    pairs.add((keya[:2],keyb[:2]))
    return pairs


def evaluate_pair(model_raw, native_raw, chain_map):
    if not isinstance(chain_map,dict) or set(chain_map)!={'receptor','ligand'}:
        raise ValueError('Explicit receptor and ligand chain mapping required')
    for role in ('receptor','ligand'):
        value=chain_map[role]
        if not isinstance(value,dict) or set(value)!={'model','native'} or any(not isinstance(c,str) or not re.fullmatch('[A-Za-z0-9]',c) for c in value.values()):
            raise ValueError('Mapping requires single alphanumeric model/native chain IDs')
    if any(chain_map['receptor'][side]==chain_map['ligand'][side] for side in ('model','native')):
        raise ValueError('Receptor and ligand chains must be distinct')
    model=parse_pdb(model_raw);native=parse_pdb(native_raw)
    for data,side in ((model,'model'),(native,'native')):
        if {k[0] for k in data}!={chain_map[r][side] for r in chain_map}:
            raise ValueError('Structure chain IDs must exactly match the two mapped chains')
    partners={}
    for role in ('receptor','ligand'):
        m=_chain(model,chain_map[role]['model']);n=_chain(native,chain_map[role]['native'])
        if not m or set(m)!=set(n):raise ValueError(role+' native/model atom identities or counts mismatch')
        partners[role]=(m,n)
    rec_m,rec_n=partners['receptor'];lig_m,lig_n=partners['ligand']
    rec_keys=sorted(k for k in rec_n if k[2] in BACKBONE)
    lig_keys=sorted(k for k in lig_n if k[2] in BACKBONE)
    rm=[rec_m[k] for k in rec_keys];rn=[rec_n[k] for k in rec_keys]
    if not _noncollinear(rm) or not _noncollinear(rn):raise ValueError('Receptor alignment is geometrically degenerate')
    fit=fit_transform(rm,rn)
    native_contacts=_contacts(rec_n,lig_n,5.0)
    if not native_contacts:raise ValueError('Native pair has no heavy-atom residue contacts within 5 A')
    model_contacts=_contacts(rec_m,lig_m,5.0)
    interface=_contacts(rec_n,lig_n,10.0)
    rec_interface={p[0] for p in interface};lig_interface={p[1] for p in interface}
    im=[rec_m[k] for k in rec_keys if k[:2] in rec_interface]+[lig_m[k] for k in lig_keys if k[:2] in lig_interface]
    inn=[rec_n[k] for k in rec_keys if k[:2] in rec_interface]+[lig_n[k] for k in lig_keys if k[:2] in lig_interface]
    if not _noncollinear(im) or not _noncollinear(inn):raise ValueError('Interface alignment is geometrically degenerate')
    ifit=fit_transform(im,inn)
    return {'status':'ASSESSED','receptor_fit_backbone_rmsd_angstrom':rmsd([fit(p) for p in rm],rn),
      'receptor_fit_ligand_backbone_rmsd_angstrom':rmsd([fit(lig_m[k]) for k in lig_keys],[lig_n[k] for k in lig_keys]),
      'native_interface_backbone_rmsd_angstrom':rmsd([ifit(p) for p in im],inn),
      'native_contact_recovery':len(native_contacts & model_contacts)/len(native_contacts),
      'native_residue_contact_count':len(native_contacts),'recovered_native_contact_count':len(native_contacts & model_contacts),
      'model_residue_contact_count':len(model_contacts),'receptor_backbone_atom_count':len(rm),'ligand_backbone_atom_count':len(lig_keys),
      'native_interface_backbone_atom_count':len(im),'native_interface_residue_counts':{'receptor':len(rec_interface),'ligand':len(lig_interface)},
      'excluded_atoms':'H, D, OXT; HETATM records excluded; alternate locations rejected', 'methods':METHODS}


def find_dockq(root=None):
    exe=shutil.which('DockQ')
    if exe:return [exe]
    try:
        if importlib.util.find_spec('DockQ'):return [sys.executable,'-m','DockQ']
    except (ImportError,ValueError):pass
    if root is not None:
        from .validation import probe_capabilities
        config=probe_capabilities(root=root).get('tools',{}).get('DockQ',{})
        if config.get('available'): return config['command']
    return None


def _dockq(model_raw,native_raw,mapping,folder,command):
    if not command:return {'status':'UNAVAILABLE','value':None,'reason':'Official DockQ executable/module unavailable; independent metrics are not DockQ'}
    folder.mkdir();(folder/'model.pdb').write_bytes(model_raw);(folder/'native.pdb').write_bytes(native_raw)
    mapping_text=''.join(mapping[r]['model'] for r in ('receptor','ligand'))+':'+''.join(mapping[r]['native'] for r in ('receptor','ligand'))
    model_path='model.pdb';native_path='native.pdb'
    if 'wsl' in Path(command[0]).name.lower():
        from .validation import _tool_path
        model_path=_tool_path(folder/'model.pdb','wsl');native_path=_tool_path(folder/'native.pdb','wsl')
    argv=[*command,model_path,native_path,'--mapping',mapping_text,'--short','--no_align','--n_cpu','1']
    try:
        result=subprocess.run(argv,cwd=folder,timeout=60,capture_output=True,text=True,encoding='utf-8',errors='replace',shell=False)
        (folder/'stdout.txt').write_text(result.stdout,encoding='utf-8');(folder/'stderr.txt').write_text(result.stderr,encoding='utf-8')
        if result.returncode:return {'status':'FAILED','value':None,'command':argv,'returncode':result.returncode,'reason':'DockQ command failed'}
        rows=re.findall(r'^DockQ\s+([0-9.eE+-]+)\s+iRMSD\s+([0-9.eE+-]+)\s+LRMSD\s+([0-9.eE+-]+)\s+fnat\s+([0-9.eE+-]+).*?\bmapping\s+(\S+)',result.stdout,re.M)
        if len(rows)!=1 or rows[0][4]!=mapping_text:raise ValueError('Unexpected DockQ interface/mapping output')
        score,irmsd,lrmsd,fnat=map(float,rows[0][:4])
        if not all(math.isfinite(v) and v>=0 for v in (score,irmsd,lrmsd,fnat)) or score>1 or fnat>1:raise ValueError('Invalid DockQ output values')
        return {'status':'ASSESSED','value':score,'iRMSD':irmsd,'LRMSD':lrmsd,'fnat':fnat,'command':argv,
          'category':('HIGH' if score>=.80 else 'MEDIUM' if score>=.49 else 'ACCEPTABLE' if score>=.23 else 'INCORRECT'),
          'scope':'Official installed DockQ, explicit fixed mapping; protein-protein standard categories only'}
    except (OSError,subprocess.TimeoutExpired,ValueError) as exc:
        return {'status':'FAILED','value':None,'command':argv,'reason':str(exc)}


def run_benchmark(root,spec):
    """Evaluate an explicitly ranked, bounded subset and write new evidence only."""
    root=Path(root).resolve()
    if not isinstance(spec,dict):raise ValueError('Benchmark specification must be an object')
    if not spec.get('native_path'):
        folder,identifier=new_report_dir(root,'docking_benchmarks','benchmark')
        report={'benchmark_id':identifier,'status':'NOT_ASSESSED','reason':'Known native complex reference not supplied; unknown-pair docking accuracy cannot be assessed.',
          'models':[],'top_n':[],'report_file':(folder/'report.json').relative_to(root).as_posix()}
        write_json(folder/'report.json',report);return report
    provenance=spec.get('input_provenance',{})
    if not isinstance(provenance,dict) or set(provenance)!={'receptor','ligand'} or any(v not in {'bound','unbound','predicted','unknown'} for v in provenance.values()):
        raise ValueError('Declare receptor/ligand input provenance as bound, unbound, predicted or unknown')
    native_provenance=spec.get('native_provenance')
    if not isinstance(native_provenance,dict) or not isinstance(native_provenance.get('source'),str) or not native_provenance['source'].strip():
        raise ValueError('Native reference source provenance is required')
    native_file=checked_path(root,spec['native_path']);native_raw=native_file.read_bytes()
    if spec.get('native_sha256') and sha256(native_raw)!=spec['native_sha256']:raise ValueError('Native reference hash mismatch')
    rows=spec.get('models')
    if not isinstance(rows,list) or not 1<=len(rows)<=50:raise ValueError('Provide 1 to 50 explicitly ranked models')
    top_n=spec.get('top_n',[1,5,10])
    if not isinstance(top_n,list) or not top_n or len(top_n)>10 or any(type(n) is not int or not 1<=n<=1000 for n in top_n):raise ValueError('Invalid Top-N list')
    ranks=[];ids=[];resolved=[]
    for row in rows:
        if not isinstance(row,dict) or type(row.get('rank')) is not int or row['rank']<1 or not isinstance(row.get('id'),str) or not re.fullmatch('[A-Za-z0-9_.-]{1,80}',row['id']):
            raise ValueError('Model id and positive integer rank required')
        ranks.append(row['rank']);ids.append(row['id']);file=checked_path(root,row.get('path'));raw=file.read_bytes()
        if row.get('sha256') and sha256(raw)!=row['sha256']:raise ValueError('Model hash mismatch')
        resolved.append((row,raw,evaluate_pair(raw,native_raw,spec.get('chain_map'))))
    if len(set(ranks))!=len(ranks) or len(set(ids))!=len(ids):raise ValueError('Duplicate model rank or id')
    folder,identifier=new_report_dir(root,'docking_benchmarks','benchmark');write_json(folder/'spec.json',spec)
    command=find_dockq(root);evaluated=[]
    for index,(row,raw,metrics) in enumerate(sorted(resolved,key=lambda x:x[0]['rank'])):
        evaluated.append({**row,'sha256':sha256(raw),'metrics':metrics,'dockq':_dockq(raw,native_raw,spec['chain_map'],folder/('dockq_'+str(index)),command)})
    summaries=[]
    for n in sorted(set(top_n)):
        selected=[r for r in evaluated if r['rank']<=n];complete={r['rank'] for r in selected}==set(range(1,n+1))
        assessed=[r for r in selected if r['dockq']['status']=='ASSESSED'];success=any(r['dockq']['value']>=.23 for r in assessed)
        summaries.append({'n':n,'evaluated_count':len(selected),'complete_top_n':complete,
          'success':True if success else False if complete and len(assessed)==len(selected) else None,
          'success_rule':'Official DockQ >=0.23 (protein-protein acceptable or better); null if incomplete/unavailable and no observed success',
          'success_rate':None,'top_ranked_metrics':selected[0]['metrics'] if selected else None,'best_contact_recovery':max(({'id':r['id'],'rank':r['rank'],'value':r['metrics']['native_contact_recovery']} for r in selected),key=lambda r:r['value'],default=None),'scope':'One declared complex and this supplied ranked subset; no population accuracy estimate'})
    report={'benchmark_id':identifier,'status':'COMPLETED','native_path':spec['native_path'],'native_sha256':sha256(native_raw),
      'engine_id':spec.get('engine_id'),'qualification_scope':spec.get('qualification_scope'),'native_provenance':native_provenance,'input_provenance':provenance,'chain_map':spec['chain_map'],'models':evaluated,'top_n':summaries,
      'ranking_provenance':spec.get('ranking_provenance','User-declared rank; ranking generation not independently verified'),
      'methods':METHODS,'limitations':['Only exact mapped two-chain standard protein structures are supported.',
       'Bound input comparison is easier than unbound or predicted-input docking; this case cannot validate those tasks.',
       'An evaluated exported subset does not establish global Top-N performance unless its ranks are complete and provenance is supported.',
       'No native reference exists for the current unknown research pair; self-fit or repeated pose agreement cannot establish docking accuracy.',
       'Independent backbone/contact metrics are not official DockQ and have no automatic scientific acceptance threshold.'],
      'report_file':(folder/'report.json').relative_to(root).as_posix()}
    write_json(folder/'report.json',report);return report
