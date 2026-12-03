"""Select a bounded, interface-diverse pool; raw model verdicts stay immutable."""
import json
from pathlib import Path
from collections import Counter
from ..utils.core import digest, uid, write_new
from ..structures.standardize import checked_file

def local(root, value):
    value=str(value)
    if value.startswith('/mnt/') and Path(root).drive:
        return Path(value[5].upper()+':'+value[6:])
    if len(value)>2 and value[1]==':' and not Path(root).drive:
        return Path('/mnt/'+value[0].lower()+value[2:].replace('\\','/'))
    return Path(value)

def contact_set(geometry):
    return {(x['receptor'],x['candidate']) for x in geometry['interface']['5.0']['contacts']}

def jaccard(a,b):
    return len(a&b)/len(a|b) if a|b else 0

def select_pool(root, records, runs, per_seed=10, per_pair=30):
    if not 1<=per_seed<=10 or not 1<=per_pair<=30:
        raise ValueError('Refinement cap: at most10/seed and30/pair')
    from ..docking.sites import coverage_complete
    completed={r['run_id']:r for r in runs if r.get('execution_status')=='COMPLETED'
               and (coverage_complete(r) if r.get('search_scope')=='SITE_GUIDED' else r.get('all_surface_complete') is True)}
    groups={};reasons=Counter()
    for row in records:
        run=completed.get(row['run_id'])
        if not run:
            reasons['INCOMPLETE_INDEPENDENT_RUN']+=1;continue
        try:
            file=local(root,row['file']);raw=file.read_bytes()
            if any(line.startswith(b'HETATM') for line in raw.splitlines()):
                reasons['SPECIAL_COMPONENT_REFINEMENT_NOT_VALIDATED']+=1;continue
            if len({line[21:22] for line in raw.splitlines() if line.startswith(b'ATOM  ')})>2:
                reasons['MULTICHAIN_REFINEMENT_MAPPING_NOT_VALIDATED']+=1;continue
            if not file.resolve().is_relative_to(Path(root).resolve()) or digest(raw)!=row['sha256']:
                raise ValueError('Parent pose SHA mismatch')
            geo=local(root,row['geometry_file']);g=json.loads(geo.read_text(encoding='utf-8'))
            probe=local(root,row['probe_file']);q=json.loads(probe.read_text(encoding='utf-8'))
            interface=g['interface']['5.0'];minimum=interface.get('minimum_contact_distance')
            if (q['status']!='COMPLETED' or interface['heavy_atom_contacts']==0 or
                minimum is None or minimum<2 or interface['severe_pairs_below_2_angstrom']):
                reasons['DEEP_OVERLAP_OR_NO_VALIDATED_INTERFACE']+=1;continue
            item={**row,'seed':run['seed'],'pair_id':run['pair_id'],
                  'contacts':contact_set(g),'parent_geometry':g,'parent_probe':q}
            groups.setdefault(run['pair_id'],{}).setdefault(run['seed'],[]).append(item)
        except (OSError,ValueError,KeyError,TypeError):
            reasons['PARENT_VERIFICATION_FAILED']+=1
    selected=[]
    for pair,seeds in sorted(groups.items()):
        pair_rows=[]
        for seed,candidates in sorted(seeds.items()):
            # First prioritize geometric burden; raw scores are only compared in one seed/run.
            candidates.sort(key=lambda x:(x['parent_probe'].get('heavy_heavy_bad_contacts_count',10**9),-x['score']))
            representatives=[]
            for row in candidates:
                if all(jaccard(row['contacts'],x['contacts'])<.5 for x in representatives):
                    representatives.append(row)
                if len(representatives)==per_seed:break
            pair_rows.extend(representatives)
        selected.extend(pair_rows[:per_pair])
    return selected,dict(reasons)

def prepare_request(root, records, runs):
    root=Path(root).resolve();selected,rejected=select_pool(root,records,runs)
    folder=root/'results/bounded_refinement'/uid('refine');folder.mkdir(parents=True)
    rows=[]
    for model in selected:
        canonical=local(root,model['geometry_file']).parent/'canonical_AB.pdb'
        rows.append({k:v for k,v in model.items() if k not in ('contacts','parent_geometry','parent_probe')}|{
            'canonical_parent':{'file':canonical.relative_to(root).as_posix(),'sha256':digest(canonical.read_bytes())},
            'parent_pose':{'file':local(root,model['file']).relative_to(root).as_posix(),'sha256':model['sha256']},
            'parent_probe_ref':{'file':local(root,model['probe_file']).relative_to(root).as_posix(),'sha256':digest(local(root,model['probe_file']).read_bytes())},
            'parent_geometry_ref':{'file':local(root,model['geometry_file']).relative_to(root).as_posix(),'sha256':digest(local(root,model['geometry_file']).read_bytes())}})
    result={'protocol_id':'haddock-emref200-once-v1','models':rows,'rejected_selection_reasons':rejected,
            'cap_per_seed':10,'cap_per_pair':30,'nemsteps':200,'sampling_factor':1,'ncores':2,
            'allow_md':False,'raw_verdicts_changed':False,'scope':'Derived exploratory local minima; not new independent docking repeats'}
    write_new(folder/'request.json',json.dumps(result,ensure_ascii=False,indent=2))
    return folder,result
