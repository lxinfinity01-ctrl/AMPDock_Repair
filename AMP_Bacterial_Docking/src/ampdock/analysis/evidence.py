"""Read-only scientific summaries and bounded, append-only supplementary assessments."""
import csv
import io
import json
import math
import re
import zipfile
from pathlib import Path
from .quality import atoms, ca, split_model, residue_key, supplementary_geometry, pose_distance
from ..docking.sampling import scoring_provenance
from ..utils.core import digest, uid, now, write_new

VERSION='ampdock-scientific-evidence-v1'
MAX_MODELS=80
MAX_PAE_RESIDUES=2000
COMPLETE={'status':'NOT_ASSESSED','reason':'Complete stereochemistry with optimized hydrogens, torsions and chemical topology has not been assessed.'}

def validate_pae(payload, binding):
    """Validate a local AlphaFold-format matrix against an explicit ordered binding.

    The caller must additionally verify the structure and source hashes against files.
    PAE remains monomer relative-position uncertainty, never interface accuracy.
    """
    keys=binding.get('residue_keys') if isinstance(binding,dict) else None
    sha=binding.get('structure_sha256','') if isinstance(binding,dict) else ''
    if not isinstance(sha,str) or not re.fullmatch('[0-9a-f]{64}',sha):raise ValueError('PAE requires exact structure_sha256')
    if (not isinstance(keys,list) or not keys or len(keys)>MAX_PAE_RESIDUES or
        any(not isinstance(k,str) or not k for k in keys) or len(set(keys))!=len(keys)):
        raise ValueError('PAE requires ordered unique residue_keys (maximum 2000)')
    if isinstance(payload,list) and len(payload)==1 and isinstance(payload[0],dict):payload=payload[0]
    matrix=payload.get('predicted_aligned_error') if isinstance(payload,dict) else None
    n=len(keys)
    if not isinstance(matrix,list) or len(matrix)!=n or any(not isinstance(row,list) or len(row)!=n for row in matrix):
        raise ValueError('PAE matrix dimensions do not match exact residue count')
    total=0.;maximum=0.;long_total=0.;long_count=0
    for i,row in enumerate(matrix):
        for j,value in enumerate(row):
            if type(value) not in (float,int) or not math.isfinite(value) or value<0:raise ValueError('PAE matrix must contain finite nonnegative numbers')
            total+=value;maximum=max(maximum,value)
            if abs(i-j)>=10:long_total+=value;long_count+=1
    if not math.isfinite(total) or not math.isfinite(long_total):raise ValueError('PAE numeric range overflows finite summaries')
    return {'status':'ASSESSED','matrix_size':n,'mean_pae_angstrom':round(total/(n*n),3),
        'max_pae_angstrom':maximum,'long_range_mean_pae_angstrom':round(long_total/long_count,3) if long_count else None,
        'long_range_definition':'ordered residue index separation >=10; both directions; excludes diagonal',
        'structure_sha256':sha,'residue_keys_sha256':digest(keys),
        'meaning':'Monomer relative-position uncertainty; not complex interface confidence, ipTM or docking accuracy.'}

def _inside(root,relative,container=None):
    if not isinstance(relative,str) or not relative or Path(relative).is_absolute():raise ValueError('Expected root-relative local evidence path')
    file=(root/relative).resolve()
    if not file.is_relative_to((container or root).resolve()):raise ValueError('Evidence path escapes its scoped directory')
    return file

def _analysis_dir(root,report):
    ident=report.get('analysis_id')
    if not isinstance(ident,str) or not re.fullmatch('analysis_[A-Za-z0-9_]+',ident):raise ValueError('Invalid analysis identifier')
    return _inside(root,'results/ppi_analysis/'+ident)

def _pae(root,report,directory,role):
    metadata=(report.get('inputs') or {}).get(role) or {}
    binding=metadata.get('pae')
    if not binding and metadata.get('input_id') and metadata.get('sha256'):
        try:
            from .profile import pae_binding
            binding=pae_binding(root,metadata)
        except ImportError:pass
        except (OSError,ValueError,KeyError) as error:return {'status':'INVALID','reason':str(error)}
    if not binding:return {'status':'NOT_ASSESSED','reason':'No identity-bound local PAE input recorded.'}
    try:
        if not isinstance(binding,dict):raise ValueError('Invalid PAE binding')
        expected=(report.get('input_sha256') or {}).get(role)
        if not expected or binding.get('structure_sha256')!=expected:raise ValueError('PAE structure identity does not match this analysis input')
        name='receptor.pdb' if role=='receptor' else 'ligand.pdb'
        raw=(directory/name).read_bytes()
        if digest(raw)!=expected:raise ValueError('PAE structure source hash mismatch')
        keys=list(dict.fromkeys(residue_key(a) for a in atoms(raw)))
        if binding.get('residue_keys')!=keys:raise ValueError('PAE ordered residue identities do not match structure')
        source=_inside(root,binding.get('file'))
        if source.stat().st_size>64*1024*1024:raise ValueError('PAE source exceeds 64 MiB assessment limit')
        raw=source.read_bytes()
        if digest(raw)!=binding.get('sha256'):raise ValueError('PAE source hash mismatch')
        if binding.get('binding_file'):
            binding_raw=_inside(root,binding['binding_file']).read_bytes()
            if digest(binding_raw)!=binding.get('binding_sha256'):raise ValueError('PAE binding source hash mismatch')
        result=validate_pae(json.loads(raw),binding)
        return {**result,'file':source.relative_to(root).as_posix(),'sha256':digest(raw),
            'binding_file':binding.get('binding_file'),'binding_sha256':binding.get('binding_sha256')}
    except (OSError,ValueError,KeyError,TypeError) as error:return {'status':'INVALID','reason':str(error)}

def _scoring(root,report,directory):
    if report.get('engine_id')=='haddock3_wsl':
        sources={str((directory/n).relative_to(root)):digest((directory/n).read_bytes()) for n in ('source_report.json','workflow.cfg','native_models.json')}
        return {'status':'CONFIRMED','function':'HADDOCK score','rank_order':'ascending','direction':'ascending','source_files':sources,'meaning':'Native stage score, arbitrary units; not affinity or comparable to DFIRE'}
    source=directory/'source_report.json';commands=directory/'native_commands.json';native={};hashes={}
    if source.is_file():
        raw=source.read_bytes()
        if report.get('source_report_sha256') and digest(raw)!=report['source_report_sha256']:raise ValueError('Source report hash mismatch')
        native=json.loads(raw);hashes[source.relative_to(root).as_posix()]=digest(raw)
    if not commands.is_file() and native.get('run_id'):
        run_id=native['run_id']
        if not isinstance(run_id,str) or not re.fullmatch('ppi_[A-Za-z0-9_]+',run_id):raise ValueError('Invalid source run identifier')
        commands=_inside(root,'results/ppi_runs/'+run_id+'/native_commands.json')
    values=[]
    if commands.is_file():
        raw=commands.read_bytes();values=json.loads(raw);hashes[commands.relative_to(root).as_posix()]=digest(raw)
    return {**scoring_provenance(native or report,values),'source_files':hashes}



def _robustness_context(root, report):
    """Load small saved configuration/command evidence; never load pose coordinates."""
    directory=_analysis_dir(root,report);issues=[];config=None
    try:
        raw=(directory/'setup.json').read_bytes()
        if len(raw)>128*1024 or digest(raw)!=(report.get('source_files') or {}).get('setup.json'):
            raise ValueError('saved setup hash missing or mismatched')
        config=json.loads(raw)
        if any(k not in config for k in ('setup_version','glowworms','use_anm')):raise ValueError('saved setup lacks required engine/sampling settings')
        config={k:v for k,v in config.items() if k not in {'receptor_pdb','ligand_pdb','starting_points_seed','swarms','write_starting_positions','verbose_parser'}}
    except (ValueError,OSError,TypeError) as error:issues.append(str(error));config=None
    try:
        commands=directory/'native_commands.json'
        if commands.is_file() and (report.get('source_files') or {}).get('native_commands.json'):
            if digest(commands.read_bytes())!=report['source_files']['native_commands.json']:raise ValueError('saved scoring command hash mismatched')
        scoring=_scoring(root,report,directory)
        if scoring['status']!='EXPLICIT':issues.append('explicit scoring command unavailable')
    except (OSError,ValueError,TypeError,KeyError) as error:scoring={};issues.append(str(error))
    sampling=report.get('sampling') or {};proof=sampling.get('provenance') or {}
    starts=proof.get('selected_centers') or []
    position_hashes=sorted((str(r.get('swarm',i)),r.get('initial_positions_sha256')) for i,r in enumerate(starts))
    if not position_hashes or any(not isinstance(h,str) or not re.fullmatch('[0-9a-f]{64}',h) for _,h in position_hashes):position_hashes=None
    return {'setup':config,'scoring':scoring,'issues':issues,'sampling':sampling,'proof':proof,'position_hashes':position_hashes}

def robustness_evidence(root, report):
    """Inventory saved comparable designs, not robustness or biological validation.

    At most 64 recent completed analysis records are inspected. Same recorded full
    sequences and reference identity plus pinned scoring/configuration are required
    for OBSERVED_COMPARISONS. No structural distances are computed here.
    """
    if report.get('engine_id')=='haddock3_wsl':
        return {'status':'NOT_ASSESSED','dimensions':{},'robustness_validated':False,'source_files':{},'reason':'HADDOCK independent-seed and cross-method comparison is recorded in cross_method.json, not LightDock fixed-start evidence.'}
    root=Path(root).resolve();dimensions={key:{'status':'NOT_ASSESSED','eligible_comparisons':0,
        'partial_comparisons':0,'comparisons':[],'reason':'No eligible saved comparison with this factor changed.'}
        for key in ('search_seed','initial_starts','steps','model_inputs')}
    current=_robustness_context(root,report);scanned=0;seen={report.get('run_id')};hashes={}
    paths=sorted((root/'results/ppi_analysis').glob('analysis_*/analysis.json'),key=lambda p:p.stat().st_mtime_ns,reverse=True)
    for file in paths[:64]:
        if file.parent.name==report.get('analysis_id'):continue
        try:
            if file.stat().st_size>32*1024*1024:continue
            raw=file.read_bytes();other=json.loads(raw)
            if other.get('status')!='COMPLETED' or other.get('run_id') in seen:continue
            if other.get('analysis_id')!=file.parent.name:continue
            scanned+=1;seen.add(other.get('run_id'))
            identity_issues=[];unrelated=False
            for role in ('receptor','candidate'):
                a=(report.get('inputs') or {}).get(role) or {};b=(other.get('inputs') or {}).get(role) or {}
                sa,sb=a.get('sequence'),b.get('sequence')
                if sa and sb and sa!=sb:unrelated=True;break
                if not sa or not sb or a.get('full_length_match') is not True or b.get('full_length_match') is not True:
                    identity_issues.append(role+' full-sequence correspondence unavailable')
                ra,rb=a.get('reference_identity'),b.get('reference_identity')
                ha,hb=a.get('reference_sha256'),b.get('reference_sha256')
                same_reference=bool((ha and hb and ha==hb) or (ra and rb and ra==rb))
                if not same_reference:identity_issues.append(role+' reference identity unavailable or different')
            if unrelated:continue
            context=_robustness_context(root,other);a=current['sampling'];b=context['sampling']
            same_models=bool(report.get('input_sha256') and report.get('input_sha256')==other.get('input_sha256'))
            seed_a,seed_b=a.get('gso_seed'),b.get('gso_seed')
            same_regions=bool(current['proof'].get('region_sha256') and current['proof'].get('region_sha256')==context['proof'].get('region_sha256'))
            same_start=bool(current['proof'].get('fixed_start_sha256') and current['proof'].get('fixed_start_sha256')==context['proof'].get('fixed_start_sha256'))
            positions_changed=bool(current['position_hashes'] and context['position_hashes'] and current['position_hashes']!=context['position_hashes'])
            # A full-start fingerprint also includes models/modes; it alone does not prove changed initial orientations.
            changed={'search_seed':type(seed_a) is int and type(seed_b) is int and seed_a!=seed_b,
                'initial_starts':positions_changed,
                'steps':type(report.get('steps')) is int and type(other.get('steps')) is int and report['steps']!=other['steps'],
                'model_inputs':bool(report.get('input_sha256') and other.get('input_sha256') and not same_models)}
            if not any(changed.values()):continue
            reasons=identity_issues+current['issues']+context['issues']
            if current['setup'] is None or context['setup'] is None or current['setup']!=context['setup']:reasons.append('engine/setup settings differ or are unavailable')
            score_a,score_b=current['scoring'],context['scoring']
            if not score_a.get('function') or score_a.get('function')!=score_b.get('function') or score_a.get('engine_version')!=score_b.get('engine_version'):
                reasons.append('score function or engine version differs or is unavailable')
            if not report.get('parameters') or report.get('parameters')!=other.get('parameters'):reasons.append('selection/clustering settings differ or are unavailable')
            if not a.get('selected_swarms') or len(a['selected_swarms'])!=len(b.get('selected_swarms') or []):reasons.append('run-region counts differ or are unavailable')
            for key,is_changed in changed.items():
                if not is_changed:continue
                why=list(dict.fromkeys(reasons))
                if key in {'search_seed','initial_starts','steps'} and not same_models:why.append('coordinate inputs also changed')
                if key in {'search_seed','steps'} and not same_start:why.append('actual starting conditions also differ or are unverified')
                if key in {'search_seed','initial_starts','steps'} and not same_regions:why.append('actual sampled regions differ or are unverified')
                if key=='search_seed' and report.get('steps')!=other.get('steps'):why.append('step count also changed')
                eligible=not why
                item={'analysis_id':other['analysis_id'],'run_id':other.get('run_id'),
                    'status':'OBSERVED_COMPARISON' if eligible else 'PARTIAL','reasons':why,
                    'changed_factors':[k for k,v in changed.items() if v],'same_coordinate_inputs':same_models,
                    'same_actual_regions':same_regions,'same_actual_starts':same_start,
                    'controlled_repeat':bool(eligible and key=='search_seed' and same_models and same_start and same_regions and
                        a.get('sampling_design')==b.get('sampling_design')=='FIXED_START_REPEATS'),
                    'steps':[report.get('steps'),other.get('steps')],
                    'source_analysis_sha256':digest(raw),'robustness_validated':False}
                dimensions[key]['comparisons'].append(item)
                dimensions[key]['eligible_comparisons' if eligible else 'partial_comparisons']+=1
            hashes[file.relative_to(root).as_posix()]=digest(raw)
        except (OSError,ValueError,KeyError,TypeError,AttributeError):continue
    for key,value in dimensions.items():
        if value['eligible_comparisons']:
            value.update(status='OBSERVED_COMPARISONS',reason='Comparable saved factor variation exists; this inventory does not assess pose stability or validate robustness.')
        elif value['partial_comparisons']:
            value.update(status='PARTIAL',reason='Changed-factor records exist, but identity, scoring or other settings prevent a controlled comparison.')
    statuses={v['status'] for v in dimensions.values()}
    status='OBSERVED_COMPARISONS' if statuses=={'OBSERVED_COMPARISONS'} else ('PARTIAL' if statuses!={'NOT_ASSESSED'} else 'NOT_ASSESSED')
    return {'status':status,'dimensions':dimensions,'analysis_records_scanned':scanned,'max_analysis_records':64,
        'source_files':hashes,'robustness_validated':False,
        'identity_basis':'Recorded complete sequences/full-length correspondence and matching reference identity or reference hash.',
        'limitations':['Search-seed repeats with fixed starts do not test independent initial orientations.',
            'Changed position files demonstrate changed recorded starts, not statistical independence.',
            'Different model-coordinate hashes do not establish meaningful conformational diversity.',
            'No new RMSD/contact calculation, convergence test, refinement or docking was performed.']}


def analysis_evidence(root, report):
    """Summarize only recorded facts; never modifies an analysis or research input."""
    root=Path(root).resolve();directory=_analysis_dir(root,report)
    sampling=report.get('sampling') or {};models=report.get('models') or []
    latest=None
    # Bounded metadata scan; every returned record is bound to the analysis bytes.
    source=directory/'analysis.json';source_hash=digest(source.read_bytes()) if source.is_file() else None
    evidence_root=root/'results/ppi_evidence'
    for folder in sorted(evidence_root.glob('evidence_*'),reverse=True)[:200]:
        file=folder/'evidence.json'
        try:
            if file.stat().st_size>16*1024*1024:continue
            value=json.loads(file.read_text(encoding='utf8'))
            if value.get('analysis_id')==report['analysis_id'] and value.get('source_analysis_sha256')==source_hash and value.get('status')=='COMPLETED':
                if latest is None or (value['created_at'],value['evidence_id'])>(latest['created_at'],latest['evidence_id']):
                    latest={k:value[k] for k in ('evidence_id','created_at','files','scope','sensitivity','geometry')}
        except (OSError,ValueError,KeyError):continue
    return {'version':VERSION,'analysis_id':report['analysis_id'],'status':'SUMMARY',
        'scoring':_scoring(root,report,directory),
        'scope':{'scored_poses':report.get('score_count'),'selected_poses':report.get('selected_count'),
            'exported_poses':len(models),'original_geometry_assessed_poses':sum(isinstance(m.get('interface'),dict) for m in models),
            'unexported_poses_assessed':False},
        'sampling_design':{'design':sampling.get('sampling_design','UNKNOWN'),'steps':report.get('steps'),
            'input_sha256':report.get('input_sha256'),
            'generated_regions':sampling.get('generated_swarms'),'run_regions':sampling.get('selected_swarms'),
            'starting_points_seed':sampling.get('starting_points_seed'),'search_seed':sampling.get('seed') if report.get('engine_id')=='haddock3_wsl' else sampling.get('gso_seed'),
            'actual_start_fingerprint':(sampling.get('provenance') or {}).get('fixed_start_sha256'),
            'comparisons':[{**c,'different_search_seed':c.get('different_search_seed',c.get('independent_random_sampling')),
                'independent_initial_starts':False if c.get('same_initial_conditions') else None,
                'initial_start_design':'FIXED_ACTUAL_STARTS' if c.get('same_initial_conditions') else 'CHANGED_OR_UNVERIFIED_STARTS'}
                for c in (report.get('consistency') or {}).get('comparisons',[])],
            'meaning':'Generated and run region counts are not surface-area coverage. Fixed-start search-seed repeats do not test independent initial orientations.'},
        'robustness':robustness_evidence(root,report),
        'pae':{role:_pae(root,report,directory,role) for role in ('receptor','candidate')},
        'geometry':latest['geometry'] if latest else {'status':'NOT_ASSESSED','complete_stereochemistry':dict(COMPLETE),
            'meaning':'Original cross-molecule screens are retained; supplementary internal/output checks have not run.'},
        'sensitivity':latest['sensitivity'] if latest else {'status':'NOT_ASSESSED'},
        'latest_assessment':latest,
        'limitations':['Assessments are restricted to existing selected/exported poses; no new docking or refinement.',
            'Missing PAE and complete stereochemistry remain NOT_ASSESSED; software checks do not validate biological binding.']}

def _parameters(parameters):
    value={} if parameters is None else parameters
    if not isinstance(value,dict):raise ValueError('Evidence parameters must be an object')
    if set(value)-{'top_n_values','cluster_thresholds'}:raise ValueError('Unknown evidence parameter')
    ns=value.get('top_n_values',[20,40,80]);thresholds=value.get('cluster_thresholds',[2.,4.,6.])
    if (not isinstance(ns,list) or not 1<=len(ns)<=4 or any(type(n) is not int or not 1<=n<=200 for n in ns) or
        not isinstance(thresholds,list) or not 1<=len(thresholds)<=4 or
        any(type(t) not in (int,float) or not math.isfinite(t) or not .5<=t<=15 for t in thresholds)):
        raise ValueError('Use 1-4 top-N values (1-200) and RMSD thresholds (0.5-15 Angstrom)')
    return {'top_n_values':sorted(set(ns)),'cluster_thresholds':sorted(set(float(t) for t in thresholds))}

def assess_analysis(root, analysis_id, parameters=None, *, cancel=None):
    """Assess at most 80 existing poses with up to 16 parameter combinations."""
    from .service import checked_analysis
    def cancelled():
        if cancel is not None and cancel.is_set():raise InterruptedError('Supplementary assessment cancelled')
    cancelled()
    root=Path(root).resolve();params=_parameters(parameters)
    directory,report=checked_analysis(root,analysis_id)
    summary=analysis_evidence(root,report)
    raw=(directory/'analysis.json').read_bytes()
    source_files={(directory/'analysis.json').relative_to(root).as_posix():digest(raw)}
    source_files.update(summary['scoring']['source_files'])
    for name,sha in report['source_files'].items():source_files[(directory/name).relative_to(root).as_posix()]=sha
    for q in summary['pae'].values():
        if q.get('status')=='ASSESSED':
            source_files[q['file']]=q['sha256']
            if q.get('binding_file') and q.get('binding_sha256'):source_files[q['binding_file']]=q['binding_sha256']
    prepared=[];input_checks={}
    bases=report.get('prepared_files',{'receptor':'lightdock_receptor.pdb','candidate':'lightdock_ligand.pdb'})
    for role,name in bases.items():
        file=directory/name;raw=file.read_bytes();source_files[file.relative_to(root).as_posix()]=digest(raw)
        data=atoms(raw);prepared.append(data)
        original=directory/('receptor.pdb' if role=='receptor' else 'ligand.pdb')
        original_raw=original.read_bytes()
        if digest(original_raw)!=report['input_sha256'][role]:raise ValueError('Original input hash mismatch')
        source_files[original.relative_to(root).as_posix()]=digest(original_raw)
        input_checks[role]=supplementary_geometry(atoms(original_raw))
    ranked=sorted(report['models'],key=lambda m:m['rank'])
    # Inspect only global score top-N intersections; per-region extras are not mislabeled top-N.
    models=[m for m in ranked if m['rank']<=max(params['top_n_values'])][:MAX_MODELS]
    coords={};contacts={};output_checks={}
    for model in models:
        cancelled()
        file=_inside(root,model['file'],directory);raw=file.read_bytes()
        if digest(raw)!=model['sha256']:raise ValueError('Exported pose hash mismatch')
        source_files[file.relative_to(root).as_posix()]=digest(raw)
        left,right=split_model(raw,*prepared)
        coords[model['pose_id']]=(ca(left),ca(right))
        contacts[model['pose_id']]={(c['receptor'],c['candidate']) for c in model['interface']['contacts']}
        output_checks[model['pose_id']]={'receptor':supplementary_geometry(left),'candidate':supplementary_geometry(right)}
    distances={};jaccards={}
    for i,a in enumerate(models):
        aid=a['pose_id']
        for b in models[:i]:
            cancelled()
            bid=b['pose_id'];pair=(aid,bid)
            distances[pair]=pose_distance(*coords[aid],*coords[bid])
            aset,bset=contacts[aid],contacts[bid];union=aset|bset
            jaccards[pair]=len(aset&bset)/len(union) if union else None
    scenarios=[]
    for n in params['top_n_values']:
        subset=[m for m in models if m['rank']<=n];ids={m['pose_id'] for m in subset}
        js=[value for pair,value in jaccards.items() if set(pair)<=ids and value is not None]
        expected=min(n,report['score_count'])
        exported_top_n=sum(m['rank']<=n for m in ranked)
        for threshold in params['cluster_thresholds']:
            cancelled()
            clusters=[]
            for model in subset:
                ident=model['pose_id'];best=None;best_distance=None
                for cluster in clusters:
                    leader=cluster['representative'];d=distances.get((ident,leader),distances.get((leader,ident)))
                    if d<=threshold and (best_distance is None or d<best_distance):best=cluster;best_distance=d
                if best is None:
                    best={'representative':ident,'members':[]};clusters.append(best)
                best['members'].append(ident)
            within=[]
            for cluster in clusters:
                members=set(cluster['members'])
                within.extend(v for pair,v in jaccards.items() if set(pair)<=members and v is not None)
            scenarios.append({'top_n':n,'cluster_rmsd_angstrom':threshold,'expected_top_n_poses':expected,
                'assessed_poses':len(subset),'unavailable_top_n_poses':expected-len(subset),
                'unexported_top_n_poses':expected-exported_top_n,
                'work_limit_excluded_top_n_poses':exported_top_n-len(subset),
                'complete_top_n_exported':len(subset)==expected,'cluster_count':len(clusters),
                'largest_cluster_size':max((len(c['members']) for c in clusters),default=0),
                'clusters':clusters,'contact_pairs_compared':len(js),
                'mean_contact_jaccard':round(sum(js)/len(js),4) if js else None,
                'within_cluster_contact_pairs_compared':len(within),
                'mean_within_cluster_contact_jaccard':round(sum(within)/len(within),4) if within else None,
                'meaning':'Global top-N intersected with existing exports; contact Jaccard across all assessed pose pairs, empty/empty undefined.'})
    geometry={'status':'SUPPLEMENTARY_SCREEN','inputs':input_checks,'outputs':output_checks,
        'output_poses_assessed':len(models),'complete_stereochemistry':dict(COMPLETE),
        'original_verdict_preserved':True,'meaning':'Internal heavy-atom and broad backbone-distance checks supplement original interface screens; no new pass verdict.'}
    cancelled()
    work=root/'results/ppi_evidence'/uid('evidence');work.mkdir(parents=True)
    result={**summary,'evidence_id':work.name,'created_at':now(),'status':'COMPLETED',
        'source_analysis_sha256':digest((directory/'analysis.json').read_bytes()),'source_files':source_files,
        'parameters':params,'geometry':geometry,'latest_assessment':None,
        'scope':{**summary['scope'],'supplementary_output_poses_assessed':len(models),'max_pose_limit':MAX_MODELS},
        'sensitivity':{'status':'ASSESSED','scenarios':scenarios,'pairwise_rmsd_count':len(distances),
            'metric':'receptor C-alpha least-squares fit, candidate C-alpha RMSD; greedy score leaders',
            'selection':'global rank <=N, intersected with exports, capped at 80; no additional pose export',
            'convergence_claim':False},
        'files':[(work/name).relative_to(root).as_posix() for name in ('evidence.json','report.md','sensitivity.csv','evidence.zip')]}
    stream=io.StringIO(newline='');fields=['top_n','cluster_rmsd_angstrom','expected_top_n_poses','assessed_poses','unavailable_top_n_poses','cluster_count','largest_cluster_size','contact_pairs_compared','mean_contact_jaccard']
    writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(scenarios)
    write_new(work/'sensitivity.csv',stream.getvalue())
    text=['# Scientific supplementary evidence','', 'Analysis: '+analysis_id,
        'Only existing exported poses assessed; original analysis and verdict unchanged.',
        'Scoring provenance: '+result['scoring']['status'],
        'Scored / selected / exported / supplementary checked: '+str([result['scope'].get(k) for k in ('scored_poses','selected_poses','exported_poses','supplementary_output_poses_assessed')]),
        'PAE receptor / candidate: '+str([result['pae'][r]['status'] for r in ('receptor','candidate')]),
        'Complete stereochemistry: NOT_ASSESSED.',
        'Generated and run region counts are not surface-area coverage; fixed-start repeats vary search randomness only.',
        '', 'Sensitivity compares score top-N intersections with exports; unavailable poses are never counted as passed.',
        stream.getvalue(), '', *result['limitations']]
    write_new(work/'report.md','\n'.join(text))
    write_new(work/'evidence.json',json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
    with zipfile.ZipFile(work/'evidence.zip','x',zipfile.ZIP_DEFLATED) as bundle:
        for name in ('evidence.json','report.md','sensitivity.csv'):bundle.write(work/name,name)
    return result
