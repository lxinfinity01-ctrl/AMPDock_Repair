"""AF3 protein-pair measurements. No reference-complex accuracy or affinity claims."""
from __future__ import annotations
import json, math
from pathlib import Path
import amp_validation as v

def score(value):
    if value is None:return {'status':'NOT_ASSESSED','value':None}
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not 0<=value<=1:raise ValueError('Invalid confidence score')
    return {'status':'ASSESSED','value':float(value)}

def token_map(full,lengths):
    chains=full.get('token_chain_ids');ids=full.get('token_res_ids');n=sum(lengths.values())
    if chains is None:return None
    if len(chains)!=n or set(chains)!=set(lengths):raise ValueError('Confidence tokens do not match protein chains')
    if ids is None:
        counts={};ids=[]
        for c in chains:counts[c]=counts.get(c,0)+1;ids.append(counts[c])
    if len(ids)!=n:raise ValueError('Wrong token residue index count')
    keys=[(str(c),int(i)) for c,i in zip(chains,ids)]
    expected={(c,i) for c,length in lengths.items() for i in range(1,length+1)}
    if len(set(keys))!=n or set(keys)!=expected:raise ValueError('Token residue mapping is incomplete/ambiguous')
    return {key:i for i,key in enumerate(keys)}

def confidence(summary,full,rc,lc,lengths,contacts):
    result={'iptm':score(summary.get('iptm')),'pair_iptm':{'status':'NOT_ASSESSED'},'interface_pae':{'status':'NOT_ASSESSED'}}
    pair=summary.get('chain_pair_iptm')
    if pair is not None:
        if not isinstance(pair,list) or len(pair)!=2 or any(not isinstance(r,list) or len(r)!=2 for r in pair):raise ValueError('Wrong chain-pair ipTM shape')
        values=[score(pair[0][1]),score(pair[1][0])]
        if all(x['status']=='ASSESSED' for x in values):result['pair_iptm']={'status':'ASSESSED','directions':[x['value'] for x in values],'minimum':min(x['value'] for x in values),'meaning':'Unordered pair of the only two protein chains; not binding probability'}
    mapping=token_map(full,lengths);pae=full.get('pae')
    if pae is not None:
        n=sum(lengths.values());v.validate_pae(json.dumps({'predicted_aligned_error':pae}).encode(),n)
        if mapping is not None:
            forward=[];reverse=[]
            for p in contacts:
                i=mapping[(rc,int(p['receptor_residue']))];j=mapping[(lc,int(p['candidate_residue']))]
                forward.append(pae[i][j]);reverse.append(pae[j][i])
            result['interface_pae']={'status':'ASSESSED' if forward else 'NO_CONTACT','receptor_to_candidate':v.stats(forward),'candidate_to_receptor':v.stats(reverse),'definition':'Both directed PAE values for observed <=5A heavy-atom contact residue pairs; not whole inter-chain minimum'}
    return result

def model_atoms(raw,rc,lc):
    from ampdock.structures.cif import parse_cif,category
    data=parse_cif(raw.decode('utf-8'));partners={rc:[],lc:[]};seen=set()
    for a in category(data,'_atom_site'):
        if a.get('pdbx_pdb_model_num','1')!='1':continue
        if a.get('type_symbol') in ('H','D'):continue
        c=a['label_asym_id']
        if c not in partners:raise ValueError('Unexpected non-protein component')
        if a.get('label_alt_id','.') not in ('.','?'):raise ValueError('Ambiguous atom altloc')
        residue=str(int(a['label_seq_id']));name=a['label_atom_id'];key=(c,residue,name)
        if key in seen:raise ValueError('Duplicate predicted atom')
        seen.add(key);xyz=tuple(float(a['cartn_'+k]) for k in 'xyz')
        if not all(math.isfinite(x) for x in xyz) or float(a.get('occupancy','1'))<=0:raise ValueError('Invalid predicted coordinate/occupancy')
        b=a.get('b_iso_or_equiv');b=None if b in (None,'.','?') else float(b)
        if b is not None and (not math.isfinite(b) or not 0<=b<=100):raise ValueError('Invalid AF3 pLDDT')
        partners[c].append({'chain':c,'residue':residue,'resname':a['label_comp_id'],'name':name,'element':a['type_symbol'],'xyz':xyz,'bfactor':b})
    return partners[rc],partners[lc]

def analyze_model(raw,summary,full,rc,lc):
    import amp_pose_optimization as legacy
    rec,lig=model_atoms(raw,rc,lc)
    if len(v.residues(rec))!=806 or v.sequence(rec)!=v.input_data()['receptor']['sequence'] or v.sequence(lig)!=v.LIGAND:raise ValueError('Incomplete/wrong AF3 protein pair')
    unknown=any(a['bfactor'] is None for a in rec+lig)
    safe=lambda rows:[{**a,'bfactor':a['bfactor'] if a['bfactor'] is not None else 0.} for a in rows]
    interface=v.interface(safe(rec),safe(lig));internal={role:legacy.fast_internal(rows) for role,rows in [('receptor',rec),('candidate',lig)]}
    lengths={rc:806,lc:148};conf=confidence(summary,full,rc,lc,lengths,interface['contact_pairs_pdb'])
    plddt={role:{'status':'NOT_ASSESSED' if any(a['bfactor'] is None for a in rows) else 'ASSESSED','all_heavy_atoms':v.stats(a['bfactor'] for a in rows if a['bfactor'] is not None),'interface_atoms':v.stats(a['bfactor'] for a in rows if a['residue'] in interface[role+'_residues'] and a['bfactor'] is not None)} for role,rows in [('receptor',rec),('candidate',lig)]}
    if unknown:
        interface['low_conf_receptor_residues']=None;interface['low_conf_candidate_residues']=None
    complete=all(conf[k]['status']=='ASSESSED' for k in ('iptm','pair_iptm','interface_pae')) and not unknown
    return {'status':'ANALYZED' if complete else 'ANALYZED_PARTIAL_CONFIDENCE','geometry_status':'SUPPLEMENTARY_SCREEN_ONLY','interface':interface,'internal_geometry':internal,'confidence':conf,'plddt':plddt,'complete_stereochemistry':{'status':'NOT_ASSESSED'},'meaning':'Predicted geometry and confidence only; no binding, activity or accuracy confirmed'}

def monomer_pae():
    raw=(v.ROOT/'results/structure_evidence/public_pae_20261027T031255_7236e3eb9b/Q9I7C2-pae.json').read_bytes()
    audit=v.load(v.OUT/'audit.json')
    if v.digest(raw)!=audit['inputs']['receptor']['pae_sha256']:raise ValueError('Monomer PAE hash changed')
    return v.validate_pae(raw,806)

def compare_pair(a,b):
    import numpy as np
    from amp_validation_workers import fit
    pairs=lambda x:{(p['receptor_residue'],p['candidate_residue']) for p in x['interface']['contact_pairs_pdb']}
    pa,pb=pairs(a),pairs(b);jac=lambda x,y:len(x&y)/len(x|y) if x|y else None
    result={'model_a':a['id'],'model_b':b['id'],'kind':'CROSS_METHOD' if a['method']!=b['method'] else 'CROSS_SEED','contact_pair_jaccard':jac(pa,pb),'gyrb_contact_jaccard':jac({x for x,y in pa},{x for x,y in pb}),'candidate_contact_jaccard':jac({y for x,y in pa},{y for x,y in pb})}
    cas=lambda rows:{int(x['residue']):x for x in rows if x['name']=='CA'}
    ar,br=cas(a['rec']),cas(b['rec']);al,bl=cas(a['lig']),cas(b['lig'])
    ids=[i for i in sorted(ar.keys()&br.keys()) if ar[i]['bfactor'] is not None and br[i]['bfactor'] is not None and min(ar[i]['bfactor'],br[i]['bfactor'])>=70]
    def measurement(indices):
        rot,shift,rmsd=fit([ar[i]['xyz'] for i in indices],[br[i]['xyz'] for i in indices]);li=sorted(al.keys()&bl.keys())
        moved=np.array([al[i]['xyz'] for i in li])@rot+shift
        return {'fit_ca_count':len(indices),'receptor_fit_rmsd_angstrom':rmsd,'candidate_ca_pose_difference_angstrom':float(np.sqrt(np.mean(np.sum((moved-np.array([bl[i]['xyz'] for i in li]))**2,axis=1))))}
    result['global_receptor_frame']=measurement(ids) if len(ids)>=6 else {'status':'NOT_ASSESSED'}
    shared={int(x) for x,y in pa}&{int(x) for x,y in pb};core=[i for i in ids if i in shared]
    result['local_receptor_frame']={'status':'NOT_ASSESSED','reason':'Requires >=6 shared contact CAs, pLDDT>=70, and within-core mean PAE<=5A in both models'}
    if len(core)>=6 and a.get('rec_pae') is not None and b.get('rec_pae') is not None:
        means=[v.paired_pae(x['rec_pae'],[i-1 for i in core])['mean'] for x in (a,b)]
        if max(means)<=5:
            result['local_receptor_frame']={'status':'ASSESSED_LOCAL_PAE_CORE','residues':core,'within_core_mean_pae_angstrom':means,**measurement(core)}
    result['meaning']='Pose difference, not reference accuracy. Local contact core is not an experimentally assigned domain.'
    return result

def compare_all():
    from amp_validation_workers import cif_records
    from ampdock.structures.cif import category
    models=[];mono=None
    def lightdock(folder,ident):
        nonlocal mono
        raw=(folder/'after_refined.pdb').read_bytes();ats=v.pdb_atoms(raw,exclude_oxt=True);rec=[a for a in ats if a['chain']=='A'];lig=[a for a in ats if a['chain']=='B']
        if v.sequence(rec)!=v.input_data()['receptor']['sequence'] or v.sequence(lig)!=v.LIGAND:raise ValueError('Wrong LightDock pair in comparison')
        if mono is None:mono=monomer_pae()
        models.append({'id':ident,'method':'LightDock','seed':None,'rec':rec,'lig':lig,'interface':v.interface(rec,lig),'rec_pae':mono})
    for folder in sorted((v.OLD/'representatives').glob('rep_*')):lightdock(folder,'historical/'+folder.name)
    for folder in sorted((v.OUT/'runs').glob('group*_step*/reviews/review_20261030_oxt_v1/representatives/rep_*')):
        if (folder/'after_refined.pdb').exists() and (folder/'refinement.json').exists():lightdock(folder,folder.relative_to(v.OUT).as_posix())
    af3=[]
    for folder in sorted((v.OUT/'af3/imports').glob('*')):
        if not (folder/'import.json').exists():continue
        record=v.load(folder/'import.json')
        for m in record['models']:
            raw=(folder/'raw'/m['file']).read_bytes()
            if v.digest(raw)!=m['sha256']:raise ValueError('Imported AF3 model hash changed')
            rec,lig=model_atoms(raw,m['receptor_chain'],m['candidate_chain']);full=v.load(folder/'raw'/m['full_confidence_file']) if m.get('full_confidence_file') else {};mapping=token_map(full,{m['receptor_chain']:806,m['candidate_chain']:148});matrix=full.get('pae');rp=None
            if matrix is not None and mapping is not None:
                ids=[mapping[(m['receptor_chain'],i)] for i in range(1,807)];rp=[[matrix[i][j] for j in ids] for i in ids]
            item={'id':folder.name+'/'+m['file'],'method':'AF3','seed':record['seed'],'rec':rec,'lig':lig,'interface':m['analysis']['interface'],'rec_pae':rp};af3.append(item)
    haddock=[]
    for folder in sorted((v.STUDY/'results/ppi_analysis').glob('analysis_*')) if hasattr(v,'STUDY') else sorted((v.ROOT/'studies/study_20261021T093246_0679dbe5e6/results/ppi_analysis').glob('analysis_*')):
        report_file=folder/'analysis.json'
        if not report_file.exists():continue
        record=v.load(report_file)
        if record.get('engine_id')!='haddock3_wsl' or record.get('status')!='COMPLETED':continue
        if record.get('input_sha256')!={role:v.input_data()[role]['sha256'] for role in ('receptor','candidate')}:continue
        if mono is None:mono=monomer_pae()
        for cluster in record['clusters']:
            m=next(x for x in record['models'] if x['pose_id']==cluster['inspection_representative'])
            f=(folder.parents[2]/m['file']).resolve()
            if not f.is_relative_to(folder) or v.digest(f.read_bytes())!=m['sha256']:raise ValueError('HADDOCK model hash/path mismatch')
            ats=v.pdb_atoms(f.read_bytes(),exclude_oxt=True);rec=[x for x in ats if x['chain']=='A'];lig=[x for x in ats if x['chain']=='B']
            if v.sequence(rec)!=v.input_data()['receptor']['sequence'] or v.sequence(lig)!=v.LIGAND:raise ValueError('Wrong HADDOCK protein pair')
            haddock.append({'id':record['run_id']+'/'+m['pose_id'],'method':'HADDOCK3','seed':record['sampling']['seed'],'rec':rec,'lig':lig,'interface':v.interface(rec,lig),'rec_pae':mono,'analysis':record['analysis_id']})
    comparisons=[]
    for i,a in enumerate(haddock):
        for b in models:comparisons.append(compare_pair(a,b))
        for b in af3:comparisons.append(compare_pair(a,b))
        for b in haddock[i+1:]:
            if a['seed']!=b['seed']:comparisons.append(compare_pair(a,b))
    for i,a in enumerate(af3):
        for b in models:comparisons.append(compare_pair(a,b))
        for b in af3[i+1:]:
            if a['seed']!=b['seed']:comparisons.append(compare_pair(a,b))
    dest=v.OUT/'cross_method';dest.mkdir(parents=True,exist_ok=True)
    report={'status':'COMPLETED_AVAILABLE_METHODS' if haddock or af3 else 'WAITING_FOR_SECOND_METHOD','af3_models':len(af3),'haddock_models':len(haddock),'lightdock_models':len(models),'pairs':comparisons,'expansion_status':'REQUIRES_REVIEW_OF_CROSS_SEED_INTERFACE_CONFIDENCE_AND_COMPLETE_GEOMETRY','binding':'NOT_ASSESSED','truncation':'DEFERRED','parameters':{'contact_angstrom':5,'local_core_min_ca':6,'local_core_min_plddt':70,'local_core_max_mean_pae_angstrom':5,'pose_sensitivity_angstrom':[2,4,6]},'scope':'Computational cross-support only; no raw score comparison, DockQ accuracy, affinity or experimental binding inference'}
    v.save(dest/'comparison.json',report)
    fields=['model_a','model_b','kind','contact_pair_jaccard','gyrb_contact_jaccard','candidate_contact_jaccard']
    v.csv_write(dest/'comparison.csv',[{**p,'global_pose_difference_angstrom':p['global_receptor_frame'].get('candidate_ca_pose_difference_angstrom'),'local_frame_status':p['local_receptor_frame']['status'],'local_pose_difference_angstrom':p['local_receptor_frame'].get('candidate_ca_pose_difference_angstrom')} for p in comparisons],fields+['global_pose_difference_angstrom','local_frame_status','local_pose_difference_angstrom'])
    (dest/'比较报告.md').write_text('# 跨方法比较\n\n状态：'+report['status']+'\n\nAF3模型 '+str(len(af3))+' 个；LightDock精修代表 '+str(len(models))+' 个。\n\n详见comparison.json及comparison.csv。RMSD仅描述预测姿态差异。局部对齐须满足共享界面与PAE条件，不把全局域间移动解释为界面错误。缺少完整几何质控时不自动扩展AF3。当前未验证结合或截短等效。\n',encoding='utf-8')
    return report
