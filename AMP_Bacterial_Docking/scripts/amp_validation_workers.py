"""Scientific workers for AMP validation; explicit per-stage source preservation."""
from __future__ import annotations
import argparse, gzip, io, json, math, os, re, shutil, sys, time, urllib.request, zipfile
from pathlib import Path
import amp_validation as v

def fetch_reference():
    folder=v.OUT/'reference_9NX5';folder.mkdir(parents=True,exist_ok=True)
    urls={'9NX5.cif':'https://files.rcsb.org/download/9NX5.cif','9NX5-assembly1.cif.gz':'https://files.rcsb.org/download/9NX5-assembly1.cif.gz'}
    records=[]
    for name,url in urls.items():
        dest=folder/name
        if not dest.exists():
            req=urllib.request.Request(url,headers={'User-Agent':'AMP-validation-research/1.0'})
            with urllib.request.urlopen(req,timeout=60) as response:
                raw=response.read(20*1024*1024+1)
                if len(raw)>20*1024*1024:raise ValueError('Reference download exceeds limit')
            dest.write_bytes(raw)
        raw=dest.read_bytes();text=gzip.decompress(raw).decode('utf-8') if name.endswith('.gz') else raw.decode('utf-8')
        if not text.lstrip().startswith('data_'):raise ValueError('Reference is not mmCIF')
        records.append({'file':name,'source':url,'sha256':v.digest(raw),'bytes':len(raw),'retrieved_or_checked_at':v.now()})
    v.save(folder/'sources.json',{'pdb_id':'9NX5','records':records,'scope':'Public experimental cleavage-core chimera; not full-length PAO1 GyrB or the AMP–GyrB native complex'})
    return folder

def cif_records(raw):
    from ampdock.structures.cif import parse_cif,category
    data=parse_cif(raw.decode('utf-8'));atoms=[]
    for r in category(data,'_atom_site'):
        if r.get('pdbx_pdb_model_num','1')!='1':continue
        if r.get('label_alt_id','.') not in ('.','?','A'):continue
        if r.get('type_symbol') in ('H','D') or r.get('label_comp_id') in ('HOH','WAT'):continue
        xyz=tuple(float(r['cartn_'+axis]) for axis in 'xyz')
        if not all(math.isfinite(x) for x in xyz):raise ValueError('Nonfinite reference atom')
        atoms.append({'chain':r['label_asym_id'],'seqid':int(r['label_seq_id']) if r.get('label_seq_id','').isdigit() else None,'entity':r.get('label_entity_id'),'resname':r['label_comp_id'],'name':r['label_atom_id'],'xyz':xyz})
    return data,atoms

def fit(x,y):
    import numpy as np
    x=np.asarray(x);y=np.asarray(y)
    if x.shape!=y.shape or len(x)<3 or np.linalg.matrix_rank(x-x.mean(0))<2:raise ValueError('Insufficient nondegenerate fit')
    cx=x.mean(0);cy=y.mean(0);u,_,vt=np.linalg.svd((x-cx).T@(y-cy));rot=u@vt
    if np.linalg.det(rot)<0:u[:,-1]*=-1;rot=u@vt
    shift=cy-cx@rot;rmsd=float(np.sqrt(np.mean(np.sum((x@rot+shift-y)**2,axis=1))))
    return rot,shift,rmsd

def reference_mapping():
    import numpy as np
    from scipy.spatial import cKDTree
    from Bio.Align import PairwiseAligner
    from ampdock.structures.cif import category
    folder=v.OUT/'reference_9NX5'
    if not (folder/'9NX5.cif').exists() or not (folder/'9NX5-assembly1.cif.gz').exists():raise ValueError('Download both reference coordinate files first')
    data,atoms=cif_records((folder/'9NX5.cif').read_bytes());_,assembly=cif_records(gzip.decompress((folder/'9NX5-assembly1.cif.gz').read_bytes()))
    entity=category(data,'_entity_poly')[0];fusion=re.sub(r'\s+','',entity['pdbx_seq_one_letter_code_can'])
    target=v.input_data()['receptor']['sequence'];aligner=PairwiseAligner();aligner.mode='local';aligner.match_score=2.;aligner.mismatch_score=-3.;aligner.open_gap_score=-10.;aligner.extend_gap_score=-.5
    alignment=aligner.align(target,fusion)[0];mapping={};identical=0;aligned=0
    for t,q in zip(*alignment.aligned):
        for i,j in zip(range(*t),range(*q)):
            mapping[j+1]=i+1;aligned+=1;identical+=target[i]==fusion[j]
    identity=identical/aligned if aligned else 0
    if identity<.9 or aligned<100:raise ValueError('Experimental core cannot be mapped with sufficient identity')
    # Select the actual assembly chain carrying the mapped GyrB segment, never a presumed author numbering.
    chains=sorted({a['chain'] for a in assembly if a['entity']==entity['entity_id']})
    main=chains[0];ca={mapping[a['seqid']]:a for a in assembly if a['chain']==main and a['name']=='CA' and a['seqid'] in mapping}
    environment=[a for a in assembly if not (a['chain']==main and a['seqid'] in mapping)]
    tree=cKDTree([a['xyz'] for a in environment]) if environment else None
    observed_map=[{'reference_entity_position':q,'target_position':t,'reference_aa':fusion[q-1],'target_aa':target[t-1],'exact_match':fusion[q-1]==target[t-1],'observed_ca':t in ca} for q,t in sorted(mapping.items())]
    v.csv_write(folder/'sequence_mapping.csv',observed_map)
    results=[]
    audit=v.load(v.OUT/'audit.json')
    for row in audit['representatives']:
        aa=v.pdb_atoms((v.OLD/'representatives'/row['representative']/'after_refined.pdb').read_bytes(),exclude_oxt=True)
        rec={int(a['residue']):a for a in aa if a['chain']=='A' and a['name']=='CA'};lig=[a for a in aa if a['chain']=='B']
        keys=[k for k in sorted(ca) if k in rec and rec[k]['bfactor']>=70 and target[k-1]==AA1(ca[k]['resname'])]
        rot,shift,rmsd=fit([rec[k]['xyz'] for k in keys],[ca[k]['xyz'] for k in keys])
        transformed=np.asarray([a['xyz'] for a in lig])@rot+shift
        ds=tree.query(transformed)[0] if tree is not None else np.array([])
        contacts={int(x) for x in row['interface']['receptor_residues']};covered=contacts&set(ca)
        scope='MAPPED_PARTIAL_REFERENCE_CONTEXT' if contacts-set(ca) else 'MAPPED_INTERFACE_IN_PARTIAL_REFERENCE'
        if rmsd>3:scope='NOT_ASSESSED_POOR_CORE_SUPERPOSITION'
        results.append({'representative':row['representative'],'status':scope,'fit_ca_count':len(keys),'fit_rmsd_angstrom':rmsd,'mapped_interface_residues':v.spans(covered),'unmapped_interface_residues':v.spans(contacts-set(ca)),'interface_coverage_fraction':len(covered)/len(contacts) if contacts else None,'minimum_candidate_to_other_components_angstrom':float(ds.min()) if len(ds) else None,'candidate_atoms_within_2A_of_environment':int((ds<2).sum()) if len(ds) else None,'meaning':'Conditional geometric check in a partial, chimeric experimental assembly; unmapped regions and missing DNA/full-length domains are not assessed'})
    result={'status':'ASSESSED_PARTIAL_REFERENCE','created_at':v.now(),'reference':'9NX5 biological assembly 1','summary':{'fusion_sequence_length':len(fusion),'gyrb_aligned_residues':aligned,'sequence_identity_over_aligned_positions':identity,'target_coverage':aligned/806,'observed_gyrb_ca':len(ca),'mapped_target_span':v.spans(mapping.values()),'assembly_protein_chains':chains},'per_representative':results,'limitations':['Local sequence alignment is explicit; no automatic replacement of research receptor','Reference has missing residues and is a GyrB/GyrA cleavage-core fusion, not the full functional system','Assembly fitting is conditional; sequence/strain and conformational differences retained','This is not a native AMP–GyrB complex and cannot validate docking accuracy']}
    v.save(v.OUT/'reference_mapping.json',result);v.report();return result

def AA1(name):return v.AA.get(name,'X')

def localize_outliers():
    from amp_molprobity import configure_runtime
    runtime=configure_runtime()
    import iotbx.pdb
    from mmtbx.validation.ramalyze import ramalyze
    from mmtbx.validation.rotalyze import rotalyze
    from mmtbx.validation.cbetadev import cbetadev
    audit=v.load(v.OUT/'audit.json');rows=[]
    for row in audit['representatives']:
        file=v.OLD/'representatives'/row['representative']/'after_refined.pdb';raw=file.read_bytes()
        hierarchy=iotbx.pdb.input(file_name=str(file)).construct_hierarchy();hierarchy.atoms().reset_i_seq()
        contacts={'A':set(row['interface']['receptor_residues']),'B':set(row['interface']['candidate_residues'])};items=[];counts={}
        for label,cls in [('ramachandran',ramalyze),('rotamer',rotalyze),('cbeta',cbetadev)]:
            result=cls(pdb_hierarchy=hierarchy,outliers_only=True,out=io.StringIO(),quiet=True)
            counts[label]=len(result.results)
            for r in result.results:
                item={'type':label}
                for k in ['chain_id','resseq','icode','resname','altloc','score','outlier','phi','psi','deviation']:
                    val=getattr(r,k,None)
                    if isinstance(val,(str,int,float,bool)) or val is None:item[k]=val
                number=str(getattr(r,'resseq','')).strip()+str(getattr(r,'icode','')).strip()
                item['residue_pdb']=number;item['at_interface']=number in contacts.get(str(getattr(r,'chain_id','')).strip(),set());items.append(item)
        expected=row['molprobity_metrics'].get('cbeta_outliers')
        rows.append({'representative':row['representative'],'status':'COMPLETED','input_sha256':v.digest(raw),'source_molprobity_status':row['molprobity_status'],'counts':counts,'cbeta_count_matches_recorded':counts['cbeta']==expected,'outliers':items,'scope':'Native standalone CCTBX residue validators; does not upgrade historical PARTIAL full MolProbity status'})
        if file.read_bytes()!=raw:raise ValueError('Outlier localization modified original input')
    result={'status':'COMPLETED','created_at':v.now(),'runtime':runtime,'representatives':rows,'full_molprobity_status_preserved':True}
    v.save(v.OUT/'outlier_localization.json',result)
    v.csv_write(v.OUT/'outlier_residues.csv',[{'representative':r['representative'],**x} for r in rows for x in r['outliers']])
    v.verify_sources();v.report();return result

def import_af3(archive):
    if archive is None or not archive.is_file():raise ValueError('An actual AlphaFold Server result ZIP is required')
    raw=archive.read_bytes();folder=v.OUT/'af3/imports'/v.digest(raw)[:16]
    if folder.exists():return v.load(folder/'import.json')
    from amp_validation_af3 import analyze_model,score
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members=v.safe_zip_members(z);names={i.filename for i in members}
        cif_names=[i.filename for i in members if re.search(r'_model_?\d+\.cif$',i.filename)]
        if not cif_names:raise ValueError('No numbered AlphaFold Server model mmCIF files')
        requests=[i.filename for i in members if i.filename.endswith('job_request.json')]
        if len(requests)!=1:raise ValueError('Exactly one saved AF3 request is required per result ZIP')
        request=json.loads(z.read(requests[0]));request=request[0] if isinstance(request,list) and len(request)==1 else request
        wanted=v.input_data();seqs=[x.get('proteinChain',{}).get('sequence') for x in request.get('sequences',[])]
        if seqs!=[wanted['receptor']['sequence'],v.LIGAND]:raise ValueError('AF3 request sequences/order do not match registered full-length pair')
        if any(x.get('proteinChain',{}).get('count',1)!=1 for x in request['sequences']):raise ValueError('Wrong AF3 stoichiometry')
        if any(x['proteinChain'].get('templates') or x['proteinChain'].get('useStructureTemplate') is not False for x in request['sequences']):raise ValueError('Independent route requires disabled structure templates')
        seeds=request.get('modelSeeds') or []
        if len(seeds)!=1 or not str(seeds[0]).isdigit() or not 0<=int(seeds[0])<=2**32-1:raise ValueError('Invalid actual single AF3 seed')
        previous=[v.load(p) for p in (v.OUT/'af3/imports').glob('*/import.json')]
        if str(seeds[0]) not in {str(p['seed']) for p in previous} and len({str(p['seed']) for p in previous})>=v.LIMITS['max_af3_seeds']:raise ValueError('AF3 seed budget exceeded')
        if any(str(p['seed'])==str(seeds[0]) for p in previous):raise ValueError('Seed already imported with a different archive; review duplication explicitly')
        models=[]
        from ampdock.structures.cif import category
        for name in sorted(cif_names):
            modelraw=z.read(name);data,atoms=cif_records(modelraw)
            entities=category(data,'_entity_poly');sequences={e['entity_id']:re.sub(r'\s+','',e['pdbx_seq_one_letter_code_can']) for e in entities}
            chains={a['chain']:sequences.get(a['entity']) for a in atoms if a['name']=='CA'}
            rchains=[c for c,s in chains.items() if s==wanted['receptor']['sequence']];lchains=[c for c,s in chains.items() if s==v.LIGAND]
            if len(rchains)!=1 or len(lchains)!=1 or len(chains)!=2:raise ValueError('AF3 model chain identities are ambiguous')
            key=re.sub(r'_model_?(\d+)\.cif$',r'_summary_confidences_\1.json',name)
            conf=json.loads(z.read(key)) if key in names else {}
            candidates=[re.sub(r'_model_?(\d+)\.cif$',r'_full_data_\1.json',name),re.sub(r'_model_?(\d+)\.cif$',r'_confidences_\1.json',name)]
            fullkey=next((k for k in candidates if k in names),None);full=json.loads(z.read(fullkey)) if fullkey else {}
            analysis=analyze_model(modelraw,conf,full,rchains[0],lchains[0])
            models.append({'file':name,'sha256':v.digest(modelraw),'receptor_chain':rchains[0],'candidate_chain':lchains[0],'summary_file':key if key in names else None,'full_confidence_file':fullkey,'iptm':score(conf.get('iptm'))['value'],'confidence_summary':conf,'analysis':analysis,'status':analysis['status']})
        folder.mkdir(parents=True)
        (folder/'original_result.zip').write_bytes(raw)
        for i in members:
            if i.is_dir():continue
            dest=folder/'raw'/i.filename;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(i.filename))
    report={'status':'IMPORTED','analysis_status':'ANALYZED' if all(m['status']=='ANALYZED' for m in models) else 'ANALYZED_PARTIAL_CONFIDENCE','archive_sha256':v.digest(raw),'seed':str(seeds[0]),'request':request,'models':models,'meaning':'Actual archive and supplementary analysis; complete stereochemistry, binding and activity remain unverified'}
    v.save(folder/'import.json',report)
    records=[v.load(p) for p in (v.OUT/'af3/imports').glob('*/import.json')]
    v.save(v.OUT/'af3/submission_status.json',{'status':'RESULTS_PARTIALLY_IMPORTED','last_import':str(folder.relative_to(v.OUT)),'imported_seeds':sorted({r['seed'] for r in records}),'models_imported':sum(len(r['models']) for r in records),'initial_jobs':5,'maximum_jobs':20})
    from amp_validation_af3 import compare_all
    compare_all();v.report();return v.load(folder/'import.json')

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['fetch-reference','map-reference','localize']);args=p.parse_args()
    result=fetch_reference() if args.stage=='fetch-reference' else reference_mapping() if args.stage=='map-reference' else localize_outliers()
    print(json.dumps({'stage':args.stage,'status':result.get('status','DOWNLOADED') if isinstance(result,dict) else 'DOWNLOADED'},ensure_ascii=False))
if __name__=='__main__':main()
