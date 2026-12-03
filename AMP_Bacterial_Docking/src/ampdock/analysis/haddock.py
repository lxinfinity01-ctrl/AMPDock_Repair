"""HADDOCK native scores, geometry and independent method comparison."""
import json,csv,io,shutil,zipfile,subprocess,os,time
from pathlib import Path
from .quality import atoms,split_model,ca,interface,pose_distance,input_quality,supplementary_geometry
from .interpretation import interpret_report,interpretation_markdown
from .profile import confidence_source
from ..docking.engines.haddock_common import ENGINE_ID,SCORE
from ..utils.core import uid,digest,write_new,atomic_view,now
from .service import run_directory,analysis_list,checked_analysis

def analyze(root,run_id,cancel=None,progress=None,runtime_root=None):
    root=Path(root).resolve();source,native,raw=run_directory(root,run_id)
    if native.get('engine_id')!=ENGINE_ID or native.get('status')!='COMPLETED':raise ValueError('需要完整、已验证坐标的HADDOCK运行')
    for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:
        if digest((source/name).read_bytes())!=native['input_sha256'][role]:raise ValueError('原始输入校验失败')
    work=root/'results/ppi_analysis'/uid('analysis');work.mkdir(parents=True)
    files={}
    for name in ['receptor.pdb','ligand.pdb','staged_receptor.pdb','staged_candidate.pdb','residue_mapping.json','workflow.cfg','request.json','native_models.json']:
        content=(source/name).read_bytes();write_new(work/name,content);files[name]=digest(content)
    write_new(work/'source_report.json',raw);files['source_report.json']=digest(raw)
    rec=atoms((work/'staged_receptor.pdb').read_bytes());lig=atoms((work/'staged_candidate.pdb').read_bytes())
    all_native=json.loads((work/'native_models.json').read_text());screened=[];models=[];coords={}
    report={'analysis_id':work.name,'run_id':run_id,'engine_id':ENGINE_ID,'engine':'HADDOCK3','status':'PREPARING','created_at':now(),'source_files':files,'source_report_sha256':digest(raw),'inputs':native['inputs'],'input_sha256':native['input_sha256'],
        'native_score_spec':SCORE,'parameters':{'cluster_rmsd_angstrom':4.0,'top_n':native['parameters']['select']},'prepared_files':{'receptor':'staged_receptor.pdb','candidate':'staged_candidate.pdb'},
        'sampling':{'sampling_design':'HADDOCK_RANDOM_SURFACE_PATCHES','seed':native['seed'],'selected_swarms':[],'generated_swarms':None,'full_surface_sampled':False,'surface_area_coverage':'NOT_ASSESSED','scope':'random solvent-accessible surface patches; finite blind sampling'},
        'score_count':native['model_count'],'selected_count':native['model_count'],'native_counts':native['native_counts'],'flags':[],
        'methods':{'ranking':'HADDOCK native emref score ascending; scores are not comparable to DFIRE','selection':'All energy-minimized models; all rigidbody models separately screened','clustering':'receptor-aligned candidate C-alpha RMSD greedy clustering at 4A; native FCC files retained separately','geometry':'same heavy-atom interface screen as LightDock','complete_stereochemistry':'NOT_ASSESSED until a separate mature QC record completes'},
        'limitations':native['limitations']+['随机区域覆盖与单体构象采样有限','受约束最小化后接触保留不是稳定结合证据'],
        'consistency':{'comparisons':[],'independent_comparisons':0,'controlled_comparisons':0,'interpretation':'不同种子的HADDOCK盲对接另作比较，不计为LightDock固定起点重复。'}}
    atomic_view(work/'analysis.json',json.dumps(report,ensure_ascii=False,indent=2))
    for index,row in enumerate(all_native['models']):
        if cancel and cancel.is_set():raise InterruptedError('分析已停止')
        path=(source/row['file']).resolve()
        if not path.is_relative_to(source) or digest(path.read_bytes())!=row['sha256']:raise ValueError('原生归一化构象校验失败')
        left,right=split_model(path.read_bytes(),rec,lig);g=interface(left,right)
        screened.append({**row,'interface':g,'internal_geometry':supplementary_geometry(left+right)})
        if row['stage']=='emref':
            original=next(m for m in native['models'] if m['native_id']==row['native_id']);dest=work/'models'/path.name;write_new(dest,path.read_bytes())
            m={**original,'file':dest.relative_to(root).as_posix(),'interface':g,'heavy_atoms_and_identity_validated':True,'complete_stereochemistry':{'status':'NOT_ASSESSED'}}
            models.append(m);coords[m['pose_id']]=(ca(left),ca(right))
        if progress:progress({'message':f'HADDOCK全部姿态几何检查 {index+1}/{len(all_native["models"])}','seconds':0,'stage':'quality_analysis'})
    write_new(work/'all_pose_review.json',json.dumps(screened,ensure_ascii=False,indent=2))
    models.sort(key=lambda m:m['rank']);clusters=[]
    for m in models:
        group=next((c for c in clusters if pose_distance(*coords[m['pose_id']],*coords[c['representative']])<=4),None)
        if group is None:group={'cluster_id':len(clusters)+1,'representative':m['pose_id'],'members':[],'best_score':m['native_score'],'sampling_regions':[]};clusters.append(group)
        group['members'].append(m['pose_id']);m['cluster_id']=group['cluster_id'];m['rmsd_to_representative']=round(pose_distance(*coords[m['pose_id']],*coords[group['representative']]),3)
    for c in clusters:
        members=[m for m in models if m['pose_id'] in c['members']]
        c.update(size=len(members),inspection_representative=min(members,key=lambda m:(m['interface']['severe_pairs_below_2_angstrom']>0,m['interface']['heavy_atom_contacts']==0,m['interface']['vdw_overlap_pairs'],m['native_score']))['pose_id'])
    quality={}
    for role,original in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:
        metadata=native['inputs'][role];confidence=confidence_source(metadata,(work/original).read_bytes())
        quality[role]=input_quality((work/('staged_'+role+'.pdb')).read_bytes(),confidence['interpret_as_plddt']);quality[role]['source_confidence']=confidence
    report.update(status='COMPLETED',ended_at=now(),models=models,clusters=clusters,input_quality=quality)
    report['interpretation']=interpret_report(report)
    run_mature_qc(root,work,report,runtime_root,cancel,progress)
    write_new(work/'report.md','# HADDOCK3几何分析\n\n原生评分仅作方法内排序。全部刚体与最小化模型均有几何检查，完整MolProbity另行记录。\n\n'+interpretation_markdown(report))
    stream=io.StringIO(newline='');w=csv.writer(stream);w.writerow(['stage','native_id','native_score','vdw_overlap_pairs','severe_pairs','residue_contact_count'])
    for m in screened:w.writerow([m['stage'],m['native_id'],m['native_score'],m['interface']['vdw_overlap_pairs'],m['interface']['severe_pairs_below_2_angstrom'],m['interface']['residue_contact_count']])
    write_new(work/'scores.csv',stream.getvalue())
    compare(root,report,validate_current=False)
    report['files']=[(work/f).relative_to(root).as_posix() for f in ['analysis.json','report.md','scores.csv','all_pose_review.json','residue_mapping.json','cross_method.json','analysis.zip']]
    atomic_view(work/'analysis.json',json.dumps(report,ensure_ascii=False,indent=2))
    with zipfile.ZipFile(work/'analysis.zip','w',zipfile.ZIP_DEFLATED) as bundle:
        for f in sorted(work.rglob('*')):
            if f.is_file() and f.name!='analysis.zip':bundle.write(f,f.relative_to(work).as_posix())
    native.update(analysis_status='COMPLETED',analysis_id=work.name)
    atomic_view(source/'report.json',json.dumps(native,ensure_ascii=False,indent=2))
    return report

def compare(root,current,validate_current=True):
    """Contact overlap and global pose differences only; local PAE checked by study report."""
    from .quality import residue_key
    root=Path(root);directory=root/'results/ppi_analysis'/current['analysis_id'];pairs=[]
    def load(report):
        folder=root/'results/ppi_analysis'/report['analysis_id']
        if validate_current or report['analysis_id']!=current['analysis_id']:folder,report=checked_analysis(root,report['analysis_id'])
        bases=report.get('prepared_files',{'receptor':'lightdock_receptor.pdb','candidate':'lightdock_ligand.pdb'})
        base=[atoms((folder/bases[r]).read_bytes()) for r in ('receptor','candidate')];indexes=[]
        for data in base:
            keys=list(dict.fromkeys(residue_key(a) for a in data));indexes.append({k:i+1 for i,k in enumerate(keys)})
        out=[]
        for c in report['clusters']:
            m=next(m for m in report['models'] if m['pose_id']==c['inspection_representative']);f=(root/m['file']).resolve()
            if not f.is_relative_to(folder) or digest(f.read_bytes())!=m['sha256']:raise ValueError('比较模型校验失败')
            left,right=split_model(f.read_bytes(),*base)
            contacts={(indexes[0][x['receptor']],indexes[1][x['candidate']]) for x in m['interface']['contacts']}
            out.append((m,ca(left),ca(right),contacts))
        return out
    current_models=load(current)
    for other in analysis_list(root):
        if other.get('status')!='COMPLETED' or other['analysis_id']==current['analysis_id'] or other['run_id']==current['run_id'] or other.get('input_sha256')!=current['input_sha256']:continue
        # Use only newest completed analysis per run.
        if any(x.get('other_run')==other['run_id'] for x in pairs):continue
        for a,ar,al,ap in current_models:
            for b,br,bl,bp in load(other):
                jac=lambda x,y:round(len(x&y)/len(x|y),5) if x|y else None
                pairs.append({'current':a['pose_id'],'other':b['pose_id'],'other_analysis':other['analysis_id'],'other_run':other['run_id'],
                    'current_method':ENGINE_ID,'other_method':other.get('engine_id','lightdock_wsl'),'kind':'CROSS_METHOD' if other.get('engine_id','lightdock_wsl')!=ENGINE_ID else 'CROSS_SEED',
                    'contact_pair_jaccard':jac(ap,bp),'receptor_contact_jaccard':jac({x for x,y in ap},{x for x,y in bp}),'candidate_contact_jaccard':jac({y for x,y in ap},{y for x,y in bp}),
                    'receptor_aligned_candidate_ca_pose_difference_angstrom':round(pose_distance(ar,al,br,bl),3),
                    'local_frame':{'status':'NOT_ASSESSED','reason':'Requires mapped reliable region and PAE; see study-specific comparison'},
                    'meaning':'Global pose difference only, may include receptor domain movement. Not accuracy, affinity or binding validation.'})
    result={'status':'COMPLETED' if pairs else 'NO_COMPARABLE_ANALYSIS','input_sha256':current['input_sha256'],'analysis_id':current['analysis_id'],'pairs':pairs,'scope':'All compared inspection representatives, no inter-method score comparison; native scores are deliberately omitted.'}
    atomic_view(directory/'cross_method.json',json.dumps(result,ensure_ascii=False,indent=2));return result


def run_mature_qc(root,work,report,runtime_root,cancel=None,progress=None):
    """New analyses may attach a summary; mature artifacts remain independent."""
    from .model_qc import run_models
    atomic_view(work/'analysis.json',json.dumps(report,ensure_ascii=False,indent=2))
    value=run_models(root,report['analysis_id'],runtime_root,cancel=cancel,progress=progress)
    report['mature_qc']={k:v for k,v in value.items() if k not in ('models','file_hashes')}
    for row in value['models']:
        model=next(m for m in report['models'] if m['pose_id']==row['pose_id'])
        model['complete_stereochemistry']={'status':row['molprobity']['status'],'metrics':row['molprobity'].get('metrics',{}),'gate_eligible':row['gate_eligible'],'input_sha256':row['sha256']}
    report['methods']['complete_stereochemistry']='Independent Reduce/MolProbity records for <=8 representatives; completion is not metric acceptance or binding validation.'
