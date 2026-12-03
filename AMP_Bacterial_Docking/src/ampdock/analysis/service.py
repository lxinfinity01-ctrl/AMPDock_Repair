"""Append-only analysis of genuine LightDock outputs, including historical runs."""
import csv
import io
import json
import re
import shutil
import statistics
import zipfile
from pathlib import Path
from .quality import atoms, prepared, split_model, ca, input_quality, interface, pose_distance
from .interpretation import interpret_report, interpretation_markdown
from ..docking.ppi import scores
from ..docking.sampling import comparison_design, sampling_provenance, FIXED, scoring_provenance
from ..utils.core import digest, uid, now, write_new, atomic_view

def run_directory(root, ident):
    root=Path(root).resolve()
    if not isinstance(ident,str) or not re.fullmatch(r'ppi_[A-Za-z0-9_]+',ident): raise ValueError('运行编号无效')
    directory=(root/'results/ppi_runs'/ident).resolve()
    if not directory.is_relative_to(root/'results/ppi_runs'): raise ValueError('运行路径异常')
    raw=(directory/'report.json').read_bytes(); report=json.loads(raw)
    return directory,report,raw

def checked_run(root,ident):
    directory,report,raw=run_directory(root,ident)
    if report.get('status')!='COMPLETED' or report.get('engine_version')!='0.9.4' or report.get('engine_id','lightdock_wsl')!='lightdock_wsl': raise ValueError('仅支持已完成的 LightDock 0.9.4 运行')
    for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:
        if digest((directory/name).read_bytes())!=report['input_sha256'][role]: raise ValueError('原始输入校验失败')
    return directory,report,raw

def prepare_analysis(root, ident, top_n=40, threshold=4.0):
    if type(top_n) is not int or not 10<=top_n<=200: raise ValueError('筛选数量应为 10–200')
    if type(threshold) not in (int,float) or not 0.5<=threshold<=15: raise ValueError('聚类阈值应为 0.5–15 Å')
    root=Path(root).resolve(); source,report,report_raw=checked_run(root,ident)
    if (report.get('sampling_design')==FIXED or 'sampling_provenance' in report) and not (source/'sampling_provenance.json').is_file():
        raise ValueError('缺少实际采样起点记录，不能按历史数据跳过校验')
    work=root/'results/ppi_analysis'/uid('analysis'); work.mkdir(parents=True)
    manifest={'analysis_id':work.name,'run_id':ident,'status':'PREPARING','created_at':now(),
      'source_report_sha256':digest(report_raw),'source_files':{},'parameters':{'top_n':top_n,'cluster_rmsd_angstrom':threshold},
      'inputs':report['inputs'],'input_sha256':report['input_sha256'],'steps':report['steps']}
    # Native prepared structures and ANM modes are essential for correct reconstruction.
    for name in ['receptor.pdb','ligand.pdb','lightdock_receptor.pdb','lightdock_ligand.pdb',
                 'lightdock_rec.nm.npy','lightdock_lig.nm.npy','setup.json']:
        file=source/name
        if not file.exists() and name.endswith('.npy'): continue
        raw=file.read_bytes();write_new(work/name,raw);manifest['source_files'][name]=digest(raw)
    write_new(work/'source_report.json',report_raw)
    manifest['source_files']['source_report.json']=digest(report_raw)
    native_commands=[]
    if (source/'native_commands.json').is_file():
        raw=(source/'native_commands.json').read_bytes();native_commands=json.loads(raw)
        write_new(work/'native_commands.json',raw);manifest['source_files']['native_commands.json']=digest(raw)
    manifest['scoring_provenance']=scoring_provenance(report,native_commands)
    provenance=None
    if (source/'sampling_provenance.json').exists():
        raw=(source/'sampling_provenance.json').read_bytes()
        provenance=json.loads(raw)
        actual=sampling_provenance(source,report.get('swarm_indices',[0]),report.get('sampling_design'))
        if provenance!=actual or report.get('sampling_provenance')!=provenance:raise ValueError('实际采样起点记录校验失败')
        write_new(work/'sampling_provenance.json',raw)
        manifest['source_files']['sampling_provenance.json']=digest(raw)
        for name,expected in provenance['source_files'].items():
            file=(source/name).resolve()
            if not file.is_relative_to(source) or digest(file.read_bytes())!=expected:raise ValueError('初始采样文件校验失败')
            if not (work/name).exists():write_new(work/name,file.read_bytes())
            manifest['source_files'][name]=expected
    setup=json.loads((work/'setup.json').read_text())
    if setup.get('use_anm') and not all((work/n).exists() for n in ['lightdock_rec.nm.npy','lightdock_lig.nm.npy']):
        raise ValueError('缺失 ANM 文件，不能可靠补导出')
    ranked=[]; checkpoints=[]
    for swarm in report.get('swarm_indices',[0]):
        file=source/f'swarm_{swarm}'/f"gso_{int(report['steps'])}.out"
        raw=file.read_bytes();parsed=scores(raw.decode())
        if len(parsed)!=setup['glowworms']:raise ValueError('评分数量与配置的 glowworms 不一致')
        for checkpoint in sorted((source/f'swarm_{swarm}').glob('gso_*.out'),key=lambda p:int(p.stem.split('_')[-1])):
            step=int(checkpoint.stem.split('_')[-1])
            if step>report['steps']:continue
            checkpoint_raw=checkpoint.read_bytes()
            values=[r['dfire_score'] for r in scores(checkpoint_raw.decode())]
            checkpoints.append({'swarm':swarm,'step':step,'count':len(values),
              'best':max(values),'median':statistics.median(values)})
            if checkpoint!=file:
                checkpoint_name=f'swarm_{swarm}/{checkpoint.name}'
                write_new(work/checkpoint_name,checkpoint_raw);manifest['source_files'][checkpoint_name]=digest(checkpoint_raw)
        lines=[line for line in raw.decode().splitlines() if line.strip() and not line.lstrip().startswith('#')]
        if any(not line.startswith('(') for line in lines): raise ValueError('评分坐标行格式不被官方导出器支持')
        name=f'swarm_{swarm}/gso_{report["steps"]}.out'
        write_new(work/name,raw);manifest['source_files'][name]=digest(raw)
        for row,line in zip(parsed,lines):
            ranked.append({**row,'swarm':swarm,'pose_id':f's{swarm}-p{row["pose_index"]}','raw_line':line})
    ranked.sort(key=lambda s:(-s['dfire_score'],s['swarm'],s['pose_index']))
    if report.get('score_count')!=len(ranked):raise ValueError('报告中的评分数量与原始输出不一致')
    recorded=json.loads((source/'scores.json').read_text(encoding='utf-8'))
    recorded_map={(r.get('swarm',0),r['pose_index']):r['dfire_score'] for r in recorded}
    if len(recorded_map)!=len(ranked) or any(abs(recorded_map.get((r['swarm'],r['pose_index']),float('inf'))-r['dfire_score'])>1e-7 for r in ranked):
        raise ValueError('记录评分与原始引擎评分不一致')
    for i,row in enumerate(ranked): row['rank']=i+1
    # Score shortlist plus per-swarm coverage; every decision is in scores.csv.
    selected={r['pose_id'] for r in ranked[:top_n]}
    for swarm in report.get('swarm_indices',[0]):
        selected.update(r['pose_id'] for r in [r for r in ranked if r['swarm']==swarm][:min(10,top_n)])
    selection=[]
    for swarm in report.get('swarm_indices',[0]):
        rows=[r for r in ranked if r['swarm']==swarm and r['pose_id'] in selected]
        write_new(work/f'swarm_{swarm}/selected.out','\n'.join(r['raw_line'] for r in rows)+'\n')
        for index,row in enumerate(rows):
            selection.append({k:v for k,v in row.items() if k!='raw_line'}|{'export_index':index,
              'file':f'swarm_{swarm}/lightdock_{index}.pdb'})
    write_new(work/'selection.json',json.dumps(selection,ensure_ascii=False,indent=2))
    stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=['rank','swarm','pose_index','pose_id','dfire_score','selected'])
    writer.writeheader()
    for row in ranked:writer.writerow({k:row[k] for k in writer.fieldnames if k!='selected'}|{'selected':row['pose_id'] in selected})
    write_new(work/'scores.csv',stream.getvalue())
    manifest.update(score_count=len(ranked),selected_count=len(selection),score_sha256=digest([{k:v for k,v in r.items() if k!='raw_line'} for r in ranked]),
      score_checkpoints=checkpoints,
      sampling={'selected_swarms':report.get('swarm_indices',[0]),'generated_swarms':setup.get('swarms'),
        'starting_points_seed':setup.get('starting_points_seed'),'anm_seed':setup.get('anm_seed'),
        'gso_seed':report.get('gso_seed'),'replicate_group':report.get('replicate_group'),
        'sampling_design':report.get('sampling_design','LEGACY_EXPLORATION'),'provenance':provenance,
        'scope':'局部多区域' if len(report.get('swarm_indices',[0]))>1 else '单个局部区域',
        'full_surface_sampled':len(report.get('swarm_indices',[0]))==setup.get('swarms'),
        'all_generated_regions_run':len(report.get('swarm_indices',[0]))==setup.get('swarms'),
        'surface_area_coverage':'NOT_ASSESSED'})
    atomic_view(work/'analysis.json',json.dumps(manifest,ensure_ascii=False,indent=2))
    return work,manifest

def checked_analysis(root, ident):
    root=Path(root).resolve()
    if not isinstance(ident,str) or not re.fullmatch(r'analysis_[A-Za-z0-9_]+',ident):raise ValueError('分析编号无效')
    directory=(root/'results/ppi_analysis'/ident).resolve()
    if not directory.is_relative_to(root/'results/ppi_analysis'):raise ValueError('分析路径异常')
    report=json.loads((directory/'analysis.json').read_text(encoding='utf-8'))
    if report.get('status')!='COMPLETED':raise ValueError('该分析尚未完成')
    for name,sha in report['source_files'].items():
        file=(directory/name).resolve()
        if not file.is_relative_to(directory) or digest(file.read_bytes())!=sha:raise ValueError('分析输入校验失败')
    return directory,report

def analysis_list(root, run_id=None):
    result=[]
    for file in sorted((Path(root)/'results/ppi_analysis').glob('*/analysis.json'),reverse=True):
        try:
            r=json.loads(file.read_text(encoding='utf-8'))
            if run_id is None or r.get('run_id')==run_id:result.append(r)
        except (ValueError,OSError): continue
    return result

def finish_analysis(root, work, cancel=None, progress=None):
    root=Path(root).resolve();work=Path(work).resolve()
    report=json.loads((work/'analysis.json').read_text(encoding='utf-8'))
    selection=json.loads((work/'selection.json').read_text(encoding='utf-8'))
    rec=atoms((work/'lightdock_receptor.pdb').read_bytes());lig=atoms((work/'lightdock_ligand.pdb').read_bytes())
    models=[];coordinates={};reference=None
    for i,row in enumerate(selection):
        if cancel and cancel.is_set():raise InterruptedError('分析已停止')
        raw=(work/row['file']).read_bytes();left,right=split_model(raw,rec,lig)
        geom=interface(left,right); lc,rc=ca(left),ca(right)
        coordinates[row['pose_id']]=(lc,rc)
        model={**row,'sha256':digest(raw),'interface':geom,
          'file':(work/row['file']).relative_to(root).as_posix(),
          'heavy_atoms_and_identity_validated':True,
          'receptor_residues':len(lc),'candidate_residues':len(rc)}
        models.append(model)
        if progress:progress({'message':f'质量评估 {i+1}/{len(selection)}','seconds':0,'stage':'quality_analysis'})
    models.sort(key=lambda m:m['rank'])
    # Greedy score-leader clustering; receptor-aligned ligand Cα RMSD.
    clusters=[]
    for model in models:
        if cancel and cancel.is_set():raise InterruptedError('分析已停止')
        rec_a,lig_a=coordinates[model['pose_id']];best=None;distance=None
        for cluster in clusters:
            rec_b,lig_b=coordinates[cluster['representative']]
            d=pose_distance(rec_a,lig_a,rec_b,lig_b)
            if d<=report['parameters']['cluster_rmsd_angstrom'] and (distance is None or d<distance):
                best=cluster;distance=d
        if best is None:
            best={'cluster_id':len(clusters)+1,'representative':model['pose_id'],'members':[],'best_score':model['dfire_score']}
            clusters.append(best);distance=0
        best['members'].append(model['pose_id']);model.update(cluster_id=best['cluster_id'],rmsd_to_representative=round(distance,3))
    for cluster in clusters:
        members=[m for m in models if m['pose_id'] in cluster['members']]
        # Prefer a geometry-screened member for manual inspection; retain score leader.
        order=lambda m:(m['interface']['severe_pairs_below_2_angstrom']>0,
          m['interface']['heavy_atom_contacts']==0,m['interface']['vdw_overlap_pairs'],-m['dfire_score'])
        cluster.update(size=len(members),inspection_representative=min(members,key=order)['pose_id'],
          sampling_regions=sorted({m['swarm'] for m in members}))
    qc={}
    for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:
        metadata=report['inputs'].get(role,{})
        from .profile import confidence_source
        raw=(work/name).read_bytes()
        source=confidence_source(metadata,raw)
        qc[role]=input_quality(raw,source['interpret_as_plddt'])
        qc[role]['source_confidence']=source
    flags=[]
    if any(q.get('source_confidence',{}).get('interpret_as_plddt') and q.get('plddt_status')!='ASSESSED' for q in qc.values()):flags.append('PREDICTION_CONFIDENCE_NOT_ASSESSED')
    if not report['sampling']['full_surface_sampled']:flags.append('PARTIAL_SURFACE_SAMPLING')
    if any(q['missing_heavy_atoms'] or q['ca_chain_breaks'] for q in qc.values()):flags.append('INPUT_GEOMETRY_REVIEW')
    if any(q['residues_plddt_below_50'] for q in qc.values()):flags.append('LOW_CONFIDENCE_INPUT_REGIONS')
    if not any(m['interface']['severe_pairs_below_2_angstrom']==0 and m['interface']['heavy_atom_contacts']>0 for m in models):
        flags.append('NO_CANDIDATE_WITHOUT_SEVERE_OVERLAP')
    report.update(status='COMPLETED',ended_at=now(),models=models,clusters=clusters,input_quality=qc,flags=flags,
      assessment='EXPLORATORY_REVIEW_REQUIRED',
      methods={'ranking':'LightDock 0.9.4 DFIRE descending, ties by swarm/native ID',
        'selection':'global top N plus top 10 per sampled swarm; no missing-score imputation',
        'clustering':'greedy score-leader; receptor Cα least-squares fit then candidate Cα RMSD',
        'geometry':'cross-molecule heavy-atom VdW overlap ≥0.4 Å; severe distance <2 Å; residue contacts ≤5 Å',
        'cluster_population':'仅筛选集合；簇大小不代表热力学概率'},
      limitations=['未进行结合自由能或抗菌活性预测','重原子几何筛查不替代加氢后的立体化学验证',
        '预测单体、低置信区和天然复合物缺失需要结合研究背景复核','局部采样的最高分不代表全表面最优结合位点'])
    compare_analyses(root,work,report,coordinates,cancel)
    write_outputs(root,work,report)
    return report

def compare_analyses(root,work,report,coordinates,cancel=None):
    comparisons=[];seen_runs={report['run_id']}
    top_ids=[c['inspection_representative'] for c in report['clusters']]
    for old in analysis_list(root):
        if old.get('engine_id','lightdock_wsl')!=report.get('engine_id','lightdock_wsl'):continue
        if old.get('status')!='COMPLETED' or old['analysis_id']==report['analysis_id'] or old.get('input_sha256')!=report['input_sha256']:continue
        if old['run_id'] in seen_runs:continue
        seen_runs.add(old['run_id'])
        other_dir,other=checked_analysis(root,old['analysis_id'])
        same_scores=other.get('score_sha256')==report['score_sha256']
        seed_a=report['sampling'];seed_b=other['sampling']
        independent=(type(seed_a.get('gso_seed')) is int and type(seed_b.get('gso_seed')) is int and
                     seed_a['gso_seed']!=seed_b['gso_seed'])
        design=comparison_design(seed_a,seed_b)
        controlled=(independent and report['steps']==other['steps'] and
          report['parameters']['cluster_rmsd_angstrom']==other['parameters']['cluster_rmsd_angstrom'] and
          design['comparison_design']==FIXED)
        other_coordinates={}
        nr=len(atoms((other_dir/'lightdock_receptor.pdb').read_bytes()))
        def load_other(model):
            if model['pose_id'] not in other_coordinates:
                file=(root/model['file']).resolve()
                if not file.is_relative_to(other_dir) or digest(file.read_bytes())!=model['sha256']:raise ValueError('比较构象校验失败')
                data=atoms(file.read_bytes())
                other_coordinates[model['pose_id']]=(ca(data[:nr]),ca(data[nr:]))
            return other_coordinates[model['pose_id']]
        pairs=[]
        for oc in other.get('clusters',[]):
            om=next(m for m in other['models'] if m['pose_id']==oc['inspection_representative'])
            orc,olc=load_other(om)
            oset={(x['receptor'],x['candidate']) for x in om['interface']['contacts']}
            for ident in top_ids:
                m=next(m for m in report['models'] if m['pose_id']==ident);rc,lc=coordinates[ident]
                aset={(x['receptor'],x['candidate']) for x in m['interface']['contacts']}
                union=aset|oset
                pairs.append({'current':ident,'other':om['pose_id'],'ligand_ca_rmsd':round(pose_distance(rc,lc,orc,olc),3),
                  'contact_jaccard':round(len(aset&oset)/len(union),3) if union else None})
        all_selected=None
        if controlled:
            count=0;matches=[];best=None
            threshold=report['parameters']['cluster_rmsd_angstrom']
            for om in other['models']:
                if cancel and cancel.is_set():raise InterruptedError('分析已停止')
                orc,olc=load_other(om)
                for ident,(rc,lc) in coordinates.items():
                    distance=pose_distance(rc,lc,orc,olc);count+=1
                    match={'current':ident,'other':om['pose_id'],'ligand_ca_rmsd':round(distance,3)}
                    if best is None or distance<best[0]:best=(distance,match)
                    if distance<=threshold:matches.append(match)
            all_selected={'pairs_compared':count,'pairs_within_threshold':len(matches),
              'threshold_angstrom':threshold,'minimum_ligand_ca_rmsd':best[1]['ligand_ca_rmsd'] if best else None,
              'best_match':best[1] if best else None,'matching_pairs':matches,
              'scope':'全部已筛选构象；不包括其余未导出的末步解'}
        comparisons.append({'analysis_id':other['analysis_id'],'run_id':other['run_id'],'identical_scores':same_scores,
          'independent_random_sampling':independent,
          'different_search_seed':independent,
          'independent_initial_starts':False,
          'initial_start_design':'FIXED_ACTUAL_STARTS' if design['same_initial_conditions'] else 'CHANGED_OR_UNVERIFIED_STARTS',
          'comparison_settings':{'same_input_hashes':True,'same_steps':report['steps']==other['steps'],
              'same_top_n':report['parameters']['top_n']==other['parameters']['top_n'],
              'same_rmsd_threshold':report['parameters']['cluster_rmsd_angstrom']==other['parameters']['cluster_rmsd_angstrom'],
              'same_scoring_function':report.get('scoring_provenance',{}).get('function') is not None and
                  report.get('scoring_provenance',{}).get('function')==other.get('scoring_provenance',{}).get('function')},
          **design,'controlled_repeat':controlled,
          'all_selected_comparison':all_selected,
          'same_sampling_region_ids':seed_a['selected_swarms']==seed_b['selected_swarms'],
          'representative_pairs_compared':len(pairs),
          'pairs_within_current_cluster_rmsd':sum(p['ligand_ca_rmsd']<=report['parameters']['cluster_rmsd_angstrom'] for p in pairs),
          'best_matches':sorted(pairs,key=lambda p:p['ligand_ca_rmsd'])[:5]})
        if len(comparisons)>=12:break
    report['consistency']={'comparisons':comparisons,'independent_comparisons':sum(c['independent_random_sampling'] for c in comparisons),
      'controlled_comparisons':sum(c['controlled_repeat'] for c in comparisons),
      'interpretation':'仅实际区域与全部起点指纹相同、步数和阈值相同、GSO 种子不同的运行计为固定起点受控比较。区域探索和历史未知设置只作探索性比较；相近姿态不证明亲和力。固定起点重复不检验不同初始取向的稳健性。'}

def write_outputs(root,work,report):
    report['interpretation']=interpret_report(report)
    text=['# 对接初步质量评估','',f"- 分析：{report['analysis_id']}",f"- 原运行：{report['run_id']}",
      f"- 全部评分：{report['score_count']}；筛选并核查：{len(report['models'])}；聚类：{len(report['clusters'])}",
      f"- 采样区域：{report['sampling']['selected_swarms']} / 共生成 {report['sampling']['generated_swarms']}",
      f"- 设计：{report['sampling'].get('sampling_design','LEGACY_EXPLORATION')}；受控比较数：{report['consistency'].get('controlled_comparisons',0)}",
      '- 结论：探索性结果，需人工复核；不能解释为结合能力或抗菌活性。','',
      '## 输入结构','']
    for role,q in report['input_quality'].items():
        text.append(f"- {role}：{q['residues']} aa；缺重原子残基 {len(q['missing_heavy_atoms'])}；Cα 异常连接 {len(q['ca_chain_breaks'])}；平均 pLDDT {q['mean_plddt']}；低于 50 的残基 {len(q['residues_plddt_below_50'])}")
    text+=['','## 候选构象','', '| 评分名次 | 区域/原生编号 | DFIRE | 簇 | 重原子重叠对 | <2Å 对 | 接触残基对 |','|---|---|---|---|---|---|---|']
    stream=io.StringIO(newline='');writer=csv.writer(stream);writer.writerow(['rank','pose_id','score','cluster','vdw_overlap_pairs','severe_pairs','residue_contacts'])
    contacts=io.StringIO(newline='');cw=csv.writer(contacts);cw.writerow(['pose_id','receptor','candidate','receptor_atom','candidate_atom','distance_angstrom'])
    for m in report['models']:
        g=m['interface'];row=[m['rank'],m['pose_id'],m['dfire_score'],m['cluster_id'],g['vdw_overlap_pairs'],g['severe_pairs_below_2_angstrom'],g['residue_contact_count']]
        writer.writerow(row);text.append('| '+' | '.join(map(str,row))+' |')
        for c in g['contacts']:cw.writerow([m['pose_id'],c['receptor'],c['candidate'],c['receptor_atom'],c['candidate_atom'],c['distance']])
    text+=['','## 方法与限制','']+['- '+v for v in report['methods'].values()]+['- '+v for v in report['limitations']]
    text+=['',f"独立随机采样比较数：{report['consistency']['independent_comparisons']}。",report['consistency']['interpretation'],
      '', '原始运行保持不变。scores.csv 含全部评分及入选标记，contacts.csv 含残基对最近重原子接触；analysis.json 含阈值、输入质量、模型哈希及重复比较。']
    text+=['',interpretation_markdown(report)]
    write_new(work/'report.md','\n'.join(text))
    write_new(work/'models.csv',stream.getvalue());write_new(work/'contacts.csv',contacts.getvalue())
    report['files']=[(work/n).relative_to(root).as_posix() for n in ['report.md','scores.csv','models.csv','contacts.csv','analysis.json','analysis.zip']]
    serialized=json.dumps(report,ensure_ascii=False,indent=2)
    with zipfile.ZipFile(work/'analysis.zip.tmp','w',zipfile.ZIP_DEFLATED) as bundle:
        for file in sorted(work.rglob('*')):
            if file.is_file() and file.name not in {'analysis.json','analysis.zip','analysis.zip.tmp'}:
                bundle.write(file,file.relative_to(work).as_posix())
        bundle.writestr('analysis.json',serialized)
    (work/'analysis.zip.tmp').replace(work/'analysis.zip')
    atomic_view(work/'analysis.json',serialized)

def model_view(root,analysis_id,pose_id,runtime_root=None):
    directory,report=checked_analysis(root,analysis_id)
    model=next((m for m in report['models'] if m['pose_id']==pose_id),None)
    if model is None:raise ValueError('构象不存在')
    file=(Path(root)/model['file']).resolve()
    if not file.is_relative_to(directory) or digest(file.read_bytes())!=model['sha256']:raise ValueError('构象校验失败')
    bases=report.get('prepared_files',{'receptor':'lightdock_receptor.pdb','candidate':'lightdock_ligand.pdb'})
    rec=atoms((directory/bases['receptor']).read_bytes());lig=atoms((directory/bases['candidate']).read_bytes())
    left,right=split_model(file.read_bytes(),rec,lig)
    interpretation=interpret_report(report)
    from .credibility import evidence_summary
    evidence=evidence_summary(root,report,runtime_root)
    return {'evidence_summary':evidence,'pose_evidence':next(p for p in evidence['poses'] if p['pose_id']==pose_id),'analysis_id':analysis_id,'pose_id':pose_id,'run_id':report['run_id'],'model':model,
      'receptor_pdb':'\n'.join(a['line'] for a in left)+'\nEND\n',
      'candidate_pdb':'\n'.join(a['line'] for a in right)+'\nEND\n',
      'input_quality':report['input_quality'],'parameters':report['parameters'],
      'interpretation':interpretation['poses'][pose_id],'interpretation_standard':interpretation['standard'],
      'analysis_summary':interpretation['summary'],'sampling_interpretation':interpretation['sampling'],
      'repeat_interpretation':interpretation['repeat']}
