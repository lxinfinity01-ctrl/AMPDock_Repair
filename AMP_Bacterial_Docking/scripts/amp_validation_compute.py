"""Bounded, resumable local robustness experiment, isolated from the production API."""
from __future__ import annotations
import argparse,json,math,os,shutil,signal,subprocess,sys,time,traceback,zipfile
from pathlib import Path
import amp_validation as v
import amp_pose_optimization as legacy
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
QC='/home/ampdock/.venvs/amp-qc_20261029/bin/python'
GROUPS=[(730221,910221),(834950,1014950),(939679,1119679)]
REVIEW_VERSION='review_20261030_oxt_v1'

def review_path(source):
    return source/'reviews'/REVIEW_VERSION

def export_inputs(rec_raw,lig_raw,setup):
    from ampdock.analysis.quality import atoms,signature
    if setup.get('noxt') is not True or setup.get('noh') is not True:
        raise ValueError('Review requires the recorded noxt/noh preparation rules')
    keep=lambda raw:[a for a in atoms(raw) if a['name']!='OXT' and a['element'] not in ('H','D')]
    rec,lig=keep(rec_raw),keep(lig_raw)
    if not rec or not lig:raise ValueError('Empty prepared partner')
    return rec,lig,signature(rec+lig)

def prepare_review(source):
    work=review_path(source);work.mkdir(parents=True,exist_ok=True)
    for name in ('receptor.pdb','ligand.pdb'):
        raw=(source/name).read_bytes();dest=work/name
        if dest.exists() and dest.read_bytes()!=raw:raise ValueError('Staged review input changed')
        if not dest.exists():dest.write_bytes(raw)
    record={'version':REVIEW_VERSION,'source_run':source.name,'source_files':{name:v.digest((source/name).read_bytes()) for name in ('receptor.pdb','ligand.pdb','setup.json','scores.json','run_report.json')},'scope':'New review of existing final poses; original reconstruction and failure preserved'}
    marker=work/'source_run.json'
    if marker.exists() and v.load(marker)!=record:raise ValueError('Review source fingerprint changed')
    if not marker.exists():v.save(marker,record)
    return work


def status(stage,**kw):
    value={'status':stage,'updated_at':v.now(),**kw};v.save(v.OUT/'compute_status.json',value);v.report();print(json.dumps(value,ensure_ascii=False),flush=True)
def execute(argv,cwd,log,timeout):
    if (v.OUT/'cancel.requested').exists():raise InterruptedError('User cancellation requested')
    start=time.monotonic()
    with Path(log).open('wb') as output:
        p=subprocess.Popen([str(x) for x in argv],cwd=cwd,stdout=output,stderr=subprocess.STDOUT,env=dict(os.environ),start_new_session=True)
        try:
            while p.poll() is None:
                if (v.OUT/'cancel.requested').exists():raise InterruptedError('User cancellation requested')
                if time.monotonic()-start>timeout:raise TimeoutError('Bounded command exceeded '+str(timeout)+' seconds')
                time.sleep(.5)
            if p.returncode:raise RuntimeError('Command exited '+str(p.returncode)+'; see '+str(log))
        finally:
            if p.poll() is None:
                os.killpg(p.pid,signal.SIGTERM)
                try:p.wait(timeout=5)
                except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait(timeout=5)
    return time.monotonic()-start

def select_centers(work,count=8):
    centers=[]
    for line in (work/'init/swarm_centers.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):centers.append(tuple(float(line[i:i+8]) for i in (30,38,46)))
    if len(centers)<count:raise ValueError('Too few generated surface centers')
    selected=[0]
    while len(selected)<count:
        remaining=[i for i in range(len(centers)) if i not in selected]
        selected.append(max(remaining,key=lambda i:min(sum((centers[i][k]-centers[j][k])**2 for k in range(3)) for j in selected)))
    return selected

def run_docking(group,steps,paired=None,cores=4):
    from ampdock.docking.sampling import sampling_provenance
    work=v.OUT/'runs'/('group'+str(group)+'_step'+str(steps))
    if (work/'run_report.json').exists() and v.load(work/'run_report.json').get('status')=='COMPLETED':
        report=v.load(work/'run_report.json');data=v.input_data()
        if report.get('input_sha256')!={k:v.digest(x['raw']) for k,x in data.items()} or report.get('group')!=group or report.get('steps')!=steps:raise ValueError('Existing run identity/configuration changed')
        for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:
            if v.digest((work/name).read_bytes())!=report['input_sha256'][role]:raise ValueError('Existing run input changed')
        return work
    if work.exists():raise ValueError('Incomplete run preserved; inspect before an explicit retry: '+str(work))
    work.mkdir(parents=True);data=v.input_data();points,gso=GROUPS[group-1]
    for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]: (work/name).write_bytes(data[role]['raw'])
    commands=[];start=time.monotonic();binpath=Path(sys.executable).parent
    def native(stage,args,cwd=work,timeout=360):
        argv=[binpath/args[0],*args[1:]];commands.append({'stage':stage,'argv':[str(x) for x in argv],'cwd':str(cwd)});v.save(work/'native_commands.json',commands)
        status(stage,group=group,steps=steps,cores=cores,run=str(work.relative_to(v.OUT)))
        return execute(argv,cwd,work/(stage+'.log'),timeout)
    if paired:
        names=['setup.json','lightdock_receptor.pdb','lightdock_ligand.pdb','lightdock_receptor_mask.npy','lightdock_ligand_mask.npy','lightdock_rec.nm.npy','lightdock_lig.nm.npy']
        for name in names:
            if (paired/name).exists():shutil.copy2(paired/name,work/name)
        shutil.copytree(paired/'init',work/'init')
        selected=v.load(paired/'sampling_regions.json')['swarm_indices']
        for s in selected:(work/('swarm_'+str(s))).mkdir()
    else:
        native('SETUP',['lightdock3_setup.py','receptor.pdb','ligand.pdb','--noxt','--noh','--now','-anm','-ar','10','-al','10','--anm_rec_rmsd','0.5','--anm_lig_rmsd','0.5','-g','200','--seed_points',str(points),'--seed_anm','324324'])
        selected=select_centers(work)
    setup=v.load(work/'setup.json')
    if not setup.get('use_anm'):raise ValueError('ANM was not enabled')
    proof=sampling_provenance(work,selected,'REGION_EXPLORATION')
    if paired:
        oldproof=v.load(paired/'sampling_provenance.json')
        if proof['fixed_start_sha256']!=oldproof['fixed_start_sha256']:raise ValueError('100/200-step initial conditions differ')
    v.save(work/'sampling_provenance.json',proof);v.save(work/'sampling_regions.json',{'swarm_indices':selected,'starting_points_seed':points,'gso_seed':gso,'selection':'Farthest point, initial center 0','scope':'Eight locally selected regions; not global surface coverage'})
    native('SIMULATION',['lightdock3.py','setup.json',str(steps),'-s','fastdfire','-c',str(cores),'-sg',str(gso),'-l',*map(str,selected)],timeout=max(1800,steps*len(selected)*8))
    rows=[]
    for s in selected:
        lines=[line for line in (work/('swarm_'+str(s))/('gso_'+str(steps)+'.out')).read_text().splitlines() if line.startswith('(')]
        if len(lines)!=200:raise ValueError('Not exactly 200 final positions in a selected swarm')
        for i,line in enumerate(lines):
            score=float(line.split(')',1)[1].split()[-1])
            if not math.isfinite(score):raise ValueError('Nonfinite native score')
            rows.append({'swarm':s,'native_index':i,'dfire_score':score,'line':line})
    v.save(work/'scores.json',rows)
    v.save(work/'run_report.json',{'status':'COMPLETED','created_at':v.now(),'seconds':time.monotonic()-start,'group':group,'steps':steps,'cores':cores,'starting_points_seed':points,'gso_seed':gso,'scoring_function':'fastdfire','swarm_indices':selected,'score_count':len(rows),'input_sha256':{k:v.digest(x['raw']) for k,x in data.items()},'paired_initial_conditions_verified':bool(paired),'scope':'Execution complete, not scientific acceptance'})
    return work

def screen(source):
    from ampdock.analysis.quality import atoms,signature
    work=prepare_review(source)
    if (work/'screen_summary.json').exists():return v.load(work/'screen_summary.json')
    legacy.OUT=work
    rec,lig,expected=export_inputs((work/'receptor.pdb').read_bytes(),(work/'ligand.pdb').read_bytes(),v.load(source/'setup.json'));nr=len(rec)
    if len(v.residues(rec))!=806 or v.sequence(lig)!=v.LIGAND:raise ValueError('Prepared full-length partner identity changed')
    for name,wanted in [('lightdock_receptor.pdb',rec),('lightdock_ligand.pdb',lig)]:
        actual=atoms((source/name).read_bytes())
        if signature(actual)!=signature(wanted):raise ValueError('Prepared atom signature differs from native setup')
    v.save(work/'preparation.json',{'receptor_heavy_atoms':nr,'candidate_heavy_atoms':len(lig),'exclude_oxt':True,'exclude_hydrogens':True,'full_lengths':[806,148]})
    scored=v.load(source/'scores.json');
    if len(scored)!=1600 or len({(r['swarm'],r['native_index']) for r in scored})!=1600:raise ValueError('Incomplete/duplicate pilot pose ledger')
    ranked=sorted(scored,key=lambda r:(-r['dfire_score'],r['swarm'],r['native_index']));rank={(r['swarm'],r['native_index']):i+1 for i,r in enumerate(ranked)};metrics=[]
    for s in sorted({r['swarm'] for r in scored}):
        rows=[r for r in scored if r['swarm']==s]
        for start in range(0,len(rows),50):
            batch=work/'reconstruction'/('swarm_'+str(s))/('batch_'+str(start).zfill(3))
            if (batch/'metrics.json').exists() and (batch/'coordinates.zip').exists():
                cached=v.load(batch/'metrics.json')
                if len(cached)!=len(rows[start:start+50]):raise ValueError('Incomplete cached batch')
                for row in cached:legacy.evaluate(legacy.load_pose(row),nr,expected)
                metrics.extend(cached);continue
            if batch.exists():
                attempt=1;base=batch
                while batch.exists():batch=base.with_name(base.name+'_retry_'+str(attempt));attempt+=1
            batch.mkdir(parents=True)
            part=rows[start:start+50];selection=batch/'selected.out';selection.write_text('\n'.join(r['line'] for r in part)+'\n')
            argv=[Path(sys.executable).parent/'lgd_generate_conformations.py',source/'receptor.pdb',source/'ligand.pdb',selection,str(len(part)),'--setup',source/'setup.json']
            v.save(batch/'command.json',{'argv':[str(x) for x in argv]})
            status('SCREEN_EXPORT',run=str(work.relative_to(v.OUT)),screened=len(metrics),total=1600)
            execute(argv,batch,batch/'export.log',300)
            archive=batch/'coordinates.zip'
            with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
                for index,row in enumerate(part):
                    file=batch/('lightdock_'+str(index)+'.pdb');raw=file.read_bytes();m,_,_=legacy.evaluate(raw,nr,expected)
                    pose_id='s'+str(s)+'-p'+str(row['native_index'])
                    m.update(run_id=source.name,pose_id=pose_id,swarm=s,native_index=row['native_index'],dfire_score=row['dfire_score'],rank=rank[(s,row['native_index'])],receptor_heavy_atoms=nr,coordinate_sha256=v.digest(raw),coordinate_archive=archive.relative_to(work).as_posix(),archive_member=file.name,previously_screened=False)
                    m['status']=legacy.scientific_status(m);metrics.append(m);z.writestr(file.name,raw)
                    if not file.resolve().is_relative_to(work.resolve()):raise ValueError('Temporary export escaped run folder')
                    file.unlink()
            v.save(batch/'metrics.json',metrics[-len(part):])
    v.save(work/'all_pose_metrics.json',metrics);legacy.select_representatives(metrics)
    summary={'screened':len(metrics),'severe':sum(r['severe_pairs']>0 for r in metrics),'no_contact':sum(r['heavy_atom_contacts']==0 for r in metrics),'zero_vdw_with_contact':sum(r['heavy_atom_contacts']>0 and r['vdw_overlap_pairs']==0 for r in metrics),'representatives':len(v.load(work/'representatives.json'))}
    v.save(work/'screen_summary.json',summary);return summary

def qualify_one(work,row):
    folder=work/'representatives'/row['representative_id']
    if not (folder/'refinement.json').exists():
        try:execute([QC,'-B',v.ROOT/'scripts/amp_refine_pose.py','--worker',folder],work,folder/'refine_worker.log',600)
        except Exception as e:
            v.save(folder/'refinement_failure.json',{'status':'FAILED','reason':str(e)});return {'representative':row['representative_id'],'status':'FAILED','gate_eligible':False}
    refined=v.load(folder/'refinement.json');mp={}
    for stage,file in [('before','before_prepared.pdb'),('after','after_refined.pdb')]:
        out=folder/('molprobity_'+stage+'.json')
        if not out.exists():
            try:execute([QC,'-B',v.ROOT/'scripts/amp_molprobity.py','--file',folder/file,'--output',out],work,folder/('molprobity_'+stage+'_worker.log'),240)
            except Exception as e:
                if not out.exists():v.save(out,{'status':'FAILED','reason':str(e),'metrics':{}})
        mp[stage]=v.load(out)
    after=refined.get('after',{});m=mp['after'].get('metrics',{})
    eligible=after.get('status')=='几何初筛候选' and mp['after']['status']=='COMPLETED' and m.get('cbeta_outliers')==0 and m.get('ramachandran_outliers_percent')==0 and m.get('rotamer_outliers_percent',float('inf'))<=1.5
    return {'representative':row['representative_id'],'source_pose':row['pose_id'],'status':'COMPLETED_BOUNDED','gate_eligible':eligible,'geometry_status':after.get('status'),'molprobity_before':mp['before'],'molprobity_after':mp['after'],'refinement':refined,'note':'Gate is a conservative project continuation rule, not proof of correct docking'}

def qualify(work,cores=4):
    from concurrent.futures import ThreadPoolExecutor,as_completed
    selected=v.load(work/'representatives.json');results=[]
    # Each OpenMM worker uses 2 threads; never exceed the four-core project budget.
    workers=max(1,min(2,cores//2))
    status('REPRESENTATIVE_QC',run=str(work.relative_to(v.OUT)),total=len(selected),workers=workers)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(qualify_one,work,row):row for row in selected}
        for future in as_completed(futures):
            results.append(future.result())
            status('REPRESENTATIVE_QC',run=str(work.relative_to(v.OUT)),completed=len(results),total=len(selected),workers=workers)
    order={row['representative_id']:i for i,row in enumerate(selected)}
    results.sort(key=lambda r:order[r['representative']])
    v.save(work/'representative_validation.json',results)
    result={'status':'PASS_FOR_BOUNDED_CONTINUATION' if any(r['gate_eligible'] for r in results) else 'STOP_EXPANSION','eligible_representatives':[r['representative'] for r in results if r['gate_eligible']],'total_representatives':len(results),'scope':'Geometry/quality only; no docking correctness, biological binding, or activity claim'}
    v.save(work/'continuation_gate.json',result);return result

def compare_completed():
    import numpy as np
    runs=[review_path(p) for p in sorted((v.OUT/'runs').glob('group*_step*'))];allrows=[]
    for work in runs:
        if not (work/'representative_validation.json').exists():continue
        for r in v.load(work/'representative_validation.json'):
            if not r.get('gate_eligible'):continue
            raw=(work/'representatives'/r['representative']/'after_refined.pdb').read_bytes();ats=v.pdb_atoms(raw,exclude_oxt=True);rec=[a for a in ats if a['chain']=='A'];lig=[a for a in ats if a['chain']=='B'];contacts=v.interface(rec,lig)
            allrows.append({'run':work.parents[1].name,'representative':r['representative'],'coords':(np.array([a['xyz'] for a in rec if a['name']=='CA']),np.array([a['xyz'] for a in lig if a['name']=='CA'])),'pairs':{(p['receptor_residue'],p['candidate_residue']) for p in contacts['contact_pairs_pdb']}})
    jacc=lambda a,b:len(a&b)/len(a|b) if a|b else None
    comparisons=[]
    for i,a in enumerate(allrows):
        for b in allrows[i+1:]:
            if a['run']==b['run']:continue
            comparisons.append({'run_a':a['run'],'representative_a':a['representative'],'run_b':b['run'],'representative_b':b['representative'],'receptor_fit_candidate_ca_rmsd_angstrom':legacy.aligned_ligand_rmsd(a['coords'],b['coords']),'contact_pair_jaccard':jacc(a['pairs'],b['pairs']),'candidate_contact_jaccard':jacc({p[1] for p in a['pairs']},{p[1] for p in b['pairs']}),'gyrb_contact_jaccard':jacc({p[0] for p in a['pairs']},{p[0] for p in b['pairs']})})
    v.csv_write(v.OUT/'robustness_pair_comparison.csv',comparisons,['run_a','representative_a','run_b','representative_b','receptor_fit_candidate_ca_rmsd_angstrom','contact_pair_jaccard','candidate_contact_jaccard','gyrb_contact_jaccard'])
    sensitivity=[{'rmsd_threshold_angstrom':t,'cross_run_pairs_within_threshold':sum(x['receptor_fit_candidate_ca_rmsd_angstrom']<=t for x in comparisons),'compared_pairs':len(comparisons),'meaning':'Counts are not independent samples or binding probability'} for t in [2.,4.,6.]]
    # Explicit triple-wise check, never infer a common pose from leader-only greedy clusters.
    triples=[];bykey={(a['run'],a['representative']):a for a in allrows}
    for step in (100,200):
        sets=[[a for a in allrows if a['run']=='group'+str(g)+'_step'+str(step)] for g in (1,2,3)]
        counts={t:0 for t in (2.,4.,6.)}
        for a in sets[0]:
            for b in sets[1]:
                for c in sets[2]:
                    ds=[legacy.aligned_ligand_rmsd(x['coords'],y['coords']) for x,y in [(a,b),(a,c),(b,c)]]
                    for t in counts:counts[t]+=max(ds)<=t
        triples.append({'steps':step,'three_group_common_pose_triples_by_rmsd':counts,'meaning':'All three pairwise comparisons evaluated; no statistical success rate'})
    v.save(v.OUT/'robustness_summary.json',{'eligible_representatives':len(allrows),'sensitivity':sensitivity,'three_group_comparison':triples,'scope':'Restrained refined geometry and search robustness, not experimentally verified interface'})

def run(pilot_only=False,cores=4):
    if sys.platform!='linux':raise ValueError('Use the registered existing WSL LightDock Python')
    audit=v.load(v.OUT/'audit.json');qc=v.load(v.OUT/'outlier_localization.json');mapping=v.load(v.OUT/'reference_mapping.json')
    if len(audit['representatives'])!=8 or qc['status']!='COMPLETED' or not mapping['status'].startswith('ASSESSED'):raise ValueError('Input audit/outlier localization/reference range gate not complete')
    v.verify_sources();first=run_docking(1,100,cores=cores);screen(first);gate=qualify(review_path(first),cores)
    if gate['status']=='STOP_EXPANSION':
        status('STOPPED_AT_PILOT',reason='8区域100步小试未得到满足保守几何/完整质控继续条件的代表；未扩展其余5次。',completed_runs=1,pilot_gate=gate);v.verify_sources();return
    if pilot_only:status('PILOT_COMPLETED',pilot_gate=gate,completed_runs=1);v.verify_sources();return
    completed=1
    for group in (1,2,3):
        step100=first if group==1 else run_docking(group,100,cores=cores)
        if group!=1:screen(step100);qualify(review_path(step100),cores);completed+=1
        step200=run_docking(group,200,paired=step100,cores=cores);screen(step200);qualify(review_path(step200),cores);completed+=1
    compare_completed();v.verify_sources();status('BOUNDED_ROBUSTNESS_COMPLETED',completed_runs=completed,total_final_poses=9600,reason='Bounded computation complete; independent AF3 and experimental support still evaluated separately.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pilot-only',action='store_true');p.add_argument('--cores',type=int,default=4);args=p.parse_args()
    if not 1<=args.cores<=4:raise ValueError('CPU process budget is 1–4')
    try:run(args.pilot_only,args.cores)
    except BaseException as exc:
        status('CANCELLED' if isinstance(exc,(InterruptedError,KeyboardInterrupt)) else 'FAILED',reason=str(exc));traceback.print_exc();sys.exit(1)
