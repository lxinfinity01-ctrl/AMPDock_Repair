"""Bounded OpenMM minimization, atom mapping, and evidence report for AMP poses."""
from __future__ import annotations
import argparse,io,json,math,os,signal,subprocess,sys,time,traceback
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENMM_CPU_THREADS='2')
import amp_pose_optimization as opt

def staged_source(raw,nr):
 from ampdock.analysis.quality import atoms
 data=atoms(raw);lines=[];mapping=[]
 for i,a in enumerate(data):
  chain='A' if i<nr else 'B';line=a['line'];line=line[:6]+f'{i+1:5d}'+line[11:21]+chain+line[22:]
  if i==nr:lines.append('TER')
  lines.append(line);mapping.append({'role':'receptor' if i<nr else 'candidate','original_chain':a['chain'],'staged_chain':chain,'residue':a['residue'],'resname':a['resname'],'atom':a['name'],'bfactor':a['bfactor']})
 lines.extend(['TER','END'])
 return ('\n'.join(lines)+'\n').encode('ascii'),mapping

def topology_key(atom):
 r=atom.residue
 return (r.chain.id,(str(r.id)+str(r.insertionCode or '')).strip(),atom.name)
def restore_bfactors(file,mapping):
 lookup={(m['staged_chain'],m['residue'],m['atom']):m['bfactor'] for m in mapping};text=[]
 for line in file.read_text().splitlines():
  if line.startswith(('ATOM  ','HETATM')):
   key=(line[21:22],line[22:27].strip(),line[12:16].strip());b=lookup.get(key)
   if b is not None:line=line[:60]+f'{b:6.2f}'+line[66:]
  text.append(line)
 file.write_text('\n'.join(text)+'\n')
def comparable_heavy(file,mapping):
 from ampdock.analysis.quality import atoms
 all_atoms=atoms(file.read_bytes());lookup={(a['chain'],a['residue'],a['name']):a for a in all_atoms};result=[]
 if len(lookup)!=len(all_atoms):raise ValueError('Duplicate atom identity after preparation')
 for m in mapping:
  key=(m['staged_chain'],m['residue'],m['atom'])
  if key not in lookup:raise ValueError('Original heavy atom disappeared: '+str(key))
  a=dict(lookup[key]);a['bfactor']=m['bfactor'];result.append(a)
 return result,all_atoms

def run_worker(folder):
 import numpy as np
 import openmm
 from openmm import unit
 from openmm.app import ForceField,CutoffNonPeriodic,HBonds,PDBFile,Simulation
 from pdbfixer import PDBFixer
 from ampdock.analysis.quality import atoms
 started=time.monotonic();source=json.loads((folder/'source.json').read_text());raw=(folder/'original_lightdock.pdb').read_bytes();nr=source['receptor_heavy_atoms'];staged,mapping=staged_source(raw,nr)
 if opt.sha(raw)!=source['coordinate_sha256']:raise ValueError('Representative coordinate SHA256 mismatch')
 (folder/'staged_input.pdb').write_bytes(staged);opt.save(folder/'atom_mapping.json',mapping)
 print('PREPARING',folder.name,flush=True)
 platform=openmm.Platform.getPlatformByName('CPU')
 fixer=PDBFixer(filename=str(folder/'staged_input.pdb'),platform=platform)
 fixer.findMissingResidues()
 if fixer.missingResidues:raise ValueError('Missing residues require separate modeling; no automatic insertion allowed')
 fixer.findNonstandardResidues()
 if fixer.nonstandardResidues:raise ValueError('Nonstandard residues are not automatically mutated')
 fixer.findMissingAtoms()
 if fixer.missingAtoms:raise ValueError('Unexpected missing original heavy atoms')
 terminal_missing=[{'chain':r.chain.id,'residue':r.id,'atoms':names} for r,names in fixer.missingTerminals.items()]
 if any(any(n!='OXT' for n in names) for names in fixer.missingTerminals.values()):raise ValueError('Unsupported terminal changes')
 before_atom_keys={topology_key(a) for a in fixer.topology.atoms()}
 fixer.addMissingAtoms(seed=20261029);fixer.addMissingHydrogens(7.0)
 chain_lengths=[len(list(c.residues())) for c in fixer.topology.chains()]
 if chain_lengths!=[806,148]:raise ValueError('Sequence lengths/order changed during preparation')
 residues=list(fixer.topology.residues());original_resnames=[]
 for m in mapping:
  key=(m['staged_chain'],m['residue'])
  if not original_resnames or original_resnames[-1][0]!=key:original_resnames.append((key,m['resname']))
 topology_resnames=[((r.chain.id,(str(r.id)+str(r.insertionCode or '')).strip()),r.name) for r in residues]
 if topology_resnames!=original_resnames:raise ValueError('Residue identity or numbering changed')
 if any(a.residue.chain.id!=b.residue.chain.id for a,b in fixer.topology.bonds()):raise ValueError('Unexpected covalent bond between partners')
 pos=fixer.positions
 with (folder/'before_prepared.pdb').open('w') as out:PDBFile.writeFile(fixer.topology,pos,out,keepIds=True)
 restore_bfactors(folder/'before_prepared.pdb',mapping)
 before,full_before=comparable_heavy(folder/'before_prepared.pdb',mapping)
 original=atoms(staged)
 prep_delta=float(np.max(np.abs(np.array([a['xyz'] for a in before])-np.array([a['xyz'] for a in original]))))
 if prep_delta>0.00101:raise ValueError('Preparation moved original heavy atoms unexpectedly')
 forcefield=ForceField(*opt.PARAMETERS['forcefield']);system=forcefield.createSystem(fixer.topology,nonbondedMethod=CutoffNonPeriodic,nonbondedCutoff=2.0*unit.nanometer,constraints=None)
 restraint=openmm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)');restraint.addGlobalParameter('k',1000.0)
 for parameter in ['x0','y0','z0']:restraint.addPerParticleParameter(parameter)
 positions=pos.value_in_unit(unit.nanometer);anchors=0
 for atom in fixer.topology.atoms():
  if atom.name=='CA':restraint.addParticle(atom.index,list(positions[atom.index]));anchors+=1
 if anchors!=954:raise ValueError('Expected 954 C-alpha anchors')
 system.addForce(restraint);integrator=openmm.VerletIntegrator(.001*unit.picoseconds)
 simulation=Simulation(fixer.topology,system,integrator,platform,{'Threads':'2'});simulation.context.setPositions(pos)
 initial=float(simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
 if not math.isfinite(initial):raise ValueError('Nonfinite initial potential energy')
 print('MINIMIZING',folder.name,'initial_potential',initial,flush=True)
 iteration_record={'last_iteration':None,'stopped_for_wall_budget':False}
 class Reporter(openmm.MinimizationReporter):
  def report(self,iteration,x,grad,args):
   iteration_record['last_iteration']=int(iteration)
   if iteration%25==0:
    opt.save(folder/'minimization_progress.json',{'iteration':int(iteration),'elapsed_seconds':round(time.monotonic()-started,2),'gradient_rms':float(np.sqrt(np.mean(np.array(grad)**2)))})
    print('ITERATION',iteration,flush=True)
   if time.monotonic()-started>=opt.PARAMETERS['minimization_wall_budget_seconds']:
    iteration_record['stopped_for_wall_budget']=True;return True
   return False
 simulation.minimizeEnergy(tolerance=10.*unit.kilojoule_per_mole/unit.nanometer,maxIterations=500,reporter=Reporter())
 state=simulation.context.getState(getPositions=True,getEnergy=True,getForces=True);final=float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
 if not math.isfinite(final):raise ValueError('Nonfinite final potential energy')
 with (folder/'after_refined.pdb').open('w') as out:PDBFile.writeFile(fixer.topology,state.getPositions(),out,keepIds=True)
 restore_bfactors(folder/'after_refined.pdb',mapping)
 after,full_after=comparable_heavy(folder/'after_refined.pdb',mapping)
 def metrics(data):
  rec,lig=data[:nr],data[nr:];m=opt.fast_interface(rec,lig);r,l=opt.fast_internal(rec),opt.fast_internal(lig)
  for key in ['backbone_outliers','backbone_bonds_checked','missing_heavy_atoms','ca_chain_breaks','internal_nonlocal_pairs_below_2']:m[key]=r[key]+l[key]
  m['backbone_outlier_examples']={'receptor':r['backbone_outlier_examples'],'candidate':l['backbone_outlier_examples']};m['status']=opt.scientific_status(m);return m
 bm,am=metrics(before),metrics(after)
 before_pairs=set(tuple(x) for x in bm['contact_residue_pairs']);after_pairs=set(tuple(x) for x in am['contact_residue_pairs']);union=before_pairs|after_pairs
 xyz0=np.array([a['xyz'] for a in before]);xyz1=np.array([a['xyz'] for a in after]);ca0=np.array([a['xyz'] for a in before if a['name']=='CA']);ca1=np.array([a['xyz'] for a in after if a['name']=='CA'])
 def ca_role(data,left,right):return np.array([a['xyz'] for a in data[left:right] if a['name']=='CA'])
 ligand_rmsd=opt.aligned_ligand_rmsd((ca_role(before,0,nr),ca_role(before,nr,len(before))),(ca_role(after,0,nr),ca_role(after,nr,len(after))))
 full_before_heavy=[a for a in full_before if a['element'] not in ('H','D')];full_after_heavy=[a for a in full_after if a['element'] not in ('H','D')]
 extra_before=opt.fast_interface([a for a in full_before_heavy if a['chain']=='A'],[a for a in full_before_heavy if a['chain']=='B']);extra_after=opt.fast_interface([a for a in full_after_heavy if a['chain']=='A'],[a for a in full_after_heavy if a['chain']=='B'])
 result={'status':'COMPLETED_BOUNDED','representative_id':folder.name,'source_run':source['run_id'],'source_pose':source['pose_id'],'is_control':source['is_control'],'elapsed_seconds':round(time.monotonic()-started,3),'parameters':opt.PARAMETERS,'preparation':{'sequence_lengths':chain_lengths,'residue_identity_and_numbering_preserved':True,'original_heavy_atoms':len(mapping),'all_prepared_atoms':len(full_before),'added_terminal_atoms':terminal_missing,'max_original_heavy_atom_shift_angstrom':prep_delta,'inter_partner_covalent_bonds':0},'before':bm,'after':am,'including_added_terminal_heavy_atoms':{'before':extra_before,'after':extra_after},'displacement':{'common_heavy_rmsd_unaligned_angstrom':float(np.sqrt(np.mean(np.sum((xyz1-xyz0)**2,axis=1)))),'ca_rmsd_unaligned_angstrom':float(np.sqrt(np.mean(np.sum((ca1-ca0)**2,axis=1)))),'candidate_ca_rmsd_after_receptor_fit_angstrom':ligand_rmsd,'contact_residue_jaccard':len(before_pairs&after_pairs)/len(union) if union else None},'energy_diagnostic':{'initial_total_potential_kj_mol':initial,'final_total_potential_kj_mol':final,'meaning':'Total restrained system potential, NOT binding free energy or a cross-pose affinity ranking','convergence_verified':False,'iteration_limit':500,'iteration_record':iteration_record},'all_atom_validation':{'status':'NOT_ASSESSED','reason':'MolProbity results are recorded separately for before and after structures'},'limitations':['Finite bounded local minimization does not establish the true docking pose','Original pLDDT is carried through by atom mapping; it is not recomputed or improved','No MD, binding free energy or antimicrobial activity was calculated']}
 opt.save(folder/'refinement.json',result);print('REFINED',folder.name,am['vdw_overlap_pairs'],am['backbone_outliers'],flush=True)
 return result

def bounded_process(command,logfile,timeout):
 with Path(logfile).open('w') as log:
  p=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,start_new_session=os.name!='nt',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
  try:return p.wait(timeout=timeout),'COMPLETED'
  except subprocess.TimeoutExpired:
   p.terminate() if os.name=='nt' else os.killpg(p.pid,signal.SIGTERM)
   try:p.wait(timeout=5)
   except subprocess.TimeoutExpired:p.kill() if os.name=='nt' else os.killpg(p.pid,signal.SIGKILL);p.wait()
   return p.returncode,'TIMED_OUT'
def refine_all():
 selected=json.loads((opt.OUT/'representatives.json').read_text());results=[]
 for i,source in enumerate(selected):
  folder=opt.OUT/'representatives'/source['representative_id'];existing=folder/'refinement.json'
  if existing.exists():
   old=json.loads(existing.read_text())
   if old.get('status')=='COMPLETED_BOUNDED':results.append(old);continue
  opt.progress('REFINING',representative=i+1,total=len(selected),pose=source['pose_id'])
  attempt=len(list(folder.glob('worker_*.log')))+1;log=folder/f'worker_{attempt:02d}.log'
  command=[sys.executable,'-B',str(Path(__file__).resolve()),'--worker',str(folder)]
  code,status=bounded_process(command,log,600)
  if code or not existing.exists():
   failure={'status':'TIMED_OUT' if status=='TIMED_OUT' else 'FAILED','representative_id':folder.name,'returncode':code,'log':log.relative_to(opt.OUT).as_posix(),'all_atom_validation':{'status':'NOT_ASSESSED'},'reason':log.read_text(errors='replace')[-3000:]};opt.save(folder/f'failure_{attempt:02d}.json',failure);results.append(failure)
  else:results.append(json.loads(existing.read_text()))
  opt.save(opt.OUT/'refinement_summary.json',results)
 opt.original_sources_unchanged();write_report();opt.progress('REFINEMENT_COMPLETED',completed=sum(r['status']=='COMPLETED_BOUNDED' for r in results),attempted=len(results))

def write_report():
 s=json.loads((opt.OUT/'screen_summary.json').read_text());rows=json.loads((opt.OUT/'all_pose_metrics.json').read_text());selected=json.loads((opt.OUT/'representatives.json').read_text());results=json.loads((opt.OUT/'refinement_summary.json').read_text()) if (opt.OUT/'refinement_summary.json').exists() else []
 table_rows=[]
 for r in results:
  b=r.get('before',{});a=r.get('after',{});folder=opt.OUT/'representatives'/r['representative_id'];mp={}
  for stage in ['before','after']:
   f=folder/f'molprobity_{stage}.json';mp[stage]=json.loads(f.read_text()) if f.exists() else {'status':'NOT_ASSESSED'}
  item={'representative':r['representative_id'],'source_pose':r.get('source_pose'),'status':r['status'],'geometry_status_after':a.get('status'),'vdw_before':b.get('vdw_overlap_pairs'),'vdw_after':a.get('vdw_overlap_pairs'),'severe_before':b.get('severe_pairs'),'severe_after':a.get('severe_pairs'),'backbone_outliers_before':b.get('backbone_outliers'),'backbone_outliers_after':a.get('backbone_outliers'),'residue_contacts_before':b.get('residue_contact_pairs'),'residue_contacts_after':a.get('residue_contact_pairs'),'low_conf_interface_after':a.get('low_conf_interface_residues'),'heavy_rmsd_angstrom':r.get('displacement',{}).get('common_heavy_rmsd_unaligned_angstrom'),'contact_jaccard':r.get('displacement',{}).get('contact_residue_jaccard'),'molprobity_before_status':mp['before']['status'],'molprobity_after_status':mp['after']['status']}
  for stage in ['before','after']:
   for metric in ['clashscore','ramachandran_outliers_percent','ramachandran_favored_percent','rotamer_outliers_percent','molprobity_score','rms_bonds_angstrom','rms_angles_degrees','cbeta_outliers']:item[metric+'_'+stage]=mp[stage].get('metrics',{}).get(metric)
  table_rows.append(item)
 opt.table(opt.OUT/'refinement_comparison.csv',table_rows)
 zero=[r for r in rows if r['heavy_atom_contacts']>0 and r['vdw_overlap_pairs']==0];lowfree=sum(r['low_conf_interface_residues']==0 for r in zero)
 text=['# AMP对接补充复查与小规模精修','',f'日期：2026-10-29；研究对象：148 aa全长候选 × PAO1 GyrB（806 aa）。','', '## 本轮实际完成范围','',f'- 重建并检查全部 {s["screened"]} 个既有末步构象，新增检查 {s["newly_screened"]} 个。没有提交新对接。',f'- 已有166个导出构象全部核对，最大坐标差 {s["max_verified_coordinate_difference_angstrom"]} Å；原界面计数一致。',f'- {s["severe_overlap"]} 个存在<2 Å严重过近，{s["no_contact"]} 个无≤5 Å接触，{s["no_severe_with_contact"]} 个有接触且无<2 Å过近。',f'- 其中 {len(zero)} 个有接触且无≥0.4 Å范德华重叠；{lowfree} 个同时不涉及pLDDT<50界面残基。这些是此前166个评分筛选集合以外的姿态。',f'- 这{len(zero)}个无跨分子重叠姿态均触发宽范围主链键长诊断；该诊断是补充质控，不是重新改写旧版初筛规则。',f'- 几何优先聚类得到 {s["clusters_among_nonsevere"]} 个簇，从中保留最多7个代表，加s3-p132检查对照，共 {len(selected)} 个。簇数受筛选及阈值影响，不是结合概率。','','## 精修前后对比','', '| 代表 | 姿态 | 重叠前→后 | 严重过近前→后 | 主链诊断异常前→后 | 残基接触前→后 |','|---|---|---:|---:|---:|---:|']
 for r in table_rows:
  text.append(f'|{r["representative"]}|{r["source_pose"]}|{r["vdw_before"]}→{r["vdw_after"]}|{r["severe_before"]}→{r["severe_after"]}|{r["backbone_outliers_before"]}→{r["backbone_outliers_after"]}|{r["residue_contacts_before"]}→{r["residue_contacts_after"]}|')
 if not table_rows:text.append('|尚未完成|—|—|—|—|—|')
 successful=[r for r in results if r.get('status')=='COMPLETED_BOUNDED']
 geometric=[r for r in successful if r['after']['status']=='几何初筛候选']
 complete_after=sum(r['molprobity_after_status']=='COMPLETED' for r in table_rows)
 partial=sum(r[stage]=='PARTIAL' for r in table_rows for stage in ['molprobity_before_status','molprobity_after_status'])
 text[3:3]=['','## 当前结论','',f'已完成{len(successful)}/{len(selected)}个代表的有界精修；其中{len(geometric)}个满足本轮重原子与主链几何初筛。精修后完整MolProbity完成{complete_after}个。几何初筛候选仍须逐项复核MolProbity指标、不同起点重复和生物学位点，不能称为已验证结合。',f'MolProbity前后记录中有{partial}份为PARTIAL：原生核心指标已取得，附加检查未完整完成，具体失败原因保留。']
 text+=['','## MolProbity核心指标与完整性','', '|代表|clashscore 前→后|前状态|后状态|','|---|---:|---|---|']
 for record in table_rows:
  before=record.get('clashscore_before');after=record.get('clashscore_after')
  before='未取得' if before is None else f'{before:.3f}';after='未取得' if after is None else f'{after:.3f}'
  text.append(f'|{record["representative"]}|{before}→{after}|{record["molprobity_before_status"]}|{record["molprobity_after_status"]}|')
 text+=['','MolProbity实际状态和数值见 refinement_comparison.csv 与各代表的 molprobity_before/after.json；缺失和失败保留为空或NOT_ASSESSED，绝不按零分处理。','','## 方法与解释','', '- 原接触阈值5 Å、范德华球重叠0.4 Å、严重过近2 Å保持一致；内部主链及非邻残基距离是新增诊断，不等于完整立体化学合格。','- 精修使用Amber14＋GBn2隐式溶剂、pH 7.0加氢、所有954个Cα位置约束（1000 kJ/mol/nm²），其余键按力场优化，非周期2 nm非键截断，每构象最多500次最小化迭代；小试在约120秒的迭代回调处提前结束，整个作业硬超时10分钟，2线程。没有运行MD。','- 精修报告中的总势能仅用于数值诊断，不能称为结合能或用于亲和力排名。达到迭代上限不等于已证实收敛。','- 精修前后保留相同原始重原子集合用于可比统计；新增OXT的全部重原子界面统计另行保存，避免隐藏末端碰撞。','- 原始预测置信度通过残基/原子映射保留；最小化不会消除低pLDDT或域间位置不确定性。','','## 后续判断','', '- 已设计具体的下一轮采样与继续条件，见[下一轮验证方案](下一轮验证方案.md)，本轮未执行新对接。','- 只有碰撞改善、主链/侧链质控可接受且接触保留的姿态，才值得进入不同起点和更充分采样的后续探索。','- 当前只有三个局部区域的既有结果，未证明全局覆盖、真实界面、稳定结合或GyrB抑制。','- 148 aa输入的数据库注释为uL15，其是否对应实际抗菌活性实体仍待确认。没有重做序列、截短或改写活性声明。','','## 文件','', '- all_pose_screening.csv：全部1800个构象逐项检查。','- refinement_comparison.csv：代表精修与MolProbity前后对比。','- representatives/：原始、加氢前准备、精修后PDB及原子映射。','- source_hashes_before.json / source_verification.json：原始研究文件保护核对。','- reconstruction/：官方导出日志、原始构象行和压缩坐标，支持复核与重现。','', '## 方法来源','', '- https://server.lightdock.org/help','- https://docs.openmm.org/latest/userguide/application/02_running_sims.html','- https://github.com/cctbx/cctbx_project','- https://github.com/openmm/pdbfixer']
 opt.save(opt.OUT/'parameters.json',opt.PARAMETERS)
 (opt.OUT/'结果报告.md').write_text('\n'.join(text)+'\n',encoding='utf-8');opt.save(opt.OUT/'comparison_records.json',table_rows)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--worker',type=Path);args=p.parse_args()
 if args.worker:
  try:run_worker(args.worker)
  except Exception:traceback.print_exc();sys.exit(1)
 else:refine_all()
