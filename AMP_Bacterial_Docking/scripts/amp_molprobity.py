"""Actual CCTBX MolProbity assessment with official data and compiled Probe/Reduce."""
import os,sys,json,shutil,time,traceback,argparse
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
import amp_pose_optimization as opt

def configure_runtime():
 import libtbx.load_env,libtbx
 env=Path(sys.prefix).resolve();data=env/'qc-data';src=env/'qc-sources'
 os.environ['PATH']=str(env/'bin')+os.pathsep+os.environ.get('PATH','')
 for dispatcher in ['molprobity.reduce','phenix.reduce']:
  alias=env/'bin'/dispatcher
  if not alias.exists():alias.symlink_to('reduce')
 libtbx.env.add_repository(str(data))
 if (src/'stable/reduce').exists():libtbx.env.add_repository(str(src/'stable'))
 libtbx.env.add_repository(str(src))
 for name in ['probe','reduce']:
  libtbx.env.process_module(None,name,False)
  if name=='reduce':os.environ['REDUCE_HET_DICT']=str(Path(libtbx.env.dist_path(name))/'reduce_wwPDB_het_dict.txt')
  target=Path(libtbx.env.under_build(name+'/exe/'+name)).resolve()
  if not target.is_relative_to(env):raise ValueError('Tool installation escaped isolated environment')
  target.parent.mkdir(parents=True,exist_ok=True)
  binary=env/'bin'/name
  if target.exists() and opt.sha(target.read_bytes())!=opt.sha(binary.read_bytes()):raise ValueError('Existing compiled tool differs')
  if not target.exists():shutil.copy2(binary,target);target.chmod(0o755)
 if libtbx.env.find_in_repositories('chem_data/rotarama_data') is None:raise RuntimeError('Missing official reference distributions')
 return {'python':sys.version,'isolated_prefix':str(env),'reference_data':str(data),'probe_sha256':opt.sha((env/'bin/probe').read_bytes()),'reduce_sha256':opt.sha((env/'bin/reduce').read_bytes())}
def assess(file,output):
 file=file.resolve();output=output.resolve();previous_cwd=Path.cwd()
 started=time.monotonic();input_sha=opt.sha(file.read_bytes())
 if output.exists():
  attempt=len(list(output.parent.glob(output.stem+'_previous_*.json')))+1
  shutil.copyfile(output,output.with_name(output.stem+f'_previous_{attempt:02d}.json'))
 os.chdir(output.parent)
 model=None
 result={'status':'NOT_ASSESSED','input_file':str(file),'input_sha256':input_sha,'metrics':{}}
 try:
  result['runtime']=configure_runtime()
  import iotbx.pdb,mmtbx.model
  from mmtbx.validation.molprobity import molprobity,molprobity_flags
  log_path=output.with_suffix('.txt')
  with log_path.open('w') as log:
   model=mmtbx.model.manager(model_input=iotbx.pdb.input(file_name=str(file)),log=log)
   params=model.get_default_pdb_interpretation_params();params.pdb_interpretation.clash_guard.nonbonded_distance_threshold=None
   params.pdb_interpretation.use_neutron_distances=True
   model.process(make_restraints=True,pdb_interpretation_params=params)
   model.setup_scattering_dictionaries(scattering_table='neutron',log=log)
   validation=molprobity(model=model,keep_hydrogens=True,nuclear=True,flags=molprobity_flags(),file_name=str(file),outliers_only=True)
   validation.show(out=log)
   values={'clashscore':validation.clashscore(),'ramachandran_outliers_percent':validation.rama_outliers(),'ramachandran_favored_percent':validation.rama_favored(),'rotamer_outliers_percent':validation.rota_outliers(),'molprobity_score':validation.molprobity_score(),'rms_bonds_angstrom':validation.rms_bonds(),'rms_angles_degrees':validation.rms_angles(),'cbeta_outliers':validation.cbeta_outliers()}
   if any(v is None or not __import__('math').isfinite(float(v)) for v in values.values()):raise ValueError('MolProbity omitted a required metric')
   result.update(status='COMPLETED',metrics={k:float(v) for k,v in values.items()},report_file=str(log_path),hydrogen_policy='MolProbity keeps the OpenMM prepared/optimized hydrogens and uses nuclear X-H distances and matching radii; neutron scattering mode selects this distance convention only, no experimental diffraction data',scope='Model stereochemistry only; no diffraction/map evidence or docking accuracy validation')
 except (Exception,SystemExit) as exc:
  result.update(status='FAILED',reason=str(exc),traceback=traceback.format_exc());print(result['traceback'][:3000],flush=True)
  if model is not None and model.processed():
   try:
    native=model.geometry_statistics(use_hydrogens=True,fast_clash=False,condensed_probe=False);stats=native.result()
    values={'clashscore':stats.clash.score,'ramachandran_outliers_percent':stats.ramachandran.outliers,'ramachandran_favored_percent':stats.ramachandran.favored,'rotamer_outliers_percent':stats.rotamer.outliers,'molprobity_score':stats.molprobity_score,'rms_bonds_angstrom':stats.bond.mean,'rms_angles_degrees':stats.angle.mean,'cbeta_outliers':stats.c_beta.cbetadev.get_outlier_count()}
    if any(v is None or not __import__('math').isfinite(float(v)) for v in values.values()):raise ValueError('Core MolProbity metric missing')
    with output.with_name(output.stem+'_core.txt').open('w') as core_log:native.show(log=core_log)
    result.update(status='PARTIAL',metrics={k:float(v) for k,v in values.items()},full_validation_status='FAILED',scope='Native MolProbity core geometry metrics available; complete validation including N/Q/H flips did not finish. Original full failure retained.',hydrogen_policy='Original OpenMM hydrogens retained; nuclear X-H distance convention; no experimental diffraction data')
   except Exception as core_exc:result['core_metric_failure']=str(core_exc)
 os.chdir(previous_cwd)
 result['elapsed_seconds']=round(time.monotonic()-started,3);result['input_unchanged']=input_sha==opt.sha(file.read_bytes())
 if not result['input_unchanged']:raise ValueError('Validation modified source coordinates')
 opt.save(output,result);return result

def assess_all(wait_for_refinement=False):
 from amp_refine_pose import bounded_process,write_report
 selected=json.loads((opt.OUT/'representatives.json').read_text());results=[];deadline=time.monotonic()+1800
 for row in selected:
  folder=opt.OUT/'representatives'/row['representative_id']
  while wait_for_refinement and not (folder/'refinement.json').exists() and time.monotonic()<deadline:time.sleep(2)
  for stage,name in [('before','before_prepared.pdb'),('after','after_refined.pdb')]:
   file=folder/name;output=folder/f'molprobity_{stage}.json'
   if not file.exists():continue
   if output.exists():
    previous=json.loads(output.read_text())
    if previous.get('status') in ('COMPLETED','PARTIAL') and previous.get('input_sha256')==opt.sha(file.read_bytes()):results.append(previous);continue
   attempt=len(list(folder.glob(f'molprobity_{stage}_*.log')))+1;log=folder/f'molprobity_{stage}_{attempt:02d}.log'
   message={'stage':'MOLPROBITY','representative':folder.name,'coordinate_stage':stage};opt.save(opt.OUT/'molprobity_progress.json',message);print(json.dumps(message),flush=True)
   code,status=bounded_process([sys.executable,'-B',str(Path(__file__).resolve()),'--file',str(file),'--output',str(output)],log,240)
   if not output.exists() or status=='TIMED_OUT':opt.save(output,{'status':'TIMED_OUT' if status=='TIMED_OUT' else 'FAILED','returncode':code,'metrics':{},'log':str(log)})
   results.append(json.loads(output.read_text()))
 opt.save(opt.OUT/'molprobity_summary.json',results);write_report();opt.original_sources_unchanged()
 message={'stage':'MOLPROBITY_COMPLETED','completed':sum(r['status']=='COMPLETED' for r in results),'attempted':len(results)};opt.save(opt.OUT/'molprobity_progress.json',message);print(json.dumps(message),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--file',type=Path);p.add_argument('--output',type=Path);p.add_argument('--wait-refinement',action='store_true');args=p.parse_args()
 if args.file:
  r=assess(args.file,args.output);sys.exit(0 if r['status'] in ('COMPLETED','PARTIAL') else 1)
 else:assess_all(args.wait_refinement)
