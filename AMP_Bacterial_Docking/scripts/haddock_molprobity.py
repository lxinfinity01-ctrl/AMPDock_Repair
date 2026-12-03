"""HADDOCK heavy-atom outputs: Reduce hydrogen generation and standard MolProbity."""
import os,sys,json,shutil,time,traceback,argparse,subprocess
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
import amp_pose_optimization as opt
from amp_molprobity import configure_runtime
def prepare_hydrogens(file,output):
 """Explicit Reduce BUILD avoids the installed trim-only exit-code defect."""
 binary=Path(sys.prefix)/'bin/reduce';command=[str(binary),'-quiet','-BUILD','-NOFLIP',str(file)]
 result=subprocess.run(command,capture_output=True,timeout=90)
 output.with_name('reduce_build.stderr.txt').write_bytes(result.stderr)
 output.with_name('reduce_build.command.json').write_text(json.dumps({'argv':command,'returncode':result.returncode}))
 # In pinned Reduce 4.15, code 1 is ABANDONED_RC (incomplete clique optimization).
 # Retain valid coordinates and metrics only as PARTIAL; never count this as full completion.
 if result.returncode not in (0,1):raise RuntimeError('Reduce BUILD failed with code '+str(result.returncode))
 def heavy(raw):
  rows={}
  for line in raw.decode('ascii').splitlines():
   if not line.startswith('ATOM  '):continue
   element=line[76:78].strip() if len(line)>=78 else ''
   if element in ('H','D') or line[12:16].strip().lstrip('0123456789').startswith(('H','D')):continue
   key=(line[21:22],line[22:27],line[17:20],line[12:16].strip())
   if key in rows:raise ValueError('Duplicate heavy atom in hydrogen preparation')
   rows[key]=tuple(float(line[k:k+8]) for k in (30,38,46))
  return rows
 if not heavy(result.stdout) or heavy(file.read_bytes())!=heavy(result.stdout):raise ValueError('Reduce altered heavy-atom identities or coordinates')
 if not any(l.startswith('ATOM  ') and l[76:78].strip() in ('H','D') for l in result.stdout.decode('ascii').splitlines()):raise ValueError('Reduce did not generate hydrogens')
 prepared=output.with_name('with_hydrogens.pdb');prepared.write_bytes(result.stdout);return prepared,{'returncode':result.returncode,'status':'COMPLETED' if result.returncode==0 else 'PARTIAL','reason':'Reduce optimization abandoned one or more cliques' if result.returncode==1 else None}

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
  prepared,hydrogen_preparation=prepare_hydrogens(file,output)
  result['hydrogen_preparation']=hydrogen_preparation
  import iotbx.pdb,mmtbx.model
  from mmtbx.validation.molprobity import molprobity,molprobity_flags
  log_path=output.with_suffix('.txt')
  with log_path.open('w') as log:
   model=mmtbx.model.manager(model_input=iotbx.pdb.input(file_name=str(prepared)),log=log)
   params=model.get_default_pdb_interpretation_params();params.pdb_interpretation.clash_guard.nonbonded_distance_threshold=None
   params.pdb_interpretation.use_neutron_distances=False
   model.process(make_restraints=True,pdb_interpretation_params=params)
   model.setup_scattering_dictionaries(scattering_table='wk1995',log=log)
   validation=molprobity(model=model,keep_hydrogens=True,nuclear=False,flags=molprobity_flags(),file_name=str(file),outliers_only=True)
   validation.show(out=log)
   values={'clashscore':validation.clashscore(),'ramachandran_outliers_percent':validation.rama_outliers(),'ramachandran_favored_percent':validation.rama_favored(),'rotamer_outliers_percent':validation.rota_outliers(),'molprobity_score':validation.molprobity_score(),'rms_bonds_angstrom':validation.rms_bonds(),'rms_angles_degrees':validation.rms_angles(),'cbeta_outliers':validation.cbeta_outliers()}
   if any(v is None or not __import__('math').isfinite(float(v)) for v in values.values()):raise ValueError('MolProbity omitted a required metric')
   result.update(status='COMPLETED' if hydrogen_preparation['status']=='COMPLETED' else 'PARTIAL',metrics={k:float(v) for k,v in values.items()},report_file=str(log_path),hydrogen_policy='Reduce BUILD NOFLIP generated hydrogens; all heavy-atom identities and coordinates checked unchanged; MolProbity retains hydrogens with standard electron X-H distances',scope='Model stereochemistry only; no diffraction/map evidence or docking accuracy validation')
   if hydrogen_preparation['status']!='COMPLETED':result.update(full_validation_status='PARTIAL',reason=hydrogen_preparation['reason'])
 except (Exception,SystemExit) as exc:
  result.update(status='FAILED',reason=str(exc),traceback=traceback.format_exc());print(result['traceback'][:3000],flush=True)
  if model is not None and model.processed():
   try:
    native=model.geometry_statistics(use_hydrogens=True,fast_clash=False,condensed_probe=False);stats=native.result()
    values={'clashscore':stats.clash.score,'ramachandran_outliers_percent':stats.ramachandran.outliers,'ramachandran_favored_percent':stats.ramachandran.favored,'rotamer_outliers_percent':stats.rotamer.outliers,'molprobity_score':stats.molprobity_score,'rms_bonds_angstrom':stats.bond.mean,'rms_angles_degrees':stats.angle.mean,'cbeta_outliers':stats.c_beta.cbetadev.get_outlier_count()}
    if any(v is None or not __import__('math').isfinite(float(v)) for v in values.values()):raise ValueError('Core MolProbity metric missing')
    with output.with_name(output.stem+'_core.txt').open('w') as core_log:native.show(log=core_log)
    result.update(status='PARTIAL',metrics={k:float(v) for k,v in values.items()},full_validation_status='FAILED',scope='Native MolProbity core geometry metrics available; complete validation including N/Q/H flips did not finish. Original full failure retained.',hydrogen_policy='Reduce-built hydrogens; standard electron X-H convention; no experimental diffraction data')
   except Exception as core_exc:result['core_metric_failure']=str(core_exc)
 os.chdir(previous_cwd)
 result['elapsed_seconds']=round(time.monotonic()-started,3);result['input_unchanged']=input_sha==opt.sha(file.read_bytes())
 if not result['input_unchanged']:raise ValueError('Validation modified source coordinates')
 opt.save(output,result);return result

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--file',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=assess(a.file,a.output);sys.exit(0 if r['status'] in ('COMPLETED','PARTIAL') else 1)
