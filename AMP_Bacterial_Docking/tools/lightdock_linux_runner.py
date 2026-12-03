"""Linux-side bounded runner using only documented LightDock 0.9.4 commands."""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from ampdock.docking.sampling import sampling_provenance, verify_fixed_reference, simulation_arguments, SCORING_FUNCTION, select_swarms, select_exports

work = Path(sys.argv[1]).resolve()
steps = int(sys.argv[2])
if steps not in {10, 20, 50, 100, 200, 500}: raise ValueError('Unsupported bounded step count')
binpath = Path(sys.executable).parent
cancel = work/'cancel.requested'
environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
commands = []
options_file=work/'sampling.json'
options=json.loads(options_file.read_text()) if options_file.exists() else {'swarm_count':1,'seed':324324,'official':True}
seed=options['seed']

def progress(stage, **extra):
    value = {'stage': stage, 'updated_at_epoch': time.time(), **extra}
    temp = work/'progress.tmp'
    temp.write_text(json.dumps(value)); temp.replace(work/'progress.json')
    print(json.dumps(value), flush=True)

def run(stage, arguments, cwd, timeout):
    if cancel.exists(): raise InterruptedError('User cancellation requested')
    command = [str(binpath/arguments[0]), *arguments[1:]]
    commands.append({'stage': stage, 'argv': command, 'cwd': str(cwd)})
    (work/'native_commands.json').write_text(json.dumps(commands, indent=2))
    progress(stage, command=command)
    start = time.monotonic()
    with (work/(stage+'.log')).open('wb') as log:
        process = subprocess.Popen(command, cwd=cwd, env=environment, stdout=log,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        try:
            while process.poll() is None:
                if cancel.exists(): raise InterruptedError('User cancellation requested')
                if time.monotonic()-start > timeout: raise TimeoutError(stage+' timed out')
                time.sleep(.5)
            if process.returncode: raise RuntimeError(stage+' failed, exit code '+str(process.returncode))
        finally:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGTERM)
                try: process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL); process.wait(timeout=5)

try:
    run('setup', ['lightdock3_setup.py', 'receptor.pdb', 'ligand.pdb', '--noxt', '--noh', '--now', '-anm', '--seed_points', str(options.get('starting_points_seed',seed)), '--seed_anm', str(options.get('anm_seed',324324)), '-g', str(options.get('glowworms',200)), '-sd', str(options.get('surface_density',50)), '-sr', str(options.get('swarm_radius',10))], work, 360)
    setup=json.loads((work/'setup.json').read_text())
    centers=[]
    for line in (work/'init/swarm_centers.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):centers.append(tuple(float(line[i:i+8]) for i in (30,38,46)))
    if len(centers)!=setup['swarms']:raise ValueError('Sampling center count mismatch')
    selected=select_swarms(centers,options)
    proof=sampling_provenance(work,selected,options.get('sampling_design','REGION_EXPLORATION'))
    if options.get('fixed_reference_provenance'):
        verify_fixed_reference(proof,options['fixed_reference_provenance'])
    (work/'sampling_provenance.json').write_text(json.dumps(proof,ensure_ascii=False,indent=2))
    (work/'sampling_regions.json').write_text(json.dumps({'swarm_indices':selected,'seed':options.get('starting_points_seed',seed),'gso_seed':seed,'search_scope':options.get('search_scope','LOCAL'),'generated_swarms':len(centers),'selection':'all automatic surface centers' if options.get('search_scope')=='ALL_SURFACE' else 'farthest-point surface centers, starting at 0','sampling_design':options.get('sampling_design','REGION_EXPLORATION')},indent=2))
    run('simulation', simulation_arguments(steps,seed,selected,options.get('search_scope','LOCAL')), work, options.get('timeout_seconds',max(900,steps*len(selected)*8)))
    all_scores=[]
    for swarm in selected:
        lines=[l for l in (work/f'swarm_{swarm}'/f'gso_{steps}.out').read_text().splitlines() if l.startswith('(')]
        if len(lines)!=setup['glowworms']:raise ValueError('Missing/extra terminal scores in swarm '+str(swarm))
        for index,line in enumerate(lines):all_scores.append({'swarm':swarm,'native_index':index,'score':float(line.split(')',1)[1].split()[-1]),'line':line})
    selected_rows=select_exports(all_scores,options)
    (work/'score_coverage.json').write_text(json.dumps({'generated_swarms':setup['swarms'],'executed_swarm_ids':selected,'glowworms':setup['glowworms'],'terminal_score_count':len(all_scores),'all_generated_swarms_executed':selected==list(range(setup['swarms'])),'raw_scores_retained':True,'export_limit':options.get('max_export_models',200)},indent=2))
    exported=[]
    for swarm in selected:
        rows=([r for r in all_scores if r['swarm']==swarm][:10] if options.get('official') else [r for r in selected_rows if r['swarm']==swarm])
        if not rows:continue
        folder=work/f'swarm_{swarm}'
        (folder/'selected.out').write_text('\n'.join(r['line'] for r in rows)+'\n')
        run('model_export_'+str(swarm), ['lgd_generate_conformations.py', '../receptor.pdb', '../ligand.pdb', 'selected.out', str(len(rows)), '--setup', '../setup.json'], folder, 300)
        for index,row in enumerate(rows):
            source=folder/f'lightdock_{index}.pdb';dest=folder/f'pose_{row["native_index"]}.pdb';source.replace(dest)
            exported.append({'swarm':swarm,'native_index':row['native_index'],'file':dest.relative_to(work).as_posix()})
    (work/'exported_models.json').write_text(json.dumps(exported,indent=2))
    progress('EXPORTED', swarm_indices=selected, steps=steps)
except InterruptedError as error:
    progress('CANCELLED', error=str(error)); sys.exit(2)
except Exception as error:
    progress('FAIL', error=str(error)); sys.exit(1)
