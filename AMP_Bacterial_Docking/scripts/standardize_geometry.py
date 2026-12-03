"""Native worker for one conservative, full-entity geometry regularization."""
import json
import math
import os
import signal
import subprocess
import sys
import traceback
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT/'src'), str(PROJECT/'scripts')]
from ampdock.structures.standardize import checked_file, compare_derivative, diagnose, native_qc
from ampdock.analysis.quality import atoms
from ampdock.utils.core import digest, write_new


def local(value):
    if os.name != 'nt' and len(value) > 2 and value[1] == ':':
        return Path('/mnt/' + value[0].lower() + value[2:].replace('\\', '/'))
    return Path(value)


def main(request_file):
    request = json.loads(Path(request_file).read_text())
    root = local(request['project_root']).resolve()
    out = local(request['output_directory']).resolve()
    assert out.is_relative_to(root/'results/standard_preparation')
    entity, tools = request['entity'], request['toolchain']
    result = {'status': 'FAILED', 'derivative': None, 'formal_admission_changed': False}
    previous = Path.cwd()
    try:
        def deadline(*_):
            raise TimeoutError('Bounded geometry/QC worker deadline reached')
        if hasattr(signal, 'SIGALRM'):
            signal.signal(signal.SIGALRM, deadline)
            signal.alarm(550)
        assert diagnose(root, entity)['repair_candidate'], 'Input not eligible for conservative regularization'
        source, raw = checked_file(root, entity['structure'])
        qc_script, _ = checked_file(root, tools['qc_script'])
        reduce, _ = checked_file(root, tools['reduce_binary'])
        dispatch = (root/tools['reduce_dispatch']).resolve()
        assert dispatch.is_relative_to(root) and dispatch.is_dir()
        os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                          AMPDOCK_TEST_REDUCE=str(reduce), AMPDOCK_TEST_DISPATCH=str(dispatch))
        os.environ['PYTHONPATH'] = os.pathsep.join([str(PROJECT/'scripts'), str(PROJECT/'src'), os.environ.get('PYTHONPATH', '')])
        os.environ['PATH'] = str(dispatch) + os.pathsep + os.environ['PATH']
        from amp_molprobity import configure_runtime
        runtime = configure_runtime()
        os.environ['PATH'] = str(dispatch) + os.pathsep + os.environ['PATH']
        from mmtbx.command_line.geometry_minimization import run
        original = out/'original_copy.pdb'
        write_new(original, raw)
        args = [str(original), 'output_file_name_prefix=regularized', 'directory='+str(out),
                'write_geo_file=False', 'show_states=False', 'fix_rotamer_outliers=True',
                'pdb_interpretation.reference_coordinate_restraints.enabled=True',
                'pdb_interpretation.reference_coordinate_restraints.sigma=0.2',
                'pdb_interpretation.reference_coordinate_restraints.exclude_outliers=False',
                'pdb_interpretation.peptide_link.ramachandran_restraints=True',
                'pdb_interpretation.c_beta_restraints=True',
                'minimization.max_iterations=500', 'minimization.macro_cycles=5']
        write_new(out/'parameters.json', json.dumps({'argv': args, 'runtime': runtime,
                  'restraint_sigma_A': .2, 'core_RMS_limit_A': .5, 'core_max_limit_A': 1,
                  'policy': 'one fixed attempt; full sequence; no increased confidence; no threshold relaxation'}, indent=2))
        os.chdir(out)
        try:
            with (out/'geometry.log').open('w') as log:
                run(args=args, log=log)
        except Exception:
            # Known tool can fail in optional mmCIF statistics after writing PDB.
            # Never hide that failure; an independently validated derivative is required.
            if not (out/'regularized.pdb').exists():
                raise
            result['geometry_tool_warning'] = traceback.format_exc()
            write_new(out/'geometry_tool_warning.log', result['geometry_tool_warning'])
        produced = atoms((out/'regularized.pdb').read_bytes())
        lookup = {(a['chain'], a['residue'], a['resname'], a['name']): a for a in produced}
        assert len(lookup) == len(produced), 'Duplicate output atoms'
        parent = atoms(raw)
        keys = {(a['chain'], a['residue'], a['resname'], a['name']) for a in parent}
        assert keys <= lookup.keys(), 'Geometry tool lost original atoms'
        assert all(k[-1] == 'OXT' for k in lookup.keys()-keys), 'Unexpected added atom'
        # Retain original order, annotations, chain records and all original residues.
        lines = []
        for line in raw.decode('ascii').splitlines():
            if line.startswith('ATOM  '):
                key = (line[21:22].strip() or '_', line[22:27].strip(), line[17:20].strip(), line[12:16].strip())
                line = line[:30] + ''.join(f'{v:8.3f}' for v in lookup[key]['xyz']) + line[54:]
            lines.append(line)
        prepared = ('REMARK 900 GEOMETRY DERIVATIVE; PARENT CONFIDENCE NOT RECOMPUTED\n' + '\n'.join(lines) + '\n').encode('ascii')
        displacement = compare_derivative(raw, prepared, entity['model_source_type'] == 'ALPHAFOLD_MONOMER')
        file = out/'full_length_regularized.pdb'
        write_new(file, prepared)
        sha = digest(prepared)
        argv = [sys.executable, '-B', str(qc_script), '--file', str(file), '--output', str(out/'molprobity.json')]
        write_new(out/'native_qc_command.json', json.dumps({'argv': argv}, indent=2))
        with (out/'native_qc.log').open('wb') as log:
            completed = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, timeout=400)
        assert completed.returncode == 0, 'Native QC subprocess failed'
        ref = {'file': (out/'molprobity.json').relative_to(root).as_posix(), 'sha256': digest((out/'molprobity.json').read_bytes())}
        qc = native_qc(root, ref, sha)
        assert digest(source.read_bytes()) == entity['structure']['sha256'], 'Parent structure changed'
        result.update(status='GEOMETRY_PREPARED_PENDING_SCIENTIFIC_REVIEW' if qc['geometry_eligible'] else 'HOLD_REMAINING_GEOMETRY',
                      displacement=displacement, native_qc=qc, original_unchanged=True)
        if qc['geometry_eligible']:
            result['derivative'] = {'structure': {'file': file.relative_to(root).as_posix(), 'sha256': sha}, 'native_qc': ref}
    except (Exception, SystemExit) as exc:
        result.update(status='FAILED', error=str(exc), traceback=traceback.format_exc(), derivative=None)
    finally:
        if hasattr(signal, 'SIGALRM'):
            signal.alarm(0)
        os.chdir(previous)
    write_new(out/'result.json', json.dumps(result, ensure_ascii=False, indent=2))
    print(json.dumps({'status': result['status'], 'error': result.get('error')}))
    return 1 if result['status'] == 'FAILED' else 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1]))
