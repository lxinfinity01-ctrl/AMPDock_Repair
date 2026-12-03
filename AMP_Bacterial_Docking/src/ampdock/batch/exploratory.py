"""Read local docking trials without counting them as admitted batch jobs."""
import json
from pathlib import Path


def list_runs(root):
    root = Path(root).resolve()
    folder = root / 'results' / 'batch_exploratory'
    runs = []
    for file in folder.glob('explore_*/report.json'):
        try:
            report = json.loads(file.read_text(encoding='utf-8'))
            if report.get('scope') != 'REPAIRED_STRUCTURE_EXPLORATORY_ONLY' or report.get('run_id') != file.parent.name:
                continue
            runs.append(_summary(root, file, report))
        except (OSError, ValueError, AttributeError, TypeError):
            continue
    return sorted(runs, key=lambda run: str(run['started_at'] or ''), reverse=True)


def _summary(root, file, report):
    work = file.parent.resolve()
    if not work.is_relative_to(root / 'results' / 'batch_exploratory'):
        raise ValueError('探索性试算目录超出工作区')

    def link(value):
        path = (root / value).resolve()
        return path.relative_to(root).as_posix() if path.is_relative_to(work) and path.is_file() else None

    fields = ('run_id', 'pairing_index', 'candidate_name', 'target_name', 'peptide_conformation',
              'engine', 'status', 'started_at', 'ended_at', 'limitations', 'sampled_regions',
              'generated_regions', 'all_surface_complete', 'raw_scores', 'model_count',
              'geometry_screened', 'error')
    run = {name: report.get(name) for name in fields}
    parameters = report.get('parameters', {})
    run.update(report_file=file.relative_to(root).as_posix(),
               table_file=link(report['table_file']) if report.get('table_file') else None,
               regional_scores_file=link(report['regional_scores_file']) if report.get('regional_scores_file') else None,
               search_scope=parameters.get('search_scope'), steps=parameters.get('steps'))
    log = work / 'runner.log'
    run['log_file'] = link(log.relative_to(root).as_posix())
    run['poses'] = [
        {'file': path, 'native_score': pose.get('native_score'),
         'residue_contact_count': pose.get('residue_contact_count'),
         'severe_pairs_below_2_angstrom': pose.get('severe_pairs_below_2_angstrom')}
        for pose in report.get('poses', [])[:5] if (path := link(pose.get('file', '')))
    ]
    try:
        progress = json.loads((work / 'progress.json').read_text(encoding='utf-8'))
        run['stage'] = progress.get('stage')
    except (OSError, ValueError):
        pass
    if run['status'] == 'RUNNING' and run['search_scope'] == 'ALL_SURFACE':
        try:
            regions = json.loads((work / 'sampling_regions.json').read_text(encoding='utf-8'))
            steps = run['steps']
            run['generated_regions'] = regions['generated_swarms']
            if type(steps) is int and steps > 0:
                run['regions_with_output'] = sum(
                    1 for path in work.glob(f'swarm_*/gso_{steps}.out') if path.is_file()
                )
        except (OSError, ValueError, KeyError):
            pass
    return run
