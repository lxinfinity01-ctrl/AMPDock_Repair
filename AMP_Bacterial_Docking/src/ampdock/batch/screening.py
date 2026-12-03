"""Schedule an initial whole-surface seed before spending on repetitions."""
import json
from pathlib import Path

from ..docking.sites import coverage_complete
from ..utils.core import digest

WAITING = 'WAITING_SCREEN_GATE'
REVIEW = 'SCREEN_REVIEW'
DEFERRED = 'DEFERRED_AFTER_SCREEN'
BLIND_ROUTE = 'A_EXPLORATORY_FULL_LENGTH_REFERENCE_PPI'


def stage_unstarted(db, exclude=()):
    """Keep only the first seed runnable for each wholly unstarted blind pair."""
    excluded = set(exclude)
    db.execute('BEGIN IMMEDIATE')
    changed = []
    try:
        for pair_id, raw in db.execute('SELECT pair_id,data FROM pairs').fetchall():
            if pair_id in excluded:
                continue
            review = json.loads(raw)
            if review.get('route') != BLIND_ROUTE or review.get('site') or review.get('search_scope', 'ALL_SURFACE') != 'ALL_SURFACE':
                continue
            rows = db.execute('SELECT job_id,seed,status,attempt FROM jobs WHERE pair_id=? ORDER BY seed',
                              (pair_id,)).fetchall()
            if len(rows) < 2 or any(status != 'QUEUED' or attempt != 0 for _,_,status,attempt in rows):
                continue
            if db.execute('SELECT 1 FROM runs WHERE pair_id=? LIMIT 1', (pair_id,)).fetchone():
                continue
            first = rows[0][1]
            for job_id, _, _, _ in rows[1:]:
                db.execute('UPDATE jobs SET status=?,error=? WHERE job_id=?',
                           (WAITING, f'Screening seed {first} must yield an eligible pose', job_id))
            changed.append({'pair_id':pair_id,'screen_seed':first,'deferred_seeds':[row[1] for row in rows[1:]]})
        db.commit()
    except BaseException:
        db.rollback()
        raise
    return changed


def model_has_verified_qc(model):
    try:
        raw = Path(model['file']).read_bytes()
        geometry = json.loads(Path(model['geometry_file']).read_bytes())
        probe_file = Path(model['probe_file'])
        probe = json.loads(probe_file.read_bytes())
        canonical = (probe_file.parent/'canonical_AB.pdb').read_bytes()
        return (digest(raw)==model['sha256']==geometry['sha256']
                and probe.get('input_sha256')==digest(canonical)
                and probe.get('status')=='COMPLETED'
                and probe.get('heavy_coordinates_unchanged') is True)
    except (OSError, KeyError, ValueError, TypeError):
        return False


def screen_decision(run, models):
    if not run or run.get('execution_status') != 'COMPLETED' or not coverage_complete(run):
        return REVIEW, 'Initial seed has no validated full-surface completion'
    eligible = [model for model in models if model.get('scientific_quality')=='ELIGIBLE_FOR_FURTHER_VALIDATION']
    if any(model_has_verified_qc(model) for model in eligible):
        return 'QUEUED', 'Initial seed yielded an eligible, verified interface'
    if not models or any(not model_has_verified_qc(model) for model in models):
        return REVIEW, 'Initial seed needs further geometry or Probe QC review'
    if any(model.get('scientific_quality')!='REJECT' for model in models):
        return REVIEW, 'Initial seed yielded review-only poses'
    return DEFERRED, 'No qualifying pose in the checked initial-seed sample'


def advance_screening(db):
    pairs = db.execute('SELECT DISTINCT pair_id FROM jobs WHERE status=?', (WAITING,)).fetchall()
    decisions = []
    for (pair_id,) in pairs:
        baseline = db.execute('SELECT seed,status,run_id FROM jobs WHERE pair_id=? ORDER BY seed LIMIT 1',
                              (pair_id,)).fetchone()
        seed, status, run_id = baseline
        if status in ('QUEUED','RUNNING','PENDING'):
            continue
        run_row = db.execute('SELECT data FROM runs WHERE run_id=?', (run_id,)).fetchone()
        run = json.loads(run_row[0]) if run_row else None
        models = [json.loads(row[0]) for row in db.execute('SELECT data FROM models WHERE run_id=?',(run_id,))]
        outcome, reason = screen_decision(run,models)
        db.execute('UPDATE jobs SET status=?,error=? WHERE pair_id=? AND status=?',
                   (outcome,None if outcome=='QUEUED' else reason,pair_id,WAITING))
        decisions.append({'pair_id':pair_id,'screen_seed':seed,'run_id':run_id,'outcome':outcome,'reason':reason})
    return decisions
