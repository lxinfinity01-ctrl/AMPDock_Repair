"""Atomic Linux queue claims and a finite budget for independent native workers."""
GIB = 1024**3
CORES_PER_JOB = 4
MAX_JOBS = 2
RESUME_PREFIX = 'RESUME_SAME_ATTEMPT:'


def capacity(cpus, memory_available, disk_free, active):
    if disk_free < 20 * GIB or memory_available < 8 * GIB:
        return 0
    total = min(MAX_JOBS, max(0, (cpus - 2) // CORES_PER_JOB))
    memory_slots = max(0, (memory_available - 2 * GIB) // (6 * GIB))
    return max(0, min(total - active, memory_slots, 1 if disk_free < 30 * GIB else MAX_JOBS))


def claim(db, active_pairs):
    """Claim a different pair; a seed's workspace has exactly one owner."""
    db.execute('BEGIN IMMEDIATE')
    try:
        rows = db.execute("""SELECT j.job_id,j.pair_id,j.seed,j.attempt,j.run_id,j.error
                           FROM jobs j JOIN pairs p ON p.pair_id=j.pair_id
                           WHERE j.status='QUEUED'
                           ORDER BY CASE WHEN json_extract(p.data,'$.search_scope')='SITE_GUIDED' THEN 0
                                         WHEN substr(j.error,1,?)=? THEN 1 ELSE 2 END,
                           j.priority,j.job_id""", (len(RESUME_PREFIX), RESUME_PREFIX))
        blocked = set(active_pairs)
        blocked.update(row[0] for row in db.execute("SELECT pair_id FROM jobs WHERE status='RUNNING'"))
        row = next((row for row in rows if row[1] not in blocked), None)
        if row:
            job_id, pair_id, seed, attempts, previous_id, error = row
            resuming = bool(error and error.startswith(RESUME_PREFIX))
            attempt = attempts if resuming else attempts + 1
            run_id = f'{pair_id}_seed{seed}' + (f'_attempt{attempt}' if attempt > 1 else '')
            if resuming and (attempt < 1 or previous_id != run_id):
                raise ValueError('Resume must retain an existing run identity')
            db.execute("UPDATE jobs SET status='RUNNING',attempt=?,run_id=?,error=? WHERE job_id=? AND status='QUEUED'",
                       (attempt, run_id, error if resuming else None, job_id))
            row = job_id, pair_id, seed, attempt - 1
        db.commit()
        return row
    except BaseException:
        db.rollback()
        raise
