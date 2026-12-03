"""Promote reviewed receptor regions into the existing unstarted LightDock queue."""
from copy import deepcopy
from contextlib import closing
import json
import os
import sqlite3
import subprocess
import time

from .campaign_queue import _queue_pair
from ..analysis.bounded_refinement import local
from ..docking.sites import select_site_centers, validate_site
from ..utils.core import digest


def prefer_registered_sites(campaign, database, prepare, apply=False, target_ids=()):
    if os.name=='nt':
        raise ValueError('Native site preflight and live queue access require Linux')
    manifest = campaign.manifest()
    targets = {entity['id']:entity for entity in manifest['entities'] if entity['role']=='receptor'}
    primary = {pair['pair_id']:pair for pair in campaign.project()['pairs']}
    legacy = {ident:pair['pair_id'] for pair in primary.values() for ident in pair.get('native_pair_ids',[])}
    result = {'created_epoch':time.time(),'apply':apply,'pairs':[]}
    with closing(sqlite3.connect(database,timeout=20)) as db, db:
        originals = db.execute('SELECT pair_id,review_file,review_sha256 FROM pairs').fetchall()
    for native_id,review_file,review_sha in originals:
        row = {'old_pair_id':native_id}
        failed_prefix = 'SITE_PREFLIGHT_FAILED:'
        try:
            raw = local(campaign.root,review_file).read_bytes()
            if digest(raw)!=review_sha:
                raise ValueError('Original native review SHA mismatch')
            review = json.loads(raw)
            pair = primary.get(review.get('primary_pair_id') or legacy.get(native_id))
            if not pair or pair['admission_status']!='ADMITTED_EXPLORATORY':
                continue
            target = targets[pair['target_id']]
            if target_ids and target['id'] not in target_ids:
                continue
            site = target.get('binding_site')
            if (not site or review.get('site') or review.get('route')!='A_EXPLORATORY_FULL_LENGTH_REFERENCE_PPI'
                or pair.get('search_scope')=='ALL_SURFACE'):
                continue
            failed_prefix += digest(site)+':'
            row.update(primary_pair_id=pair['pair_id'],target_id=target['id'])
            with closing(sqlite3.connect(database,timeout=20)) as db, db:
                jobs = db.execute('SELECT seed,status,attempt FROM jobs WHERE pair_id=? ORDER BY seed',(native_id,)).fetchall()
                started = db.execute('SELECT 1 FROM runs WHERE pair_id=? LIMIT 1',(native_id,)).fetchone()
                failure = db.execute("SELECT error FROM jobs WHERE pair_id=? AND status='SITE_REVIEW' LIMIT 1",(native_id,)).fetchone()
                if failure and (failure[0] or '').startswith(failed_prefix):
                    row.update(status='SITE_REVIEW',reason=failure[0][len(failed_prefix):])
                    result['pairs'].append(row)
                    continue
                if jobs and all(state=='SUPERSEDED_BY_SITE_GUIDED' for _,state,_ in jobs):
                    links = db.execute('SELECT DISTINCT error FROM jobs WHERE pair_id=?',(native_id,)).fetchall()
                    if len(links)==1:
                        saved = db.execute('SELECT data FROM pairs WHERE pair_id=?',(links[0][0],)).fetchone()
                        if saved:
                            guided = json.loads(saved[0])
                            row.update(status='SITE_PREFLIGHT_OK',new_pair_id=links[0][0],
                                       site=guided.get('site'),site_sha256=guided.get('site_sha256'),
                                       seeds=guided.get('site_preflight',[]))
                            result['pairs'].append(row)
                            continue
            if (started or not jobs or any(attempt or state not in ('QUEUED','WAITING_SCREEN_GATE','SITE_REVIEW')
                                          for _,state,attempt in jobs)):
                row['status'] = 'EXISTING_STARTED_OR_REVIEWED_PROTOCOL'
                result['pairs'].append(row)
                continue
            receptor = next(item for item in review['inputs'] if item['role']=='receptor')
            for item in review['inputs']:
                if digest(local(campaign.root,item['path']).read_bytes())!=item['sha256']:
                    raise ValueError('Pinned input changed')
            validate_site(campaign.root,site,local(campaign.root,receptor['path']).read_bytes())
            site_sha = digest(site)
            new_id = 'EXP_SITE_'+digest({'parent':native_id,'review':review_sha,'site':site_sha})[:24]
            guided = deepcopy(review)
            guided.update(pair_id=new_id,protocol_id='lightdock_site_guided_v1',search_scope='SITE_GUIDED',
                          site=site,site_sha256=site_sha,hypothesis=site['hypothesis'],
                          original_protocol={'pair_id':native_id,'review_sha256':review_sha})
            previews = []
            for seed,_,_ in jobs:
                folder,_,generated = prepare(guided,seed)
                selected = select_site_centers(folder,site)
                previews.append({'seed':seed,'generated':len(generated),'selected_swarms':selected,
                                 'centers_sha256':digest((folder/'init/swarm_centers.pdb').read_bytes())})
            guided['site_preflight'] = previews
            row.update(status='SITE_PREFLIGHT_OK',new_pair_id=new_id,site=site,site_sha256=site_sha,seeds=previews)
            if apply:
                inputs = {item['role']:{'file':local(campaign.root,item['path']).relative_to(campaign.root).as_posix(),
                                        'sha256':item['sha256']} for item in review['inputs']}
                row['jobs'] = _queue_pair(campaign,database,new_id,guided,inputs,[seed for seed,_,_ in jobs],
                                          replaces=(native_id,review_sha))
                row['status'] = 'GUIDED_QUEUED'
        except (OSError,ValueError,KeyError,TypeError,StopIteration,AssertionError,RuntimeError,subprocess.SubprocessError,sqlite3.Error) as exc:
            row.update(status='SITE_REVIEW',reason=str(exc))
            if apply:
                with closing(sqlite3.connect(database,timeout=20)) as db, db:
                    db.execute("""UPDATE jobs SET status='SITE_REVIEW',error=?
                        WHERE pair_id=? AND attempt=0 AND status='QUEUED'
                        AND NOT EXISTS(SELECT 1 FROM jobs j WHERE j.pair_id=? AND j.attempt>0)
                        AND NOT EXISTS(SELECT 1 FROM runs r WHERE r.pair_id=?)""",
                        (failed_prefix+str(exc),native_id,native_id,native_id))
        result['pairs'].append(row)
    return result
