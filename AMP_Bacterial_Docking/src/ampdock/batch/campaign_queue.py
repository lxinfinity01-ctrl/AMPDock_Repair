"""Small Linux-only bridge into the existing real LightDock queue."""
import json,os,sqlite3,time
from contextlib import closing
from pathlib import Path
from ..utils.core import digest,write_new
from ..structures.standardize import checked_file
from ..docking.sites import SITE_GUIDED, validate_site
from ..analysis.bounded_refinement import local

def _registered_pair(con,campaign,primary_id,inputs,known_ids=(),protocol_id=None):
    """Find the current immutable registration, including a superseding site protocol."""
    clause="json_extract(data,'$.primary_pair_id')=?"
    params=[primary_id]
    if known_ids:
        clause+=" OR pair_id IN ("+','.join('?' for _ in known_ids)+")"
        params.extend(known_ids)
    rows=con.execute('SELECT pair_id,review_file,review_sha256,data FROM pairs WHERE '+clause,params).fetchall()
    matches=[]
    expected={role:ref['sha256'] for role,ref in inputs.items()}
    allowed={None,protocol_id,'lightdock_site_guided_v1'}
    if protocol_id=='lightdock_site_guided_v1':
        allowed.add('lightdock_protein_v1')
    for ident,file,sha,data in rows:
        review=json.loads(data)
        if (review.get('route')!='A_EXPLORATORY_FULL_LENGTH_REFERENCE_PPI'
            or review.get('protocol_id') not in allowed
            or {i['role']:i['sha256'] for i in review.get('inputs',[])}!=expected):
            continue
        states={row[0] for row in con.execute('SELECT status FROM jobs WHERE pair_id=?',(ident,))}
        if states and states<={'SUPERSEDED_BY_SITE_GUIDED'}:
            continue
        rank=(not bool(states&{'RUNNING'}),not bool(states&{'COMPLETED'}),
              not bool(states&{'QUEUED','WAITING_SCREEN_GATE'}),ident)
        matches.append((rank,ident,file,sha,review))
    if not matches:
        return None
    _,ident,file,sha,review=min(matches,key=lambda row:row[0])
    raw=local(campaign.root,file).read_bytes()
    if digest(raw)!=sha or json.loads(raw)!=review:
        raise ValueError('Existing registered review or metadata changed')
    return ident,review

def reconcile(campaign, database):
    if os.name=='nt':raise ValueError('Native queue is Linux-only; Windows must use exported snapshots')
    manifest=campaign.manifest();projection=campaign.project();queued=[];errors=[]
    for pair in projection['pairs']:
        if pair['admission_status']!='ADMITTED_EXPLORATORY':continue
        protocol=manifest['protocols'][pair['protocol_id']]
        if protocol['engine']!='lightdock_wsl':
            continue # Dedicated protocols must never enter the ordinary protein worker.
        clearance=pair['clearance'];inputs=clearance['inputs']
        native_ids=pair.get('native_pair_ids',[])
        try:
            with closing(sqlite3.connect(database,timeout=20)) as con:
                registered=_registered_pair(con,campaign,pair['pair_id'],inputs,native_ids,pair['protocol_id'])
            if registered:
                ident,review=registered
                queued.extend(_queue_pair(campaign,database,ident,review,inputs,protocol['independent_seeds'],
                                          known_native_ids=native_ids))
                continue
        except (OSError,ValueError,sqlite3.Error,KeyError,TypeError) as exc:
            errors.append({'pair_id':pair['pair_id'],'status':'FAILED_TO_QUEUE','reason':str(exc)})
            continue
        compatible=[ident for ident in native_ids if {k:v['sha256'] for k,v in manifest.get('pinned_native_inputs',{}).get(ident,{}).items()}=={k:v['sha256'] for k,v in inputs.items()}]
        entities={e['id']:e for e in manifest['entities']}
        site=entities[pair['target_id']].get('binding_site') if not compatible and pair.get('search_scope')!='ALL_SURFACE' else None
        if site:
            try:
                _, raw = checked_file(campaign.root, inputs['receptor'])
                validate_site(campaign.root,site,raw)
            except (OSError,ValueError,KeyError,TypeError) as exc:
                errors.append({'pair_id':pair['pair_id'],'status':'SITE_REVIEW','reason':str(exc)})
                continue
        fingerprint={'pair':pair['pair_id'],'inputs':inputs,'protocol':protocol}
        if site:fingerprint['site_sha256']=digest(site)
        native_id=compatible[0] if compatible else ('EXP_SITE_' if site else 'EXP_')+digest(fingerprint)[:24]
        bound_review={'pair_id':native_id,'primary_pair_id':pair['pair_id'],'route':'A_EXPLORATORY_FULL_LENGTH_REFERENCE_PPI',
            'candidate_identity':'KNOWN_PROTEIN_OR_DECLARED_CANDIDATE_NOT_CONFIRMED_AMP','AMP_status':'UNVERIFIED',
            'decision':'SCOPED_EXPLORATORY_CLEARANCE_RECORDED','protocol_id':pair['protocol_id'],
            'clearance_record':clearance,'restrictions':clearance['limitations'],'inputs':[]}
        if site:
            bound_review.update(protocol_id='lightdock_site_guided_v1',search_scope=SITE_GUIDED,
                                site=site,site_sha256=digest(site),hypothesis=site['hypothesis'])
        for role,entity_id in [('candidate',pair['candidate_id']),('receptor',pair['target_id'])]:
            entity=entities[entity_id]
            bound_review['inputs'].append({'role':role,'path':str(campaign.root/inputs[role]['file']),'sha256':inputs[role]['sha256'],
                'sequence':entity.get('sequence'),'molecular_form':entity['molecular_form'],'accession':entity_id,
                'interface_review_masks':entity.get('interface_review_masks',[])})
        try:
            for ref in inputs.values():checked_file(campaign.root,ref)
            queued.extend(_queue_pair(campaign,database,native_id,bound_review,inputs,protocol['independent_seeds'],
                                      known_native_ids=native_ids))
        except (OSError,ValueError,sqlite3.Error,KeyError,TypeError) as exc:
            errors.append({'pair_id':pair['pair_id'],'status':'FAILED_TO_QUEUE','reason':str(exc)})
    return {'jobs':queued,'errors':errors,'special_protocols_forced_into_protein_worker':False}

def _queue_pair(campaign,database,native_id,bound_review,inputs,seeds,replaces=None,known_native_ids=()):
    queued=[]
    # A short per-pair transaction; errors roll back that pair only.
    with closing(sqlite3.connect(database,timeout=20)) as con, con:
        con.execute('BEGIN IMMEDIATE')
        if not replaces and bound_review.get('primary_pair_id'):
            registered=_registered_pair(con,campaign,bound_review['primary_pair_id'],inputs,
                                        known_native_ids,bound_review.get('protocol_id'))
            if registered:
                native_id,bound_review=registered
        parent_jobs = {}
        if replaces:
            parent_id, expected_review = replaces
            parent = con.execute('SELECT review_file,review_sha256 FROM pairs WHERE pair_id=?',(parent_id,)).fetchone()
            if not parent or parent[1] != expected_review:
                raise ValueError('Original queue review changed before site migration')
            parent_raw = local(campaign.root,parent[0]).read_bytes()
            if digest(parent_raw) != expected_review:
                raise ValueError('Original review bytes changed before site migration')
            if {x['role']:x['sha256'] for x in json.loads(parent_raw)['inputs']} != {k:v['sha256'] for k,v in inputs.items()}:
                raise ValueError('Site migration must preserve the original input versions')
            rows = con.execute('SELECT seed,status,attempt,priority FROM jobs WHERE pair_id=?',(parent_id,)).fetchall()
            if (not rows or any(attempt or status not in ('QUEUED','WAITING_SCREEN_GATE','SITE_REVIEW') for _,status,attempt,_ in rows)
                or con.execute('SELECT 1 FROM runs WHERE pair_id=? LIMIT 1',(parent_id,)).fetchone()):
                raise ValueError('Site migration requires a wholly unstarted pair')
            parent_jobs = {seed:('QUEUED' if status=='SITE_REVIEW' else status,priority) for seed,status,_,priority in rows}
            if set(parent_jobs) != set(seeds):
                raise ValueError('Site migration must preserve the original requested seeds')
        existing=con.execute('SELECT review_file,review_sha256 FROM pairs WHERE pair_id=?',(native_id,)).fetchone()
        if existing:
            file=local(campaign.root,existing[0]);raw=file.read_bytes()
            if digest(raw)!=existing[1]:raise ValueError('Existing native pair review SHA changed')
            actual={x['role']:x['sha256'] for x in json.loads(raw)['inputs']}
            if actual!={k:v['sha256'] for k,v in inputs.items()}:raise ValueError('Existing queue input version conflict')
            if json.loads(raw).get('site_sha256') != bound_review.get('site_sha256'):
                raise ValueError('Existing queue site version conflict')
        else:
            file=campaign.directory/'native_reviews'/(native_id+'.json')
            raw=json.dumps(bound_review,ensure_ascii=False,indent=2).encode('utf-8')
            if file.exists():
                if file.read_bytes()!=raw:raise ValueError('An unregistered review with different content already exists')
            else:write_new(file,raw)
            con.execute('INSERT INTO pairs VALUES(?,?,?,?,?,?)',(native_id,'A_EXPLORATORY','ADMITTED_EXPLORATORY',str(file),digest(raw),json.dumps(bound_review)))
        for seed in seeds:
            job_id=native_id+'_seed'+str(seed)
            old=con.execute('SELECT job_id FROM jobs WHERE pair_id=? AND seed=?',(native_id,seed)).fetchall()
            if len(old)>1:
                raise ValueError('Multiple job records for the same native pair and seed')
            if old:
                queued.append({'job_id':old[0][0],'status':'REUSED_PINNED_JOB'});continue
            if con.execute('SELECT 1 FROM jobs WHERE job_id=?',(job_id,)).fetchone():
                raise ValueError('Job identity conflict')
            priority=con.execute('SELECT COALESCE(MAX(priority),0)+1 FROM jobs').fetchone()[0]
            status,priority = parent_jobs.get(seed,('QUEUED',priority))
            if status=='QUEUED' and bound_review.get('first_seed_quality_gate') is True and seed!=min(seeds):
                status='WAITING_SCREEN_GATE'
            con.execute('INSERT INTO jobs VALUES(?,?,?,?,?,0,NULL,NULL)',(job_id,native_id,seed,priority,status))
            queued.append({'job_id':job_id,'status':status})
        if replaces:
            con.execute("UPDATE jobs SET status='SUPERSEDED_BY_SITE_GUIDED',error=? WHERE pair_id=?",
                        (native_id,parent_id))
    return queued
