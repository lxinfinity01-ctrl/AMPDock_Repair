"""Evidence-driven preparation and read-only projection of an existing campaign.

Native docking remains in its existing Linux queue. This module does not launch
engines, replace pinned inputs, or turn preparation into scientific clearance.
"""
import json
import re
import time
from collections import Counter
from pathlib import Path
from ..utils.core import digest, now, uid, write_new, atomic_view
from ..structures.standardize import checked_file
from ..docking.sites import coverage_complete

TERMINAL = {'COMPLETED', 'FAILED', 'CANCELLED'}
TASK_STATES = {'QUEUED', 'RUNNING', 'COMPLETED', 'BLOCKED', 'FAILED', 'INTERRUPTED'}


class Campaign:
    def __init__(self, root, campaign_id):
        self.root = Path(root).resolve()
        if not isinstance(campaign_id, str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,80}', campaign_id):
            raise ValueError('Invalid campaign ID')
        self.directory = self.root/'state/research_campaigns'/campaign_id
        self.id = campaign_id

    def initialize(self, manifest):
        entities = manifest['entities']
        if len({e['id'] for e in entities}) != len(entities):
            raise ValueError('Duplicate entity ID')
        candidates = [e['id'] for e in entities if e['role'] == 'candidate']
        receptors = [e['id'] for e in entities if e['role'] == 'receptor']
        expected = {(c, t) for c in candidates for t in receptors}
        actual = {(p['candidate_id'], p['target_id']) for p in manifest['pairs']}
        if actual != expected or len(actual) != len(manifest['pairs']):
            raise ValueError('Manifest must contain the full unique candidate × target matrix')
        tasks = {t['task_id']: t for t in manifest['preparation_tasks']}
        if len(tasks) != len(manifest['preparation_tasks']):
            raise ValueError('Duplicate preparation task')
        for task in tasks.values():
            if any(x not in tasks for x in task.get('depends_on', [])):
                raise ValueError('Missing preparation dependency')
        def visit(ident, stack):
            if ident in stack:
                raise ValueError('Cyclic preparation dependency')
            for parent in tasks[ident].get('depends_on', []):
                visit(parent, stack | {ident})
        for ident in tasks:
            visit(ident, set())
        for pair in manifest['pairs']:
            if any(x not in tasks for x in pair['required_tasks']):
                raise ValueError('Pair references a missing preparation task')
        self.directory.mkdir(parents=True, exist_ok=True)
        target = self.directory/'manifest.json'
        text = json.dumps(manifest, ensure_ascii=False, sort_keys=True, indent=2)
        if target.exists():
            if json.loads(target.read_text(encoding='utf-8')) != manifest:
                raise ValueError('Campaign manifest is immutable; register a new revision')
        else:
            write_new(target, text)
        return self.manifest()

    def manifest(self):
        value=json.loads((self.directory/'manifest.json').read_text(encoding='utf-8'))
        for file in sorted((self.directory/'manifest_revisions').glob('*.json')):
            revision=json.loads(file.read_text(encoding='utf-8'))
            if revision['parent_sha256']!=digest(value) or revision['sha256']!=digest(revision['manifest']):
                raise ValueError('Campaign manifest revision binding mismatch')
            value=revision['manifest']
        return value

    def revise(self, manifest, reason):
        previous=self.manifest()
        if manifest==previous:return
        if not reason or {p['pair_id'] for p in previous['pairs']}!={p['pair_id'] for p in manifest['pairs']}:
            raise ValueError('Revision must preserve the primary matrix; new candidate sets require a new campaign')
        identity=lambda m:{p['pair_id']:(p['candidate_id'],p['target_id']) for p in m['pairs']}
        if identity(previous)!=identity(manifest):
            raise ValueError('Revision cannot replace primary candidate/target identities')
        tasks={t['task_id']:t for t in manifest['preparation_tasks']}
        if len(tasks)!=len(manifest['preparation_tasks']) or any(
            t not in tasks for p in manifest['pairs'] for t in p['required_tasks']):
            raise ValueError('Invalid preparation dependencies')
        def visit(ident,stack):
            if ident not in tasks or ident in stack:raise ValueError('Invalid preparation dependencies')
            for parent in tasks[ident].get('depends_on',[]):visit(parent,stack|{ident})
        for ident in tasks:visit(ident,set())
        payload={'manifest':manifest,'parent_sha256':digest(previous),'sha256':digest(manifest),'reason':reason,'created_at':now()}
        write_new(self.directory/'manifest_revisions'/(uid('revision')+'.json'),json.dumps(payload,ensure_ascii=False,indent=2))

    def record_task(self, task_id, status, evidence=None, outputs=None, reason='', next_action=''):
        tasks = {x['task_id']: x for x in self.manifest()['preparation_tasks']}
        if task_id not in tasks or status not in TASK_STATES:
            raise ValueError('Unknown task/status')
        refs = evidence or []
        for ref in refs:
            checked_file(self.root, ref)
        if status == 'COMPLETED' and not refs:
            raise ValueError('Completed preparation requires inspectable evidence')
        record = {'record_id': uid('preparation'), 'task_id': task_id, 'status': status,
                  'created_at': now(), 'evidence': refs, 'outputs': outputs or {},
                  'reason': reason, 'next_action': next_action}
        write_new(self.directory/'task_records'/(record['record_id']+'.json'),
                  json.dumps({'payload': record, 'sha256': digest(record)}, ensure_ascii=False, indent=2))
        return record

    def tasks(self):
        latest = {}
        for file in sorted((self.directory/'task_records').glob('*.json')):
            value = json.loads(file.read_text(encoding='utf-8'))
            data = value['payload']
            if digest(data) != value['sha256']:
                raise ValueError('Preparation record hash mismatch')
            previous = latest.get(data['task_id'])
            if not previous or (data['created_at'], data['record_id']) > (previous['created_at'], previous['record_id']):
                latest[data['task_id']] = data
        rows = []
        for task in self.manifest()['preparation_tasks']:
            record = latest.get(task['task_id'], {})
            row = {**task, 'status': record.get('status', 'QUEUED'), 'record': record}
            try:
                output=record.get('outputs',{})
                outputs=[output[key] for key in ('selected_structure','calculation_input') if output.get(key)]
                for ref in task.get('input_bindings', []) + record.get('evidence', []) + outputs:
                    checked_file(self.root, ref)
            except (OSError, ValueError, KeyError) as exc:
                row.update(status='BLOCKED', binding_error=str(exc))
            if row['status'] == 'COMPLETED' and task.get('kind') == 'protocol':
                output = record.get('outputs', {})
                if (output.get('protocol_validated') is not True or
                        not set(task.get('required_components', [])) <= set(output.get('supported_components', []))):
                    row.update(status='BLOCKED', binding_error='Protocol chemistry/components not validated')
            rows.append(row)
        by_id = {x['task_id']: x for x in rows}
        resolved=set()
        def resolve(row):
            if row['task_id'] in resolved:return
            for parent in row.get('depends_on',[]):resolve(by_id[parent])
            row['waiting_for'] = [x for x in row.get('depends_on', []) if by_id[x]['status'] != 'COMPLETED']
            if row['waiting_for'] and row['status'] == 'COMPLETED':
                row['status'] = 'BLOCKED'
            resolved.add(row['task_id'])
        for row in rows:resolve(row)
        return rows

    def record_clearance(self, pair_id, inputs, evidence, protocol_id, limitations):
        pair = next(x for x in self.manifest()['pairs'] if x['pair_id'] == pair_id)
        if protocol_id != pair['protocol_id'] or set(inputs) != {'candidate', 'receptor'}:
            raise ValueError('Clearance protocol/roles mismatch')
        for role in inputs:
            checked_file(self.root, inputs[role])
        for ref in evidence:
            checked_file(self.root, ref)
        if not evidence or not limitations:
            raise ValueError('Exploratory clearance requires evidence and explicit scope/limitations')
        record = {'record_id': uid('clearance'), 'created_at': now(), 'pair_id': pair_id,
                  'inputs': inputs, 'evidence': evidence, 'protocol_id': protocol_id,
                  'limitations': limitations, 'route': 'A_EXPLORATORY', 'formal_route_B': 'UNCHANGED'}
        write_new(self.directory/'clearances'/(record['record_id']+'.json'), json.dumps({**record,'record_sha256':digest(record)}, ensure_ascii=False, indent=2))
        return record

    def clearances(self):
        rows = {}
        for file in sorted((self.directory/'clearances').glob('*.json')):
            data = json.loads(file.read_text(encoding='utf-8'))
            try:
                checksum=data.pop('record_sha256',None)
                if checksum!=digest(data) or not data.get('evidence') or not data.get('limitations'):
                    continue
                for ref in list(data['inputs'].values()) + data['evidence']:
                    checked_file(self.root, ref)
                if data['route'] != 'A_EXPLORATORY':
                    continue
                rows[data['pair_id']] = data
            except (ValueError, OSError, KeyError):
                continue
        return rows

    def project(self, native=None, observation=None):
        native = native or {'runs': [], 'jobs': [], 'models': []}
        manifest = self.manifest()
        tasks = self.tasks()
        by_task = {x['task_id']: x for x in tasks}
        clearances = self.clearances()
        observed = observation or {}
        fresh = time.time() - observed.get('observed_epoch', 0) < 120
        if fresh and observed.get('preparation_worker_alive') is False:
            for task in tasks:
                if task['status']=='RUNNING':task['status']='INTERRUPTED'
        rows = []
        site_preview_file=self.root/'docs/campaign_execution_20261104/gyrb_site_preflight.json'
        site_previews={}
        if site_preview_file.exists():
            site_previews={p['primary_pair_id']:{k:v for k,v in p.items() if k!='review'}
                           for p in json.loads(site_preview_file.read_text(encoding='utf-8'))['pairs']}
        registered_preview=self.root/'docs/campaign_execution_20261104/registered_site_preflight.json'
        if registered_preview.exists():
            site_previews.update({p['primary_pair_id']:p for p in
                                  json.loads(registered_preview.read_text(encoding='utf-8')).get('pairs',[])
                                  if p.get('primary_pair_id') and p.get('seeds')})
        for pair in manifest['pairs']:
            required = [by_task[x] for x in pair['required_tasks']]
            remaining = [t for t in required if t['status'] != 'COMPLETED']
            clearance = clearances.get(pair['pair_id'])
            scope_ids = set(pair.get('native_pair_ids', []))
            scope_ids.update(ident for ident,primary in native.get('native_pair_primary',{}).items() if primary==pair['pair_id'])
            runs = [dict(x) for x in native.get('runs', []) if x['pair_id'] in scope_ids]
            pinned = manifest.get('pinned_native_inputs', {})
            for run in runs:
                # Reported RUNNING is never sufficient evidence of a live worker.
                if run.get('execution_status') == 'RUNNING':
                    alive = observed.get('runs', {}).get(run['run_id'], {}).get('native_alive')
                    if not fresh or alive is None:
                        run['execution_status'] = 'UNKNOWN_REQUIRES_REFRESH'
                    elif not alive:
                        run['execution_status'] = 'INTERRUPTED'
                expected = run.get('expected_input_sha256') or {k:v['sha256'] for k,v in pinned.get(run['pair_id'],{}).items()}
                if expected and run.get('input_sha256') and run['input_sha256'] != expected:
                    run['execution_status'] = 'INPUT_BINDING_CONFLICT'
            seeds = set(manifest['protocols'][pair['protocol_id']]['independent_seeds'])
            groups={}
            for run in runs:
                if (run.get('execution_status')=='COMPLETED' and coverage_complete(run)
                    and set(run.get('input_sha256',{}))=={'candidate','receptor'}):
                    key=digest({'inputs':run['input_sha256'],'engine':run.get('engine'),'scoring':run.get('scoring'),
                        'protocol':run.get('protocol_id',pair['protocol_id']),'steps':run.get('steps'),
                        'scope':run.get('search_scope'),'site_sha256':run.get('site_sha256')})
                    groups.setdefault(key,[]).append(run)
            elected=max(groups.values(),key=lambda rr:len({r['seed'] for r in rr}),default=[])
            done={r['seed'] for r in elected}
            jobs = [x for x in native.get('jobs', []) if x['pair_id'] in scope_ids]
            jobs = [{**x,'status':'QUEUED','dispatch_stage':'WAITING_PROTOCOL_HANDOFF'} if x['status']=='WAITING_PROTOCOL_HANDOFF' else x for x in jobs]
            models = [x for x in native.get('models', []) if x.get('run_id') in {r['run_id'] for r in runs}]
            quality = dict(Counter(m['scientific_quality'] for m in models))
            running = any(r.get('execution_status') == 'RUNNING' for r in runs) or (fresh and any(
                j['status']=='RUNNING' and observed.get('runs',{}).get(j.get('run_id'),{}).get('native_alive') for j in jobs))
            interrupted = any(r.get('execution_status') in ('INTERRUPTED', 'UNKNOWN_REQUIRES_REFRESH', 'INPUT_BINDING_CONFLICT') for r in runs)
            completed = seeds <= done
            execution = ('COMPLETED' if completed else 'RUNNING' if running else 'INTERRUPTED' if interrupted
                         else 'QUEUED' if any(x['status'] in ('QUEUED', 'PENDING') for x in jobs)
                         else 'INTERRUPTED' if any(x['status']=='INTERRUPTED' for x in jobs)
                         else 'SITE_REVIEW' if any(x['status']=='SITE_REVIEW' for x in jobs)
                         else 'SCREEN_REVIEW' if any(x['status']=='SCREEN_REVIEW' for x in jobs)
                         else 'SCREENED' if any(x['status']=='DEFERRED_AFTER_SCREEN' for x in jobs)
                         else 'FAILED' if (runs and any(r.get('execution_status')=='FAILED' for r in runs))
                             or any(x['status']=='FAILED' for x in jobs) else 'NOT_EXECUTED')
            preparation = 'PREPARED' if not remaining else 'PROCESSING' if any(x['status']=='RUNNING' for x in remaining) else 'BLOCKED'
            legacy_bound=bool(clearance) and any({r:x['sha256'] for r,x in clearance['inputs'].items()}==
                {r:x['sha256'] for r,x in pinned.get(ident,{}).items()} for ident in pair.get('native_pair_ids',[]))
            def prepared_input(entity_id):
                state=by_task.get('state:'+entity_id,{}).get('record',{}).get('outputs',{})
                return state.get('calculation_input') or by_task['geometry:'+entity_id]['record'].get('outputs',{}).get('selected_structure') or {}
            prepared_bound=bool(clearance) and all(clearance['inputs'][role]['sha256']==prepared_input(entity_id).get('sha256')
                for role,entity_id in [('candidate',pair['candidate_id']),('receptor',pair['target_id'])])
            admission = 'ADMITTED_EXPLORATORY' if clearance and ((not remaining and prepared_bound) or (pair.get('preserve_pinned_legacy_clearance') and legacy_bound)) else 'REVIEW'
            refinement = native.get('refinements',{}).get(pair['pair_id'], {})
            elected_ids={r['run_id'] for r in elected}
            elected_models=[m for m in models if m.get('run_id') in elected_ids]
            qc_complete = completed and all(any(m.get('run_id')==r['run_id'] for m in elected_models) for r in elected) and all(m.get('probe_status') == 'COMPLETED' and m.get('evidence_valid') is True for m in elected_models)
            if completed and qc_complete and refinement.get('status') in ('COMPLETED', 'NOT_APPLICABLE'):
                closeout = 'COMPUTED_WITH_ELIGIBLE_POSES' if any(m['scientific_quality']=='ELIGIBLE_FOR_FURTHER_VALIDATION' for m in elected_models) else 'COMPUTED_NO_ELIGIBLE_POSES'
            else:
                closeout = 'NOT_CLOSED'
            screened_repeats = [j for j in jobs if j['status'] in (
                'WAITING_SCREEN_GATE','SCREEN_REVIEW','DEFERRED_AFTER_SCREEN')]
            screening = ({
                'seed':min(j['seed'] for j in jobs if j['pair_id']==screened_repeats[0]['pair_id']),
                'followup':[{k:j.get(k) for k in ('seed','status','error')} for j in screened_repeats],
            } if screened_repeats else None)
            rows.append({**pair, 'preparation_status': preparation, 'admission_status': admission,
                         'execution_status': execution, 'quality_counts': quality, 'closeout_status': closeout,
                         'completed_independent_seeds': sorted(done), 'required_independent_seeds': sorted(seeds),
                         'repeat_groups':[{'fingerprint':k,'complete_seeds':sorted({r['seed'] for r in v}),'run_ids':[r['run_id'] for r in v]} for k,v in groups.items()],
                         'blockers': [{'task_id':t['task_id'], 'status':t['status'], 'next_action':t['record'].get('next_action') or t.get('next_action')} for t in remaining],
                         'runs': runs, 'jobs':jobs, 'site_preview':site_previews.get(pair['pair_id']), 'screening':screening,
                         'clearance': clearance, 'score_count': sum(r.get('terminal_score_count',0) for r in runs),
                         'pose_count': len(models), 'QC_complete': qc_complete,'refinement_summary':refinement})
        counts = dict(Counter(x['execution_status'] for x in rows))
        return {'campaign_id': self.id, 'generated_epoch': time.time(), 'pairs': rows, 'preparation_tasks': tasks,
                'summary': {'total_pairs':len(rows), 'candidate_count':len({p['candidate_id'] for p in rows}),
                    'target_count':len({p['target_id'] for p in rows}), 'execution_counts':counts,
                    'admitted_pairs':sum(p['admission_status']=='ADMITTED_EXPLORATORY' for p in rows),
                    'closed_pairs':sum(p['closeout_status']!='NOT_CLOSED' for p in rows),
                    'project_complete':bool(rows) and all(p['closeout_status']!='NOT_CLOSED' for p in rows),
                    'score_count':sum(p['score_count'] for p in rows), 'pose_count':sum(p['pose_count'] for p in rows)},
                'formal_route_B':'UNCHANGED', 'activity_status':'UNVERIFIED', 'observation_fresh':fresh}


def active_campaign(runtime):
    runtime=Path(runtime).resolve();pointer=runtime/'state/research_campaigns/active.json'
    if not pointer.exists():
        return None
    value=json.loads(pointer.read_text(encoding='utf-8'))
    campaign=Campaign(runtime,value['campaign_id'])
    native_file=campaign.directory/'native_snapshot.json'
    observation_file=campaign.directory/'observation.json'
    native=json.loads(native_file.read_text(encoding='utf-8')) if native_file.exists() else None
    observation=json.loads(observation_file.read_text(encoding='utf-8')) if observation_file.exists() else None
    return campaign.project(native,observation)
