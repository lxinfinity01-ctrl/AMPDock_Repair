"""Transactional campaign queue. Native artifacts live once in their engine directories."""
import json,sqlite3,time,secrets
from contextlib import contextmanager
from pathlib import Path
from ..utils.core import digest,now

SCHEMA='''
CREATE TABLE IF NOT EXISTS pairs(pair_id TEXT PRIMARY KEY,data TEXT NOT NULL,updated_at TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS batches(batch_id TEXT PRIMARY KEY,fingerprint TEXT UNIQUE NOT NULL,engine TEXT NOT NULL,parameters TEXT NOT NULL,created_at TEXT NOT NULL,cancelled INTEGER NOT NULL DEFAULT 0);
CREATE TABLE IF NOT EXISTS jobs(job_id TEXT PRIMARY KEY,batch_id TEXT NOT NULL,pair_id TEXT NOT NULL,fingerprint TEXT UNIQUE NOT NULL,status TEXT NOT NULL,attempt INTEGER NOT NULL DEFAULT 0,owner TEXT,lease REAL,result TEXT,run_id TEXT,updated_at TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS attempts(job_id TEXT NOT NULL,attempt INTEGER NOT NULL,status TEXT NOT NULL,started_at TEXT NOT NULL,ended_at TEXT,result TEXT,PRIMARY KEY(job_id,attempt));
CREATE TABLE IF NOT EXISTS discovery(id TEXT PRIMARY KEY,status TEXT NOT NULL,data TEXT NOT NULL,updated_at TEXT NOT NULL);
CREATE INDEX IF NOT EXISTS jobs_batch_status ON jobs(batch_id,status);
CREATE TABLE IF NOT EXISTS batch_jobs(batch_id TEXT NOT NULL,job_id TEXT NOT NULL,PRIMARY KEY(batch_id,job_id));
INSERT OR IGNORE INTO batch_jobs SELECT batch_id,job_id FROM jobs;
CREATE TABLE IF NOT EXISTS batch_labels(batch_id TEXT PRIMARY KEY,purpose TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS job_inputs(job_id TEXT PRIMARY KEY,data TEXT NOT NULL);
INSERT OR IGNORE INTO job_inputs SELECT j.job_id,p.data FROM jobs j JOIN pairs p USING(pair_id);
CREATE TABLE IF NOT EXISTS job_parameters(job_id TEXT PRIMARY KEY,data TEXT NOT NULL);
PRAGMA user_version=5;
'''
class LeaseLost(ValueError):
 pass

class BatchStore:
 def __init__(self,root):
  self.file=Path(root)/'state/batch_docking.sqlite';self.file.parent.mkdir(exist_ok=True,parents=True)
  with self.connection() as con:con.executescript(SCHEMA)
 @contextmanager
 def connection(self):
  con=sqlite3.connect(self.file,timeout=20);con.row_factory=sqlite3.Row
  try:yield con;con.commit()
  except:con.rollback();raise
  finally:con.close()
 def sync(self,rows):
  with self.connection() as con:
   for row in rows:con.execute('INSERT OR REPLACE INTO pairs VALUES(?,?,?)',(row['pair_id'],json.dumps(row,ensure_ascii=False),now()))
 def enqueue(self,pairs,engine,parameters,purpose='PRODUCTION'):
  if purpose not in {'PRODUCTION','SMOKE'}:raise ValueError('Unknown batch purpose')
  if not isinstance(pairs,list) or not pairs or len(set(pairs))!=len(pairs):raise ValueError('请选择非重复组合')
  if engine not in {'lightdock_wsl','haddock3_wsl'}:raise ValueError('引擎未接入实际计算')
  selected=[]
  with self.connection() as con:
   for ident in pairs:
    row=con.execute('SELECT data FROM pairs WHERE pair_id=?',(ident,)).fetchone()
    if not row:raise ValueError('组合不存在')
    data=json.loads(row[0])
    if data['preparation_status']!='READY':raise ValueError('组合尚未就绪：'+data.get('reason',''))
    if data.get('recommended_engines') and engine not in data['recommended_engines']:raise ValueError('引擎不适用于此组合')
    from ..science.admission import require_admission
    structures_only=(data.get('scientific_admission') or {}).get('basis')=='VALIDATED_PDB_INPUTS'
    decision=require_admission(self.file.parent.parent,data['candidate_input_id'],data['receptor_input_id'],engine,parameters,structures_only=structures_only)
    selected.append({**data,'admission_at_enqueue':decision})
   expanded=[]
   for row in selected:
    count=parameters.get('replicates',1)
    if engine=='lightdock_wsl' and count>1:
     from ..docking.sampling import sampling_parameters,repeat_parameters
     plan=sampling_parameters(parameters);plan['replicate_group']='campaign_'+digest({'pair':row['pair_id'],'inputs':row['input_sha256'],'parameters':parameters})[:24]
     configs=[repeat_parameters(plan,index) for index in range(count)]
    else:configs=[parameters]
    for config in configs:expanded.append((row,config))
   fingerprints=[digest({'pair':r['pair_id'],'inputs':r['input_sha256'],'engine':engine,'parameters':config,'purpose':purpose}) for r,config in expanded]
   fingerprint=digest({'jobs':sorted(fingerprints),'purpose':purpose});existing=con.execute('SELECT batch_id FROM batches WHERE fingerprint=?',(fingerprint,)).fetchone()
   if existing:return {'batch_id':existing[0],'reused':True}
   ident='batch_'+now().replace(':','').replace('.','')+'_'+secrets.token_hex(4)
   con.execute('INSERT INTO batches VALUES(?,?,?,?,?,0)',(ident,fingerprint,engine,json.dumps(parameters),now()))
   con.execute('INSERT INTO batch_labels VALUES(?,?)',(ident,purpose))
   reused=[]
   for (row,config),fp in zip(expanded,fingerprints):
    old=con.execute('SELECT job_id FROM jobs WHERE fingerprint=?',(fp,)).fetchone()
    if not old and purpose=='PRODUCTION':
     legacy=digest({'pair':row['pair_id'],'inputs':row['input_sha256'],'engine':engine,'parameters':config})
     old=con.execute("SELECT j.job_id FROM jobs j JOIN batch_labels l ON l.batch_id=j.batch_id WHERE j.fingerprint=? AND j.status='COMPLETED' AND l.purpose='PRODUCTION'",(legacy,)).fetchone()
    if old:
     reused.append(old[0]);con.execute('INSERT INTO batch_jobs VALUES(?,?)',(ident,old[0]));continue
    con.execute('INSERT INTO jobs VALUES(?,?,?,?,?,0,NULL,NULL,NULL,NULL,?)',('job_'+fp[:24],ident,row['pair_id'],fp,'PENDING',now()))
    con.execute('INSERT INTO batch_jobs VALUES(?,?)',(ident,'job_'+fp[:24]))
    con.execute('INSERT INTO job_parameters VALUES(?,?)',('job_'+fp[:24],json.dumps(config)))
    con.execute('INSERT INTO job_inputs VALUES(?,?)',('job_'+fp[:24],json.dumps(row,ensure_ascii=False)))
  return {'batch_id':ident,'reused_job_ids':reused,'reused':False}
 def claim(self,batch,owner,lease_seconds=120):
  with self.connection() as con:
   con.execute('BEGIN IMMEDIATE');b=con.execute('SELECT * FROM batches WHERE batch_id=?',(batch,)).fetchone()
   if not b or b['cancelled']:return None
   j=con.execute("SELECT jobs.* FROM jobs JOIN batch_jobs USING(job_id) WHERE batch_jobs.batch_id=? AND status='PENDING' ORDER BY job_id LIMIT 1",(batch,)).fetchone()
   if not j:return None
   attempt=j['attempt']+1;con.execute("UPDATE jobs SET status='RUNNING',attempt=?,owner=?,lease=?,result=NULL,run_id=NULL,updated_at=? WHERE job_id=?",(attempt,owner,time.time()+lease_seconds,now(),j['job_id']))
   con.execute("INSERT INTO attempts VALUES(?,?,'RUNNING',?,NULL,NULL)",(j['job_id'],attempt,now()))
   pair=json.loads(con.execute('SELECT data FROM job_inputs WHERE job_id=?',(j['job_id'],)).fetchone()[0])
   return {**dict(j),'run_id':None,'result':None,'status':'RUNNING','attempt':attempt,'engine':b['engine'],'parameters':json.loads((con.execute('SELECT data FROM job_parameters WHERE job_id=?',(j['job_id'],)).fetchone() or [b['parameters']])[0]),'pair':pair,'owner':owner}
 def _owned(self,con,job,owner,attempt,statuses=('RUNNING',)):
  j=con.execute('SELECT * FROM jobs WHERE job_id=?',(job,)).fetchone()
  if not j or j['status'] not in statuses or (owner is not None and (j['owner']!=owner or j['attempt']!=attempt)):raise LeaseLost('任务租约/尝试已变化，拒绝过期worker写回')
  return j
 def heartbeat(self,job,progress=None,*,owner=None,attempt=None):
  with self.connection() as con:
   con.execute('BEGIN IMMEDIATE');self._owned(con,job,owner,attempt)
   con.execute('UPDATE jobs SET lease=?,updated_at=? WHERE job_id=?',(time.time()+120,now(),job))
   if progress:con.execute('UPDATE jobs SET result=? WHERE job_id=?',(json.dumps({'progress':progress},ensure_ascii=False),job))
 def bind_run(self,job,run,*,owner=None,attempt=None):
  with self.connection() as con:
   con.execute('BEGIN IMMEDIATE');self._owned(con,job,owner,attempt);con.execute('UPDATE jobs SET run_id=? WHERE job_id=?',(run,job))
 def finish(self,job,status,result,*,owner=None,attempt=None):
  if status not in {'COMPLETED','FAILED','CANCELLED','INTERRUPTED'}:raise ValueError('未知执行状态')
  with self.connection() as con:
   con.execute('BEGIN IMMEDIATE');j=self._owned(con,job,owner,attempt,('RUNNING',) if owner is not None else ('RUNNING','INTERRUPTED'))
   value=json.dumps(result,ensure_ascii=False);con.execute('UPDATE jobs SET status=?,result=?,run_id=COALESCE(?,run_id),lease=NULL,updated_at=? WHERE job_id=?',(status,value,result.get('run_id'),now(),job));con.execute('UPDATE attempts SET status=?,ended_at=?,result=? WHERE job_id=? AND attempt=?',(status,now(),value,job,j['attempt']))
 def job_cancelled(self,job):
  with self.connection() as con:return not con.execute('SELECT 1 FROM batch_jobs m JOIN batches b USING(batch_id) WHERE m.job_id=? AND b.cancelled=0',(job,)).fetchone()
 def cancelled(self,batch):
  with self.connection() as con:
   row=con.execute('SELECT cancelled FROM batches WHERE batch_id=?',(batch,)).fetchone();return not row or bool(row[0])
 def cancel(self,batch):
  with self.connection() as con:con.execute('UPDATE batches SET cancelled=1 WHERE batch_id=?',(batch,));con.execute("UPDATE jobs SET status='CANCELLED',updated_at=? WHERE job_id IN (SELECT job_id FROM batch_jobs WHERE batch_id=?) AND status='PENDING' AND NOT EXISTS (SELECT 1 FROM batch_jobs m JOIN batches b ON m.batch_id=b.batch_id WHERE m.job_id=jobs.job_id AND b.cancelled=0)",(now(),batch))
 def retry(self,batch,include_interrupted=False):
  with self.connection() as con:
   con.execute('UPDATE batches SET cancelled=0 WHERE batch_id=?',(batch,));states=['FAILED','CANCELLED']+(['INTERRUPTED'] if include_interrupted else [])
   for status in states:con.execute("UPDATE jobs SET status='PENDING',owner=NULL,lease=NULL,updated_at=? WHERE job_id IN (SELECT job_id FROM batch_jobs WHERE batch_id=?) AND status=?",(now(),batch,status))
 def recover(self):
  with self.connection() as con:
   rows=con.execute("SELECT job_id,attempt FROM jobs WHERE status='RUNNING' AND lease<?",(time.time(),)).fetchall()
   for j in rows:
    con.execute("UPDATE jobs SET status='INTERRUPTED',owner=NULL,lease=NULL,updated_at=? WHERE job_id=?",(now(),j[0]));con.execute("UPDATE attempts SET status='INTERRUPTED',ended_at=? WHERE job_id=? AND attempt=?",(now(),j[0],j[1]))
  return len(rows)
 def attempts(self,job):
  with self.connection() as con:return [dict(r) for r in con.execute('SELECT * FROM attempts WHERE job_id=? ORDER BY attempt',(job,))]
 def discovery(self,ident,data):
  with self.connection() as con:con.execute('INSERT OR REPLACE INTO discovery VALUES(?,?,?,?)',(ident,data.get('status','RECORDED'),json.dumps(data,ensure_ascii=False),now()))
 def snapshot(self):
  with self.connection() as con:
   pairs=[json.loads(r[0]) for r in con.execute('SELECT data FROM pairs')];jobs=[dict(r) for r in con.execute('SELECT * FROM jobs ORDER BY updated_at DESC')];batches=[dict(r) for r in con.execute("SELECT b.*,COALESCE(l.purpose,'PRODUCTION') AS purpose FROM batches b LEFT JOIN batch_labels l USING(batch_id) ORDER BY created_at DESC")];discovery=[json.loads(r[0]) for r in con.execute('SELECT data FROM discovery')]
  for b in batches:
   with self.connection() as con:b['job_ids']=[r[0] for r in con.execute('SELECT job_id FROM batch_jobs WHERE batch_id=?',(b['batch_id'],))]
  counts={}
  for j in jobs:counts[j['status']]=counts.get(j['status'],0)+1;j['result']=json.loads(j['result']) if j['result'] else None
  return {'pairs':pairs,'jobs':jobs,'batches':batches,'discovery':discovery,'counts':counts}
