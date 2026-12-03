"""Durable bounded real engine execution; no output fabrication."""
import json,os,time,threading,socket
from pathlib import Path
from ..docking.engines.registry import engine_for,external_calculation
from ..docking.ppi import checked_input
from .store import BatchStore,LeaseLost
from .methods import budget

class Cancel:
 def __init__(self,store,batch,job=None):self.store=store;self.batch=batch;self.job=job
 def is_set(self):return self.store.job_cancelled(self.job) if self.job else self.store.cancelled(self.batch)

def reconcile(root,store):
 # Native run_id is bound as soon as progress reveals it. Do not blindly repeat
 # interrupted work when there may be an existing child/native calculation.
 for job in store.snapshot()['jobs']:
  if job['status']!='INTERRUPTED' or not job.get('run_id'):continue
  base=(Path(root)/'results/ppi_runs').resolve();file=(base/job['run_id']/'report.json').resolve()
  try:
   if not file.is_relative_to(base):raise ValueError('原生结果路径无效')
   if not file.exists():continue
   report=json.loads(file.read_text(encoding='utf-8'))
   with store.connection() as con:pair=json.loads(con.execute('SELECT data FROM job_inputs WHERE job_id=?',(job['job_id'],)).fetchone()[0])
   if report.get('run_id')!=job['run_id'] or report.get('input_sha256')!=pair['input_sha256']:raise ValueError('原生结果与排队结构指纹不一致，未复用')
   if report.get('status')=='COMPLETED':store.finish(job['job_id'],'COMPLETED',{'run_id':report['run_id'],'model_count':report.get('model_count'),'reconciled':True,'source':'native_report'})
  except (OSError,ValueError,KeyError,TypeError) as exc:store.finish(job['job_id'],'FAILED',{'error':str(exc),'run_id':job['run_id']})

def execute(root,runtime,batch_id,resources=None):
 resources=budget(resources or {});store=BatchStore(root);store.recover();reconcile(root,store)
 # Existing native runners may use their own processes and mutable startup files.
 # A per-study process lock prevents two web/CLI workers claiming unrelated jobs.
 lock=Path(root)/'state/batch_worker.lock'
 try:fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
 except FileExistsError:raise ValueError('已有批量工作进程或遗留锁；先核查其PID及原生计算再恢复')
 os.write(fd,json.dumps({'pid':os.getpid(),'host':socket.gethostname(),'started':time.time()}).encode());os.close(fd)
 try:
  if resources['workers']!=1:raise ValueError('当前验证过的WSL适配器限定1个组合并发；资源设置可保存但不以未经验证的并发运行')
  if external_calculation(root):raise ValueError('已有原生计算正在运行，请稍后恢复队列')
  while True:
   job=store.claim(batch_id,str(os.getpid()))
   if not job:break
   cancel=Cancel(store,batch_id,job['job_id']);pair=job['pair'];job_id=job['job_id'];owned={'owner':job['owner'],'attempt':job['attempt']};stop_heartbeat=threading.Event()
   def keep_lease(ident=job_id,event=stop_heartbeat):
    while not event.wait(30):
     try:store.heartbeat(ident,**owned)
     except LeaseLost:return
   heartbeat=threading.Thread(target=keep_lease,daemon=True);heartbeat.start()
   try:
    for role in ['candidate','receptor']:
     row,_=checked_input(root,pair[role+'_input_id'],role)
     if row['sha256']!=pair['input_sha256'][role]:raise ValueError('结构版本在排队后已变化')
    from ..science.admission import require_admission
    params=job['parameters']
    structures_only=(pair.get('admission_at_enqueue') or {}).get('basis')=='VALIDATED_PDB_INPUTS'
    admission=require_admission(root,pair['candidate_input_id'],pair['receptor_input_id'],job['engine'],params,structures_only=structures_only)
    engine=engine_for(root,runtime,job['engine'])
    if job['engine']=='haddock3_wsl' and params.get('ncores',4)>resources['cpu_limit']:raise ValueError('引擎CPU参数超出预算')
    request={**params,'mode':'EXPLORATORY_PPI','acknowledge_exploratory':True,'structures_only':structures_only,
             'candidate_input_id':pair['candidate_input_id'],'receptor_input_id':pair['receptor_input_id']}
    initial={p.name for p in (Path(root)/'results/ppi_runs').glob('*')}
    def progress(value):
     store.heartbeat(job_id,value,**owned)
     if value.get('run_id'):store.bind_run(job_id,value['run_id'],**owned)
     else:
      new=[p.name for p in (Path(root)/'results/ppi_runs').glob('*') if p.name not in initial]
      if len(new)==1:store.bind_run(job_id,new[0],**owned)
    result=engine.run(request,cancel=cancel,progress=progress)
    status='COMPLETED' if result.get('status')=='COMPLETED' else 'CANCELLED' if result.get('status')=='CANCELLED' else 'FAILED'
    result={key:result[key] for key in ['run_id','replicate_run_ids','replicate_results','model_count','status','error','analysis_id','quality_analysis','warning'] if key in result}
    result['scope']='真实引擎输出；计算完成不等于完整质控或界面支持'
    result['scientific_admission']=admission
    store.finish(job_id,status,result,**owned)
   except LeaseLost:raise
   except Exception as exc:
    with store.connection() as con:bound_run=con.execute('SELECT run_id FROM jobs WHERE job_id=?',(job_id,)).fetchone()[0]
    store.finish(job_id,'FAILED',{'error':str(exc),'run_id':bound_run,'execution_status':'FAILED' if bound_run else 'NOT_EXECUTED'},**owned)
   finally:stop_heartbeat.set();heartbeat.join(timeout=2)
 finally:
  lock.unlink(missing_ok=True)
 return store.snapshot()
