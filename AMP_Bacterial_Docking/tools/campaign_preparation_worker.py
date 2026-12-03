import sys,os,json,time,traceback
from pathlib import Path
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'src'))
from ampdock.batch.campaign import Campaign
from ampdock.batch.preparation import execute_task
from ampdock.utils.core import atomic_view
campaign=Campaign(root,sys.argv[1] if len(sys.argv)>1 else 'full32_20261104');output=root/'docs/campaign_execution_20261104'
lock=output/'preparation_worker.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.write(fd,str(os.getpid()).encode());os.close(fd)
try:
    progress=[]
    while True:
        tasks=campaign.tasks();todo=[t for t in tasks if t['status']=='QUEUED' and not t['waiting_for']]
        if not todo:break
        task=todo[0]
        available=next(int(x.split()[1])*1024 for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:'))
        if available<8*1024**3 or os.cpu_count()<12:
            atomic_view(output/'preparation_resource_hold.json',json.dumps({'available_memory':available,'cpus':os.cpu_count(),'status':'RESOURCE_HOLD'}));break
        result=execute_task(campaign,task);progress.append({'task_id':task['task_id'],'status':result['status'],'next_action':result.get('next_action')})
        from ampdock.batch.campaign_queue import reconcile
        bridge=reconcile(campaign,Path('/home/ampdock/ampdock_campaigns/phase4_exploratory_20261103/results.sqlite'))
        atomic_view(output/'queue_reconciliation.json',json.dumps(bridge,indent=2))
        atomic_view(output/'preparation_progress.json',json.dumps({'tasks_executed':len(progress),'tasks':progress},ensure_ascii=False,indent=2))
finally:lock.unlink(missing_ok=True)
