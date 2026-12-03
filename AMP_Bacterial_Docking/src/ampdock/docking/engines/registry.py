"""Engine dispatch with a backward-compatible LightDock default."""
import json,time
from pathlib import Path
from datetime import datetime,timezone
from .lightdock_wsl import LightDockWSLAdapter
from .haddock_wsl import HADDOCK3WSLAdapter
LIGHTDOCK='lightdock_wsl'
HADDOCK='haddock3_wsl'

def engine_for(root,runtime_root=None,engine_id=None,run_id=None):
    if run_id:
        from ...analysis.service import run_directory
        _,report,_=run_directory(root,run_id)
        actual=report.get('engine_id',LIGHTDOCK)
        if engine_id and engine_id!=actual:raise ValueError('所选引擎与运行记录不一致')
        engine_id=actual
    engine_id=engine_id or LIGHTDOCK
    if engine_id==LIGHTDOCK:return LightDockWSLAdapter(root,runtime_root)
    if engine_id==HADDOCK:return HADDOCK3WSLAdapter(root,runtime_root)
    raise ValueError('未知对接引擎：'+str(engine_id))

def engine_states(root,runtime_root=None):
    return {key:{**engine_for(root,runtime_root,key).check_installation(),'engine_id':key,'name':'LightDock' if key==LIGHTDOCK else 'HADDOCK3'} for key in (LIGHTDOCK,HADDOCK)}

def external_calculation(root):
    root=Path(root)
    for report_file in (root/'results/ppi_runs').glob('*/report.json'):
        try:
            report=json.loads(report_file.read_text());heartbeat=report_file.parent/'progress.json'
            if report.get('status')=='RUNNING' and time.time()-heartbeat.stat().st_mtime<180 and json.loads(heartbeat.read_text()).get('stage')=='RUNNING':
                return {'message':('HADDOCK3' if report.get('engine_id')==HADDOCK else '对接')+'任务正在运行，请等待或停止','run_id':report['run_id'],'file':str(report_file)}
        except (OSError,ValueError,KeyError,TypeError):continue
    for folder in (root/'results/model_validation').glob('qc_*'):
        heartbeat=folder/'supervisor_progress.json'
        if not (folder/'report.json').exists() and heartbeat.is_file() and time.time()-heartbeat.stat().st_mtime<120:
            return {'message':'独立成熟质控正在运行，请等待完成或取消','file':str(heartbeat),'status':'MATURE_QC'}
    for path in (Path(root)/'results').glob('validation_*/compute_status.json'):
        try:
            data=json.loads(path.read_text());stamp=datetime.fromisoformat(data['updated_at']).timestamp()
            if data.get('status') in {'RUNNING','NATIVE_DOCKING','REPRESENTATIVE_QC','REVIEWING','SAMPLING','MINIMIZING','MOLPROBITY'} and time.time()-stamp<180:
                return {'message':'LightDock补充验证仍在运行，请等待完成','file':str(path),'status':data['status']}
        except (OSError,ValueError,KeyError,TypeError):continue
    return None
