"""Bounded mature QC worker and scoped supervisor cancellation."""
import sys,os,json,signal
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from ampdock.analysis.model_qc import worker
if __name__=='__main__':
 if sys.argv[1]=='--stop':
  work=Path(sys.argv[2]).resolve();state=json.loads((work/'worker_state.json').read_text(encoding="utf-8"));pid=state['pid']
  command=Path('/proc')/str(pid)/'cmdline'
  if state.get('group_leader') and command.exists() and str(work).encode() in command.read_bytes():os.killpg(pid,signal.SIGTERM)
 else:
  work=Path(sys.argv[1]).resolve()
  if os.name!='nt':
   try:os.setsid()
   except PermissionError:pass
  (work/'worker_state.json').write_text(json.dumps({'pid':os.getpid(),'group_leader':os.name!='nt' and os.getpgrp()==os.getpid()}))
  value=worker(work,ROOT);print(json.dumps({k:v for k,v in value.items() if k!='models'}),flush=True)
