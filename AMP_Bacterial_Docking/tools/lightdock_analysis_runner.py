"""Reconstruct shortlisted native poses in a separate analysis directory."""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

work=Path(sys.argv[1]).resolve()
selection=json.loads((work/'selection.json').read_text())
commands=[]
def progress(stage,**extra):
    value={'stage':stage,**extra}
    temporary=work/'progress.tmp';temporary.write_text(json.dumps(value));temporary.replace(work/'progress.json')
try:
    for swarm in sorted({r['swarm'] for r in selection}):
        if (work/'cancel.requested').exists():raise InterruptedError('分析已停止')
        rows=[r for r in selection if r['swarm']==swarm]
        if all((work/r['file']).exists() for r in rows):continue
        args=[str(Path(sys.executable).parent/'lgd_generate_conformations.py'),
          '../receptor.pdb','../ligand.pdb','selected.out',str(len(rows)),'--setup','../setup.json']
        commands.append({'argv':args,'swarm':swarm})
        (work/'export_commands.json').write_text(json.dumps(commands,indent=2))
        progress('model_export',swarm=swarm)
        with (work/f'export_swarm_{swarm}.log').open('wb') as output:
            process=subprocess.Popen(args,cwd=work/f'swarm_{swarm}',stdout=output,stderr=subprocess.STDOUT,start_new_session=True)
            start=time.monotonic()
            try:
                while process.poll() is None:
                    if (work/'cancel.requested').exists():raise InterruptedError('分析已停止')
                    if time.monotonic()-start>300:raise TimeoutError('构象导出超时')
                    time.sleep(.3)
                if process.returncode:raise RuntimeError('构象导出失败')
            finally:
                if process.poll() is None:
                    os.killpg(process.pid,signal.SIGTERM)
                    try:process.wait(timeout=5)
                    except subprocess.TimeoutExpired:os.killpg(process.pid,signal.SIGKILL);process.wait()
        if not all((work/r['file']).exists() for r in rows):raise ValueError('导出文件不完整')
    progress('EXPORTED')
except InterruptedError as e:progress('CANCELLED',error=str(e));sys.exit(2)
except Exception as e:progress('FAIL',error=str(e));sys.exit(1)
