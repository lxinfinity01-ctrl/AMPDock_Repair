"""Run the configured ColabFold CPU environment in WSL for one study input."""

import fcntl
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def predict(work, runtime):
    python = runtime / 'colabfold-cpu-1.6.3/bin/python'
    weights = runtime / 'weights_monomer_only'
    params = weights / 'params'
    if (not python.is_file() or not (params / 'download_finished.txt').is_file() or
            not all((params / f'params_model_{i}_ptm.npz').is_file() for i in range(1, 6))):
        raise ValueError('WSL 的 ColabFold 环境或 AlphaFold2 权重缺失，请检查固定运行目录')

    profile = json.loads((work / 'profile.json').read_text(encoding='utf-8'))
    cpus = sorted(os.sched_getaffinity(0))[:4]
    os.sched_setaffinity(0, cpus)
    env = {**os.environ, 'JAX_PLATFORMS': 'cpu', 'CUDA_VISIBLE_DEVICES': '',
           'OMP_NUM_THREADS': str(len(cpus)), 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}
    command = [str(python), '-c', 'from colabfold.batch import main; main()',
               str(work / 'structure.fasta'), str(work / 'models'),
               '--model-type', 'alphafold2_ptm', '--msa-mode', profile['msa_mode'],
               '--host-url', 'http://127.0.0.1:9', '--data', str(weights),
               '--num-models', str(profile['models']), '--num-recycle', str(profile['recycles']),
               '--random-seed', str(profile['seed'])]
    stop = False

    def interrupt(_signum, _frame):
        nonlocal stop
        stop = True

    signal.signal(signal.SIGTERM, interrupt)
    signal.signal(signal.SIGINT, interrupt)
    with (runtime / '.prediction.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError('已有网页结构预测正在运行，请等待其结束') from error

        process = subprocess.Popen(command, env=env, start_new_session=True)
        try:
            while process.poll() is None:
                heartbeat = work / 'heartbeat'
                if stop or (work / 'cancel.requested').exists() or time.time()-heartbeat.stat().st_mtime > 90:
                    raise InterruptedError('已停止结构预测')
                time.sleep(1)
        finally:
            if process.poll() is None:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                except ProcessLookupError:
                    process.wait()
        if process.returncode:
            raise ValueError('ColabFold 计算失败（退出码 '+str(process.returncode)+'），请查看预测日志')


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    try:
        predict(folder, Path(sys.argv[2]))
    except (ValueError, OSError) as error:
        (folder / 'worker-error.txt').write_text(str(error), encoding='utf-8')
        raise SystemExit(str(error)) from error
