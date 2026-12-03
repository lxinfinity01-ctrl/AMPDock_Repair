"""Run the existing Repair pipeline in a separate directory for each GUI job."""

import errno
import json
import os
import re
import shutil
import subprocess
import sys
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[1]
JOB_ROOT = ROOT / "gui_runs"
ENTRY = Path(__file__).with_name("launch.py")
JOB_ID = re.compile(r"[0-9a-f]{32}")
PENDING_SECONDS = 45
ACTIVE = {"pending", "running"}
LOG_DIR = Path("logs/combo_20261117")
RECEPTORS = {
    "MexB": "runs/blocker_audit_20261112/haddock_MexB/receptor.pdb",
    "YejM": "runs/blocker_audit_20261112/YejM/receptor.pdb",
}
CANDIDATES = {
    "148aa": "structures/candidates/148aa_A6KYH6/run_input_candidate.pdb",
    "170aa": "structures/candidates/170aa_A0A174V0N9/run_input_candidate.pdb",
    "286aa": "structures/candidates/286aa_A6L8X9/run_input_candidate.pdb",
}
SCRIPTS = ("run_combo.sh", "lightdock_run.py", "consensus_refine.py", "prodigy_score.py")


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def save_state(directory, state):
    draft = directory / "job.tmp"
    draft.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")
    for _ in range(3):
        try:
            draft.replace(directory / "job.json")
            return
        except PermissionError:
            time.sleep(0.025)
    draft.replace(directory / "job.json")


def read_state(directory):
    return json.loads((directory / "job.json").read_text(encoding="utf-8"))


def inputs_for(pair):
    candidate, target = pair.split("_", 1)
    return CANDIDATES[candidate], RECEPTORS[target]


def available_pairs():
    return [
        f"{candidate}_{target}"
        for candidate in CANDIDATES
        for target in RECEPTORS
        if all((ROOT / p).is_file() for p in inputs_for(f"{candidate}_{target}"))
    ]


def engine_command(directory, script, *args):
    if os.name != "nt":
        return ["bash", script, *args]
    command = ["wsl.exe"]
    for flag, variable in (("-d", "AMPDOCK_WSL_DISTRO"), ("-u", "AMPDOCK_WSL_USER")):
        if value := os.environ.get(variable):
            command.extend((flag, value))
    return [*command, "--cd", str(directory), "--exec", "bash", script, *args]


def decoded(raw):
    if b"\x00" in raw:
        return raw.decode("utf-16-le", errors="replace").lstrip("\ufeff").replace("\r\r", "\r")
    return raw.decode("utf-8", errors="replace")


def check_environment():
    try:
        result = subprocess.run(
            engine_command(ROOT, "./gui/engine_check.sh"),
            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=35,
        )
        detail = decoded(result.stdout).strip() or f"进程返回码为 {result.returncode}。"
        return {"ok": result.returncode == 0, "detail": detail[-4500:]}
    except subprocess.TimeoutExpired:
        return {"ok": False, "detail": "等待 WSL 或计算环境响应超时。"}
    except OSError as exc:
        return {"ok": False, "detail": str(exc)}


@contextmanager
def exclusive(path):
    """A process lock that is released if the worker exits unexpectedly."""
    with path.open("a+b") as file:
        if os.name == "nt":
            import msvcrt
            file.seek(0)
            try:
                msvcrt.locking(file.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError as exc:
                if exc.errno in {errno.EACCES, errno.EAGAIN, errno.EDEADLK}:
                    raise BlockingIOError("已有任务正在提交或运行。") from exc
                raise
        else:
            import fcntl
            fcntl.flock(file.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def has_worker():
    if not JOB_ROOT.is_dir():
        return False
    try:
        with exclusive(JOB_ROOT / "compute.lock"):
            return False
    except BlockingIOError:
        return True


def list_jobs():
    if not JOB_ROOT.is_dir():
        return []
    alive = has_worker()
    records = []
    for directory in JOB_ROOT.iterdir():
        if not JOB_ID.fullmatch(directory.name) or not directory.is_dir():
            continue
        try:
            state = read_state(directory)
        except (OSError, ValueError):
            continue
        age = time.time() - (directory / "job.json").stat().st_mtime
        if state["state"] in ACTIVE and not alive and age > PENDING_SECONDS:
            state = {**state, "state": "interrupted", "detail": "计算进程已退出，保留现有日志。"}
        records.append(state)
    return sorted(records, key=lambda record: record["submitted"], reverse=True)


def submit(pair):
    if pair not in available_pairs():
        raise ValueError("这个组合缺少已登记的运行输入。")
    JOB_ROOT.mkdir(exist_ok=True)
    with exclusive(JOB_ROOT / "submit.lock"):
        if has_worker() or any(record["state"] in ACTIVE for record in list_jobs()):
            raise BlockingIOError("已有任务正在运行，请等待当前任务结束。")
        job_id = uuid4().hex
        directory = JOB_ROOT / job_id
        directory.mkdir()
        state = {"id": job_id, "pair": pair, "submitted": timestamp(),
                 "state": "pending", "detail": "正在启动计算进程。"}
        save_state(directory, state)
        options = ({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW}
                   if os.name == "nt" else {"start_new_session": True})
        try:
            with (directory / "worker.log").open("ab") as log:
                subprocess.Popen(
                    [sys.executable, "-B", str(ENTRY), "--worker", job_id],
                    cwd=ROOT, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                    **options,
                )
        except OSError as exc:
            save_state(directory, {**state, "state": "failed", "detail": str(exc)})
            raise
    return state


def run_worker(job_id):
    if not JOB_ID.fullmatch(job_id):
        return 2
    directory = JOB_ROOT / job_id
    state = read_state(directory)

    def update(status, detail):
        save_state(directory, {**state, "state": status, "detail": detail, "updated": timestamp()})

    try:
        with exclusive(JOB_ROOT / "compute.lock"):
            if state["state"] != "pending":
                return 2
            update("running", "检查计算环境。")
            env = check_environment()
            if not env["ok"]:
                update("failed", env["detail"])
                return 1

            pair = state["pair"]
            for relative in (*SCRIPTS, *inputs_for(pair)):
                copied = directory / relative
                copied.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT / relative, copied)

            update("running", "正在运行 Repair 流程。")
            with (directory / "pipeline.log").open("wb") as log:
                result = subprocess.run(
                    engine_command(directory, "./run_combo.sh", pair),
                    cwd=directory, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                )
            if result.returncode:
                update("failed", f"计算进程退出，返回码为 {result.returncode}。请查看任务日志。")
                return 1

            from catalog import score_rows
            scores = score_rows(directory)
            if not any(row["pose"] and row["qc"] for row in scores):
                update("failed", "脚本已退出，未生成可登记的构象、质控和评分表。")
                return 1
            if not any(row["delta_g"] is not None for row in scores):
                update("partial", "已生成构象和质控，PRODIGY 未返回有效评分。")
                return 0
            update("completed", "脚本已结束，构象、质控和预测评分可查看。")
            return 0
    except (OSError, KeyError, ValueError) as exc:
        update("failed", str(exc))
        return 1


def job_logs(directory, pair):
    files = [directory / "worker.log", directory / "pipeline.log"]
    for stage in ("setup", "sample", "export", "cluster", "collect", "step5"):
        files.append(directory / LOG_DIR / f"{pair}.{stage}.log")
    files.append(directory / LOG_DIR / "prodigy_all.log")
    logs = []
    for file in files:
        if not file.is_file() or not file.stat().st_size:
            continue
        with file.open("rb") as stream:
            stream.seek(max(0, file.stat().st_size - 5000))
            snippet = decoded(stream.read())
        logs.append({"name": file.name, "text": snippet})
    return logs
