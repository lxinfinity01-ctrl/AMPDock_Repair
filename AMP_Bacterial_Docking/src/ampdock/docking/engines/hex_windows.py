"""Verified Windows Hex launcher, restricted to unmodified vendor examples.

Research execution stays gated until exported models can be validated. A zero
exit code or a score table alone is deliberately not a docking PASS.
"""
import json
import math
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

from .base import EngineAdapter, EngineUnavailable
from ...utils.core import audit, csv_text, digest, now, uid, write_new, atomic_view

EXE_SHA256 = "bfe0f7de7be113155204816237917cecec9d7284e509ecba0a3620f2c1f349d3"
EXAMPLES = {
    "2ptc": {"label": "2PTC · 胰蛋白酶 / 抑制剂", "macro": "dock_2ptc.mac",
        "files": ["dock_2ptc.mac", "2ptc.mac", "2ptc_e.pdb", "2ptc_i.pdb", "2ptc.pdb"]},
    "3hfl_fv": {"label": "3HFL · 抗体 Fv / 溶菌酶", "macro": "dock_3hfl_fv_short.mac",
        "files": ["dock_3hfl_fv_short.mac", "3hfl_fv.mac", "3hfl_fv.pdb", "3hfl_ly.pdb", "3hfl.pdb", "3hfl.col"]},
}
SCORE_FIELDS = ["rank", "Etotal", "Eshape", "Eforce", "Eair", "vendor_reference_rms_angstrom"]


def parse_scores(text):
    """Parse the observed Hex 8.0.0 correlation-summary schema, not clusters."""
    if "Hex 8.0.0" not in text or "Hex stopping:" not in text:
        raise ValueError("Hex 日志不完整或版本不匹配")
    if "*Error*" in text:
        raise ValueError("Hex 报告了错误，即使退出码为 0 也不能记为成功")
    rows = []
    summary = False
    for line in text.splitlines():
        if re.search(r"\bSoln\s+Etotal\s+Eshape\s+Eforce\s+Eair", line):
            summary = True
            continue
        if not summary:
            continue
        fields = line.split()
        if not fields or set(line.strip()) <= {"-", " "}:
            if rows:
                break
            continue
        if not fields[0].isdigit():
            if rows:
                break
            continue
        if len(fields) < 7:
            raise ValueError("Hex 评分行不符合已验证格式")
        try:
            values = [float(v) for v in fields[1:6]]
            rank = int(fields[0])
        except ValueError as error:
            raise ValueError("Hex 评分行含无效数值") from error
        # The vendor filters this RMS summary, so native solution ranks have gaps.
        if not all(math.isfinite(v) for v in values) or rank < 1 or (rows and rank <= rows[-1]["rank"]):
            raise ValueError("Hex 评分含非有限值或排名顺序异常")
        rows.append(dict(zip(SCORE_FIELDS, [rank] + values)))
    if not rows:
        raise ValueError("未找到已验证格式的真实评分表")
    return rows


class HexWindowsAdapter(EngineAdapter):
    engine_id = "hex_windows"

    def __init__(self, root, runtime_root=None):
        self.root = Path(root).resolve()
        self.runtime_root = Path(runtime_root or root).resolve()
        self.home = self.runtime_root / "tools/hex-8.0.0-windows"

    def check_installation(self):
        result = {"engine_id": self.engine_id, "name": "Hex", "version": "8.0.0",
            "platform": "Windows x86 · CPU", "path": str(self.home), "installed": False,
            "status": "MISSING", "production_ready": False, "model_export_validated": False,
            "message": "尚未在本项目部署 Windows Hex",
            "examples": [{"id": k, "label": v["label"]} for k, v in EXAMPLES.items()]}
        if sys.platform != "win32":
            return {**result, "status": "UNSUPPORTED_PLATFORM", "message": "此适配器仅用于 Windows"}
        manifest_path = self.runtime_root / "state/engines/hex_windows.json"
        if not manifest_path.is_file():
            return result
        try:
            if not self.home.resolve().is_relative_to(self.runtime_root):
                raise ValueError("引擎目录不能位于当前项目之外")
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            expected_files = {"exe/hex8.0.0.exe", "data/startup_v5.mac"}
            expected_files.update("examples/" + f for example in EXAMPLES.values() for f in example["files"])
            hashes = manifest["files"]
            if not expected_files <= set(hashes):
                raise ValueError("部署清单缺少程序或官方示例")
            if hashes["exe/hex8.0.0.exe"] != EXE_SHA256:
                raise ValueError("程序与已核实的官方 Windows 文件不一致")
            for name, expected in hashes.items():
                file = (self.home / name).resolve()
                if not file.is_relative_to(self.home.resolve()) or not file.is_file():
                    raise ValueError("部署文件缺失或路径无效：" + name)
                if digest(file.read_bytes()) != expected:
                    raise ValueError("部署文件校验失败：" + name)
        except (OSError, ValueError, KeyError, TypeError) as error:
            return {**result, "status": "INTEGRITY_FAILED", "message": str(error)}
        return {**result, "installed": True, "status": "INSTALLED_TRIAL_ONLY",
            "message": "安装文件校验通过；可运行官方验证示例，正式研究任务尚未开放"}

    def validate_input(self, task):
        if task.get("mode") != "VENDOR_EXAMPLE" or task.get("example_id") not in EXAMPLES:
            return {"status": "NEEDS_REVIEW", "reason": "MODEL_EXPORT_UNVERIFIED: 正式模型导出与输入制备尚未验收"}
        installed = self.check_installation()
        return {"status": "VALID" if installed["installed"] else "ENGINE_UNAVAILABLE", "reason": installed["message"]}

    def prepare_input(self, task):
        checked = self.validate_input(task)
        if checked["status"] != "VALID":
            raise EngineUnavailable(checked["reason"])
        example = EXAMPLES[task["example_id"]]
        trial_id = uid("hextrial")
        work = self.root / "results/engine_trials" / trial_id
        (work / "input").mkdir(parents=True)
        (work / "cache").mkdir()
        sources = []
        for name in example["files"]:
            source = self.home / "examples" / name
            write_new(work / "input" / name, source.read_bytes())
            sources.append({"file": name, "source": str(source), "sha256": digest(source.read_bytes())})
        prepared = {**task, "trial_id": trial_id, "directory": str(work), "sources": sources,
            "macro": str(work / "input" / example["macro"]), "protocol": "vendor_constrained_bound_redocking",
            "label": example["label"], "threads": 1, "gpus": 0, "purpose": "SOFTWARE_VALIDATION_ONLY"}
        write_new(work / "inputs.json", json.dumps(prepared, ensure_ascii=False, indent=2))
        return prepared

    def run(self, task, cancel=None, progress=None, timeout=600):
        if task.get("mode") != "VENDOR_EXAMPLE" or task.get("example_id") not in EXAMPLES:
            raise EngineUnavailable("正式研究对接尚未开放")
        work = Path(task["directory"]).resolve()
        if not work.is_relative_to((self.root / "results/engine_trials").resolve()):
            raise ValueError("运行目录不属于当前项目")
        # Recheck original files immediately before launching any executable.
        if self.validate_input(task)["status"] != "VALID":
            raise EngineUnavailable("引擎部署文件校验未通过")
        if not 1 <= timeout <= 600:
            raise ValueError("官方示例运行上限为 600 秒")
        env = os.environ.copy()
        env.update(HEX_ROOT=str(self.home), HEX_DATA=str(self.home / "data"), HEX_PDB=str(work / "input"),
            HEX_MACROS=str(work / "input"), HEX_CACHE=str(work / "cache"), HEX_MESSAGES="0",
            HEX_STEREO="no", HEX_CPUS="1", HEX_GPUS="0", HEX_STARTUP=str(self.home / "data/startup_v5.mac"))
        env["PATH"] = str(self.home / "exe") + os.pathsep + env.get("PATH", "")
        command = [str(self.home / "exe/hex8.0.0.exe"), "-batch", "-stdout", "-noexec", "-ncpu", "1", "-ngpu", "0",
            "-e", task["macro"], "-l", "hex.log"]
        record = {**task, "command": command, "engine_id": self.engine_id, "engine_version": "8.0.0",
            "exe_sha256": EXE_SHA256, "started_at": now(), "status": "RUNNING", "research_task": False,
            "model_validation": "NOT_VALIDATED", "model_count": 0, "production_pass": False}
        report_path = work / "trial.json"
        atomic_view(report_path, json.dumps(record, ensure_ascii=False, indent=2))
        started = time.monotonic()
        process = None
        cancel = cancel or threading.Event()
        try:
            expected_macro = (work / "input" / EXAMPLES[task["example_id"]]["macro"]).resolve()
            if Path(task["macro"]).resolve() != expected_macro:
                raise ValueError("只能执行本次隔离目录中的官方示例宏")
            hashes = json.loads((self.root / "state/engines/hex_windows.json").read_text(encoding="utf-8"))["files"]
            expected_names = set(EXAMPLES[task["example_id"]]["files"])
            if {item["file"] for item in task["sources"]} != expected_names:
                raise ValueError("官方示例输入清单不匹配")
            for source in task["sources"]:
                expected = hashes["examples/" + source["file"]]
                staged = work / "input" / source["file"]
                if source["sha256"] != expected or digest(staged.read_bytes()) != expected:
                    raise ValueError("运行前官方示例输入校验失败")
            if cancel.is_set():
                raise InterruptedError("示例已停止")
            startup = None
            if sys.platform == "win32":
                startup = subprocess.STARTUPINFO()
                startup.dwFlags = subprocess.STARTF_USESHOWWINDOW
                startup.wShowWindow = 0
            with (work / "stdout.log").open("wb") as out, (work / "stderr.log").open("wb") as err:
                process = subprocess.Popen(command, cwd=work, env=env, stdin=subprocess.DEVNULL,
                    stdout=out, stderr=err, startupinfo=startup, shell=False)
                record["pid"] = process.pid
                atomic_view(report_path, json.dumps(record, ensure_ascii=False, indent=2))
                while process.poll() is None:
                    if cancel.is_set():
                        raise InterruptedError("示例已停止")
                    elapsed = time.monotonic() - started
                    if elapsed > timeout:
                        raise TimeoutError("示例超过运行时间上限")
                    if progress:
                        progress({"seconds": round(elapsed, 1), "message": "CPU 实算中 · 1 核 · 最长 600 秒",
                            "log_file": str((work / "hex.log").relative_to(self.root)).replace("\\", "/")})
                    cancel.wait(1)
                record["exit_code"] = process.returncode
            if record["exit_code"] != 0:
                raise RuntimeError("Hex 返回非零退出码：" + str(record["exit_code"]))
            for source in task["sources"]:
                if digest((work / "input" / source["file"]).read_bytes()) != source["sha256"]:
                    raise ValueError("示例输入在计算期间发生变化")
            parsed = self.parse_output(task)
            record.update(status="COMPUTED_EXPORT_PENDING", scores=parsed[:20], score_count=len(parsed),
                score_table_scope="VENDOR_FILTERED_LOG_SUMMARY",
                warning="真实计算已结束；模型导出与结构验收未完成，不能标记为正式对接 PASS。")
            write_new(work / "raw_scores.csv", csv_text(parsed, SCORE_FIELDS))
        except Exception as error:
            if process is not None and process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait(timeout=5)
            record.update(status="CANCELLED" if isinstance(error, InterruptedError) else "FAIL", error=str(error))
            if process is not None:
                record["exit_code"] = process.returncode
        record.update(ended_at=now(), seconds=round(time.monotonic() - started, 3))
        record["files"] = [str(f.relative_to(self.root)).replace("\\", "/") for f in work.iterdir()
            if f.is_file() and f.suffix in {".json", ".csv", ".log"}]
        atomic_view(report_path, json.dumps(record, ensure_ascii=False, indent=2))
        audit(self.root, "hex_vendor_trial", {"trial_id": task["trial_id"], "status": record["status"], "research_task": False})
        return record

    def parse_output(self, task):
        return parse_scores((Path(task["directory"]) / "hex.log").read_text(encoding="utf-8", errors="replace"))

    def validate_output(self, task):
        return {"valid": False, "reason": "MODEL_EXPORT_UNVERIFIED", "message": "评分表不能代替已验收的坐标模型"}

    def trials(self):
        rows = []
        for file in sorted((self.root / "results/engine_trials").glob("*/trial.json"), reverse=True):
            try:
                row = json.loads(file.read_text(encoding="utf-8"))
                if row.get("engine_id") == self.engine_id:
                    row["report_file"] = str(file.relative_to(self.root)).replace("\\", "/")
                    rows.append(row)
            except (ValueError, OSError):
                continue
        return rows[:30]
