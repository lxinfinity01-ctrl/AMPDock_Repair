"""Read-only host and Linux cgroup resource inspection."""
import os
import platform
import shutil
import sys
from pathlib import Path
from .core import now

def _read(path):
    try: return Path(path).read_text().strip()
    except OSError: return None

def inspect(root, proc=Path("/proc"), cgroup=Path("/sys/fs/cgroup")):
    disk = shutil.disk_usage(root)
    info = {"checked_at": now(), "platform": platform.platform(), "python": sys.version,
      "python_executable": sys.executable, "cwd": str(Path.cwd()), "project_root": str(Path(root).resolve()),
      "logical_cpus": os.cpu_count(), "disk_total_bytes": disk.total, "disk_available_bytes": disk.free,
      "container_indicators": [], "cgroup": {}, "ubuntu_verified": False}
    if os.name == "nt":
        import ctypes
        class Memory(ctypes.Structure):
            _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [(n,ctypes.c_ulonglong) for n in ["total","available","page_total","page_available","virtual_total","virtual_available","extended"]]
        mem = Memory(); mem.length = ctypes.sizeof(mem)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(mem)):
            info.update(memory_total_bytes=mem.total, memory_available_bytes=mem.available)
        info["ubuntu_note"] = "Windows host; Ubuntu execution and Linux quotas are unverified"
    else:
        release = _read("/etc/os-release") or ""
        info["ubuntu_verified"] = 'ID=ubuntu' in release or 'ID="ubuntu"' in release
        info["os_release"] = release
        memory = _read(proc / "meminfo") or ""
        parsed = {line.split(":")[0]: int(line.split()[1])*1024 for line in memory.splitlines() if line.split()[1].isdigit()}
        info.update(memory_total_bytes=parsed.get("MemTotal"), memory_available_bytes=parsed.get("MemAvailable"))
        info["swap_counters"] = {line.split()[0]:int(line.split()[1]) for line in (_read(proc/"vmstat") or "").splitlines() if line.startswith(("pswpin ","pswpout "))}
        membership = _read(proc / "self/cgroup") or ""
        info["cgroup_membership"] = membership
        if Path("/.dockerenv").exists(): info["container_indicators"].append("/.dockerenv")
        if any(v in membership for v in ("docker", "kubepods", "containerd", "lxc")):
            info["container_indicators"].append("cgroup membership")
        relative = next((line.split(":",2)[2].lstrip("/") for line in membership.splitlines() if line.startswith("0::")), "")
        bases = [cgroup]
        if relative and ".." not in Path(relative).parts:
            cursor = cgroup / relative
            while cursor != cgroup:
                bases.append(cursor); cursor = cursor.parent
        limits, cpus, available = [], [], []
        for base in bases:
            for name in ["memory.max", "memory.current", "cpu.max", "cpuset.cpus.effective"]:
                value = _read(base / name)
                if value is not None: info["cgroup"][str(base/name)] = value
            maximum, current = _read(base/"memory.max"), _read(base/"memory.current")
            if maximum and maximum.isdigit():
                limits.append(int(maximum))
                if current and current.isdigit(): available.append(max(0,int(maximum)-int(current)))
            cpuset=_read(base/"cpuset.cpus.effective")
            if cpuset:
                count=0
                for group in cpuset.split(","):
                    ends=group.split("-")
                    count+=int(ends[-1])-int(ends[0])+1
                if count>0: cpus.append(count)
            quota = (_read(base/"cpu.max") or "").split()
            if len(quota)==2 and quota[0].isdigit() and int(quota[1])>0: cpus.append(int(quota[0])/int(quota[1]))
        for name in ["memory.limit_in_bytes", "memory.usage_in_bytes"]:
            value = _read(cgroup/"memory"/name)
            if value: info["cgroup"][name] = value
        v1 = _read(cgroup/"memory/memory.limit_in_bytes")
        if v1 and v1.isdigit() and int(v1)<2**60:
            limits.append(int(v1)); used = _read(cgroup/"memory/memory.usage_in_bytes")
            if used and used.isdigit(): available.append(max(0,int(v1)-int(used)))
        quota, period = _read(cgroup/"cpu/cpu.cfs_quota_us"), _read(cgroup/"cpu/cpu.cfs_period_us")
        if quota and period and int(quota)>0: cpus.append(int(quota)/int(period))
        if hasattr(os,"sched_getaffinity"): cpus.append(len(os.sched_getaffinity(0)))
        if limits: info["cgroup_memory_limit_bytes"] = min(limits)
        if available: info["cgroup_memory_available_bytes"] = min(available)
        if cpus: info["cgroup_cpu_quota"] = min(cpus)
    info["effective_cpu_count"] = min(info["logical_cpus"] or 1, info.get("cgroup_cpu_quota", float("inf")))
    for label, names in {"effective_memory_total_bytes":["memory_total_bytes","cgroup_memory_limit_bytes"], "effective_memory_available_bytes":["memory_available_bytes","cgroup_memory_available_bytes"]}.items():
        values=[info[k] for k in names if info.get(k) is not None]; info[label]=min(values) if values else None
    return info
