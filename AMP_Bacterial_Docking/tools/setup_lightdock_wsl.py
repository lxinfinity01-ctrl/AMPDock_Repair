"""Install or register the local LightDock engine using official example files."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ampdock.docking.engines.lightdock_wsl import DISTRO, PYTHON, linux_path
from ampdock.utils.core import atomic_view, digest, initialize, now


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example_directory", type=Path)
    parser.add_argument("--install", action="store_true", help="install into the named WSL distribution")
    args = parser.parse_args()
    example = args.example_directory.resolve()
    sources = {name: (example / name).read_bytes() for name in ("2UUY_rec.pdb", "2UUY_lig.pdb")}
    if any(not any(line.startswith(b"ATOM  ") for line in content.splitlines()) for content in sources.values()):
        parser.error("expected the two official example PDB files")

    if args.install:
        installer = linux_path(ROOT / "tools/install_lightdock.sh")
        subprocess.run(["wsl.exe", "-d", DISTRO, "-u", "root", "--exec", "/bin/sh", installer], check=True)
    result = subprocess.run(
        ["wsl.exe", "-d", DISTRO, "-u", "ampdock", "--exec", PYTHON, "-m", "pip", "freeze"],
        capture_output=True, text=True, check=True, timeout=30,
    )
    packages = result.stdout.splitlines()
    if not any(line.lower() == "lightdock==0.9.4" for line in packages):
        parser.error("the WSL environment must have LightDock 0.9.4 installed")

    initialize(ROOT, allow_existing=True)
    relative = Path("results/engine_reference/lightdock_official")
    directory = ROOT / relative
    directory.mkdir(parents=True, exist_ok=True)
    for name, content in sources.items():
        path = directory / name
        if path.exists():
            if path.read_bytes() != content:
                raise ValueError(f"Official example already exists with different contents: {path}")
        else:
            with path.open("xb") as output:
                output.write(content)

    record = {
        "distro": DISTRO, "python": PYTHON, "version": "0.9.4",
        "example_directory": relative.as_posix(),
        "example_sha256": {name: digest(content) for name, content in sources.items()},
        "packages": packages,
    }
    state = ROOT / "state/engines/lightdock_wsl.json"
    if state.is_file():
        current = json.loads(state.read_text(encoding="utf-8"))
        if all(current.get(key) == value for key, value in record.items()):
            return
    state.parent.mkdir(parents=True, exist_ok=True)
    atomic_view(state, json.dumps({**record, "installed_at": now(), "verified_example_report": None}, indent=2))
    print("LightDock registered. Open the web workbench and run its official validation.")


if __name__ == "__main__":
    main()
