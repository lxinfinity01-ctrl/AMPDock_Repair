"""Register a local copy of the vendor's Windows Hex 8.0.0 distribution."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ampdock.docking.engines.hex_windows import EXAMPLES, EXE_SHA256, HexWindowsAdapter
from ampdock.utils.core import atomic_view, digest, initialize


def main():
    if sys.platform != "win32":
        raise SystemExit("Hex registration is supported on Windows.")
    adapter = HexWindowsAdapter(ROOT)
    home = adapter.home.resolve()
    if not home.is_relative_to(ROOT):
        raise SystemExit("The Hex installation must be inside the local workbench.")
    executable = "exe/hex8.0.0.exe"
    names = {executable, "data/startup_v5.mac"}
    names.update("examples/" + name for example in EXAMPLES.values() for name in example["files"])
    hashes = {}
    for name in sorted(names):
        file = (home / name).resolve()
        if not file.is_relative_to(home) or not file.is_file():
            raise SystemExit(f"Missing vendor installation file: {name}")
        hashes[name] = digest(file.read_bytes())
    if hashes[executable] != EXE_SHA256:
        raise SystemExit("The installed executable does not match the verified Windows release.")
    initialize(ROOT, allow_existing=True)
    state = ROOT / "state/engines/hex_windows.json"
    state.parent.mkdir(parents=True, exist_ok=True)
    atomic_view(state, json.dumps({"engine_id": adapter.engine_id, "version": "8.0.0", "files": hashes}, indent=2))
    print(adapter.check_installation()["status"])


if __name__ == "__main__":
    main()
