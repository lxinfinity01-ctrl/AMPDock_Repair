"""Double-click launcher: reuse this project's UI, or choose a free local port."""
import json
import socket
import sys
import webbrowser
from pathlib import Path
from urllib.request import build_opener,ProxyHandler
if sys.version_info < (3,10):
    print("AMPDock requires Python 3.10 or newer. No software has been installed.",file=sys.stderr)
    raise SystemExit(2)
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/"src"))
from ampdock.cli import main
from ampdock.web.protocol import UI_PROTOCOL

def launch(root=base):
    root=Path(root).resolve(); opener=build_opener(ProxyHandler({}))
    # Search all live services before choosing a free port: an old backend may
    # still serve new static assets, and a newer compatible service may exist later.
    for port in range(8766,8796):
        url="http://127.0.0.1:"+str(port)
        try:
            with opener.open(url+"/api/state",timeout=.5) as response:
                value=json.load(response)
            if Path(value.get("project",{}).get("root","")).resolve()!=root or value.get("project",{}).get("name")!="AMP_Bacterial_Docking":
                continue
            with opener.open(url+"/api/session",timeout=.5) as response:
                session=json.load(response)
            if session.get("ui_protocol")!=UI_PROTOCOL:
                print("Older AMPDock service left running: "+url)
                continue
            webbrowser.open(url); print("Existing AMPDock interface: "+url); return 0
        except (OSError,ValueError): pass
    for port in range(8766,8796):
        with socket.socket() as probe:
            try: probe.bind(("127.0.0.1",port))
            except OSError: continue
        return main(["--project-root",str(root),"ui","--port",str(port),"--open"])
    print("No free AMPDock local port (8766-8795). Close an old interface and retry.",file=sys.stderr)
    return 2

if __name__=="__main__": raise SystemExit(launch())
