"""Open the full research workspace with the Repair archive and runner."""

import sys

if sys.version_info < (3, 10):
    raise SystemExit("AMPDock Repair requires Python 3.10 or newer.")

import argparse
import hmac
import json
import secrets
import shutil
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.error import URLError
from urllib.parse import parse_qs, urlsplit
from urllib.request import ProxyHandler, build_opener

import catalog
import jobs
import workbench_bridge

HOST = "127.0.0.1"
PORTS = range(8796, 8826)
PROTOCOL = "ampdock-repair-ui/2"
WORKSPACE = jobs.ROOT.with_name("AMP_Bacterial_Docking")
PREFIX = "/repair"
STATIC = Path(__file__).with_name("static")
PAGES = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/app.js": ("app.js", "text/javascript; charset=utf-8"),
    "/styles.css": ("styles.css", "text/css; charset=utf-8"),
}
TABLES = {"scores": catalog.SCORE_TABLE, "pairs": catalog.PAIR_TABLE, "tasks": catalog.TASK_TABLE}


class Workbench(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = False

    def __init__(self, port):
        super().__init__((HOST, port), Handler)
        self.origin = f"http://{HOST}:{self.server_port}"
        self.token = secrets.token_urlsafe(32)
        self.environment = None
        self.check_lock = threading.Lock()


class Handler(BaseHTTPRequestHandler):
    def log_message(self, format, *args):
        pass

    def response_headers(self, status, content_type, size, download=None, workspace=False):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(size))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        policy = "default-src 'self'; frame-ancestors 'none'; base-uri 'none'; object-src 'none'"
        if workspace:
            policy += "; worker-src 'self' blob:; style-src 'self' 'unsafe-inline'; img-src 'self' data:"
        self.send_header("Content-Security-Policy", policy)
        if download:
            self.send_header("Content-Disposition", f'attachment; filename="{download}"')
        self.end_headers()

    def send_json(self, status, value):
        data = json.dumps(value, ensure_ascii=False, allow_nan=False).encode("utf-8")
        self.response_headers(status, "application/json; charset=utf-8", len(data))
        self.wfile.write(data)

    def host_matches(self):
        return self.headers.get("Host") == urlsplit(self.server.origin).netloc

    def file_response(self, file, content_type, download=False):
        with file.open("rb") as stream:
            self.response_headers(200, content_type, file.stat().st_size, file.name if download else None)
            shutil.copyfileobj(stream, self.wfile)

    def get_catalog_root(self, source):
        if source == "archive":
            return jobs.ROOT
        if jobs.JOB_ID.fullmatch(source) and (jobs.JOB_ROOT / source / "job.json").is_file():
            return jobs.JOB_ROOT / source
        raise FileNotFoundError

    def artifact(self, query):
        source = query.get("source", ["archive"])[0]
        root = self.get_catalog_root(source)
        kind = query.get("kind", ["pose"])[0]
        if kind in TABLES:
            relative = TABLES[kind] if source == "archive" or kind == "scores" else None
        else:
            wanted = query.get("result", [""])[0]
            row = next((r for r in catalog.score_rows(root) if r["id"] == wanted), {})
            relative = row.get(kind) if kind in catalog.ARTIFACTS else None
        file = catalog.safe_file(root, relative) if relative else None
        if not file:
            raise FileNotFoundError
        return file

    def do_GET(self):
        if not self.host_matches():
            self.send_json(403, {"error": "请使用启动窗口中的本机地址。"})
            return
        route = urlsplit(self.path)
        if route.path == PREFIX:
            self.send_response(302)
            self.send_header("Location", PREFIX + "/")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        if not route.path.startswith(PREFIX + "/"):
            return workbench_bridge.forward(self)
        target = route.path.removeprefix(PREFIX)
        try:
            if target in PAGES:
                name, content_type = PAGES[target]
                self.file_response(STATIC / name, content_type)
            elif target == "/api/identity":
                self.send_json(200, {"protocol": PROTOCOL, "root": str(jobs.ROOT)})
            elif target == "/api/dashboard":
                data = catalog.dashboard(jobs.ROOT)
                self.send_json(200, {**data, "choices": jobs.available_pairs(),
                                     "environment": self.server.environment, "token": self.server.token})
            elif target == "/api/jobs":
                self.send_json(200, jobs.list_jobs())
            elif target.startswith("/api/jobs/"):
                job_id = target.rsplit("/", 1)[-1]
                record = next((r for r in jobs.list_jobs() if r["id"] == job_id), None)
                if not record:
                    raise FileNotFoundError
                directory = jobs.JOB_ROOT / job_id
                self.send_json(200, {**record, "logs": jobs.job_logs(directory, record["pair"]),
                                     "results": catalog.score_rows(directory)})
            elif target == "/api/download":
                self.file_response(self.artifact(parse_qs(route.query)), "application/octet-stream", download=True)
            elif target == "/api/structure":
                query = parse_qs(route.query)
                query["kind"] = ["pose"]
                self.send_json(200, catalog.structure_points(self.artifact(query)))
            else:
                raise FileNotFoundError
        except FileNotFoundError:
            self.send_json(404, {"error": "没有找到此记录或文件。"})
        except (OSError, ValueError, KeyError) as exc:
            self.send_json(500, {"error": f"读取失败。{exc}"})

    def do_POST(self):
        if not self.host_matches():
            return self.send_json(403, {"error": "请使用启动窗口中的本机地址。"})
        if not urlsplit(self.path).path.startswith(PREFIX + "/"):
            return workbench_bridge.forward(self)
        target = self.path.removeprefix(PREFIX)
        token = self.headers.get("X-AMPDock-Token", "")
        if (self.headers.get("Origin") != self.server.origin
                or not token.isascii() or not hmac.compare_digest(token, self.server.token)):
            self.send_json(403, {"error": "此请求需要由本机工作台发出。"})
            return
        if target not in {"/api/environment", "/api/jobs"}:
            self.send_json(404, {"error": "未知操作。"})
            return
        try:
            if target == "/api/environment":
                if not self.server.check_lock.acquire(blocking=False):
                    self.send_json(409, {"error": "正在检查计算环境。"})
                    return
                try:
                    self.server.environment = jobs.check_environment()
                    self.send_json(200, self.server.environment)
                finally:
                    self.server.check_lock.release()
                return
            if not self.server.environment or not self.server.environment["ok"]:
                self.send_json(409, {"error": "请先通过计算环境检查。"})
                return
            length = int(self.headers.get("Content-Length", "0"))
            if not 0 < length <= 4096 or self.headers.get_content_type() != "application/json":
                raise ValueError("请提交一个已登记的组合。")
            payload = json.loads(self.rfile.read(length))
            if not isinstance(payload, dict) or not isinstance(payload.get("pair"), str):
                raise ValueError("请提交一个已登记的组合。")
            self.send_json(202, jobs.submit(payload["pair"]))
        except BlockingIOError as exc:
            self.send_json(409, {"error": str(exc)})
        except ValueError as exc:
            self.send_json(400, {"error": str(exc)})
        except OSError as exc:
            self.send_json(500, {"error": str(exc)})


def existing(ports, workspace_protocol):
    opener = build_opener(ProxyHandler({}))
    for port in ports:
        url = f"http://{HOST}:{port}"
        try:
            with opener.open(url + PREFIX + "/api/identity", timeout=0.3) as response:
                value = json.loads(response.read(4096))
            if value == {"protocol": PROTOCOL, "root": str(jobs.ROOT)}:
                with opener.open(url + "/api/session", timeout=0.8) as response:
                    if json.loads(response.read(4096)).get("ui_protocol") == workspace_protocol:
                        return url
        except (URLError, OSError, ValueError, AttributeError):
            continue
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-open", action="store_true", help="start the server without opening a browser")
    parser.add_argument("--port", type=int, help="listen on a specific loopback port")
    parser.add_argument("--check", action="store_true", help="check the Repair compute environment and exit")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        return jobs.run_worker(args.worker)
    if args.check:
        status = jobs.check_environment()
        print(status["detail"])
        return 0 if status["ok"] else 1
    if args.port is not None and not 0 <= args.port <= 65535:
        parser.error("port must be in 0–65535")
    ports = [args.port] if args.port is not None else PORTS
    bundled = jobs.ROOT / "AMP_Bacterial_Docking"
    workspace = bundled if bundled.is_dir() else WORKSPACE
    try:
        if workspace == bundled and not (workspace / "state/task_status.sqlite").is_file():
            with jobs.exclusive(workspace / ".bootstrap.lock"):
                workbench_bridge.initialize_workspace(workspace)
        protocol = workbench_bridge.workspace_protocol(workspace)
    except (OSError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    url = existing(ports, protocol) if args.port != 0 else None
    if url:
        print(f"AMPDock Repair already running at {url}", flush=True)
        if not args.no_open:
            webbrowser.open(url)
        return 0
    for port in ports:
        try:
            server = Workbench(port)
        except OSError:
            continue
        break
    else:
        print("Could not start AMPDock Repair. Check local port permissions and availability.", file=sys.stderr)
        return 2
    try:
        with server, workbench_bridge.research_workspace(workspace) as port:
            server.workspace_port = port
            print(f"AMPDock Research Workbench with Repair running at {server.origin}", flush=True)
            if not args.no_open:
                threading.Thread(target=webbrowser.open, args=(server.origin,), daemon=True).start()
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                pass
    except (OSError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
