"""Expose the existing research workspace alongside the Repair pages."""

import json
import sys
import threading
from contextlib import closing, contextmanager
from http.client import HTTPConnection, HTTPException
from http.server import ThreadingHTTPServer
from urllib.parse import urlsplit

HOST = "127.0.0.1"
NATIVE_PORTS = range(8766, 8796)
MAX_BODY = 30 * 1024 * 1024
SIDEBAR_LINK = (
    '<a id="nav-archive" href="#archive/results" data-page="archive"><span data-icon="folder"></span>项目归档</a>\n'
)


class NativeServer(ThreadingHTTPServer):
    allow_reuse_address = False


def check_json(connection, path):
    connection.request("GET", path)
    with connection.getresponse() as response:
        return json.loads(response.read(65536)) if response.status == 200 else {}


def find_workspace(project, protocol):
    for port in NATIVE_PORTS:
        try:
            with closing(HTTPConnection(HOST, port, timeout=0.3)) as connection:
                project_info = check_json(connection, "/api/state").get("project", {})
                if (project_info.get("name") == "AMP_Bacterial_Docking"
                        and project_info.get("root") == str(project)):
                    if check_json(connection, "/api/session").get("ui_protocol") == protocol:
                        return port
        except (OSError, HTTPException, ValueError, AttributeError):
            continue
    return None


def initialize_workspace(project):
    source = project / "src"
    if not (source / "ampdock/web/server.py").is_file():
        raise ValueError("发布目录中的 AMP_Bacterial_Docking 源码不完整。")
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))
    from ampdock.utils.core import initialize
    initialize(project, allow_existing=True)


def workspace_protocol(project, source=None):
    project = project.resolve()
    source = source or project / "src"
    if not (project / ".ampdock-project").is_file() or not (source / "ampdock/web/server.py").is_file():
        raise ValueError("找不到已初始化的 AMP_Bacterial_Docking 研究工作台。")
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))
    from ampdock.web.protocol import UI_PROTOCOL
    return UI_PROTOCOL


@contextmanager
def research_workspace(project, source=None):
    """Reuse an open workspace so its queue and task state have one owner."""
    project = project.resolve()
    protocol = workspace_protocol(project, source)
    if port := find_workspace(project, protocol):
        yield port
        return

    from ampdock.web.server import Handler, StudyWorkspace, WebApplication

    for port in NATIVE_PORTS:
        try:
            server = NativeServer((HOST, port), Handler)
        except OSError:
            continue
        break
    else:
        raise OSError("研究工作台的本机端口 8766–8795 均不可用。")

    with server:
        server.app = WebApplication(project)
        try:
            server.workspace = StudyWorkspace(server.app)
            try:
                with threading_lifetime(server):
                    yield server.server_port
            finally:
                server.workspace.close()
        finally:
            server.app.close()


@contextmanager
def threading_lifetime(server):
    service = threading.Thread(target=server.serve_forever, daemon=True)
    service.start()
    try:
        yield
    finally:
        server.shutdown()
        service.join()


def forward(handler):
    """Keep native workspace assets and APIs on the same browser origin."""
    route = urlsplit(handler.path)
    if route.scheme or route.netloc:
        return handler.send_json(400, {"error": "无效的本机请求地址。"})
    origin = handler.headers.get("Origin")
    if origin and origin != handler.server.origin:
        return handler.send_json(403, {"error": "此页面来源不受信任。"})

    port = handler.server.workspace_port
    upstream_origin = f"http://{HOST}:{port}"
    headers = {"Host": f"{HOST}:{port}"}
    if origin:
        headers["Origin"] = upstream_origin
    for key in ("Content-Type", "X-AMPDock-Token"):
        if value := handler.headers.get(key):
            headers[key] = value
    body = None
    if handler.command == "POST":
        try:
            length = int(handler.headers.get("Content-Length", "0"))
        except ValueError:
            return handler.send_json(400, {"error": "请求长度无效。"})
        if not 0 < length <= MAX_BODY:
            return handler.send_json(413, {"error": "请求过大或缺少请求内容。"})
        body = handler.rfile.read(length)

    sent = False
    try:
        with closing(HTTPConnection(HOST, port, timeout=60)) as connection:
            connection.request(handler.command, handler.path, body, headers)
            with connection.getresponse() as response:
                if route.path == "/" and response.status == 200:
                    html = response.read().decode("utf-8")
                    page = html.replace("</nav>", SIDEBAR_LINK + "</nav>", 1).encode("utf-8")
                    sent = True
                    handler.response_headers(200, "text/html; charset=utf-8", len(page), workspace=True)
                    handler.wfile.write(page)
                    return
                sent = True
                handler.send_response(response.status)
                for key in ("Content-Type", "Content-Length", "Content-Disposition", "Cache-Control",
                            "X-Content-Type-Options", "Content-Security-Policy"):
                    if value := response.getheader(key):
                        handler.send_header(key, value)
                handler.end_headers()
                while chunk := response.read(65536):
                    handler.wfile.write(chunk)
    except (OSError, HTTPException):
        if not sent:
            handler.send_json(502, {"error": "研究工作台服务未响应，请重新启动工作台。"})
