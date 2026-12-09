"""A browser page to pause and step a run (``darkmapper run --control``).

The run serves the page itself, on ``http://127.0.0.1:PORT/`` (``PORT`` 9800, or a free port
when that is taken), from a thread of its own process, so it works under ``mjpython``
(``--viewer``). With ``--rerun web`` the page also shows the rerun web viewer.

The run checks the page's commands after every simulator step, after the other visualizers
(``update``), so a paused run has logged its last frame to rerun and the viewers show it.
While paused the run waits in ``update``.

Buttons: run/pause, one frame, 100 frames, and next tree change: run until a node of the
exploration tree (``darkmapper.explore``) changes status, which is where a skill or a leaf
starts or ends. Quit ends the run (status ``interrupted``) and the page. The page shows the
frame, the state and the running nodes. Closing the page leaves the run as it is; opening the
address again gets it back.

While paused, a panel lists the tree's nodes (``darkmapper.viz.tree_info``) with their status
and a link that opens each node's source in PyCharm. Clicking a node shows its skill outcome,
its state (the motion's attributes, the variables its function closes over) and, for a running
skill, the generators it is suspended in down to the line that yielded the frame, each with a
PyCharm link and its locals.

When the run ends (``close``), the page and the viewers its process serves (``--rerun web``)
stay up until Quit or Ctrl-C, so the final map and tree can still be looked at; a run ended by
Ctrl-C or Quit exits at once.
"""

from __future__ import annotations

import contextlib
import html
import json
import logging
import queue
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any
from urllib.parse import parse_qs, urlparse

from py_trees.common import Status

from darkmapper.viz import tree_info

logger = logging.getLogger(__name__)

PORT = 9800
STATUS_EVERY = 10  # frames between status updates while running

PAGE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>darkmapper</title>
<style>
body { font-family: sans-serif; margin: 0; display: flex; flex-direction: column; height: 100vh; }
#bar { padding: 8px; display: flex; gap: 6px; align-items: center; border-bottom: 1px solid #ccc; }
#status { margin-left: 12px; font-family: monospace; white-space: pre; }
#main { flex: 1; display: flex; min-height: 0; }
iframe { flex: 1; border: 0; }
#side { width: 34em; overflow: auto; border-left: 1px solid #ccc; padding: 6px;
  font: 12px monospace; }
#side:only-child { width: auto; flex: 1; }
.node { cursor: pointer; white-space: nowrap; }
.node.sel { background: #e8eefc; }
.dot { display: inline-block; width: 9px; height: 9px; border-radius: 5px; margin-right: 4px; }
.RUNNING { background: #e6b428; } .SUCCESS { background: #3caa50; }
.FAILURE { background: #d23c3c; } .INVALID { background: #969696; }
#detail { margin-top: 8px; border-top: 1px solid #ccc; padding-top: 6px; }
#detail td { vertical-align: top; padding-right: 8px; } #detail h4 { margin: 8px 0 2px; }
</style></head>
<body>
<div id="bar">
<button id="toggle" onclick="cmd('toggle')">Run</button>
<button onclick="cmd('step', 1)">1 frame</button>
<button onclick="cmd('step', 100)">100 frames</button>
<button onclick="cmd('next')">Next tree change</button>
<button onclick="cmd('quit')">Quit</button>
<span id="status">waiting for the run</span>
</div>
<div id="main">VIEWER<div id="side"><div id="nodes">tree shown while paused</div>
<div id="detail"></div></div></div>
<script>
let sel = null, last = '';
const ESC = {'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'};
const esc = s => String(s).replace(/[&<>"]/g, c => ESC[c]);
const base = f => f.split('/').pop();
const link = s => !s ? '' :
  `<a href="${esc(s.url)}">${esc(base(s.file))}:${s.line}</a> ${esc(s.name)}`;
const table = o => '<table>' + Object.entries(o).map(([k, v]) =>
  `<tr><td>${esc(k)}</td><td>${esc(v)}</td></tr>`).join('') + '</table>';
function pick(id) { sel = id; last = ''; poll(); }
function render(tree) {
  document.getElementById('nodes').innerHTML = tree.length ? tree.map(n =>
    `<div class="node${n.id === sel ? ' sel' : ''}" style="padding-left:${n.depth}em"
      onclick="pick('${n.id}')"><span class="dot ${n.status}"></span>${esc(n.name)}
      <span style="color:#888">${esc(n.kind)}${n.outcome ? ' ' + esc(n.outcome) : ''}</span>
      ${n.source ? `<a href="${esc(n.source.url)}" onclick="event.stopPropagation()">src</a>` : ''}
    </div>`).join('') : 'tree shown while paused';
  const n = tree.find(n => n.id === sel);
  document.getElementById('detail').innerHTML = !n ? '' :
    `<b>${esc(n.name)}</b> ${esc(n.kind)}, ${n.status}` +
    (n.outcome ? `, outcome ${esc(n.outcome)}` : '') + (n.message ? ` (${esc(n.message)})` : '') +
    `<br>${link(n.source)}` +
    (Object.keys(n.state).length ? '<h4>state</h4>' + table(n.state) : '') +
    (n.frames.length ? '<h4>suspended in</h4>' + n.frames.map(f =>
      `<div>${link(f)}</div>` + table(f.locals)).join('') : '');
}
function cmd(c, n) { fetch('/cmd?c=' + c + (n ? '&n=' + n : ''), {method: 'POST'}).then(poll); }
function poll() {
  fetch('/status').then(r => r.json()).then(s => {
    document.getElementById('toggle').textContent = s.paused ? 'Run' : 'Pause';
    const state = s.finished ? 'run ended' : (s.paused ? 'paused' : 'running');
    document.getElementById('status').textContent =
      'frame ' + s.frame + ', ' + state + '\\n' + s.active;
    const key = JSON.stringify(s.tree);
    if (key !== last) { last = key; render(s.tree); }
  }).catch(() => { document.getElementById('status').textContent = 'run closed'; });
}
setInterval(poll, 300); poll();
</script>
</body></html>
"""


def tree_state(root: Any) -> tuple:
    """Every node's name and status: changes when a node starts or ends."""
    return tuple((n.name, n.status) for n in root.iterate()) if root is not None else ()


def active(root: Any) -> str:
    """The running nodes from the root down to the innermost, by name."""
    if root is None or root.status != Status.RUNNING:
        return ""
    names = []
    node = root
    while node is not None:
        names.append(node.name)
        node = next((c for c in node.children if c.status == Status.RUNNING), None)
    return " / ".join(names)


class Control:
    """Pause and step state, and the page's server (none with ``show=False``, for tests).
    ``viewer_url`` is a rerun web viewer to show in the page."""

    def __init__(
        self, navigator: Any, show: bool = True, port: int = PORT, viewer_url: str | None = None
    ):
        self.nav = navigator
        self.frame = 0
        self.paused = True  # a run starts paused, so the viewers can be arranged first
        self.frames_left = 0  # frames to run before pausing; 0: no limit
        self.until_tree_change = False
        self._state: tuple = ()
        self.commands: queue.Queue[tuple[str, int]] = queue.Queue()
        self.status: dict[str, Any] = {"frame": 0, "paused": True, "active": "", "finished": False}
        self.server: ThreadingHTTPServer | None = None
        if show:
            self.server = serve(self, port, viewer_url)
            host, used = self.server.server_address[:2]
            self.url = f"http://{host}:{used}/"
            logger.info("control page: %s", self.url)
            webbrowser.open(self.url)

    def toggle(self) -> None:
        self.paused = not self.paused
        self.frames_left, self.until_tree_change = 0, False

    def step(self, frames: int) -> None:
        self.paused, self.frames_left, self.until_tree_change = False, frames, False

    def next_tree_change(self) -> None:
        self.paused, self.frames_left, self.until_tree_change = False, 0, True

    def update(self, errors: Any = None) -> None:
        self.frame += 1
        root = getattr(self.nav, "tree", None)
        state = tree_state(root)
        if self.until_tree_change and state != self._state:
            self.paused, self.until_tree_change = True, False
        self._state = state
        if self.frames_left:
            self.frames_left -= 1
            if not self.frames_left:
                self.paused = True
        self._apply()
        if self.paused or self.frame % STATUS_EVERY == 0:
            self._publish()
        while self.paused and self.server is not None:
            try:
                self._do(*self.commands.get(timeout=0.1))
            except queue.Empty:
                continue
            self._apply()
            self._publish()

    def _apply(self) -> None:
        """The commands the page has sent since the last frame."""
        while not self.commands.empty():
            self._do(*self.commands.get_nowait())

    def _do(self, cmd: str, n: int) -> None:
        if cmd == "toggle":
            self.toggle()
        elif cmd == "step":
            self.step(n)
        elif cmd == "next":
            self.next_tree_change()
        elif cmd == "quit":
            raise KeyboardInterrupt  # ends the run as Ctrl-C does

    def _publish(self) -> None:
        self.status = {
            "frame": self.frame,
            "paused": self.paused,
            "active": active(getattr(self.nav, "tree", None)),
            "finished": False,
            # read here, on the run's thread; only while paused, as it walks every node
            "tree": tree_info.tree(getattr(self.nav, "tree", None)) if self.paused else [],
        }

    def close(self) -> None:
        """Keep serving until Quit or Ctrl-C, unless the run was ended by one of them."""
        if self.server is None:
            return
        if not isinstance(sys.exc_info()[1], KeyboardInterrupt):
            self.paused = True  # so the status has the final tree
            self._publish()
            self.status.update(paused=True, finished=True)
            logger.info("run ended; %s stays up until Quit or Ctrl-C", self.url)
            with contextlib.suppress(KeyboardInterrupt):
                while True:
                    try:
                        if self.commands.get(timeout=0.2)[0] == "quit":
                            break
                    except queue.Empty:
                        continue
        self.server.shutdown()
        self.server.server_close()
        self.server = None


def serve(control: Control, port: int, viewer_url: str | None) -> ThreadingHTTPServer:
    """Serve the page on 127.0.0.1 from a daemon thread: ``GET /`` the page, ``GET /status``
    the status as JSON, ``POST /cmd?c=toggle|step|next|quit&n=FRAMES`` a command."""
    viewer = f'<iframe src="{html.escape(viewer_url)}"></iframe>' if viewer_url else ""
    page = PAGE.replace("VIEWER", viewer).encode()

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            path = urlparse(self.path).path
            if path == "/":
                self._send(200, "text/html", page)
            elif path == "/status":
                self._send(200, "application/json", json.dumps(control.status).encode())
            else:
                self._send(404, "text/plain", b"not found")

        def do_POST(self) -> None:
            url = urlparse(self.path)
            q = parse_qs(url.query)
            cmd = q.get("c", [""])[0]
            if url.path != "/cmd" or cmd not in ("toggle", "step", "next", "quit"):
                self._send(400, "text/plain", b"bad command")
                return
            try:
                n = int(q.get("n", ["1"])[0])
            except ValueError:
                self._send(400, "text/plain", b"bad frame count")
                return
            control.commands.put((cmd, max(n, 1)))
            self._send(204, "text/plain", b"")

        def _send(self, code: int, kind: str, body: bytes) -> None:
            self.send_response(code)
            self.send_header("Content-Type", kind)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            pass  # the page polls the status several times a second

    try:
        server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    except OSError:  # the port is taken: any free one
        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server
