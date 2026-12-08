"""A window to pause and step a run (``darkmapper run --control``).

The run checks it after every simulator step, after the other visualizers (``update``), so a
paused run has logged its last frame to rerun and the viewer shows it. While paused the run
waits in ``update``; the rerun and MuJoCo viewers stay usable.

Buttons: run/pause, one frame, 100 frames, and next tree change: run until a node of the
exploration tree (``darkmapper.explore``) changes status, which is where a skill or a leaf
starts or ends. Closing the window lets the run go on without it.

The window (``tkinter``) runs in a child process, because ``tkinter`` needs its process's main
thread, which ``mjpython`` (``--viewer`` on macOS) keeps for the MuJoCo viewer. The run sends
it the frame, the state and the running nodes; it sends back the buttons pressed.
"""

from __future__ import annotations

import contextlib
import multiprocessing
from multiprocessing.connection import Connection
from typing import Any

from py_trees.common import Status

UI_EVERY = 10  # frames between exchanges with the window while running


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


def window(conn: Connection) -> None:
    """The window's process: buttons send commands on ``conn``; status text comes back on it
    and ends with None."""
    import tkinter as tk

    root = tk.Tk()
    root.title("darkmapper")
    root.attributes("-topmost", True)

    def send(*cmd: Any) -> None:
        try:
            conn.send(cmd)
        except OSError:  # the run has ended
            root.destroy()

    def closed() -> None:
        send("closed")
        root.destroy()

    root.protocol("WM_DELETE_WINDOW", closed)
    row = tk.Frame(root)
    row.pack(padx=6, pady=6)
    run_button = tk.Button(row, text="Run", width=8, command=lambda: send("toggle"))
    run_button.pack(side="left")
    tk.Button(row, text="1 frame", command=lambda: send("step", 1)).pack(side="left")
    tk.Button(row, text="100 frames", command=lambda: send("step", 100)).pack(side="left")
    tk.Button(row, text="Next tree change", command=lambda: send("next")).pack(side="left")
    label = tk.Label(root, anchor="w", justify="left", width=70, text="waiting for the run")
    label.pack(padx=6, pady=(0, 6), fill="x")

    def poll() -> None:
        try:
            while conn.poll():
                msg = conn.recv()
                if msg is None:
                    root.destroy()
                    return
                paused, text = msg
                run_button.config(text="Run" if paused else "Pause")
                label.config(text=text)
        except (EOFError, OSError):  # the run has ended
            root.destroy()
            return
        root.after(30, poll)

    poll()
    root.mainloop()


class Control:
    """Pause and step state, and its window (none with ``show=False``, for tests)."""

    def __init__(self, navigator: Any, show: bool = True):
        self.nav = navigator
        self.frame = 0
        self.paused = True  # a run starts paused, so the viewers can be arranged first
        self.frames_left = 0  # frames to run before pausing; 0: no limit
        self.until_tree_change = False
        self._state: tuple = ()
        self.conn: Connection | None = None
        if show:
            ctx = multiprocessing.get_context("spawn")
            self.conn, child = ctx.Pipe()
            self.proc = ctx.Process(target=window, args=(child,), daemon=True)
            self.proc.start()
            child.close()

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
        if self.conn is None:
            return
        if self.paused:
            self._exchange()
            while self.paused and self.conn is not None:
                self._exchange(wait=0.05)
        elif self.frame % UI_EVERY == 0:
            self._exchange()

    def _exchange(self, wait: float = 0.0) -> None:
        """Apply the buttons pressed, then send the status."""
        assert self.conn is not None
        try:
            while self.conn.poll(wait):
                wait = 0.0
                cmd = self.conn.recv()
                if cmd[0] == "closed":
                    self._detach()
                    return
                {"toggle": self.toggle, "step": self.step, "next": self.next_tree_change}[cmd[0]](
                    *cmd[1:]
                )
            state = "paused" if self.paused else "running"
            text = f"frame {self.frame}, {state}\n{active(getattr(self.nav, 'tree', None))}"
            self.conn.send((self.paused, text))
        except (EOFError, OSError):  # the window's process ended
            self._detach()

    def _detach(self) -> None:
        if self.conn is not None:
            self.conn.close()
        self.conn, self.paused = None, False

    def close(self) -> None:
        if self.conn is not None:
            with contextlib.suppress(OSError):
                self.conn.send(None)
            self._detach()
            self.proc.join(timeout=2)
