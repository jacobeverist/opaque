"""A window to pause and step a run (``darkmapper run --control``).

The run checks it after every simulator step, after the other visualizers (``update``), so a
paused run has logged its last frame to rerun and the viewer shows it. While paused the run
waits in ``update``; the rerun and MuJoCo viewers stay usable.

Buttons: run/pause, one frame, 100 frames, and next tree change: run until a node of the
exploration tree (``darkmapper.explore``) changes status, which is where a skill or a leaf
starts or ends. Closing the window lets the run go on without it.

``tkinter`` needs the main thread, so on macOS it does not work under ``mjpython`` (``--viewer``).
"""

from __future__ import annotations

import time
from typing import Any

from py_trees.common import Status

UI_EVERY = 10  # frames between window updates while running


def tree_state(root: Any) -> tuple:
    """Every node's name and status: changes when a node starts or ends."""
    return tuple((n.name, n.status) for n in root.iterate()) if root is not None else ()


def active(root: Any) -> str:
    """The running nodes from the root down to the innermost, by name."""
    names = []
    node = root
    while node is not None:
        names.append(node.name)
        node = next((c for c in node.children if c.status == Status.RUNNING), None)
    return " / ".join(names) if root is not None and root.status == Status.RUNNING else ""


class Control:
    """Pause and step state, and its window (none with ``window=False``, for tests)."""

    def __init__(self, navigator: Any, window: bool = True):
        self.nav = navigator
        self.frame = 0
        self.paused = True  # a run starts paused, so the viewers can be arranged first
        self.frames_left = 0  # frames to run before pausing; 0: no limit
        self.until_tree_change = False
        self._state: tuple = ()
        self.tk: Any = None
        if window:
            self._window()

    def _window(self) -> None:
        import tkinter as tk

        self.tk = root = tk.Tk()
        root.title("darkmapper")
        root.attributes("-topmost", True)
        root.protocol("WM_DELETE_WINDOW", self._closed)
        row = tk.Frame(root)
        row.pack(padx=6, pady=6)
        self.run_button = tk.Button(row, text="Run", width=8, command=self.toggle)
        self.run_button.pack(side="left")
        tk.Button(row, text="1 frame", command=lambda: self.step(1)).pack(side="left")
        tk.Button(row, text="100 frames", command=lambda: self.step(100)).pack(side="left")
        tk.Button(row, text="Next tree change", command=self.next_tree_change).pack(side="left")
        self.label = tk.Label(root, anchor="w", justify="left", width=70)
        self.label.pack(padx=6, pady=(0, 6), fill="x")
        self._show()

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
        if self.tk is None:
            return
        if self.paused:
            self._show()
            while self.paused and self.tk is not None:
                self.tk.update()
                time.sleep(0.02)
        elif self.frame % UI_EVERY == 0:
            self._show()
            self.tk.update()

    def _show(self) -> None:
        if self.tk is None:
            return
        self.run_button.config(text="Run" if self.paused else "Pause")
        root = getattr(self.nav, "tree", None)
        state = "paused" if self.paused else "running"
        self.label.config(text=f"frame {self.frame}, {state}\n{active(root)}")

    def _closed(self) -> None:
        self.tk.destroy()
        self.tk, self.paused = None, False

    def close(self) -> None:
        if self.tk is not None:
            self._closed()
