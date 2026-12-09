"""What the nodes of the exploration tree run and hold, for the control page and rerun.

``nodes`` lists a tree's nodes depth first with the ids rerun's graph uses (the child indices
from the root, ``0/1/2``). ``info`` gives one node's kind, status, skill outcome, source (file,
line and a ``pycharm://`` link that opens it in PyCharm), its state (a skill's motion
attributes, the variables its function closes over, such as the ``ExploreState`` the leaves
share) and, for a running skill, ``frames``: the generators its motion is suspended in, from
the motion down to the line that yielded the current simulator step, with their locals.

Values are shortened with ``reprlib``. Read a running tree only from the thread that ticks it
(the control page builds it in ``Control.update``, where the run waits while paused).
"""

from __future__ import annotations

import dataclasses
import functools
import inspect
import reprlib
from pathlib import Path
from typing import Any
from urllib.parse import quote

from darkmapper.skills import Motion

_short = reprlib.Repr()
_short.maxstring = 80
_short.maxother = 120
_short.maxlist = _short.maxtuple = _short.maxdict = 6


EXPAND_FIELDS = 8


def short(value: Any) -> str:
    """``value`` as a repr of at most about 120 characters."""
    try:
        return _short.repr(value)
    except Exception as err:  # noqa: BLE001 - a repr that fails is shown, not raised
        return f"<repr failed: {type(err).__name__}>"


def nodes(root: Any) -> list[tuple[str, int, Any]]:
    """``(id, depth, node)`` for every node of the tree, depth first."""
    out: list[tuple[str, int, Any]] = []

    def walk(node: Any, nid: str, depth: int) -> None:
        out.append((nid, depth, node))
        for i, child in enumerate(node.children):
            walk(child, f"{nid}/{i}", depth + 1)

    walk(root, "0", 0)
    return out


def _target(node: Any) -> Any:
    """The function or class that a node runs."""
    motion = getattr(node, "motion", None)
    if isinstance(motion, Motion):
        return motion.gen
    if motion is not None:
        return type(motion)
    make = getattr(node, "make", None)
    if make is not None:
        # a skill not started yet: the generator its motion will run, if ``make`` closes over one
        gen = inspect.getclosurevars(make).nonlocals.get("gen")
        return gen if callable(gen) else make
    return getattr(node, "fn", None) or type(node)


@functools.lru_cache(maxsize=256)
def _where(target: Any) -> tuple[str, int] | None:
    code = getattr(target, "__code__", None)
    if code is not None:
        return code.co_filename, code.co_firstlineno
    try:
        return inspect.getsourcefile(target) or "", inspect.getsourcelines(target)[1]
    except (TypeError, OSError):
        return None


def pycharm_url(file: str, line: int) -> str:
    """A link that opens ``file`` at ``line`` in PyCharm (its ``pycharm://`` URL scheme)."""
    return f"pycharm://open?file={quote(file)}&line={line}"


def source(node: Any) -> dict[str, Any] | None:
    """The file, line, name and PyCharm link of what ``node`` runs."""
    target = _target(node)
    where = _where(target)
    if where is None or not where[0]:
        return None
    file, line = where
    name = getattr(target, "__qualname__", type(target).__name__)
    return {"file": file, "line": line, "name": name, "url": pycharm_url(file, line)}


def _expand(name: str, value: Any, out: dict[str, str]) -> None:
    """``value`` shortened, or a small dataclass's fields one level down (``ExploreState``; not
    the run's config, whose many fields would bury the rest)."""
    if (
        dataclasses.is_dataclass(value)
        and not isinstance(value, type)
        and len(dataclasses.fields(value)) <= EXPAND_FIELDS
    ):
        for f in dataclasses.fields(value):
            out[f"{name}.{f.name}"] = short(getattr(value, f.name))
    else:
        out[name] = short(value)


def state(node: Any) -> dict[str, str]:
    """A skill's motion attributes and the variables its function closes over (a check's too)."""
    out: dict[str, str] = {}
    motion = getattr(node, "motion", None)
    if motion is not None and not isinstance(motion, Motion):
        for k, v in vars(motion).items():
            if not k.startswith("_") and not callable(v):
                out[f"motion.{k}"] = short(v)
    target = _target(node)
    if inspect.isfunction(target):
        for k, v in inspect.getclosurevars(target).nonlocals.items():
            if not callable(v):
                _expand(k, v, out)
    return out


def frames(node: Any) -> list[dict[str, Any]]:
    """For a running skill, the generators its motion is suspended in, outermost first: file,
    line, function, PyCharm link and locals (``self`` left out)."""
    out = []
    gen = getattr(node, "_run", None)
    while gen is not None and getattr(gen, "gi_frame", None) is not None:
        f = gen.gi_frame
        code = f.f_code
        out.append(
            {
                "file": code.co_filename,
                "line": f.f_lineno,
                "name": code.co_qualname,
                "url": pycharm_url(code.co_filename, f.f_lineno),
                "locals": {k: short(v) for k, v in f.f_locals.items() if k != "self"},
            }
        )
        gen = gen.gi_yieldfrom
    return out


def info(nid: str, depth: int, node: Any) -> dict[str, Any]:
    """Everything the control page shows about one node; see the module doc."""
    outcome = getattr(node, "outcome", None)
    running = node.status.value == "RUNNING"
    return {
        "id": nid,
        "depth": depth,
        "name": node.name,
        "kind": type(node).__name__,
        "status": node.status.value,
        "outcome": outcome.value if outcome is not None else None,
        "message": node.feedback_message,
        "source": source(node),
        "state": state(node),
        "frames": frames(node) if running else [],
    }


def tree(root: Any) -> list[dict[str, Any]]:
    """``info`` for every node of the tree (empty without one)."""
    return [info(*n) for n in nodes(root)] if root is not None else []


def _link(s: dict[str, Any] | None) -> str:
    if not s:
        return ""
    return f"[{Path(s['file']).name}:{s['line']}]({s['url']}) `{s['name']}`"


def _table(values: dict[str, str]) -> list[str]:
    def cell(v: str) -> str:
        return "`" + v.replace("`", "'").replace("|", "\\|").replace("\n", " ") + "`"

    rows = [f"| {k} | {cell(v)} |" for k, v in values.items()]
    return ["| name | value |", "|---|---|", *rows, ""]


def markdown(rows: list[dict[str, Any]], frame: int) -> str:
    """The inspector as markdown: the running nodes, and for each running node with state or
    frames (the skills), its source, state and the frames it is suspended in with their locals."""
    running = [n for n in rows if n["status"] == "RUNNING"]
    out = [f"**frame {frame}**: " + (" › ".join(n["name"] for n in running) or "not running"), ""]
    for n in running:
        if not n["state"] and not n["frames"]:
            continue
        outcome = f", last outcome {n['outcome']}" if n["outcome"] else ""
        out += [f"### {n['name']} ({n['kind']}{outcome})", "", _link(n["source"]), ""]
        if n["state"]:
            out += ["**state**", "", *_table(n["state"])]
        if n["frames"]:
            out += ["**suspended in**", ""]
            for f in n["frames"]:
                out += [_link(f), ""]
                if f["locals"]:
                    out += _table(f["locals"])
    return "\n".join(out)
