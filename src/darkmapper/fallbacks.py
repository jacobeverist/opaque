"""Recoveries, recorded: every place that substitutes a cruder value for a failed one reports it
here, so a run that finished on fallbacks is visible as such.

- ``fallback(kind, err, ...)``: called in an ``except`` block that recovers from ``err``. Logs one
  warning and records it; in strict mode raises ``err`` instead, so the tests fail where a run
  would have recovered.
- ``event(kind, ...)``: a recovery without an exception (a computation that returned no usable
  answer). Logged and recorded; strict mode does not raise.

Strict mode is ``DARKMAPPER_STRICT=1`` in the environment, read on every call, so the spawned
process-pool workers (``darkmapper.mapping.pool``) see it; ``tests/conftest.py`` sets it before any
pool starts. The records are per process: the pool returns the workers' records with each result
and merges them into the parent's (``drain``, ``merge``). ``write`` saves them as
``fallbacks.json`` in the run directory.
"""

from __future__ import annotations

import json
import logging
import os
from collections import Counter
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)

ENV = "DARKMAPPER_STRICT"

_records: list[dict[str, Any]] = []


def strict() -> bool:
    return os.environ.get(ENV) == "1"


def set_strict(on: bool) -> None:
    """Call before the process pool starts: its workers inherit the environment at spawn."""
    os.environ[ENV] = "1" if on else "0"


def _record(kind: str, node: int | None, detail: str, err: BaseException | None) -> None:
    where = f"node {node}: " if node is not None else ""
    cause = f" ({type(err).__name__}: {err})" if err is not None else ""
    logger.warning("%s%s%s%s", where, kind, cause, f", {detail}" if detail else "")
    _records.append(
        {
            "kind": kind,
            "node": node,
            "detail": detail,
            "error": type(err).__name__ if err is not None else None,
            "message": str(err) if err is not None else None,
        }
    )


def fallback(kind: str, err: BaseException, node: int | None = None, detail: str = "") -> None:
    """Record a recovery from ``err``, or raise ``err`` in strict mode. ``kind`` names the
    recovery (``occupancy_hull``, ``skeleton``); ``detail`` says what was used instead."""
    if strict():
        raise err
    _record(kind, node, detail, err)


def event(kind: str, node: int | None = None, detail: str = "") -> None:
    """Record a recovery that had no exception; strict mode does not raise."""
    _record(kind, node, detail, None)


def records() -> list[dict[str, Any]]:
    return list(_records)


def drain() -> list[dict[str, Any]]:
    """This process's records, removed (a pool worker returns them with its result)."""
    out = list(_records)
    _records.clear()
    return out


def merge(more: list[dict[str, Any]]) -> None:
    _records.extend(more)


def clear() -> None:
    _records.clear()


def counts() -> dict[str, int]:
    return dict(Counter(r["kind"] for r in _records))


def write(path: str | Path) -> None:
    """``fallbacks.json``: the counts by kind and every record."""
    Path(path).write_text(json.dumps({"counts": counts(), "records": _records}, indent=1))
