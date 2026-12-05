"""Trace the legacy Cython/C geometry functions in every process of a legacy run.

Python imports ``sitecustomize`` at startup, so putting this directory on ``PYTHONPATH`` installs
the tracer in the main process and in the spawned multiprocessing workers. Tracing is on only when
``DM_GEOM_TRACE`` names an output directory. Each process writes ``trace_<pid>.pkl`` there:

    {name: {"count": int, "seconds": float, "samples": [(args, result), ...]}}

``seconds`` is the time inside the traced call only. Functions keep the first ``FIRST`` calls and
then every ``STRIDE``-th call as samples. Classes (``Transform``, ``ValueStability``, ``RefNode``)
are replaced by a forwarding wrapper; the samples of a class hold the call log of its first
instances: ("__init__", args, None) followed by (method, args, result). Workers are terminated
rather than shut down, so the file is rewritten at most once per second while calls arrive.
"""

import atexit
import copy
import os
import pickle
import sys
import time

OUT = os.environ.get("DM_GEOM_TRACE")
FIRST = 300
STRIDE = 50
MAX_SAMPLES = 2000
LOGGED_INSTANCES = 3
LOG_CALLS = 40000

FUNCTIONS = {
    "func": ["IsContained"],
    "icp": ["matchPairs", "shapeCostC", "computeMatchErrorP"],
    "nelminICP": ["ICPmin", "ICPcost", "ICPbyPose", "pointCost"],
}
CLASSES = {"transform": "Transform", "stability": "ValueStability", "reference": "RefNode"}

_stats = {}
_last_flush = [0.0]


def _entry(name):
    return _stats.setdefault(name, {"count": 0, "seconds": 0.0, "samples": []})


def _flush(force=False):
    now = time.perf_counter()
    if not force and now - _last_flush[0] < 1.0:
        return
    _last_flush[0] = now
    path = os.path.join(OUT, f"trace_{os.getpid()}.pkl")
    with open(path + ".tmp", "wb") as f:
        pickle.dump(_stats, f)
    os.replace(path + ".tmp", path)


def _wrap_function(name, fn):
    def traced(*args):
        e = _entry(name)
        e["count"] += 1
        keep = len(e["samples"]) < MAX_SAMPLES and (e["count"] <= FIRST or e["count"] % STRIDE == 0)
        saved = copy.deepcopy(args) if keep else None
        t0 = time.perf_counter()
        result = fn(*args)
        e["seconds"] += time.perf_counter() - t0
        if keep:
            e["samples"].append((saved, copy.deepcopy(result)))
        _flush()
        return result

    traced.__name__ = fn.__name__
    return traced


def _wrap_class(name, cls):
    state = {"instances": 0}

    class Traced:
        def __init__(self, *args):
            self._log = None
            e = _entry(name)
            if state["instances"] < LOGGED_INSTANCES:
                self._log = e["samples"]
                self._log.append(("__init__", copy.deepcopy(args), None))
            state["instances"] += 1
            t0 = time.perf_counter()
            self._obj = cls(*args)
            e["seconds"] += time.perf_counter() - t0
            e["count"] += 1

        def __getattr__(self, attr):
            method = getattr(self._obj, attr)
            log = self._log
            e = _entry(name)

            def call(*args):
                e["count"] += 1
                t0 = time.perf_counter()
                result = method(*args)
                e["seconds"] += time.perf_counter() - t0
                if log is not None and len(log) < LOG_CALLS:
                    log.append((attr, copy.deepcopy(args), copy.deepcopy(result)))
                _flush()
                return result

            return call

    Traced.__name__ = cls.__name__
    return Traced


def _install():
    src = os.environ.get("DM_GEOM_SRC")
    if src:
        for p in ("modules", "modules/nelmin"):
            path = os.path.join(src, p)
            if path not in sys.path:
                sys.path.insert(1, path)
    for mod_name, names in FUNCTIONS.items():
        mod = __import__(mod_name)
        for n in names:
            setattr(mod, n, _wrap_function(n, getattr(mod, n)))
    for mod_name, cls_name in CLASSES.items():
        mod = __import__(mod_name)
        setattr(mod, cls_name, _wrap_class(cls_name, getattr(mod, cls_name)))
    os.makedirs(OUT, exist_ok=True)
    atexit.register(_flush, True)


if OUT:
    _install()
