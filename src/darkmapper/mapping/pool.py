"""Process pool for the mapping batches (branch computation, particle displacement and
localization). Replaces the per-call ``multiprocessing.Process`` + ``Queue`` pools."""

import atexit
import os
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from typing import Any

from darkmapper import fallbacks
from darkmapper import output as run_output

_executor: ProcessPoolExecutor | None = None


def num_workers() -> int:
    return os.cpu_count() or 1


def executor() -> ProcessPoolExecutor:
    """The shared pool, created on first use and kept for the process lifetime (workers start
    once, not once per batch)."""
    global _executor
    if _executor is None:
        _executor = ProcessPoolExecutor(
            max_workers=num_workers(), initializer=run_output.setup_logging
        )
        atexit.register(shutdown)
    return _executor


def shutdown() -> None:
    global _executor
    if _executor is not None:
        _executor.shutdown(cancel_futures=True)
        _executor = None


def _tracked(fn: Callable[[Any], Any], job: Any) -> tuple[Any, list[dict[str, Any]]]:
    """Run ``fn(job)`` in a worker and return the fallbacks it recorded with the result."""
    result = fn(job)
    return result, fallbacks.drain()


def map_jobs(fn: Callable[[Any], Any], jobs: Iterable[Any]) -> list[Any]:
    """``[fn(job) for job in jobs]`` in worker processes, in job order. A worker exception is
    raised here. The workers' fallback records (``darkmapper.fallbacks``) are merged into this
    process's. Chunk size as in the legacy pools: jobs per worker, at least 2."""
    jobs = list(jobs)
    if not jobs:
        return []
    chunk = max(2, len(jobs) // num_workers())
    results = []
    for result, records in executor().map(partial(_tracked, fn), jobs, chunksize=chunk):
        fallbacks.merge(records)
        results.append(result)
    return results
