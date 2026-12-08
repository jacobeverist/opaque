"""Process pool for the mapping batches (branch computation, particle displacement and
localization). Replaces the per-call ``multiprocessing.Process`` + ``Queue`` pools."""

import atexit
import os
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import partial
from typing import Any

from darkmapper import fallbacks
from darkmapper import output as run_output
from darkmapper.errors import DegenerateInputError, NoSolutionError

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


@dataclass(frozen=True)
class JobFailed:
    """The result of a job that found no answer (``map_jobs`` with ``failed_kind``)."""

    error: str
    message: str


def run_job(fn: Callable[[Any], Any], failed_kind: str | None, job: Any) -> Any:
    """``fn(job)``; with ``failed_kind``, a job that raises ``NoSolutionError`` or
    ``DegenerateInputError`` returns ``JobFailed``, recorded as that fallback kind (strict mode
    raises instead)."""
    try:
        return fn(job)
    except (NoSolutionError, DegenerateInputError) as err:
        if failed_kind is None:
            raise
        fallbacks.fallback(failed_kind, err, detail="job dropped from its batch")
        return JobFailed(type(err).__name__, str(err))


def _tracked(
    fn: Callable[[Any], Any], failed_kind: str | None, job: Any
) -> tuple[Any, list[dict[str, Any]]]:
    """``run_job`` in a worker, returning the fallbacks it recorded with the result."""
    return run_job(fn, failed_kind, job), fallbacks.drain()


def map_jobs(
    fn: Callable[[Any], Any], jobs: Iterable[Any], failed_kind: str | None = None
) -> list[Any]:
    """``[fn(job) for job in jobs]`` in worker processes, in job order. A worker exception is
    raised here, except that with ``failed_kind`` a job that found no answer gives a
    ``JobFailed`` in its place (callers drop those). The workers' fallback records (``darkmapper.fallbacks``) are merged into this
    process's. Chunk size as in the legacy pools: jobs per worker, at least 2."""
    jobs = list(jobs)
    if not jobs:
        return []
    chunk = max(2, len(jobs) // num_workers())
    results = []
    for result, records in executor().map(
        partial(_tracked, fn, failed_kind), jobs, chunksize=chunk
    ):
        fallbacks.merge(records)
        results.append(result)
    return results
