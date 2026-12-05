"""Run output switches, set once per run by ``darkmapper.cli``.

``plots``: write the matplotlib debug plots and the pickled mapper snapshots (``map_*.obj``) into
the run directory. Off by default, because nothing in a run reads them. The map is in the JSON
node and state files and the per-node map images, which are always written.

Logging: the modules log their trace through ``logging.getLogger(__name__)`` at DEBUG, shown with
``darkmapper run --verbose``. ``setup_logging`` writes the ``darkmapper`` loggers to stdout.

Both values also live in the environment (``DARKMAPPER_PLOTS``, ``DARKMAPPER_LOG_LEVEL``) so that
the spawned process-pool workers (``darkmapper.mapping.pool``), which import this module fresh,
see them.
"""

import logging
import os
import sys
from pathlib import Path

ENV = "DARKMAPPER_PLOTS"
LOG_ENV = "DARKMAPPER_LOG_LEVEL"

plots = os.environ.get(ENV) == "1"


def set_plots(on: bool) -> None:
    """Call before the process pool starts (its workers read the environment once)."""
    global plots
    plots = on
    os.environ[ENV] = "1" if on else "0"


def setup_logging(level: int | None = None, logfile: str | Path | None = None) -> None:
    """Send the ``darkmapper`` loggers to stdout (and to ``logfile``) at ``level``; with no level,
    the one the parent process set (pool worker initializer)."""
    if level is None:
        level = int(os.environ.get(LOG_ENV, logging.INFO))
    os.environ[LOG_ENV] = str(level)
    log = logging.getLogger("darkmapper")
    log.setLevel(level)
    log.propagate = False
    fmt = logging.Formatter("%(message)s")
    if not any(type(h) is logging.StreamHandler for h in log.handlers):
        console = logging.StreamHandler(sys.stdout)
        console.setFormatter(fmt)
        log.addHandler(console)
    if logfile is not None:
        handler = logging.FileHandler(logfile)
        handler.setFormatter(fmt)
        log.addHandler(handler)
