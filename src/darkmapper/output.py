"""Run output switches, set once per run by ``darkmapper.cli``.

``plots``: write the matplotlib debug plots and the pickled mapper snapshots (``map_*.obj``) into
the run directory. Off by default, because nothing in a run reads them. The map is in the JSON
node and state files and the per-node map images, which are always written.

The value also lives in ``DARKMAPPER_PLOTS`` so that the spawned process-pool workers
(``darkmapper.mapping.pool``), which import this module fresh, see it.
"""

import os

ENV = "DARKMAPPER_PLOTS"

plots = os.environ.get(ENV) == "1"


def set_plots(on: bool) -> None:
    """Call before the process pool starts (its workers read the environment once)."""
    global plots
    plots = on
    os.environ[ENV] = "1" if on else "0"
