"""Exceptions shared across the package, one per kind of failure (``darkmapper.fallbacks``):

- ``DegenerateInputError``: the world gave an input the computation cannot handle. Recovered
  from at the node boundary with a cruder value.
- ``NoSolutionError``: an algorithm ran on valid input and found no answer. Recovered from where
  a caller has a fallback (the stop keeps its guessed pose, a branch is not made).
- ``InvariantError``: the code broke its own rule. A bug: never caught.

OS errors (``OSError``, ``MemoryError``, a broken process pool) end the run cleanly at the run
boundary (``darkmapper.cli.run_main``).
"""


class DegenerateInputError(ValueError):
    """An input the computation cannot handle: too few points, coincident points, a zero-length
    curve. Raised by perception and geometry code instead of a hang or an arbitrary result;
    ``LocalNode`` catches it at the node boundary."""


class NoSolutionError(RuntimeError):
    """An algorithm ran on valid input and found no answer: no departure point, no overlap, an
    estimate that did not converge."""


class InvariantError(AssertionError):
    """The code broke one of its own rules (an index out of its range, a pair facing the same
    way). A bug: nothing catches it."""
