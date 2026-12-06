"""Exceptions shared across the package."""


class DegenerateInputError(ValueError):
    """An input the computation cannot handle: too few points, coincident points, a zero-length
    curve. Raised by perception and geometry code instead of a hang or an arbitrary result;
    ``LocalNode`` catches it at the node boundary."""
