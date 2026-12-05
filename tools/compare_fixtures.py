"""Compare two fixture directories written by tools/record_fixtures.py, array by array.

Both runs must use the same DARKMAPPER_SEED (record_fixtures sets 0) for map_state to match.
Use it to check that a refactor leaves a bounded run unchanged:

    .venv/bin/python tools/record_fixtures.py --out /tmp/before   # on the base commit
    .venv/bin/python tools/record_fixtures.py --out /tmp/after    # with the change
    .venv/bin/python tools/compare_fixtures.py /tmp/before /tmp/after

Exits 1 when any array differs.
"""

import sys

import numpy as np

FILES = ("nodes", "icp", "posture_sequence", "map_state")


def main() -> int:
    ref, new = sys.argv[1], sys.argv[2]
    same = True
    for name in FILES:
        a = np.load(f"{ref}/{name}.npz")
        b = np.load(f"{new}/{name}.npz")
        bad = sorted(set(a.files) ^ set(b.files))
        bad += [
            k
            for k in a.files
            if k in b.files
            and (
                a[k].shape != b[k].shape
                or not np.array_equal(a[k], b[k], equal_nan=a[k].dtype.kind in "fc")
            )
        ]
        same &= not bad
        print(name, "identical" if not bad else f"differ: {bad[:6]}")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
