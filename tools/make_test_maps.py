"""Write the short test maps in src/darkmapper/data.

Both continue the straight 0.4 m tube of curve_junction.txt (y -0.2 to 0.2, closed at x -8) and
place the end of the tube about 1 m ahead of the probe head (the probe starts with its head at
x 1.65 and moves +x), so a bounded run reaches the dead end within a few poses:
- short_dead_end.txt: the tube ends at x 2.6.
- short_t.txt: as short_dead_end, with a side arm going +y between x 0.8 and 1.2 (beside the probe body), closed at y 3.0.
Each file is one closed polygon; load_map_file appends the wall at x -8.
"""

from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "src" / "darkmapper" / "data"
W = 0.2  # half width of the tube
END = 2.6
MAPS = {
    "short_dead_end.txt": [(-8.0, -W), (END, -W), (END, W), (-8.0, W)],
    "short_t.txt": [
        (-8.0, -W),
        (END, -W),
        (END, W),
        (1.2, W),
        (1.2, 3.0),
        (0.8, 3.0),
        (0.8, W),
        (-8.0, W),
    ],
}

if __name__ == "__main__":
    for name, wall in MAPS.items():
        (DATA / name).write_text(repr([[list(p) for p in wall]]) + "\n")
        print("wrote", DATA / name)
