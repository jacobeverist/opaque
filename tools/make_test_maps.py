"""Write the short test map src/darkmapper/data/short_dead_end.txt.

It continues the straight 0.4 m tube of curve_junction.txt (y -0.2 to 0.2, closed at x -8) and
ends it at x 2.6, about 1 m ahead of the probe head (the probe starts with its head at x 1.65
and moves +x). A 10-pose run reaches the dead end, then plans and follows a path back.
The file is one closed polygon; load_map_file appends the wall at x -8.
"""

from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "src" / "darkmapper" / "data"
W = 0.2  # half width of the tube
END = 2.6

if __name__ == "__main__":
    wall = [(-8.0, -W), (END, -W), (END, W), (-8.0, W)]
    (DATA / "short_dead_end.txt").write_text(repr([[list(p) for p in wall]]) + "\n")
