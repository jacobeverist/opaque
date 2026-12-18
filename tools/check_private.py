"""Refuse text copied from the private DCC repositories (dcc-workspace and the repositories in
it: dcc-core, dcc-dashboard, docs). This repository is public; those are not.

A paragraph (one line of LONG or more characters, whitespace collapsed) or a run of RUN
consecutive lines of SHORT or more characters that occurs in a file tracked by a private
repository and in a file of this repository is reported; shorter matches are boilerplate
(imports, XML prologs, argparse lines). The Python bindings (``ALLOWED``, code and their usage
docs) may be included and are not compared. Without a dcc-workspace
checkout (``DCC_WORKSPACE``, default ``~/projects/dcc-workspace``) there is nothing to compare
and the check passes. Usage: ``check_private.py [--staged]``; ``--staged`` checks the files
staged for commit (the pre-commit hook), otherwise every tracked file.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

LONG = 150
RUN = 3
SHORT = 20
IMPORT = re.compile(r"(from \S+ )?import ")  # Python imports are boilerplate
ALLOWED = ("dcc-core/bindings/python/",)  # released for use in this repository
MAX_BYTES = 2_000_000  # larger files are data, not copied text

WORKSPACE = Path(os.environ.get("DCC_WORKSPACE", Path.home() / "projects/dcc-workspace"))


def files(repo: Path, staged: bool = False) -> list[Path]:
    cmd = ["git", "-C", str(repo)]
    cmd += ["diff", "--cached", "--name-only", "--diff-filter=ACMR"] if staged else ["ls-files"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [repo / f for f in out.splitlines()]


def lines(path: Path) -> set[str]:
    try:
        if path.stat().st_size > MAX_BYTES:
            return set()
        data = path.read_bytes()
    except OSError:
        return set()
    if b"\0" in data:
        return set()
    text = data.decode("utf-8", "replace")
    norm = [
        s
        for s in (" ".join(ln.split()) for ln in text.splitlines())
        if len(s) >= SHORT and not IMPORT.match(s)
    ]
    runs = {"\n".join(norm[i : i + RUN]) for i in range(len(norm) - RUN + 1)}
    return runs | {s for s in norm if len(s) >= LONG}


def main() -> int:
    repos = [WORKSPACE] + [p.parent for p in WORKSPACE.glob("*/.git")]
    if not WORKSPACE.is_dir():
        return 0
    private: dict[str, str] = {}
    for repo in repos:
        for f in files(repo):
            if str(f.relative_to(WORKSPACE)).startswith(ALLOWED):
                continue
            for s in lines(f):
                private.setdefault(s, str(f.relative_to(WORKSPACE)))
    here = Path(__file__).resolve().parents[1]
    found = 0
    for f in files(here, staged="--staged" in sys.argv):
        for s in sorted(lines(f) & private.keys()):
            print(f"{f.relative_to(here)}: text from {private[s]}: {s[:100]!r}")
            found += 1
    if found:
        print(f"{found} passages copied from the private DCC repositories; remove them")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
