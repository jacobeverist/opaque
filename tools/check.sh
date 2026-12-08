#!/bin/sh
# Every check: lint, format, types, tests. --fast skips tests marked slow (the pre-commit hook).
# Hypothesis runs derandomized (profile "check"), so a run gives the same examples every time.
# Runs the tools with ``uv run``; without uv on PATH, from the venv (.venv/bin on macOS and
# Linux, .venv/Scripts on Windows, where this runs under Git Bash).
set -e
cd "$(dirname "$0")/.."
if command -v uv >/dev/null 2>&1; then
    run() { uv run "$@"; }
else
    for dir in .venv/bin .venv/Scripts; do
        [ -d "$dir" ] && PATH="$(pwd)/$dir:$PATH"
    done
    export PATH
    run() { "$@"; }
fi
run ruff check
run ruff format --check
run pyright
if [ "$1" = "--fast" ]; then
    HYPOTHESIS_PROFILE=check run pytest -q -m "not slow"
else
    HYPOTHESIS_PROFILE=check run pytest -q
fi
