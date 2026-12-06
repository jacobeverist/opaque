#!/bin/sh
# Every check: lint, format, types, tests. --fast skips tests marked slow (the pre-commit hook).
# Hypothesis runs derandomized (profile "check"), so a run gives the same examples every time.
set -e
cd "$(dirname "$0")/.."
uv run ruff check
uv run ruff format --check
uv run pyright
if [ "$1" = "--fast" ]; then
    HYPOTHESIS_PROFILE=check uv run pytest -q -m "not slow"
else
    HYPOTHESIS_PROFILE=check uv run pytest -q
fi
