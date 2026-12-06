# Analysis

Studies of the mapping method, separate from the code that runs it. Each study has its report, validation notes and exported results under `doc/analysis/`, and its code under `tools/analysis/`. Studies of the current dual-arm robot are in `arm/`; studies of the snake robot and the 2009 method are in `snake/`.

| Study | Robot | Status | Report | Code |
|---|---|---|---|---|
| Holonomic mapping transition: 2015 dissertation method traced through the current code | arm | current, source inspection at `611f070` | `arm/holonomic_mapping_transition.md` | none |
| Self-occupancy replay: sampled footprint union, raster and alpha-hull accounting | snake | historical, pinned to `12e51e1` | `snake/self_occupancy/` | `tools/analysis/self_occupancy/` |
| Tube mapping stress test: 2009 contour method with a synthetic slip law | snake | synthetic, exploratory; see its scope | `snake/tube_mapping_2009/` | `tools/analysis/tube_mapping_2009/` |

Proposed experiments, none implemented: `proposed_experiments.md`.

The research guide for this work is the project skill `.claude/skills/proprioceptive-mapping-research/SKILL.md`. The primary methodological reference is `doc/Everist_Dissertation_2015.pdf`; page citations are printed pages, PDF page = printed page + 12.

The analysis code has its own dependencies (pandas, openpyxl, requests) that the package does not install, and ruff does not check it (`tools/analysis` is excluded in `pyproject.toml`). Install them into the venv with `uv pip install pandas openpyxl requests` before running a study.
