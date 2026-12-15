# Analysis

Studies of the mapping method, separate from the code that runs it. Each study has its report, validation notes and exported results under `doc/analysis/`, and its code under `tools/analysis/`. Studies of the current dual-arm robot are in `arm/`; studies of the snake robot and the 2009 method are in `snake/`.

| Study | Robot | Status | Report | Code |
|---|---|---|---|---|
| Contact localization: declared sweep stalls against simulator wall contacts, and where the tip-ahead obstacle cue lands; literature review, assumptions and staged recommendations | arm | historical, run at `4bf503d` | `arm/contact_localization/` (start with `AGENTS.md`) | `tools/analysis/contact_localization.py` |
| Contact methods: servo-law torque detection (D1), link isolation (M1) and contact-point search (M2) against the tip-ahead cue, offline on recorded sweeps, then wall/frontier labels on mapped routes | arm | current, run on branch `contact-methods` | `arm/contact_localization/CONTACT_METHODS.md` | `tools/analysis/contact_methods/` |
| Contact methods, the figures: legends and explanation of every figure of the contact study and the method comparison | arm | current | `arm/contact_localization/FIGURES.md` | `tools/analysis/contact_methods/render.py` |
| Holonomic mapping transition: 2015 dissertation method traced through the current code | arm | current, source inspection at `611f070` | `arm/holonomic_mapping_transition.md` | none |
| Self-occupancy replay: sampled footprint union, raster and alpha-hull accounting | snake | historical, pinned to `12e51e1` | `snake/self_occupancy/` | `tools/analysis/self_occupancy/` |
| Tube mapping stress test: 2009 contour method with a synthetic slip law | snake | synthetic, exploratory; see its scope | `snake/tube_mapping_2009/` | `tools/analysis/tube_mapping_2009/` |

Proposed experiments, none implemented: `proposed_experiments.md`.

Tool: `tools/analysis/run_overlay/run_overlay.py OUT.png RUN_DIR...` draws the global map of finished `darkmapper run` outputs (each node's occupancy map at its mapped pose, over the true walls) and prints the mapped pose error against the simulator, after the rigid transform that best fits all node positions (`--align node0` aligns on node 0 instead). Use it to compare robots, for example `--robot ideal` against `--robot arm`. It needs only the package's dependencies.

The research guide for this work is the project skill `.claude/skills/proprioceptive-mapping-research/SKILL.md`. The primary methodological reference is `doc/Everist_Dissertation_2015.pdf`; page citations are printed pages, PDF page = printed page + 12.

The analysis code has its own dependencies (pandas, openpyxl, requests, shapely) that the package does not install, and ruff does not check it (`tools/analysis` is excluded in `pyproject.toml`). Install them into the venv with `uv pip install pandas openpyxl requests shapely` before running a study.
