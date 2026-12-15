# Agent handoff: proprioceptive contact evidence for global mapping

## Purpose and scope

This file is the entry point for an agent continuing the survey, planning experiments, or implementing the recommendations in this folder (`doc/analysis/arm/contact_localization/` of the opaque repository). Read it before changing code. Follow any more specific repository instructions discovered later, and the researcher's current request.

**Creating this handoff does not mean any proposed implementation has been completed.** If asked only to discuss, review, or update documents, do not launch experiments or modify the controller. When asked to implement the plan, begin with Stage 1 below, not all stages at once.

### Scientific objective

Determine how contact evidence inferred from the robot's own sensors can improve **self-occupancy mapping, environmental contours, and global passage geometry/connectivity** in confined spaces.

The robot has forward and backward articulated probing arms on a holonomic mobile base. It attempts to hold the base still while probing, but does not always succeed. Wheel odometry is available; it does not establish that no slip or rocking occurred.

The key question is:

> Can swept-body self-occupancy plus uncertain proprioceptive contact evidence produce more reliable global maps than tip-based cues or self-occupancy alone, despite imperfect base stability?

Do not turn this into a generic industrial-arm collision-safety project, a snake-locomotion project, or a contest to minimize isolated contact-point error. Exact forces or unique contact points are useful only insofar as they support the mapping objective.

## 1. Read these documents in order

All paths in this section are relative to **this file's folder**, called the **study folder** below.

1. [CONTACT_MAPPING_RECOMMENDATIONS.md](CONTACT_MAPPING_RECOMMENDATIONS.md) — ranked implementation choices, experiments A–E, decision gates and required versus optional capabilities.
2. [REPORT.md](REPORT.md) — actual completed sweep study, evidence for the tip-location failure, metric definitions and limitations.
3. [CONTACT_LOCALIZATION_ASSUMPTIONS.md](CONTACT_LOCALIZATION_ASSUMPTIONS.md) — plain-English questions and approach-specific assumptions. Preserve its explicit/validation/inferred/unverified distinctions.
4. [CONTACT_LOCALIZATION_LITERATURE.md](CONTACT_LOCALIZATION_LITERATURE.md) — problem formulation, methods, sensor requirements, reference IDs R1–R15 and primary-paper links. Fourteen PDFs were saved in `literature/papers/`; R3 is abstract-only. The PDFs are third-party papers and are not committed (gitignored); use the primary-source links in the review.
5. [tools/analysis/CONTACT_LOCALIZATION_README.md](../../../../tools/analysis/CONTACT_LOCALIZATION_README.md) — reproduction commands, schemas and historical checks.
6. [run_manifest.json](run_manifest.json) and [analysis_summary.json](analysis_summary.json) — machine-readable provenance and completed results.

For changes to contour construction or global alignment, use the **accepted May 2015 USC dissertation**, `doc/Everist_Dissertation_2015.pdf`, as the primary methodological baseline: *Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments*. Read the relevant sections of Chapters 6–8 on Axis, Junction and Search Methods. Printed Arabic page number +12 gives the PDF page number. Do not substitute incomplete dissertation drafts or infer the accepted method from old pose-graph/TORO notes. The dissertation has not been reimplemented or revalidated merely by writing this handoff.

When explaining decisions, use plain language and concrete robot examples before mechanical terminology. The user specifically found unexplained terms such as “structural load paths” unclear.

## 2. What has actually been done

The study was run in a separate clone of `opaque`. At handoff creation, its working tree was clean and HEAD was the following; both study commits were later cherry-picked onto this repository's `main`, with the study code at its original paths in `tools/analysis/`:

- `d2bcb35` — documentation correction.
- `52519b5` — analysis additions; historical validation recorded in the commit.
- Upstream baseline: `4bf503d69be9e781e5299fb2329907d69999956e`, merge of PR #70, `sim-realism`.
- Origin: `https://github.com/jacobeverist/opaque.git`.

This was the latest upstream `main` **at the original study's start**, not a statement about the latest remote revision now. Before new implementation, inspect current status/history and any new instructions. If current upstream is needed, verify and record it; do not silently pull over local work or reinterpret old results as results from new code. Continue in this repository rather than creating another clone or copy.

### Completed evidence

Ten sweeps, 840 targets and 47,932 control frames were evaluated using unchanged upstream controller/mapping behavior:

- All 290 declared stalls coincided with active-arm wall contact in the tested cases.
- 112/290 involved only intermediate links.
- Median gap between proposed tip-ahead rectangle and nearest contact: 11.8 cm.
- Target-end recall: 74.9%, under the endpoint-window definition in `REPORT.md`.
- Boundary clipping discarded 167/290 cues. Results conditional on the remaining cues are not overall accuracy.
- Historical validation: 31 tests passed; 12 saved trace fields reproduced byte-identically in the recorded environment.

**Limits:** one seed, ideal actuators, frictionless walls, limited geometries, no hardware validation and no scored global map. Historical test success is not a new test run. These results do not prove hardware detector precision or recall of every physical contact episode.

### Not completed

Map-cue ablation, all-link candidate localization, active probing modifications, robustness experiments, and global-map comparisons in the recommendations remain **proposals**. Do not describe them as implemented or validated without inspecting subsequent commits and artifacts.

## 3. Scientific and sensing rules

### Allowed inputs

- Measured joint positions; velocities or other derivatives with their estimation method recorded.
- Motion commands and controller context, clearly identified as commands rather than measurements.
- Measured torque/current if available, or calibrated effort estimates with their limitations explicit.
- Internal structural force/torque (F/T) sensing, including **wrist F/T**, is permitted.
- Onboard base-motion estimates, including wheel odometry, with uncertainty acknowledged.
- Known robot dimensions, joint axes, kinematics and surface geometry.
- Prior map evidence constructed from permitted observations.

Do not presume a torque/current/F/T channel exists merely because MuJoCo can expose one. Inspect the robot I/O interface and distinguish hardware-available signals from proposed instrumentation.

### Outside the runtime sensing scope

Bump/contact switches, whiskers, tactile skins, environmental vision and range sensing. External instruments may supply evaluation labels if explicitly separated from runtime inference.

**Sensor placement matters:** wrist F/T directly observes loads carried through the distal hand/tool assembly, not every earlier arm-link contact. An individual arm-root F/T sensor observes a different combination of loads. A sensor under a whole platform is not automatically an individual-arm sensor.

### No simulator-truth leakage

MuJoCo collisions, wall geometry, true body/link poses, geom IDs and true contact forces are **evaluation-only**, not runtime hints. Keep an explicit sensor/evaluator interface boundary. Inspect and retain the existing `SensorOnly` protection in the analysis code; new modules must not bypass it by accessing simulator internals.

For replay of `sweep_traces.npz`:

- Potential inference inputs: `command`, `actual`, `error`, `odometry`, plus time/control indexing as appropriate. Verify their construction and frames first; derived error is not an independent effort measurement.
- Forbidden inference inputs: true `base`, true `links`, `active_wall`, `any_wall`.
- Run names, wall/map names and filenames must not indirectly reveal the obstacle layout to candidate selection.
- `contact_geometry.jsonl.gz` is truth/evaluation data only.
- Reconstruct inferred link poses from measured joints, known geometry and permitted pose estimates—not saved true link poses.

Add tests that deny or omit truth access and establish that detection/localization outputs do not depend on truth fields. Evaluation scores should of course change when evaluation labels change; inference outputs should not.

### Preserve these distinctions

1. Detecting obstruction is not identifying the link.
2. Identifying the link is not locating a point on it.
3. Distal-link contact is not necessarily tip contact.
4. Alternative explanations of one contact are not simultaneous physical contacts.
5. A candidate region is not a region whose every cell is occupied.
6. The edge of explored free space is not automatically a wall.
7. A correct link-relative contact is not automatically correct in the world map.
8. A converged estimator or low fitting error is not proof of a unique solution.
9. Learned distribution coverage is not selected-point accuracy or calibrated probability.
10. Gaps relative to this platform are not established claims of literature novelty.

## 4. Source map and implementation approach

Historical paths may have changed. Inspect current definitions before editing. Known starting points at the study revision:

- `src/darkmapper/robots/arm/behaviors.py` — sweep behavior.
- `src/darkmapper/robots/arm/detectors.py` — joint-motion/error contact detection.
- `src/darkmapper/robots/arm/body.py` — measured body/tip geometry and callbacks.
- `src/darkmapper/robots/arm/io.py` — arm I/O contract.
- `src/darkmapper/perception/local_maps.py` — swept geometry, proposed obstacle cues, boundary clipping.
- `src/darkmapper/sim/mujoco_arm.py` — simulator; truth extraction stays on evaluator side.
- `tools/analysis/contact_localization.py` — historical sweep evaluator and exports.
- `tools/analysis/contact_localization_config.json` — historical study configuration.
- `tools/analysis/test_contact_localization.py` — historical evaluator checks.
- `tests/sim/test_mujoco_arm.py`, `tests/robots/test_arm_skills.py` — existing targeted tests.

Before adding code, trace the actual call chain from declared stall to proposed quad to retained obstacle pixels. Preserve a named, reproducible **legacy** mode. Prefer small, testable changes with explicit configuration over a silent global replacement. Preserve the original study script/config where possible; add a new experiment module/config rather than rewriting historical evidence to match a new method.

## 5. Staged implementation and acceptance criteria

### Stage 0 — Establish the current baseline

- Read the documents and inspect current source, Git status and environment.
- State the exact scope of the current task and the proposed smallest change.
- Run targeted tests; investigate discrepancies before treating historical results as reproduced.
- Record exact revision, local changes, package versions, random seeds and configuration.

**Done when:** baseline behavior and discrepancies are documented, and truth separation is intact. Do not spend a long run reproducing everything if a small test already exposes a blocking mismatch.

### Stage 1 — Map-update ablation: default first implementation

Compare on identical recorded sensor histories:

- **Legacy:** current swept-body mapping plus tip-ahead obstacle cues.
- **No positive contact cues:** retain swept-body/self-occupancy evidence, but do not add occupied cells from stall events.

Keep observation histories, coordinate conventions and all unrelated settings identical. Disabling cues must not accidentally disable free-space accumulation or erase an unrelated map layer. Test this explicitly. Retain declared events for evaluation even when their positive map update is disabled.

Score proposed cues and retained pixels separately. Do not reward an empty map merely for avoiding false positives: include coverage and observed-boundary support. With existing traces, claim only local-map evidence. A later route with multiple observations and revisits is required for global-map conclusions.

**Done when:** both modes run reproducibly, legacy behavior is regression-tested, the no-cue mode preserves the intended swept evidence, and the comparison identifies whether positive cues help or hurt at the tested scale. A negative/no-improvement result is valid.

### Stage 2 — Explicit events, candidates and abstention

Separate an obstruction event from contact-location hypotheses and from the decision to commit occupied map evidence. Represent timestamp/window, arm identity, candidate links/regions, informativeness/base-motion status and decision reason. Do not label heuristic scores as calibrated probabilities.

Start by storing unresolved hypotheses outside the occupancy raster. A single uncertain event must not independently mark all candidate cells occupied. Treat repeated correlated stalls as correlated evidence.

**Done when:** intermediate-link ambiguity and fully uninformative cases can be represented without a forced tip selection or fabricated occupied region; these behaviors have tests.

### Stage 3 — Interpretable moving-window candidate scorer

Use measured motion **before** full stall. Sample known link surfaces, reconstruct candidate point velocities including available base motion, and score consistency with stationary-wall contact. Preserve multiple candidates and an uninformative outcome.

R9's published velocity method assumes the contacting link is known. Searching all links is a proposed adaptation requiring independent validation. Full stop can make all candidates satisfy zero velocity; stationary links can also remain ambiguous. Corners, surface-normal ambiguity and uncertain root motion require conservative treatment.

**Done when:** held-out tests quantify true-contact coverage and candidate size/false candidates, include distal/intermediate and no-contact cases, and demonstrate abstention under full stall or inadequate motion information. Do not use true link labels to choose the deployed candidate link.

### Stage 4 — Map-relevant validation and base robustness

Collect a short multi-observation route with straight, bent/junction interactions and a revisit. Compare modes using the same contour/registration algorithms. Record map coverage, false blockage, missed/spurious branches, observed-boundary error, revisit consistency and registration failures.

Stress base stability explicitly. Separate body-relative localization error from world-registration error. Then vary selected realistic friction/compliance and actuator conditions, with independent repeats. Do not begin with an expensive full factorial study.

**Done when:** claims match the actual tested conditions, failures and abstentions are included, and any map gain cannot be explained only by reduced coverage or selected successful trials.

### Later, only when justified

- Small reversible probing actions: validate safety, base movement and contact switching; do not assume a wedged arm can move safely.
- Effort-based candidate fitting: only after available torque/current signals and residual calibration are verified.
- Temporal/multi-contact filtering: after simpler hypotheses expose the need; explicitly test multiple contacts on one link.
- Root F/T instrumentation: separate hardware/information-gain task, not presumed available.
- Learned fields/diffusion: later comparisons, not the default first build. R12/R13 require substantial robot-specific modeling/data and assumptions.

A failed decision gate should produce a diagnosis and revised bounded experiment, not automatic escalation to a more complicated model.

## 6. Evaluation rules

- Separate calibration/development data from held-out evaluation. Do not tune thresholds on the reported test trajectories.
- State whether detection metrics concern physical episodes, control endpoints, or target ends. Do not mix them.
- Report missed contacts, wrong links, candidate size/coverage and false candidates—not only nearest-candidate error.
- Separate raw proposals from boundary-clipped map contributions and conditional from unconditional accuracy.
- Assess free-space coverage as well as false obstacles. A conservative but uninformative map is not automatically better.
- Include base error, materials/friction, contact multiplicity and independent-trial variation in the claim scope.
- Use real simulator contacts or external instrumentation only as evaluation truth. Do not pass them to the estimator to obtain a favorable score.
- If a method cannot localize, allow “unresolved.” If a signal is unavailable or an assumption was not checked, say so.

Useful unit/regression cases include: no obstacle; legacy equivalence; contact updates disabled; intermediate contact with free tip; multiple alternative candidates; full-stop uninformative motion; moving-base transforms; two contacts on one link; denied truth access; coordinate/grid conversions.

## 7. Environment and commands

Study folder: `doc/analysis/arm/contact_localization/`. Code: `tools/analysis/contact_localization*.py`, `contact_localization_config.json`, `contact_localization_requirements.txt`. Run commands from the repository root, in the repository venv (see `CLAUDE.md`). The analysis needs pandas, shapely and openpyxl, which the package does not install: `uv pip install pandas shapely openpyxl`.

```bash
git status --short
git log -3 --oneline

uv run pytest tests/sim/test_mujoco_arm.py tests/robots/test_arm_skills.py \
  tools/analysis/test_contact_localization.py -q -o addopts=''
```

These are the historical targeted tests, not the complete future acceptance suite. Add tests for each new behavior and use the repository's checks (`tools/check.sh`). Historical study runtime was Python 3.14.4 / MuJoCo 4.1.0 on Linux; the repository venv is Python 3.13. Do not claim equivalence without recording the actual environment.

Reproduce historical sweeps only when needed, and use a **new** output directory:

```bash
# Stop if this destination already exists; select another name rather than overwrite it.
test ! -e doc/analysis/arm/contact_localization/runs/baseline-reproduction-01 && \
uv run python tools/analysis/contact_localization.py \
  --config tools/analysis/contact_localization_config.json \
  --output doc/analysis/arm/contact_localization/runs/baseline-reproduction-01
```

Always pass `--output`. The script's default, `..`, was the study folder when run from the separate clone; from this repository's root it is the directory above the repository.

`sweep_traces.npz` (23 MB) is gitignored and kept only in the local study folder; a reproduction run regenerates it.

## 8. Files, Git and delivery

- Keep code in this repository. Inspect unrelated changes; never discard them.
- Commit each completed implementation piece with what changed and how it was checked. Do not assert tests passed unless run; record skips or failures honestly. Do not push without authorization.
- Keep new experiment outputs under `runs/<descriptive-run-id>/` in this study folder. Preserve the original root-level results and source reports.
- Write reusable implementation/tests inside the existing repository; do not scatter executable copies beside reports.
- Prefer Markdown reports and `.xlsx` tables unless another format is requested. Use relative links and document units, frames and provenance.
- Keep simulator truth and sensor-only trace fields clearly separated in new schemas, even if old files combine them.
- Scratch/cache files belong outside the repository. Do not retain build caches/test reports as research deliverables. Check workspace capacity before generating many files; preserve user data.
- No new UI/mini-app, bulk dependency installation, large training job or hardware redesign unless the task calls for it.
- At completion, give a short result, exact tested revision/configuration, relevant failures/limits, artifact links and the next evidence-based decision. Do not rewrite proposals as successful results.

## 9. First-action checklist for an implementation agent

1. Read the recommendations and original evidence, then the assumptions/reference sections needed for the chosen stage.
2. Inspect repository state and the current sensor-to-map call chain.
3. Confirm which observations are available and enforce truth separation.
4. Propose the smallest Stage 1 change and its tests; preserve legacy behavior.
5. Implement and evaluate the local replay ablation before claiming global-map improvement.
6. Commit the checked work and report what the evidence supports—then decide whether Stage 2/3 is warranted.
