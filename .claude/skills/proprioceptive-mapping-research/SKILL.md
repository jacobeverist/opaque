---
name: proprioceptive-mapping-research
description: Guide for investigating, reviewing or evaluating the dual-arm holonomic proprioceptive mapper in this repo (self-occupancy sensing to global maps), with the prior analysis artifacts in doc/analysis/ (arm and snake studies) and tools/analysis/. Use for research questions about mapping quality, odometry versus map-fit placement, branch/topology evaluation, evidence semantics (free/unknown, alpha fill, contact), or comparing the implementation with the 2015 dissertation method (Ch. 2-9). Not for routine code edits.
---

# Skill: self-occupancy sensing to usable global maps

## Purpose

Use this guide when investigating, reviewing or evaluating the existing **dual-arm holonomic proprioceptive mapper** in [jacobeverist/opaque](https://github.com/jacobeverist/opaque).

The objective is to understand how self-occupancy sensing produces useful global environmental maps after removing snake-specific locomotion and motion-estimation complications. Do not treat a working visualization as a research result or propose the already implemented platform transition again.

## Primary methodological reference

**Jacob Everist. _Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments_. PhD dissertation, University of Southern California, May 2015.** Use the [accepted dissertation PDF](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/doc/Everist_Dissertation_2015.pdf) as the primary account of the method—not the 2009 paper or the incomplete `doc/Dissertation/` draft chapters. Page citations below are **printed dissertation pages**; add 12 for PDF-viewer page numbers.

Use this source hierarchy:

1. **Accepted 2015 dissertation:** methodological rationale, algorithm definitions, assumptions and original experimental objectives.
2. **Pinned current repository:** what the dual-arm implementation actually does. Methodological lineage is not proof of line-for-line equivalence.
3. **Earlier papers and draft chapters:** historical context only, explicitly identified as such. Do not import their chapter numbering or backend descriptions into the accepted dissertation.

## Dissertation method to preserve

The baseline is the dissertation's complete sensing-to-global-map pipeline, not just posture-image generation:

| Accepted dissertation | Methodological role | Interpretation for the dual-arm system |
|---|---|---|
| Ch. 2, §2.2, pp. 16–28 | Obstacle exclusion turns known body geometry and proprioception into posture images with **free/unknown** states; alpha hulls complete and summarize the sampled space. A boundary can be an obstacle or an exploration frontier. | Preserve body-occupancy evidence and its assumptions. Keep alpha-inferred fill separate from directly sampled free space; do not call the completed hull a wall measurement. |
| Ch. 2, §2.3, pp. 29–36; Ch. 5, §5.12, pp. 96–98 | Stable support allows one half to probe while the other anchors. Separate front/back images accommodate reference discontinuities; progressive compliant probing increases coverage. | Retain the two probing directions. The base replaces snake anchoring, but support stability still needs evidence. The present fan controller preserves the sensing principle, not the dissertation's exact command sequence or sampling schedule. |
| Ch. 3, §§3.2–3.3, pp. 39–46 | Alpha-hull skeletonization, pruning and smoothing produce **spatial curves**; arch, bloom and bend provide void-space landmarks. Straight curves constrain lateral alignment more strongly than longitudinal placement. | Preserve local descriptors while checking changed geometry and coverage. Arch/bloom thresholds assume constant pipe width in the dissertation. |
| Ch. 4, §§4.2–4.3, pp. 51–61 | Stable reference poses and the posture-curve-generated frame separate body articulation from a useful robot pose. A **posture curve** describes the robot; a **spatial curve** describes sensed space. | The rigid base supplies a natural root frame. Current GPAC compatibility and its transforms remain implementation facts, not 39 measured arm joints. |
| Ch. 6, §§6.2–6.3, pp. 107–119 | Naive pairwise overlap gives way to an aggregate **Axis Method**; its fixed past poses and single-axis representation motivate later methods. | Do not mistake the axis-only precursor for the final global mapper. |
| Ch. 7, §§7.1–7.2, pp. 120–134 | **Junction Method:** contained/extending/diverging observations, branching skeleton maps and **splices** support mapping at junctions. | Evaluate branch identity and connectivity, not only contour smoothness. |
| Ch. 8, §8.2, pp. 136–152; Algorithm 18, p. 155 | **Search Method:** jointly searches observation poses, skeleton memberships and relative parent/child branch transforms. Its phases are Motion Estimation, Add to Skeleton Map, Overlap Skeletons, Localization and Merge Skeletons. | Odometry replaces the action-based motion prior; it does not replace the entire mapping/search problem. Current particles, branch hypotheses and skeleton assembly should be traced against these roles. |
| Ch. 9, §9.1, pp. 156–158; §9.2, p. 159 | Functional objective: another robot can navigate using the map. Evaluation includes topology and pose/orientation error, junction variants and parameter changes. | Use navigational utility and topology as primary outcomes alongside geometric error; separate mapping failures from failures to move or explore. |

**Correction to earlier framing:** the accepted dissertation's global-mapping baseline is the axis → junction → search progression in Chapters 6–8. The earlier pose-graph/TORO characterization came from draft material and must not stand in for the final dissertation's method.

## Provenance and status

This guide reflects source inspection of commit [`611f070e42aa523a3482bc8a4b0f0512774a04cb`](https://github.com/jacobeverist/opaque/tree/611f070e42aa523a3482bc8a4b0f0512774a04cb), retrieved on 2026-12-06. Relevant tests were inspected, **not executed** in that review. Pin a new revision and recheck behavior when the repository changes.

Distinguish three kinds of claims:

1. **User facts:** the user reports building a holonomic robot with forward and backward probing arms, closely preserving the snake's sensor modality; the base uses wheel odometry.
2. **Verified source behavior:** the repository implements a corresponding MuJoCo robot, probing controller and integrated mapper, described below.
3. **Unestablished performance:** physical-system accuracy, calibrated wheel uncertainty and general global-map reliability are not established by source inspection or the existence of tests.

Save requested deliverables under `doc/analysis/` (`arm/` or `snake/`), code under `tools/analysis/`. Record proposed experiments in `doc/analysis/proposed_experiments.md`.

## Current implementation: facts to preserve

| Concern | Inspected behavior |
|---|---|
| Platform | `RunConfig` defaults to `robot_type="arm"`; snake remains selectable. `cli.build_arm` builds the model and navigator. |
| Geometry | Defaults: disk base radius 0.12 m; two planar six-link arms; links 0.15 m × 0.0375 m; 1.02 m center-to-straight-tip reach per side. These are simulator defaults, not independently verified hardware dimensions. |
| Interface | `robot.Body` and `control.arm_body.ArmBody` supply the mapper with poses, footprints, tips and odometry. The platform-independent interface already exists. |
| Frame convention | Root is the base center with yaw = base yaw + π; front is negative root-frame x. Preserve the conversion between root yaw and physical forward yaw. |
| Measured versus compatibility geometry | The default arms have 12 joint angles total. `ArmBody.posture` supplies 39 straight compatibility poses for inherited posture/GPAC processing; these are not measured joints. Curved-arm footprints use `arm_angles` through `_links`. |
| Sensing cycle | Front sweep and back sweep produce two meaningful nodes per stop. Targets fold and progressively extend the selected arm over a ±90° fan in 15° increments; the other arm stays commanded straight. |
| Sampling / contact | Every four simulation frames a footprint is sampled. Contact is inferred after five low-motion frames with joint error above 0.3 rad; targets also end on settling or timeout. |
| Local evidence | `LocalNode.update` calls `Body.footprint` and `LocalMaps.add_footprint`. Full occupancy includes both arms and a square base approximation; directional sweep includes the selected arm. |
| Motion prior | The arm route uses raw odometry deltas instead of snake step/in-place guesses. `map_user.odometryDelta` (module-level) includes local GPAC transforms. Paired observations share a pose downstream. |
| Global mapping | Existing particle localization, map/path hypotheses, hulls, medial features and branching remain active. A 0.05 m translation-change guard limits map-fit corrections on the odometry route. |
| Feedback | Each stop localizes its pair and resets the body's estimated-pose correction. Navigation then uses that estimate and map paths. Raw odometry history is not overwritten by the reset. |

Do not reopen the single-arm design question, remove paired nodes by default, demand 39 measured arm angles, or assume snake-only motion guesses still drive the arm route.

## Working relationship

- **Research first:** agree on the question and decision before proposing implementation or experiments. Do not build unsolicited tools.
- **Reuse first:** inspect the current method before replacing it. Prefer a focused comparison or diagnostic over a new SLAM architecture.
- **Respect expertise:** explain consequential findings and assumptions, not elementary robotics. Ask only for missing information that changes the next decision.
- **Claim discipline:** separate inspected code, executed tests, measured performance and proposed changes. Do not translate a test name or comment into a demonstrated result.
- **Sensing equivalence:** preserve the forward/back probing principle while checking numerical geometry, physical assumptions and descriptor behavior separately.

## Evidence rules

- **Self-occupancy:** reconstructed body footprints establish conditional free-space evidence given accurate geometry, angles and placement. They do not measure the whole environment.
- **Sampling:** claim sampled footprints, not continuous swept volume, unless an explicit motion model and checked interpolation justify the latter.
- **Unknown:** unvisited regions remain unknown; a free/unknown frontier is not automatically a wall.
- **Derived shapes:** keep alpha completion, smoothing, hulls and medial descriptors distinct from raw footprint evidence. Track unsupported fill and omitted observed area separately.
- **Contact localization:** a joint-error/stall event is not necessarily a tip contact. The current callback places an obstacle rectangle ahead of the selected tip and clips it to the frontier; treat this as a heuristic.
- **Pose uncertainty:** a union over possible poses indicates possible free space, not guaranteed free space. Do not enlarge nominal free regions and describe the result as conservatively free.
- **Truth provenance:** distinguish direct estimator inputs, synthetic sensor generation, simulator control and evaluation. In this simulator odometry itself is generated from actual displacement; do not claim total truth independence.

## Source-first workflow

### 1. State a narrow mapping question

Examples: Does map fitting improve on odometry placement? Does alpha completion change connectivity? Are discovered branches retained? Which errors arise in local geometry versus inter-stop registration?

Specify the baseline, comparison and criterion before changing code. Frame the question as testing how the dissertation's sensing and skeleton/search method behaves with rigid-base support and odometry—not inventing a new sensor modality. Do not return to snake gait optimization as the default problem.

### 2. Follow the actual current call chain

Read these modules under `src/darkmapper/` as needed, not indiscriminately:

| Stage | Entry points |
|---|---|
| Selection and settings | `config.py`, `cli.py`: `ArmConfig`, `RunConfig`, `build_arm` |
| Robot and synthetic odometry | `sim/mujoco_arm.py`: `ArmParams`, `step`, `_integrate_odometry` |
| Frames and evidence geometry | `robot.py`; `darkmapper/robots/arm/body.py`: `_links`, `footprint`, `posture`, `reset_pose` |
| Probing / exploration | `darkmapper/robots/arm/behaviors.py`: `fan`, `Sweep`, `DriveTo`; `darkmapper/robots/arm/navigator.py`: `_stop`, `_run` |
| Local evidence / descriptors | `mapping/local_node.py`; `perception/local_maps.py`, `hull.py`, `skeleton.py` |
| Odometry integration | `mapping/map_user.py`: `odometryDelta`, `newNode`, `forceUpdate`; `mapping/bayes_mapper.py`: `loadNewNode`, `integrateNode` |
| Particle priors and fits | `estimation/particle_filter.py`: `displaceParticle`, `ODOM_LOCALIZE_LIMIT`; `estimation/pose_particles.py` |
| Global structure | `mapping/paths.py`, `skeletons.py`, `map_state.py` |

`estimation/motion.py` remains relevant to the snake/fallback path; its presence does not mean the odometry-equipped arm route uses its step guesses. Compare the current call chain with accepted dissertation Chapters 6–8 by algorithmic role, not by assuming that draft pose-graph/TORO material defines the final method.

### 3. Check semantics before changing architecture

Verify transform directions, base/root yaw offset, joint signs, compatibility versus measured posture, node pair identity and how GPAC transforms enter odometry deltas.

For raw base/root poses `O_i` mapping frame i into a common odometry frame, `inverse(O_i) · O_j` maps frame j into frame i. Compare that definition to the implementation's GPAC-adjusted delta rather than substituting frames implicitly.

Keep local evidence and adjustable placement traceable so corrected global maps can be reconstructed. If proposing new uncertainty handling or data retention, label it as a proposal rather than existing behavior.

### 4. Evaluate implementation-specific assumptions

Prioritize these checks when relevant to the agreed question:

- **Odometry model:** simulation integrates actual per-frame body motion with componentwise Gaussian noise proportional to each increment. CLI `ArmConfig.odom_noise` defaults to 0.02, whereas direct `ArmParams()` defaults to zero. This is not calibrated wheel encoder/slip physics.
- **Proposal versus sensor noise:** particle displacement adds spread `odomNoise*abs(delta_component)+0.001`; this differs from the simulator's increment-noise process. Do not conflate either with a measured covariance.
- **Alignment ambiguity:** the current 0.05 m guard constrains translation change, not all pose observability or a covariance-normalized residual. Straight/repeated spaces can still support ambiguous fits; do not force a unique constraint from overlap alone. This follows the dissertation's weak longitudinal spatial-curve correlation (p. 42). Its search parameterization also assumes poses on or near splices (§8.2.1, pp. 137–140); holonomic lateral motion makes that assumption worth testing, not automatically invalid.
- **Base footprint:** simulated body is a disk but mapping uses a circumscribing square. Its corners are not established free by disk occupancy alone; quantify any effect before attributing errors to alpha or registration.
- **Contact/control physics:** frictionless contacts, disabled self-collision and simulator-pose-based base holding simplify the problem. Do not infer hardware robustness from them.
- **Planar scope:** a planar free observation does not establish clearance at other heights or for every travel configuration.
- **Geometry ports:** the current alpha routine accepts a squared circumradius and retains its longest loop; the legacy grid uses a nonstandard half-spacing convention. The dissertation describes alpha construction with circle radius r (§2.2.3, pp. 26–28), so do not transfer numerical alpha values without checking units and conventions.
- **Current versus historical numerics:** current PCA code bounds its iteration and handles rank deficiency. Do not repeat the older adapter's unbounded-PCA warning as a current upstream defect.

### 5. Use tests according to what they assert

Inspect `tests/sim/test_mujoco_arm.py`, `tests/robots/test_arm.py` and `tests/test_scenario.py` for robot motion, contact behavior, frames, front/back coverage, two-stop odometry and side-branch scenarios.

A test's existence is not a passing run. Record revision, configuration, seed, commands and outcomes whenever tests are actually executed. The side-branch scenario accepts a second path at any saved stop and notes later merging: it is not proof of persistent topology or final-map accuracy. Conversely, merging itself is not a defect: accepted dissertation §8.2.6, pp. 151–152, intentionally merges skeletons. Evaluate whether distinct routes and valid connections are preserved, not whether every intermediate branch identifier survives.

### 6. Isolate mapping benefit

A minimal comparison uses identical arm observations and odometry:

- **Baseline:** raw-odometry placement of local evidence.
- **Candidate:** the implemented particle/map corrections applied to that evidence.

The controller consumes corrected map poses, so two closed-loop runs may take different trajectories and collect different data. Use replay for an estimation-only comparison, or explicitly evaluate the changed exploration policy as well.

Anchor the evaluation in dissertation Ch. 9: pose/orientation error, topological consistency and the ability of another robot to navigate using the map. Its experiments vary junction type, entrance offset, sensing and geometry; variable-width experiments disable features that assume constant width (§9.1, pp. 156–158). Do not reuse the snake's physical parameters or action prior as dual-arm defaults.

**Proposed extensions for this platform—not metrics claimed as implemented or reported in the dissertation:** separate local free-space fidelity, relative-stop pose error and global map consistency; measure falsely free area, omitted observed area, temporal branch correctness and connectivity. Test route feasibility for the base **and the arms' travel configuration**; the present drive controller commands both arms straight. Use reference geometry/poses for evaluation while documenting their separate role in synthetic odometry generation. Report Cartesian and orientation errors separately: the dissertation notes that featureless straight pipes can accumulate Cartesian drift despite useful mapping (§9.2, p. 159).

## Implementation checks when changes are requested

Test kinematics and rigid-transform consistency; root/base yaw conversion; measured footprint versus compatibility posture; pair-shared poses; odometry-delta/reset composition; evidence topology and area accounting; and degenerate-input failure handling. Test removal of direct truth inputs only where independence is actually claimed—do not silently retain truth-derived synthetic odometry and call the entire system truth-free.

Preserve component/hole information and distinguish geometry approximations from inferred environmental structure. Report failures and unobservable cases alongside successful results.

## Artifact boundaries

`doc/analysis/arm/holonomic_mapping_transition.md` is the source-linked companion review for `611f070`. The self-occupancy replay (code `tools/analysis/self_occupancy/`, report, validation and exports in `doc/analysis/snake/self_occupancy/`) still describes the older full-snake fixture at `12e51e1`; this document update does not update that replay or turn it into dual-arm/global validation. The synthetic 2009 tube-mapping model (code `tools/analysis/tube_mapping_2009/`, report and exports in `doc/analysis/snake/tube_mapping_2009/`) is a separately scoped study of the snake contour method; see its README before using it. Proposed, not implemented, experiments are in `doc/analysis/proposed_experiments.md`.

Finish each task with the finding, supporting evidence, limits and only the next decision actually needed. Do not expand the project by default.
