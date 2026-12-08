# DarkMapper Refactor Plan

## Context

The Python 3 port (branch `worktree-py3-run`, commit `e63df2615`) builds and passes `src/tests/smoke_test.py`, but the code keeps its 2014 structure: about 64k lines in `src/opaque`, god modules (`maps/shoots.py` 5.7k lines, `maps/MapState.py` 4.5k, `maps/gen_icp.py` 3.6k, `maps/LocalNode.py` 3.3k), global state, `exec`-based save files, hand-built multiprocessing queues, `print` logging, Cython helpers and a C++ Bullet wrapper.

Decisions:

- Fidelity: keep the same structure and algorithms; numerical equivalence with the dissertation runs is not required.
- Scope: rebuild the whole system (simulation, control, perception, mapping, estimation, tooling).
- Physics: MuJoCo replaces Bullet, and its viewer replaces Ogre.
- Approach: gradual migration. A new package `darkmapper` grows beside `opaque`; the legacy code keeps running and switches to new modules as they land, until it can be deleted.
- Verification: unit tests and short scenario tests only. No long simulation runs to verify a change.

## Baseline Facts

- `startSim.py` reaches 55 of 138 modules in `src/opaque` (40k of 64k lines): 23 in `maps`, 22 in `behaviors`, 2 in `pose`, 2 in `robot`, 6 top level (`TestNavigation`, `TestProcess`, `SnakeControl`, `ControlError`, `CmdDrawThings`, `DrawThings`).
- Reachable behaviors: `AdaptiveAnchorCurve`, `AdaptiveStep`, `Anchor`, `AnchorTransition`, `BackConcertinaCurve`, `Behavior`, `Curl`, `FastLocalCurveFit`, `FrontAnchorFit`, `FrontExtend`, `GlobalCurveFit`, `GlobalCurveSlide`, `HoldPosition`, `HoldSlideTransition`, `HoldTransition`, `PathStep`, `PokeWalls`, `SplineFit`, `Transition`, `ValueStability`, `VoronoiFit`, `functions`.
- Robot API used by control and mapping code (call counts): `getServo` 59, `numSegs` 44, `getServoCmd` 35, `getActualJointPose` 30, `segLength` 21, `setServo` 18, `getProbeState` 18, `segWidth` 15, `getJointWRTJointPose` 12, `setJointTorque` 9, `getJointPose` 8, `maxTorque` 6, `getWalls` 5, `getActualSegPose` 5. `_mgr`/`_ent` (42) are Ogre leftovers.
- `getActualJointPose` and `getActualSegPose` return simulator ground truth. The controller and mapper use them in places; the new design keeps ground truth out of control and mapping.
- Robot: 40 segments, segment length 0.15, height 0.1, width 0.15, max torque 1000, friction 1.0, servo commands in degrees, 1/60 s per control frame.

## Target Architecture

Package at `src/darkmapper/`, one `pyproject.toml` at the repo root managed with uv.

```
src/darkmapper/
  geometry/      se2.py (vectorized SE(2) poses), curves.py (one spline/curve class),
                 polygons.py (alpha hull, rasterize), skeleton.py (medial axis -> graph),
                 icp.py (point/curve ICP)
  sim/           robot.py (SnakeRobot protocol, RobotParams, JointState),
                 mujoco_snake.py (MJCF generation, stepping, contacts),
                 worlds.py (map files -> wall geometry), legacy_probe.py (BulletProbe-compatible adapter)
  control/       behavior.py (Behavior protocol: step(obs) -> JointCommand),
                 primitives/ (hold, extend, anchor, curl, poke walls),
                 gaits/ (adaptive concertina step, path step), transitions.py,
                 navigator.py (exploration/navigation state machine, replaces TestNavigation)
  perception/    posture.py (joint angles -> posture), local_maps.py (occupancy, sweep, obstacle),
                 pose_node.py (replaces LocalNode), features.py (bloom/bend spatial features)
  mapping/       paths.py, junctions.py, branches.py, splices.py, path_merge.py,
                 map_state.py, bayes_mapper.py
  estimation/    particle_filter.py
  io/            run directories, serialization of nodes and map states
  viz/           rerun.io logging, matplotlib figures, MuJoCo viewer hooks
  config.py      dataclass configuration (replaces argparse + module constants)
  cli.py         `darkmapper run --world ... --max-poses N`
tests/
```

Rules for new code:

- Dataclasses for state (`Pose`, `Posture`, `JointState`, `PoseNode`, `Path`, `Junction`, `MapHypothesis`, `Particle`). Frozen where practical.
- Point sets as numpy arrays of shape (N, 2) or poses (N, 3), not lists of lists.
- Pure functions for algorithms; I/O, plotting and logging only at the edges.
- Explicit `numpy.random.Generator` passed in; no global seeding.
- `logging` instead of `print`; debug images through `viz`, off by default.
- Type hints throughout, checked with pyright; ruff for lint and format.
- Control and mapping see only proprioception (joint angles, commands, torques). Ground truth is available to evaluation and visualization only.

## Library Mapping

| Legacy | Replacement |
|---|---|
| C++ Bullet wrapper `bulletsnakeprobe`, `BulletProbe.py` | `mujoco` (MJCF snake, position actuators, contacts) |
| Ogre `DrawThings`, `CmdDrawThings` | `mujoco.viewer`, offscreen `mujoco.Renderer`, `rerun-sdk` for poses/maps over time |
| `Pose.py`, Cython `transform`, `reference`, `func` | numpy SE(2) in `geometry/se2.py` |
| Cython `stability`, `behaviors/ValueStability.py` | numpy rolling variance |
| Four `SplineFit.py` copies, `GPACurve`, `StableCurve` | one `Curve` class on `scipy.interpolate.make_splprep` |
| `alphamod` | `shapely.concave_hull` (or keep the scipy Delaunay port) |
| `medialaxis` + MST pruning | `skimage.morphology.skeletonize` + `skan` / `networkx` |
| `nelminICP`, Cython `icp`, `gen_icp.py` | `scipy.spatial.cKDTree` + `scipy.optimize.minimize` |
| python-graph | `networkx` |
| `pca_module` | `numpy.linalg.eigh` |
| Hand-built process pools and queues | vectorized numpy; `concurrent.futures.ProcessPoolExecutor` only where profiling shows a need |
| `exec`/`repr` save files | `msgspec` (or JSON) for metadata, `.npz` for arrays |
| argparse + module constants (`MAX_NODES`, thresholds) | `config.py` dataclasses, loaded from TOML, overridable on the CLI |

## Phases

Each phase is one or more PRs. After every phase, `src/tests/smoke_test.py` (legacy) and `uv run pytest` (new) pass.

### Phase 0: Tooling

- `pyproject.toml` (uv), package skeleton `src/darkmapper/`, `tests/`.
- ruff, pyright, pytest, pre-commit; GitHub Actions running lint, type check and tests on Python 3.13. The workflow (`.github/workflows/ci.yml`) is kept but runs only when started by hand; checks run locally.
- Legacy `src/opaque` excluded from lint and type checks.

Exit: `uv run pytest` passes in CI.

### Phase 1: Prune Legacy

- Delete modules `startSim.py` does not reach (83 modules, about 24k lines), `src/concepts/`, `startQuick.py`/`TestProcess.py` replay path, unused `Test*.py` controllers.
- Delete vendored libraries: `ciba/`, `src/modules/*/bullet-2.*`, `CGAL-4.2`, `boost_1_53_0`, `src/binaries/`, `src/modules/ogre`, `src/modules/toro_module`.
- Delete the Ogre code paths (`DrawThings.py`, `probe._mgr` uses).

Exit: legacy smoke test passes; repository size and line count recorded in the PR.

### Phase 2: Reference Fixtures

- From the legacy code, record small fixtures into `tests/fixtures/` (`.npz`): a short posture sequence; per-node outputs for a few nodes (alpha hull, medial axis, local occupancy map, curve poses, spatial features); a few ICP input/output pairs; a map state after 3-4 poses.
- Tests compare new implementations against fixtures by structure and loose tolerances (same number of paths and junctions, hull area within a percentage, skeleton endpoints within a distance), since numerical equivalence is not required.

Exit: fixture files committed with the script that regenerates them.

### Phase 3: MuJoCo Simulation

MuJoCo comes before the geometry layer because it is the higher-risk change: the behaviors sense walls through joint error under compliant torque limits, so motor and contact behaviour have to carry over before other parts are rebuilt on top.

- `sim/mujoco_snake.py`: generate MJCF from `RobotParams` (40 box links, hinge joints, velocity servos that reproduce Bullet's hinge motor: target velocity (target - angle)/0.1 capped by the per-joint force limit), walls from map polylines as box geoms.
- `sim/calibration.py` scenarios, run once on Bullet into `tests/fixtures/bullet_response.npz` (`tools/record_bullet_response.py`) and on MuJoCo in `tests/sim`.
- `SnakeRobot` protocol: `step()`, `set_joint_targets()`, `joint_angles()`, `joint_commands()`, `joint_torques()`; ground-truth link poses through a separate accessor.
- Legacy adapter: a MuJoCo backend with the `bulletsnakeprobe` API, so `BulletProbe` (and its pose conventions) and `TestNavigation` run unchanged on MuJoCo.
- Tune timestep, actuator gains, friction and damping so the anchoring and concertina behaviors still grip the walls.
- Delete `src/modules/bulletprobe` and the Homebrew Bullet requirement.

Exit: a MuJoCo movement test (joints track commands, robot stays inside walls); legacy `startSim.py` runs its first few poses on MuJoCo.

Status: done. Rigid joints use joint equality constraints instead of position actuators (force actuators either let held joints bend under wall loads or pushed segments through the walls). The bounded fixture run reaches 4 nodes in about the same number of frames as Bullet; `tests/fixtures/*.npz` were re-recorded on MuJoCo.

### Phase 4: Visualization

Replaces the Ogre animation of the legacy probe with views of the MuJoCo physics state.

- `viz/mujoco_view.py`: `LiveViewer` (interactive `mujoco.viewer`, camera tracking segment 9 top-down as the Ogre camera did, synced at most 60 times per second or at simulated speed with `--realtime`) and `VideoRecorder` (offscreen `mujoco.Renderer` to mp4/gif at simulated speed).
- Segments shade from orange to red with joint error |command - angle|, as the Ogre view coloured segments by joint error; red at 0.3 rad, the wall-contact threshold in `AdaptiveStep`.
- `startSim.py --viewer [--realtime]` (run under `.venv/bin/mjpython` on macOS) and `--record run.mp4 [--recordEvery N]`.
- Map and pose-graph views (rerun.io) stay in the application phase.

Exit: a bounded `startSim.py --record` run writes a video of the robot moving through the map; colouring and recording have tests.

### Phase 5: Geometry Layer

- `geometry/se2.py`, `curves.py`, `polygons.py`, `skeleton.py`, `icp.py` with unit tests.
- Strangler step: point legacy callers at the new functions where signatures allow (for example `alphamod.doAlpha`, `pca_module`, `graph` usage, `Pose` conversions), so the legacy pipeline exercises them.

Exit: unit tests pass; legacy smoke test passes using the new geometry; Cython `func`, `icp`, `transform`, `reference`, `stability` and `nelminICP` are no longer imported by legacy code.

Status: done. `geometry/` has `se2`, `chain`, `polygons` (with `alpha_shape`), `skeleton`, `graph`, `pca` and `icp`; `perception/stability.py` replaces `ValueStability`. All Cython modules, `src/modules/` (python-graph, pca_module, alphamod, medialaxis) and the build steps are removed. Hot paths use numba and were benchmarked at or below the Cython time per call on recorded inputs. `graph.py` keeps the python-graph interface with python-graph's MST and Dijkstra tie order instead of `networkx`, whose tie order differs and would change the skeletons; `pca.py` keeps the NIPALS iteration because an exact eigensolver differs by its tolerance. Deferred: `curves.py` (rerouting `SplineFit`) and rewiring `Pose`/`normalizeAngle` onto `se2`; neither was a Cython module, and both change results at the rounding level or above, so they move to the phases that port their callers.

### Phase 6: Perception

- `perception/posture.py` (forward kinematics from joint angles), `local_maps.py` (raster maps with `skimage.draw`), `pose_node.py` (dataclass plus functions replacing `LocalNode` methods), `features.py` (bloom and bend features).
- Legacy `LocalNode` delegates to these functions.

Exit: fixture tests for per-node outputs.

Status: done. `perception/` has `local_maps` (occupancy, sweep, boundary and obstacle maps as uint8 arrays), `hull` (alpha hulls and the GPAC hull), `posture` (GPAC frame, GPAC postures, root pose stabilization), `curves` (the parts of `SplineFit` and `StableCurve` these use) and `skeleton` (medial axis, widths, bloom/arch/bend features, bowtie test, featurelessness), plus `io` (node state as JSON, maps as PNG) and `geometry/pose.py` (the legacy `Pose` arithmetic, vectorized). `LocalNode.py` is now a 300-line adapter over these with the method names MapUser and BayesMapper call; `LocalOccMap`, `LocalObstacleMap`, `LocalBoundaryMap`, `Map`, the `repr`/`eval`/`exec` node files and the dead restore functions in MapUser are removed. `tools/record_fixtures.py` writes `tests/fixtures/perception.pkl.gz` (per node, the ordered map events and every perception output); the tests replay the events and compare all outputs bitwise. Equality needed the legacy arithmetic order kept in a few places: elementwise 2x2 products instead of matmul in `Pose`, `numpy.sum` (pairwise) where the legacy code had it through star imports, and per-call seeded generators in place of the global `random.seed(0)` calls. In a bounded run every `LocalNode` entry point takes less time than before (medial axis 2.5 s to 0.6 s, map synch 1.9 s to 0.6 s). Not done: `pose_node.py` as a dataclass, because the per-node data the mapper copies (`PoseData`) is restructured with `BayesMapper` in phase 7; `SplineFit`, `StableCurve` and `GPACurve` stay for their mapping callers.

### Phase 7: Mapping Core

- Split `shoots.py`, `MapState.py`, `Splices.py`, `MapProcess.py` by responsibility into `mapping/paths.py`, `junctions.py`, `branches.py`, `splices.py`, `path_merge.py`, `map_state.py`.
- `BayesMapper` becomes `mapping/bayes_mapper.py`, an orchestrator over map hypotheses.
- Graphs in `darkmapper.geometry.graph`; persistence through `io/` instead of `exec`.

Exit: fixture test for the 3-4 pose map state (path and junction counts, path shapes within tolerance).

Status: done. `src/opaque/maps` is now `src/darkmapper/mapping` (snake_case module names, history kept with `git mv`). Star imports are replaced with explicit imports from the defining modules, the code is ruff formatted and ruff clean (E501, UP031, B007 and E741 ignored for these modules), and about 60 dead functions, the dead multi-fit and ICP pools and the `exec` restore paths are removed. `shoots.py` is split into `skeletons.py`, `departures.py` and `branches.py`. The three hand-built `Process` + `Queue` pools are one `ProcessPoolExecutor` (`pool.py`) that starts once per run, which brings the bounded run from 20.4 s to 18.6 s. Map state files are JSON. Thresholds with one value across functions are in `constants.py`. Pyright found code that could not run (methods using removed attributes, an undefined plot counter), which is removed or fixed; ten modules that are not typed are excluded from pyright in `pyproject.toml`. `DARKMAPPER_SEED` makes the particle draws reproducible, and `tools/compare_fixtures.py` compares two recordings; every commit of this phase gives a run identical to the one before it. Not done: splitting the `MapState` class (its particle code moves to `estimation/` in phase 8 first), a `MapContext` object (the remaining module globals are plot counters), and a save/restore round trip (nothing restores map state now).

### Phase 8: Estimation

- `estimation/particle_filter.py` with particles as arrays and vectorized displacement, localization and resampling.
- Parallelism only where profiling shows it is needed.

Exit: unit tests on synthetic paths; fixture test against legacy localization outputs.

Status: done, with the array rewrite deferred. `darkmapper/estimation/` has `contacts.py` (`AverageContacts`), `ref_node.py`, `motion.py` (the motion model from `map_process`), `particle_filter.py` (displacement and localization jobs) and `pose_particles.py` (the particle methods of `MapState` as functions over a map hypothesis, about 1.4k lines out of `MapState`). The estimator no longer reads ground truth: it takes the insertion pose as its frame, the first reference and the no-reference fallback are computed from it, and the write-only ground-truth poses on reference nodes are removed with `RefEdge` and other uncalled code. The smoke test runs `AverageContacts` on the MuJoCo probe with `getActualJointPose` made to raise. `record_fixtures.py` records particle poses, weights, splices and member paths per hypothesis, and every commit of this phase gives a seeded bounded run identical to the phase 7 code. Not done: particles as arrays with vectorized displacement and resampling. The displacement and localization jobs already run in parallel on the phase 7 pool, the bounded run shows no time problem there, and a rewrite would change results at the rounding level, which the bitwise fixture comparison would then no longer check. Unit tests on synthetic paths are replaced by that comparison, because the particle functions need a full map hypothesis as input.

### Phase 9: Control

- `control/behavior.py`: `Behavior` protocol with `reset()` and `step(obs) -> JointCommand | Done`.
- Port the 22 reachable behaviors, grouped into primitives (`HoldPosition`, `FrontExtend`, `Anchor`, `Curl`, `PokeWalls`), curve fitting (`AdaptiveAnchorCurve`, `BackConcertinaCurve`, `FrontAnchorFit`, `GlobalCurveFit`, `GlobalCurveSlide`, `FastLocalCurveFit`, `VoronoiFit`), gaits (`AdaptiveStep`, `PathStep`) and transitions (`AnchorTransition`, `HoldTransition`, `HoldSlideTransition`).
- `control/navigator.py`: state machine for exploration and path following, replacing `TestNavigation.py` (1.5k lines).
- Replace controller uses of ground truth (`getActualJointPose`) with estimated poses.

Exit: per-behavior tests on the MuJoCo robot in a straight tube (short, bounded step counts).

Status: done, as a move with the protocol and state-machine rewrite deferred. `TestNavigation`, `SnakeControl`, `ControlError`, `MuJoCoProbe`, `MuJoCoSnakeProbe`, the behaviors and `CmdDrawThings` moved to `darkmapper/control` and `darkmapper/viz/cmd_draw.py` with `git mv`; `src/opaque` has no Python code left. About 40 uncalled methods are removed, star imports are replaced with explicit imports, the code is ruff clean, `Behavior` is annotated (`step(probeState) -> bool`, joint targets in degrees) and pyright checks control except five large modules. Pyright found `BackConcertinaCurve.getPoints` reading an attribute that is never set (`version` for `inversion`), now fixed. Ground truth is out of control: the startup reset of the estimator used the simulator's pose of joint 19 and now uses the estimator's own, and the unused ground-truth read in `MapUser` is removed. That change moves the run: the bounded run still makes 4 nodes and 3 ICP calls, and after a rigid alignment to the actual node poses (now recorded as `h{hid}_gnd_poses`) the RMS node position error is 0.25 m, against 0.31 m with the ground-truth reset. All commits before it give runs identical to phase 8. The smoke test drives `HoldPosition` and `FrontExtend` on the MuJoCo probe in the default map. Not done: the `JointCommand` protocol and the navigator as an explicit state machine over a mapper interface. Both change every behavior and the navigator's control flow, and the bounded run, the only end-to-end check, covers four nodes; they are better done with the phase 10 scenario test in place. The duplicate `SplineFit` in `control/behaviors` stays for the same reason.

### Phase 10: Application and Legacy Removal

- `config.py` (dataclasses + TOML), `cli.py`, run directory output, rerun.io logging, viewer option.
- Scenario test: a few poses in the junction map (formerly `testData/curveEnv/mapFile0004.txt`), bounded to about a minute.
- Delete `src/opaque`, `src/modules`, `startSim.py`, `requirements.txt`; update README and CLAUDE.md.

Exit: `darkmapper run` explores the junction map for a few poses and writes a map; only `src/darkmapper` remains.

Status: done. The tree before the removal is tagged `legacy-final`. `darkmapper.config` holds the run settings as dataclasses (`RunConfig` with a `RobotConfig`) read from and written to TOML; tuning thresholds stay module constants. `darkmapper run` (`darkmapper.cli`, a console script) builds the probe and navigator from a config, writes plots, node and map state files and `config.toml` into a run directory (`runs/<timestamp>/` or `--out`), and takes `--viewer`, `--record` and `--rerun`. `darkmapper.viz.rerun_log` logs ground truth under `world/` (walls, actual posture) and the robot's map under `map/` (estimated posture, node poses, paths, particles, per-node hull and medial axis); logging leaves the run unchanged. The junction map moved to `src/darkmapper/data/curve_junction.txt` and is read with `sim.worlds.load_map_file`. `startSim.py`, `src/tests/smoke_test.py` and `requirements.txt` are deleted; the smoke test's probe, estimation and behavior checks are pytest tests in `tests/control`, and `tests/test_scenario.py` runs `darkmapper run --max-poses 3` (about 20 s) and checks that the map has 4 nodes. `tools/record_fixtures.py` runs `darkmapper.cli` and gives a run identical to the phase 9 code. `tools/bench_geometry.py` and `tools/record_geometry_parity.py` still need a checkout from before phase 5 for their legacy columns.

### After Phase 10: Cleanup (branch `refactor/cleanup`)

Each item was checked with seeded fixtures (`tools/record_fixtures.py`, `tools/compare_fixtures.py`) against `main`; all are identical. Items touching later code were also checked with a 12-node run (`--max-poses 10`), which is identical too. That run has one path, so branching and path following are not reached.

1. Coverage past 4 nodes: done. `record_fixtures.py --max-poses N`; the 10-pose run completes without code changes.
2. Output off by default: done. Debug plots and `map_*.obj` only with `--plots` (`darkmapper.output`); node JSON, state JSON and per-node PNG maps are always written. The 4-node run went from 19.2 s to 16.6 s.
3. Deterministic term IDs: done. A counter replaces `uuid4`; two seeded runs write byte-identical state JSON.
4. Duplicate modules: `control/behaviors/functions.py` removed. Kept: the two `SplineFit` (different algorithms), `legacy_pose.Pose` (per-point arithmetic, faster than the vectorized `Pose` for single points), `ValueStability` (differs from `JointStability`).
5. Large modules split: `MapState` operations into `paths.py`, `junctions.py`, `navigation.py` (`map_state.py` 2.7k to 660 lines); `origins.py` and `branch_points.py` from `branches.py`; `icp_geometry.py` from `gen_icp.py`; `skeleton_paths.py` from `skeletons.py`. pyright on the moved code found three bugs: `rootPoint` from a leftover loop variable, term matching reading a tuple index from a dict (each later match replaced an earlier one), and prints of a loop variable after its loop.
6. Navigator: done in part. `NavState`/`PathState` enums with one method per state; `exit()` replaced by `RunFinished`; `navigator.py` type checked. Not done: a `JointCommand` type for behaviors (the navigator reads five different behavior attributes, so one command type would not cover them) and a `Mapper` Protocol (`MapUser` is the only mapper).
7. Names and types: the pyright exclude list gives the reason and error count per module. Reading the errors found two bugs: `getMultiDeparturePoint` returned 13 instead of 15 fields for an empty path, and `MapState.copy` wrote a misspelled counter. The snake_case renames were not done: the moved modules keep their legacy names (see CLAUDE.md).
8. Particles as arrays: not done. Particle steps take 21.7 s of the 57.5 s 12-node run, and that time is in the per-particle ICP jobs (displacement 17.0 s, localization 4.7 s), not in the particle containers.

### After the cleanup: branch `refactor/next`

Each item was checked with seeded fixtures against the previous commit: the 4-node run, and 10 poses on the dead-end map for items touching mapping or navigation. All are identical.

1. Short maps: `tools/make_test_maps.py` writes `src/darkmapper/data/short_dead_end.txt`, a tube that closes about 1 m past the probe head; `record_fixtures.py` takes `--map`. On it the navigator plans and follows a path within 10 poses, which found three Python 3 errors (fmin args as a list, a missing `drawPoints`, numpy 2 scalar conversion in the behaviors' `SplineFit`), now fixed. A T-junction map did not reach the branch within 10 poses and was dropped, so branching is still not exercised.
2. Particle displacement: closest-point searches in numba, the enclosing circle from the farthest pair, and vectorized spline sampling. One displacement batch runs 3.5x faster in one process; in the dead-end run displacement went from 21.5 s to 10.2 s and the run from 73.5 s to 61.6 s.
3. Logging: 470 prints are `logger.debug` calls; `-v` shows them. A default run prints a few lines; the trace goes to `run.log` with `-v`.
4. Dead code: 5,334 lines removed in 47 files (commented-out code, the `logFunction` decorator, unreachable `jerkState` branches, 18 unreferenced functions). The AST of each file, without non-docstring strings, was compared before and after removing comments.
5. Types: 15 of the 20 excluded modules are type checked (276 errors to 23). Two bugs: `MapState.copy` read `subsumedTerms`, which is never set, so copying a hypothesis raised `AttributeError` (the scenario test now copies one), and `displaceParticle` returned `None` for node 0.
6. Long functions split into stage functions in the same module: `computeShootSkeleton` 816 to 230 lines (ten `_shoot_*` stages; the spline smoothing it ran twice is one function), `globalPathToNodeOverlapICP2` 581 to 114 (setup, iteration loop, two plot stages), `overlapICP` 354 to 115 (setup, matching, plot, optimization; its two plot copies are one function). An `if False:` plot block, three unused assignments and a 70-line string of old code went with them. The seeded 10-pose dead-end run calls the three functions 17, 880 and 366 times, and its fixtures are identical. Not split: `localizePoseParticles` (893 lines), `displaceParticle` (502) and `getMultiDeparturePoint` (489), which were not in the plan.

### Branch `arm-robot`: base + arm robot

The snake does not reach the places the navigator sends it, so bounded runs did not reach a branch. `--robot arm` selects a second robot: a holonomic disk base (0.12 m radius) with a planar 6-joint arm (0.15 m links, 0.9 m reach) whose joint angles and joint errors are the proprioceptive input. The snake was the default until the arm replaced it; each commit left both snake fixture sets identical.

1. Body interface: `darkmapper.robot.Body` is what `LocalNode`, `MapUser` and `RerunLog` read (footprint, tips, posture, estimated pose, walls). `SnakeBody` implements it over `MuJoCoProbe` and `AverageContacts`.
2. Simulation: `sim/mujoco_arm.py` (velocity-driven base, force-limited position servos on the arm, odometry with noise proportional to the displacement); `sim/walls.py` builds the wall geoms for both robots.
3. Motions: `ArmBody` puts the arm in the snake's frames (root yaw = base yaw + pi, a 39-point posture along the base axis); `Sweep` fans the arm through the front or back half and reports contacts by joint error; `DriveTo` drives the base with the arm straight ahead.
4. Mapper: bodies with odometry skip the step and in-place guesses. The pair's two nodes share one pose, particles move by the odometry delta between forward nodes with noise proportional to it, and localization keeps the odometry pose when the medial fit moves it more than 0.1 m, because in a straight tube the fit does not fix the position along it.
5. Navigator: `ArmNavigator` sweeps a node pair per stop, drives forward 0.3 m per stop until blocked, then steps along map paths toward unvisited path ends. A 10-pose run takes about 7 s. On the dead-end map it reaches the end and drives back; on `short_junction.txt` (a T-junction) the second path appears at the third stop and follows the side branch, with estimates within 0.02 m of the simulator poses. `tests/test_scenario.py` runs the T-junction case.
6. Default robot and narrow links: the arm is the default robot (`--robot snake` for the snake) and its links are 0.0375 m wide, a quarter of the snake segment width. With narrow links the base no longer turns into the side branch, which item 5's second path came from. The straight arm could swing only 0.37 rad either side in the 0.4 m tube, so the sweep did not map the tube sides. `fan` now folds the arm into a coil, turns joint 0 to each heading and straightens it joint by joint, and ends straight ahead; a contact is a joint error above 0.3 rad with the arm stopped, since large target steps left tracking lag above 0.3 rad. Under the opening the arm reaches 0.75 m up the branch. A 10-pose T-junction run takes about 20 s; the base holds still while sweeping, estimates are within 0.03 m of the simulator poses, and the map's path turns up the side branch. The tube end past the junction is not split off as a second path within 10 poses.
7. Two arms: a back arm on the back edge of the base, pointing backward, as the snake's back half; the front arm moved to the front edge. The forward node is the front arm's sweep and the backward node the back arm's, each over -90 to 90 degrees off its arm's straight direction, so the robot no longer turns one arm round to probe behind. `DriveTo` holds the starting yaw (a zero yaw-rate command let arm contacts turn the base 0.2 rad). Two mapper fixes for odometry bodies: displacement starts every particle from the mapped pose of the previous pair, not each particle's own copy (spread along the path at initialization, which with all particle weights 0 placed the pair at an arbitrary particle's pose), and the path fit after displacement is limited like localization; the limit is 0.05 m (`particle_filter.ODOM_LOCALIZE_LIMIT`). On the dead-end map (start 0.4 m back, since the 1.02 m front arm reaches the end wall from the default start) mapped poses stay within 0.08 m of the simulator poses for 10 poses. On the T-junction map the side branch becomes a second path at the third stop, ending 0.8 m up the branch; at the fourth stop the mapper moves the branch node 0.4 m and the paths are merged at the fifth. Snake fixtures are identical.

Not done: one node per stop, and arm fixtures in `record_fixtures.py` (it records the snake's posture sequence); the scenario test checks the arm run instead.
8. Sweep coil direction (#24): every coil curled counter-clockwise, so for headings on the arm's left the coiled end slid backward across the base into the other arm's side, 0.61 m past the base centre. The coil now curls toward the arm's straight direction; each arm stays within 0.05 m past the base centre, and a test checks both arms.

### Robustness (#25, #26, #28)

An unbounded arm run failed at node 226 on a 3-pixel skeleton path; this section bounds the failure modes found by that run and by property tests.

1. Short skeleton paths (#25): `_extend` read `path[4]`, so paths of 3 or 4 pixels raised `IndexError`. It now uses the steps the path has; paths of 5 or more pixels give the same result.
2. Guardrails (#26): `tools/check.sh` (ruff, format check, pyright, pytest; `--fast` skips tests marked `slow`) and a pre-commit hook in `.githooks`; pytest-timeout at 120 s per test with the thread method, because the signal method cannot interrupt numba code; Hypothesis with a random `dev` profile and a derandomized `check` profile; `tools/soak.py` for long runs per map and seed; `darkmapper.errors.DegenerateInputError`.
3. Perception and geometry (#28): Hypothesis edge tests (`tests/geometry/test_geometry_edges.py`, `tests/perception/test_perception_edges.py`) failed 11 of 12 on degenerate inputs, 5 by hanging. Angle wraps, `alpha_shape`, `principal_axes`, `alpha_hull`, the curve and skeleton helpers now raise `DegenerateInputError` or return a defined result. `LocalNode` falls back to the posture hull or `posture_skeleton` for a failed node, with a warning.
4. Mapping and estimation (#28): particle sampling and resampling loops are bounded; `computeSkeletonFromImage` stops after 10 hull tries; departure and splice scans have explicit bounds; `findClosestPointWithAngle` returns an infinite distance instead of raising, so three `except Exception: pass` blocks are gone; 39 bare `raise` statements outside an `except` raise named `RuntimeError`s; particle jobs are keyword dicts. `tests/test_mapping_edges.py` covers them.

Snake 4-node and dead-end fixtures are identical after each item; arm 10-pose runs on the junction and dead-end maps finish.

### Analysis studies (#29, #30)

Studies of the mapping method, outside the package: `doc/analysis/` (reports, validation notes, exported results; index in `doc/analysis/README.md`) and `tools/analysis/` (code, excluded from ruff, with its own dependencies).

- `arm/holonomic_mapping_transition.md`: the 2015 dissertation method traced through the current arm code, at `611f070`.
- `snake/self_occupancy/`: replay of sampled snake footprints against the raster and alpha hull, at `12e51e1`. The alpha hull added 0.454 m² beyond the footprint union and dropped 0.050 m² of it.
- `snake/tube_mapping_2009/`: a synthetic model of the 2009 contour method with a slip law, exploratory; its README states the scope.
- `proposed_experiments.md`: X1–X8, none implemented (odometry against map-fit placement, T-junction topology over time, base footprint, arm alpha-hull accounting, heading in the odometry guard, lateral offset, navigation on a saved map, the tube registration model).

The project skill `.claude/skills/proprioceptive-mapping-research/` is the guide for research questions about the mapper.

### Behaviour trees and live view (#59, #62, #64, #66)

- Skills (#59): each motion of the arm and the snake is a `py_trees` behaviour with a contract (`darkmapper/skills.py`).
- Exploration tree (#62): the exploration loop is a `py_trees` tree (`darkmapper/explore.py`). `Loop` restarts its child in the same tick, so the tree runs the same frames as the loop it replaced (fixtures identical). Rerun logs the tree and its node statuses (`tree/`).
- Control page and 3D view (#64): `--control` pauses and steps a run from the browser; `--rerun web` serves the rerun viewer; the MuJoCo scene is logged to rerun in 3D (`sim/`) with a blueprint that follows the robot.
- Tree file (#66): the tree is `src/darkmapper/data/explore.xml` in BehaviorTree.CPP v4 XML, loaded by `explore.load`, run from another file with `--tree` (fixtures identical). Groot2 has no macOS build; on the Mac it is edited in the behaviortrees browser editor.

## Risks

- `shoots.py` and `MapState.py` mix several responsibilities with shared mutable state. Splitting them needs the Phase 2 fixtures in place first.
- MuJoCo contact and friction behave differently from Bullet. Anchoring and concertina gaits depend on wall grip, so Phase 4 needs a tuning pass and may need changes to behavior thresholds.
- Branch and junction detection use hard-coded thresholds tuned on Bullet runs. Different curve fitting and physics can change branching decisions; fixture tests check counts and shapes, not exact values.
- Controller reliance on ground truth may hide estimation problems that appear once Phase 8 removes it.

## Open Questions

- Settled: Python 3.13; visualization is the MuJoCo viewer, rerun.io and matplotlib debug plots; the legacy tree is kept as the `legacy-py3` and `legacy-final` tags, not as a runnable branch.
- Open research questions are in `doc/analysis/proposed_experiments.md`.
