# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is **Opaque/DarkMapper**, a robotic navigation and mapping system for snake-like probe robots operating in unknown environments. The system uses a physics-based simulator (MuJoCo; Bullet until 2026) to test navigation algorithms that enable a flexible snake robot to explore, map, and navigate through complex environments using tactile sensing.

## Running the Simulator

Use the repo-root venv (`.venv`, Python 3.13); see "Development Workflow" for setup.

### Main Entry Points

**Checks** (prefer these over runs to check a change):
```bash
tools/check.sh --fast                     # ruff, format check, pyright, tests not marked slow (~20 s)
tools/check.sh                            # everything (~70 s)
uv run pytest tests/robots               # probe movement, estimation without ground truth, behaviors
uv run pytest tests/perception/test_skeleton.py::test_extend_short_paths   # one test
HYPOTHESIS_PROFILE=check uv run pytest tests/perception/test_perception_edges.py  # derandomized
uv run ruff check --fix && uv run ruff format   # fix lint and formatting
```

**Run** (`src/darkmapper/cli.py`):
```bash
.venv/bin/darkmapper run --max-poses 10
```

Output goes to a run directory (`runs/<timestamp>/`, or `--out DIR`): `config.toml` with the settings used, node and map state JSON files, per-node PNG maps and `run.log`. Debug plots and pickled mapper snapshots (`map_*.obj`) are written only with `--plots`.

### Command-Line Arguments

`darkmapper run` accepts:
- `--config <file.toml>`: run settings (`darkmapper.config.RunConfig`: `max_poses`, `num_particles`, `bloom`, `bend`, `start_offset`, `map_file`, `tree_file`, and a `[robot]` table); options below override it
- `--map <path>`: wall map file (default `src/darkmapper/data/curve_junction.txt`, the junction map)
- `--tree <file.xml>`: behaviour tree file, BehaviorTree.CPP v4 XML as Groot2 saves it (default `src/darkmapper/data/explore.xml`)
- `--max-poses <int>`: stop once the map has more nodes than this (default 300)
- `--num-particles <int>`: pose particles (default 40)
- `--bloom` / `--no-bloom`, `--bend` / `--no-bend`: spatial features (default bloom on, bend off)
- `--start-offset <float>`: probe start displacement (default 0.0)
- `--robot arm|ideal|longarm|snake`: robot (default arm; `RunConfig.robot_type`, the arm's settings in the `[arm]` table, `ArmConfig`, with its servo model in `[arm.actuator]` and plant randomization in `[arm.randomize]`, which `ideal` uses too; `longarm` has its own `[longarm]` table, `LongArmConfig`)
- `--out <dir>`: run directory
- `-v` / `--verbose`: log the mapping and control trace (DEBUG); the default level is INFO, a few lines per run. Modules log through `logging.getLogger(__name__)`; `darkmapper.output.setup_logging` sends records to stdout and `run.log` and is the pool worker initializer (`DARKMAPPER_LOG_LEVEL` carries the level).
- `--plots`: write the debug plots and mapper snapshots (`darkmapper.output.plots`; the `DARKMAPPER_PLOTS` environment variable carries it to the pool workers)
- `--strict`: raise instead of recovering (`DARKMAPPER_STRICT=1`; see Failure handling)
- `--viewer` (live MuJoCo viewer; on macOS run with `.venv/bin/mjpython -m darkmapper.cli run --viewer`), `--realtime` (viewer at simulated speed), `--record run.mp4` and `--record-every N` (offscreen video, default every 4th frame = real time); `src/darkmapper/viz/mujoco_view.py`
- `--control`: a browser page to pause and step the run, served by the run on `http://127.0.0.1:9800/` (a free port when 9800 is taken) from a thread of its own process, so it works under `mjpython` with `--viewer`: run/pause, 1 frame, 100 frames, next tree change (until a node of the exploration tree changes status); it starts paused and shows the frame and the running nodes. With `--rerun web` the page embeds the rerun web viewer. When the run ends, the page and the web viewer stay up until the page's Quit or Ctrl-C, so the final map and tree can be looked at (`--rerun web` without `--control` holds until Ctrl-C); Quit during a run ends it as Ctrl-C does (status `interrupted`). The run waits in it after the other visualizers, so rerun has logged the paused frame. The rerun viewer's own pause button only pauses its playback: the viewer cannot send events back to the run. `src/darkmapper/viz/control.py`
- `--rerun spawn`, `--rerun web` or `--rerun run.rrd`: `web` serves the rerun web viewer and its gRPC stream on free ports (rerun's defaults, 9876 and 9090, may be held by a desktop viewer from another run, and `serve_grpc` does not fail on a taken port); both listen on all interfaces, which rerun 0.45 does not let the caller change. Rerun analytics: the SDK and the desktop viewer follow the machine's setting (`.venv/bin/rerun analytics disable`, stored in rerun's `analytics.json`; turned off on the Mac), which `RerunLog` warns about when it is on; the web viewer URL carries `analytics=off`. rerun.io logging (`src/darkmapper/viz/rerun_log.py`). `world/` holds ground truth (walls, actual posture, `world/robot` footprint quads, `world/pose`); `map/` holds the map frame (estimated posture, `map/robot`, `map/pose` and the arms' raw odometry `map/pose/odom`, node poses, paths, particles, per-node hull and medial axis under `map/h0`). Contact evidence is grouped by behavior, then layer, then node (`src/darkmapper/viz/rerun_contacts.py`), so one click in the entity tree toggles a layer for every node: `map/sweep/<layer>/node<k>` (`free` free space, `m0` the mapper's obstacles: stall-detector tip obstacles for the arms, the ideal sensor's walls; for each end D1 detects `d1`, `m1_link`, `m1_wall` (M1+), `m2`, `m2p`, `m2_force` (the fit with the mount force), `m4_dropped`, `mount_force`), `map/probe/<kind>/{config,kept}/node<k>` (probe configurations coloured and labelled kept, emptied or not used) and `map/live/<layer>` (the latest target end at its frame, at the estimated root pose, labelled with its outcome, D1, M1 and answer; `probe_config` and `probe_kept` when its probe finishes). Each end is analysed once when it happens (`ArmNavigator.ends`, `contacts.end_contacts` with M4 on the footprints sampled so far). D1's threshold is `[arm.actuator] contact_d1` (0.4 ideal, 0.1 xm430, 1.3 xm430_pid). `servo/<joint>` plots each arm joint's external torque with `servo/d1`, `sensors/mount_force` the mount force readings. The blueprint has two 2D tabs on the map frame: "Map" (ground truth and the mapper's state) and "Contacts" (walls, robot, `map/sweep`, `map/probe`, `map/live`), with free space and M4-dropped hidden until shown. The mapper does not read any of this. `sim/` holds the MuJoCo scene in 3D, ground truth (`src/darkmapper/viz/rerun_sim.py`: each box and cylinder geom at its world pose from `MjData`, the walls once as static boxes, the robot every 4th frame; the ground plane is left out), so `--rerun` shows the robot without the MuJoCo viewer or `mjpython`. `RerunLog` sends a blueprint (`rerun_log.blueprint`): the 3D view (origin `/sim`) follows the robot by tracking `sim/robot/view`, two static points `rerun_sim.VIEW` m around the tracked body (rerun 0.45 sets a tracking eye's distance from the tracked entity's bounds and ignores the given eye position), with the 2D map (`world/`, `map/`), the tree graph and the tree text in views of their own, which keeps 2D entities out of the 3D view. `tree/` holds the exploration tree (`navigator.tree`, set by `explore`), logged at every frame where a node's status changes: `tree/graph` (nodes coloured by status: running yellow, success green, failure red, not ticked grey; laid out as `unicode_tree` prints it) `tree/text` (`py_trees.display.unicode_tree`) and `tree/inspect`, the inspector (`src/darkmapper/viz/tree_info.py`, a tab next to the tree status): markdown with the running skills, each with a `pycharm://open?file=...&line=...` link to its source, its state (the motion's attributes and the variables its function closes over, such as the leaves' `ExploreState`) and the generators it is suspended in down to the line that yielded the frame, with their locals. It is logged at every tree change and, with `--control`, at every frame where the run waits (`Control(on_pause=RerunLog.inspect)`), so scrubbing the timeline shows it at those frames only.


## Architecture

### Core Components

**Robots** (`src/darkmapper/robots/`): one package per robot, `snake/`, `arm/` and `ideal/`, each with `build(cfg)` returning its navigator. `darkmapper.cli.ROBOTS` maps `robot_type` to these; `cli.build` and `--robot` use it. A navigator is a `darkmapper.robot.Robot`: `start()`, `observe(face, travel_dir)` (one sweep, returns an `Observation`), `move_along(path, dest)` (one step forward with `path` None, or along a map path; returns a `MoveResult`) and `reset_pose`, generators that set commands for one simulator step per yield, plus `faces` (sweeps per stop), `body` (`Body`) and `truth` (`GroundTruth`). Its `frames()` iterates `darkmapper.explore.explore`, steps the simulator once per item and yields the joint errors. It also has `mapGraph` (the `MapUser`, set by `explore`, None before) and `sim` and `camera_body` for the viewer. `tests/test_robots.py` checks this for every entry of `ROBOTS`. `darkmapper.robot.RunFinished` ends a run.

`darkmapper/explore.py`: the exploration loop both robots share, a `py_trees` tree built from `src/darkmapper/data/explore.xml` (`explore.tree`; `py_trees.display.unicode_tree(tree(None, None))` prints it). The file is BehaviorTree.CPP v4 XML, so Groot2 opens, edits and saves it; `darkmapper run --tree FILE` (`RunConfig.tree_file`) runs an edited copy. `explore.load` maps `Sequence` and `Fallback` to `py_trees` sequences and selectors with memory, `ForceSuccess` to `FailureIsSuccess`, `KeepRunningUntilFailure` to `Loop`, and leaf tags (or `<Action ID=...>`) to the constructors of `explore.leaves`; an unknown element raises `ValueError`. The file's `TreeNodesModel` lists the leaves for Groot2's palette (`tests/test_tree_xml.py` checks it matches `leaves`). Groot2's live monitor does not work: it speaks BehaviorTree.CPP's ZMQ protocol. Groot2 ships only for Windows and x86_64 Linux; on the Mac the tree is edited in the behaviortrees editor (https://github.com/behaviortrees/behaviortrees, a browser app; trees stay in the browser's localStorage unless you sign in to its optional cloud sync), cloned to `~/projects/behaviortrees` and run with `pnpm install` and `pnpm dev --filter @behaviortrees/editor` (http://localhost:5173/). Load the file with the toolbar's Import (or the trees panel's "Import or example…"), File tab, "Choose a .json or .xml file…"; save with Export, Export Current Tree, tab BT.CPP v4, to a new file and run it with `--tree`. A round trip keeps the tree (the same `unicode_tree`) but drops the leaf descriptions and lists only the leaves the tree uses in `TreeNodesModel`, so saving over `explore.xml` can fail `tests/test_tree_xml.py`. The behaviortrees MCP server (`validate_tree`, `convert_tree`) runs locally with `claude mcp add -s local behaviortrees -- npx -y behaviortrees@0.2.0 mcp`. Leaves that move the robot are `Skill`s over the robot's generators, the rest are `Check`s that take no simulator step; `Loop` restarts its child in the same tick (`py_trees.decorators.Repeat` spends a tick, a simulator step, between runs), so the tree runs the same frames as the loop it replaced. A skill that a motion runs (`skills.run`) is added to the `children` of the skill whose motion runs it, so the tree's display shows the sweeps and drives inside each leaf. A stop is one sweep per entry of `faces`; the sweeps become nodes, are localized together and the estimate is reset at the end of the stop. The robot steps forward, a stop after each step, until the step or the sweep facing the travel direction is blocked, then steps along map paths toward unvisited path ends (`MapUser.selectNextDestination`), marking an end visited when a step toward it or the sweep after it is blocked.

**Snake control** (`src/darkmapper/robots/snake/`, moved from `src/opaque` in phase 9):
- `probe.py`: `MuJoCoProbe`, the probe interface (formerly `BulletProbe`); `snake_probe.py` is its backend on `darkmapper.sim.MuJoCoSnake`, reporting poses in the old Bullet frame. About 40 segments with configurable length, width and torque limits.
- `navigator.py`: `SnakeNavigator`, the snake as a `Robot`. `start` anchors and settles the estimator; `observe` takes a footprint at rest, pokes the front or back half (`PokeWalls`) with footprints every 20 frames while `StablePose` reports the posture stable, returns to rest and sets the corrected posture and probe errors; the sweep facing the travel direction is blocked when its mean probe error reaches 1.1 twice in a row (the first time the gait is inverted; `detectors.WallAheadDetector`). `move_along(None)` is `FrontExtend` then `AdaptiveStep`; along a path it is one `PathStep`, reversed for 2 steps after a tip diverges more than 1 m from the path (`detectors.diverged`). Each motion (anchor, settle, poke, rest, concertina step, path step) is a skill (`robots/snake/skills.py`, see the skills entry under the arm robot) over a generator method of the navigator. Replaced `TestNavigation` (its state machine is in git history before the snake port).
- `behaviors/`: motion behaviors on `behavior.Behavior` (`step(probeState) -> bool`, True when done; joint targets in degrees, `None` leaves a joint to a lower-priority behavior). Gaits `adaptive_step.py`, `path_step.py`; primitives `hold_position.py`, `front_extend.py`, `anchor.py`, `curl.py`, `poke_walls.py`; curve fitting (`adaptive_anchor_curve.py`, `back_concertina_curve.py`, `front_anchor_fit.py`, `fast_local_curve_fit.py`, `global_curve_fit.py`, `global_curve_slide.py`, `voronoi_fit.py`); transitions (`anchor_transition.py`, `hold_transition.py`, `hold_slide_transition.py`, `transition.py`).
- Control reads the simulator pose once, as the insertion pose of joint 19 before the probe moves; after that it uses the estimator only.

**Arm robot** (the default; `--robot snake` for the snake): a holonomic disk base with two planar 6-joint arms (links 0.15 m long, 0.0375 m wide): a front arm on the front edge pointing forward and a back arm on the back edge pointing backward, as the snake's front and back halves. It is the replacement for the snake, whose locomotion does not reach its goals.
- `darkmapper/robot.py`: `Body`, the protocol `LocalNode`, `MapUser` and `RerunLog` read the robot through; `Observation`, one sweep as data (start poses and posture, sampled footprints, contact tips), which the arm hands to `MapUser.add_observation`; and `GroundTruth`, the simulator's root pose, posture and walls, read only by plots, rerun, saved state and the nodes' ground-truth poses. `darkmapper/robots/snake/body.py` (`SnakeBody`, `SnakeGroundTruth`) and `darkmapper/robots/arm/body.py` (`ArmBody`, `ArmGroundTruth`) implement them. `Body` states what the mapper reads: `est_root_pose` (the origin of the node frame: the snake's joint 19, the arm's base centre), `posture(origin)` (poses of the body's own chain, any length, front first; `GroundTruth.posture()` and `est_posture()` have the same length), `footprint(origin, face)` (a list of `Piece(part, item, quad)`: parts `segment` for the snake, `base`, `front` and `back` for the arm; the mapper reads the quads), `tip`, `tip_poses`, and the constants `seg_length`, `seg_width`, `map_size`, `odom_noise` and `stable_base`. A node's frame (its mapped pose, `MapState.nodePoses`, the frame of its hull and medial axis) is the GPAC frame fitted to the posture for the snake (`stable_base` False; the snake has no stable base, `perception.posture.gpac_pose`) and the root itself for the arm robots (`stable_base` True: `LocalNode.localGPACPose` is zero, so a node's pose is the estimated base pose and the two nodes of a stop share it). Perception splits a posture into halves at `(len + 1) // 2`. `ArmBody` uses the snake's frames: root yaw = base yaw + pi (front at -x), a posture of 2 * num_links + 2 points along the arms from the front tip to the back tip (a pose's angle is the direction toward the back), footprint = base square plus link rectangles; a node's stable posture (`Observation.corrected_posture`, which orients its medial axes and stands in for a hull that gives no skeleton) is the straight base axis, `ArmBody.axis_posture`; the forward sweep footprint and front tip are the front arm's, the backward ones the back arm's. The joint index 19 (`SnakeBody.root_node`, `StablePose`, `AverageContacts`) is snake only.
- `sim/mujoco_arm.py`: `MuJoCoArm` (the links collide with each other, with the other arm and with the base, except a link with the body it is jointed to (MuJoCo's parent filter); before December 2026 the robot did not collide with itself and the 6-link sweep's coil passed through its own links; base velocity commands, held in place at zero; arm position servos, 12 joints with the front arm's first; `odometry()` with noise proportional to the displacement); `sim/walls.py`: wall geoms for both robots.
- Hardware boundary (`darkmapper/robots/arm/io.py`): the control modules (`behaviors`, `body`, `detectors`, `navigator`, `skills`) read and command the robot only through `ArmIO` (commands, `step()` of one control period `dt`, joint angles, targets, errors, efforts, odometry, base speed, `joint_names` `front_j<k>`/`back_j<k>`); `ArmTruth` (`base_pose`, `link_poses`, `link_wall_contacts`) is simulator-only, read by `ArmGroundTruth` and the tools; `SimArm` is both, which `MuJoCoArm` implements. `tests/robots/test_arm_io.py` runs the motions on a kinematic double and checks that the control modules import nothing from `darkmapper.sim`. `doc/ros2.md` maps `ArmIO` to ROS 2 and a Dynamixel bus; this project has no ROS dependency.
- Simulated plant settings (all opt-in; the defaults reproduce the earlier idealized model and the committed fixtures): `[arm]` (and `[longarm]`) `control_dt` (default 1/60 s), `timestep` (1/240 s, must divide it), `latency` (control steps before a command reaches the actuators; the sweep's contact detector restarts its count at each new target and skips that many still frames, `JointContactDetector.reset`, otherwise a delayed command reads as a contact), `wall_friction` (0 frictionless), `base_max_accel`, `base_max_speed`, `odom_scale_error`; `[arm.actuator]` (`ActuatorConfig`; a `max_torque` in `[arm]`, as in configs written before this table, is moved into it on load): `preset = "ideal"` (default), `"xm430"` (Dynamixel XM430-W350 at 12 V from the datasheet; `kp`, `kv`, `armature`, `frictionloss`, `effort_noise` are unfitted guesses) or `"xm430_pid"` (the XM430's position mode: `controller = "pid"`, a PID on the encoder angle run in Python at every physics step driving torque motors, `ki` 40 a guess, integral clamped to the torque limit; the effort reading is a motor current, `torque_constant` 4.1/2.3 N m/A, quantized to `current_quantum` 2.69 mA and returned in N m), with any field overriding the preset (`max_torque`, `kp`, `kv`, `damping`, `armature`, `frictionloss`, `encoder_counts`, `effort_noise`, `controller`, `ki`, `torque_constant`, `current_quantum`); `[arm.randomize]` (`RandomizeConfig`, `enabled = false`): relative spreads drawn once per run from `DARKMAPPER_SEED` on a stream apart from the odometry noise (`robots.arm.randomized`). Every arm run writes `sim_params.json` with the parameters used. The arm detectors and the sweep state frame counts at 60 Hz and scale them to `dt` (`detectors.frames_at`). With `xm430` the contact detector at 0.3 rad has arm precision 1.00, recall 0.52 and longarm 1.00, 0.84 (`tools/contact_pr.py --config`, December 2026, with self-collision). `darkmapper export-model --robot arm|longarm [--config FILE] --out FILE.xml` writes the robot's MJCF without walls.
- `darkmapper/robots/arm/behaviors.py`: `Sweep` (`fan(True)` moves the front arm, `fan(False)` the back arm, the other held straight; for each heading from -90 to 90 degrees off the arm's straight direction the arm folds into an accordion (joints alternately +2.5 and -2.5 rad, the first toward its straight direction; within about 0.30 m of the mount and clear of itself), turns, and straightens joint by joint from the base; a joint error above 0.3 rad with the arm stopped is a contact; `fan` gives the targets) and `DriveTo` (base to a point with both arms straight, holding the starting yaw). Each sets `outcome` (`behaviors.Outcome`: `DONE`; `REACHED`, `STALLED` or `TIMEOUT`); `Sweep.ends` counts its targets by how they ended (`SETTLED`, `CONTACT`, `TIMEOUT`).
- `darkmapper/robots/arm/detectors.py`: the events the motions react to, one `update` per simulator step: `JointContactDetector` (sweep contacts) and `BaseStallDetector` (a blocked drive). `MuJoCoArm.link_wall_contacts` labels contacts from the simulator for evaluation; `tools/contact_pr.py` gives the contact detector's precision and recall per robot (arm, longarm) and threshold over sweeps in the test maps (December 2026, 0.3 rad, with self-collision: arm precision 1.00, recall 0.54; longarm 1.00 and 0.86; the missed contacts are targets that end `TIMEOUT` or `SETTLED` while touching. The arm's recall was 0.76 with the earlier self-intersecting coil: the accordion is wider, so more targets touch a wall while the arm is folded).
- Skills (`darkmapper/skills.py`, for every robot): a motion as a `py_trees` behaviour with a contract (`Skill`: precondition, invariant checked after every step, success outcomes, halt on interrupt) and a typed `Outcome`; `Motion` makes a motion from a generator function. One tick is one simulator step (`skills.tick`), so a skill runs the same frames as its motion; `skills.run` raises `InvariantError` on a contract failure (no recovery yet). `robots/arm/skills.py` has `sweep` and `drive_to`: `ArmNavigator` runs them, the long-link robot through `ArmNavigator`, and the ideal robot drives with `drive_to` (its sensor takes no simulator steps, so it has no sweep skill). `robots/snake/skills.py` has the snake's. Frame caps stay in the motions, because `py_trees.decorators.Timeout` counts wall-clock time.
- Sensor noise (effort, mount force) is drawn once per control step in `MuJoCoArm.step`, so a reading is the same however often it is read: a visualizer reading the sensors does not change the run.
- Mount force sensor (opt-in, `[arm] mount_force = true`, `mount_force_noise` 0.1 N per component): a MuJoCo `force` sensor on a site at each arm's mount, read as `ArmIO.mount_force()` (front x, y then back x, y, base frame; None without it; equal to minus link 0's `cfrc_int`, `tests/robots/test_arm_probes.py`). Each target-end record carries it, and `contacts.end_contacts` places a link-0 contact or one the torques leave unanswered with `contacts.place` (torques plus `mount_force_ell` times the force; CONTACT_METHODS.md, "A force sensor at the arm mount").
- Probes (opt-in, `[arm] probes`, any of `shift`, `bend`, `pair_shift`; `darkmapper/robots/arm/probes.py`, ported from `tools/analysis/contact_methods/probe.py`): after a target end whose answer (`end_contacts`, M4 on the sweep's footprints so far) is wider than 5 cm, `probes.choose` picks T4 (single on link 0), T3 (single on link 1 or beyond) or the pair shift (two contacts, M1 + 1 < 4), none when the mount force placed it. `Sweep` runs the motion `on_end` returns (`skills.probe`, a child of the sweep skill) before the next target. The result is the record's `probe` (kind, used, narrowed points in the end's root frame, configuration angles and root pose, frames). Base probes return the base to the sweep's start by odometry within 0.5 mm: the zero-command hold holds where the base stopped, and returning to the target end's pose (pushed off by the pressing arm) moved the rest of the sweep by up to 5 mm per probe. On short_junction (4 poses, long-link arm, all probes): 117 probes, 24,000 probe frames; pair-shift candidates a median 0.058 m from the walls against 0.104 before, 44 left with none; with the mount force one probe (a bend).
- `darkmapper/robots/arm/navigator.py`: `ArmNavigator`, two nodes per stop (front arm sweep, back arm sweep) at one base pose; drives 0.3 m per stop. `observe` runs one sweep and returns its `Observation`. The behaviors only set commands and read sensors; `frames` steps the simulator between them.
- Per-node data: `PoseData.nodes` maps a node ID to a `NodeData` record (hull, medial axis, corrected posture, features, probe errors, face and travel direction; frozen, never changed after it is made), made by `pose_data.nodeData(node, frozen)` for both `BayesMapper.loadNewNode` (frozen entries shared by every snapshot) and `MapUser._fillPoseData`. `saveState` still writes one dict per field (`pose_data.SAVED_NAMES`). `PoseData.odomDeltas` stays a dict because only some nodes have an entry.
- Stops: `PoseData.stops` lists each stop's node IDs in sweep order (the first is the anchor); `BayesMapper.loadNewNode` loads a node and `integrateStop` integrates a stop with the previous stop's IDs. A stop has one forward and one backward node. The arm sweeps its arms in `ArmConfig.faces` order (default `[true, false]`; the first must be `true` and `false` must occur); `MapUser.add_observation` adds a repeated arm's sweep to that arm's node of the stop (`LocalNode.add_sweep`), since the base does not move during a stop.
- Mapper changes for observations with an odometry pose (`Observation.odom_pose`; a stop with one is a key of `PoseData.odomDeltas`): no step or in-place guesses, the pair shares one pose, particles move by the odometry delta (`PoseData.odomDeltas`) from the mapped pose of the previous pair, and the path fit weights the particles but the fit and localization keep the odometry pose when they would move it more than `particle_filter.ODOM_LOCALIZE_LIMIT` (0.02 m) or turn it more than `ODOM_HEADING_LIMIT` (0.02 rad) (`odom_guard`; 0.05 until December 2026, set under GPAC node frames, `doc/failure-audit.md` bug 1), because in a featureless tube the fit slides along it and turns it along a curve. With a stable base (`PoseData.stableBase`, from `Body.stable_base`) a path placed again (`pose_particles.updateMaxParticle`) moves its frame and not its nodes: each node keeps its mapped pose and its pose in the path is re-expressed, so a stop's two nodes keep their shared pose when they are in different paths (a branch and its parent). Before this the geometry routes misplaced nodes by up to 0.36 m (`doc/analysis/arm/contact_localization/CONTACT_METHODS.md`, "Node misplacement on the room and y_junction routes"). The snake path is unchanged (fixtures identical).
- Bounded check: `darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 10` (about 35 s): the side branch becomes a second path at the third stop and stays one; the largest node error is about 0.02 m (December 2026, after the base frame for nodes). Before it, later stops moved the branch's nodes with the branch and merged the paths again, with node errors up to 0.17 m: the GPAC node frames and `updateMaxParticle` moving nodes with a re-placed path (`doc/analysis/arm/contact_localization/CONTACT_METHODS.md`, "Node misplacement on the room and y_junction routes"). `tests/test_scenario.py` runs it.

**Ideal arm robot** (`--robot ideal`, `src/darkmapper/robots/ideal/`): the arm robot's model, driving, odometry and exploration with an ideal sensing arm, the best case to compare proprioceptive sweeps against. `IdealNavigator` (a subclass of `ArmNavigator`) observes without simulator steps or arm motion: `sensor.sense` returns every free point within one arm length (0.9 m) of the arm's mount by a path through free space, on the arm's side of the mount (the half-plane a sweep fans over), as 0.025 m grid cells (16-connected shortest paths, up to about 3% over the true geodesic). The cells are one footprint sample (all and face subset) and the walls they border are contacts, 0.05 m apart. The sensor reads the simulator's walls and base pose but returns robot-relative data, so the mapper sees the same kind of input as for the arm. On `short_junction.txt` a 10-pose run takes about 15 s; the side branch becomes a second path at the third stop (before the base frame for nodes it did not within 10 poses). `tests/robots/test_ideal.py` tests the sensor.

**Long-link arm robot** (`--robot longarm`, `src/darkmapper/robots/longarm/`): the arm robot with a few long links per arm, settings in `[longarm]` (`LongArmConfig`, a subclass of `ArmConfig`; default 2 links of 0.45 m by 0.05 m: 4 joints instead of 12, the same 0.9 m reach). Model, driving, odometry, sweep and `ArmNavigator` are the arm robot's (`make_arm(cfg, cfg.longarm)`, `ArmNavigator(..., arm_cfg)`); with 2 links `fan` is two targets per heading (fold and turn, straighten), so a sweep takes about 1300 frames against the 6-link arm's 5000. Contacts stay at the tip: in the dead-end tube the 2-link tip contacts lie within 0.035 m of the walls (the 6-link tip about 0.10 m, measured with the earlier self-intersecting coil), closer than the end of the blocked link. On `short_junction.txt` a 10-pose run takes about 13 s on Windows (the arm about 25 s) with one `particles_all_zero`; the side branch becomes a second path at the third stop (before the base frame for nodes it did not within 10 poses). `tests/robots/test_longarm.py`.

**Mapping System** (`src/darkmapper/mapping/`, moved from `src/opaque/maps` in phase 7):

- `map_user.py`: `MapUser`, the mapper interface `darkmapper.explore` calls (`add_observation`, `pairDone`, `localizePose`, path selection)
- `bayes_mapper.py`: `BayesMapper`, the single `MapState` (`mapState`) and node integration
- `map_state.py`: `MapState`, the map: the data (node poses, paths, junctions, particles) and small accessors. The larger operations are functions taking the `MapState` as `mapState`: `paths.py` (path generation, add/delete/merge paths and nodes), `junctions.py` (branch precomputation, unique branch checks, branch pairs), `navigation.py` (navigation paths). Methods called from other modules keep a one-line method that calls the function. A run has one `MapState` (`BayesMapper.mapState`); `hypothesisID` (0) stays because saved file names (`mapStateSave_<id>_<node>.json`, `map_state.npz` keys `h{id}_...`) and the particles' `mapStateID` carry it.
- `local_node.py`: `LocalNode`, an adapter over `darkmapper.perception` (maps, hulls, GPAC frame, medial axis, features)
- `splices.py`: path splicing and overlap detection
- `skeletons.py` (skeleton extraction), `skeleton_paths.py` (control poses, splicing skeletons, paths through a skeleton), `departures.py` (departure points), `branches.py` (formerly `shoots.py`; joint branch evaluation), `branch_points.py` (branch point search and trimming), `origins.py` (common origin of two paths)
- `map_process.py`: adding nodes to paths, divergence and fore/back branch checks
- `gen_icp.py`: ICP drivers for pose alignment; `icp_geometry.py`: their offset, closest point, covariance and circle helpers
- `pool.py`: the process pool for the branch and particle batches
- `constants.py`: thresholds shared between functions
- Legacy-named helpers: `functions.py`, `legacy_pose.py`, `spline_fit.py`, `stable_curve.py`, `stable_pose.py`, `diff_stability.py`, `pose_data.py`, `landmarks.py`, `icp_compat.py`

The moved modules keep their legacy names, arithmetic and thresholds. Ruff checks them with E501, UP031, B007 and E741 ignored; pyright checks all of them.

**Key Mapping Concepts:**
- Poses are organized into paths that branch at junctions
- New branches are detected when the robot departs from known paths
- Paths are represented as spline-fitted skeletons with control points
- Branch computation and particle displacement and localization run as batches on one `ProcessPoolExecutor` (`darkmapper.mapping.pool`)

**Estimation** (`src/darkmapper/estimation/`, phase 8):
- `contacts.py`: `AverageContacts`, the robot pose from joint angles and stable reference nodes (`ref_node.py`). It takes the insertion pose (joint 19 when the probe is placed) as its frame and never reads the simulator's actual poses; the smoke test checks this.
- `motion.py`: motion model, the pose of a new node pair from the previous pair (step or in place) and the medial overlap constraints behind it
- `particle_filter.py`: particle displacement and localization jobs (run on `darkmapper.mapping.pool`)
- `pose_particles.py`: the particle filter over the map (initialize, displace, localize, maximum-likelihood particle, plot), functions taking the `MapState`
- Ground truth is an evaluation channel only (`darkmapper.robot.GroundTruth`, passed to `MapUser` separately from the `Body`): `LocalNode.setGndPose` records actual node poses in `MapState.gndPoses` for plots. `record_fixtures.py` writes them to `map_state.npz` as `h{hid}_gnd_poses`. The startup reset of the estimator uses its own estimate (phase 9), so the map frame is not the world frame.

**Visualization** (`src/darkmapper/viz/`):
- `darkmapper.viz`: MuJoCo viewer and video recording of the physics state (`darkmapper run --viewer`, `--record`), rerun.io logging (`--rerun`)

### Physics and Geometry

**Physics** (`src/darkmapper/sim/`): MuJoCo snake (`mujoco_snake.py`). Rigid joints follow joint equality constraints whose setpoint ramps at Bullet's servo velocity; compliant joints (limits 0.1 and 0.005) use force-limited velocity actuators. Tuned against `tests/fixtures/bullet_response.npz`, recorded from the removed Bullet wrapper.

**Geometry** (`src/darkmapper/geometry/`, phase 5): replaces the Cython modules (`transform`, `stability`, `reference`, `func`, `icp`, `nelminICP`) and the vendored `graph`, `pca_module`, `alphamod` and `medialaxis`. No compiled extension remains.
- `se2.py`, `chain.py` (joint chain poses, numba), `polygons.py` (`in_convex_quad`, `alpha_shape`), `skeleton.py` (medial axis thinning), `graph.py` (python-graph interface, heap MST and Dijkstra with python-graph's tie order), `pca.py` (NIPALS principal axes, same iteration as `nipals_mat`), `icp.py` (match pairs, match cost and Nelder-Mead ICP, numba).
- `src/darkmapper/perception/stability.py`: joint stability windows (numba).
- `src/darkmapper/perception/` (phase 6): `local_maps.py` (node occupancy, sweep, boundary and obstacle maps as uint8 arrays indexed [y, x]), `hull.py` (alpha hulls), `posture.py` (GPAC frame, root pose stabilization), `curves.py` (`SplineFit`/`StableCurve` subset), `skeleton.py` (medial axis, widths, spatial features, bowtie and featureless tests), `io.py` (node JSON and PNG maps). `geometry/pose.py` is the legacy `Pose` arithmetic, vectorized. They matched the legacy outputs bitwise on `tests/fixtures/perception.pkl.gz` when ported (on macOS; see the `close` fixture under Testing). Matching the legacy code is no longer required: a change may alter results when it fixes or improves something, and then re-records the fixtures (see Testing).
- Legacy adapters: `darkmapper/mapping/icp_compat.py` (old `icp`/`nelminICP` names and signatures), `darkmapper/mapping/functions.py` (`doAlpha`, `computeMedialAxis`), `darkmapper/estimation/ref_node.py`.
- The Cython code existed because these functions were bottlenecks. Replacements were benchmarked against it on recorded inputs (`tools/bench_geometry.py`, needs a checkout from before phase 5 for the legacy column) and kept at or below its time per call. numba kernels use `cache=True`; the first call in a process loads the cache (about 0.1 s).

### Map File Format

Map files define wall geometries as lists of polylines:
```python
walls = [
    [[x1, y1], [x2, y2], ...],  # Wall 1
    [[x3, y3], [x4, y4], ...],  # Wall 2
]
```

The default map is `src/darkmapper/data/curve_junction.txt` (points carry 4 values; only x, y are used). `darkmapper.config.load_walls` reads it and closes the first wall. Despite its name it is one curved tube without a branch. `tools/make_test_maps.py` writes `short_dead_end.txt` and `short_junction.txt` (a T-junction).

## Development Workflow

### Setup

Tested on macOS (Apple Silicon) and Windows 10 with Python 3.13 (see macOS and Windows below). Nothing is compiled; uv installs Python 3.13 and the dependencies into `.venv`.

Install the tools:
- macOS: `xcode-select --install` (git), `curl -LsSf https://astral.sh/uv/install.sh | sh` or `brew install uv`; for the viewer, Python 3.13 from python.org (below).
- Windows (PowerShell): `winget install Git.Git` (git and Git Bash), `winget install astral-sh.uv`; open a new terminal so both are on the PATH.

Build, the same on both (Terminal, PowerShell or Git Bash):

```bash
git clone https://github.com/jacobeverist/opaque.git
cd opaque
uv sync --python 3.13                    # darkmapper, mujoco, numba and dev tools
```

Run: `uv run darkmapper run ...` on both (the `.venv/bin/darkmapper` commands in this file are `.venv\Scripts\darkmapper.exe` on Windows). Viewer: `.venv/bin/mjpython -m darkmapper.cli run --viewer` on macOS, `uv run darkmapper run --viewer` on Windows.

On macOS the viewer (`mjpython`) needs a venv on the python.org framework Python: uv's own Python builds fail in `mjpython` with `Library not loaded: @executable_path/../lib/libpython3.13.dylib`. Use `uv sync --python /Library/Frameworks/Python.framework/Versions/3.13/bin/python3.13`, or `uv venv --clear --python <that path>` and `uv sync` to rebuild an existing venv.

### macOS and Windows

The code runs on both; the commands in this file are written for macOS (`.venv/bin/...`). Tested on an Apple Silicon Mac and on a Windows 10 machine with 8 cores and 24 GB (Python 3.13.18 from uv, mujoco 4.1, numpy 2.5, numba 0.68). On Windows `uv run darkmapper run` was checked for the arm, ideal and snake robots, `--record` and `--viewer`, and `tools/check.sh` in Git Bash with and without uv.

| | macOS | Windows |
|---|---|---|
| Venv tools | `.venv/bin/darkmapper`, `.venv/bin/python` | `.venv/Scripts/darkmapper.exe`, `.venv/Scripts/python.exe` |
| Shell for `tools/*.sh` and `.githooks` | any POSIX shell | Git Bash (`git config core.hooksPath .githooks` works there too); PowerShell for the rest |
| `uv` | installer script or Homebrew | `winget install astral-sh.uv` (on the PATH in terminals opened afterwards); without it `tools/check.sh` runs the venv's tools directly |
| pyright outside `check.sh` | `uv run pyright` | `uv run pyright`; without uv, `.venv/Scripts/pyright --pythonpath .venv/Scripts/python.exe` (otherwise it picks the system Python) |
| Viewer | `mjpython`, on the python.org framework Python (above) | `uv run darkmapper run --viewer` with the plain interpreter (`mjpython` is macOS only); works |
| `record_fixtures.py` 180 s cap | `SIGALRM` | none (no `SIGALRM`) |
| Pool workers | spawned | spawned (no fork on Windows): job functions must be module-level on both |
| Soak timeout kill | process group | `taskkill /T` (the run and its pool workers) |
| Line endings | LF | `core.autocrlf=true` checks out CRLF; git's "LF will be replaced by CRLF" warnings are harmless (no `.gitattributes`) |

Results differ between the two:
- **Floats in the last bit**: numpy and libm round some transcendental results differently, so a value recorded on macOS is not bitwise equal on Windows. The legacy-match tests compare with the `close` fixture (Testing). Over a run the differences grow: a snake fixture set recorded on Windows differs from the committed (macOS) one in all four files (posture sequence, nodes, ICP calls, map state). To see whether a change alters results, record before and after on the same machine (`tools/compare_fixtures.py`); the committed fixtures are recorded on macOS.
- **Timing** (Windows, December 2026): `tools/check.sh --fast` about 50 s, the full test suite about 100 s, `record_fixtures.py` (3 snake poses) about 30 s, a 300-pose arm run 12 to 21 minutes. Timings elsewhere in this file are the Mac's.
- **Memory**: each run has its own process pool of one worker per core. On the 24 GB Windows machine three arm runs at once (or two plus the test suite) ended in `BrokenProcessPool` (`os_error`, exit code 3): run soaks, evaluations and the tests one at a time. A soak runs `darkmapper` from the source tree, so edits during a soak reach its later runs: soak a frozen copy (`git archive` into a directory, `PYTHONPATH` at its `src`) when working at the same time.
- **Disk**: a failed 300-pose run keeps every stop's saved state (about 600 MB); `tools/soak.py` stops below `--min-free-gb` (2 GB).

Nothing is compiled. Removed or replaced dependencies:
- CGAL, OpenCV, python-graph and pca_module: replaced by `darkmapper.geometry` (see Physics and Geometry).
- `ogre` (Ogre3D 1.x + OIS) and `DrawThings.py`: removed in the prune (phase 1 of `doc/refactor-plan.md`).
- `guppy` heap profiling was removed from `BayesMapper.py`.

### Python Environment

Dependencies are in `pyproject.toml` (`uv sync`).

**Migration Status:**
- `2to3` conversion of `src/` (2025).
- All 235 non-vendored `.py` files compile on Python 3.13.
- `darkmapper run` runs 12 nodes on the junction map (`--max-poses 10`). On `src/darkmapper/data/short_dead_end.txt` (written by `tools/make_test_maps.py`) the probe reaches the dead end within 10 poses and the navigator plans and follows a path. With the arm robot, 10 poses on `short_junction.txt` reach branching (a second path, path merging).

Python 2 behaviours that 2to3 does not handle, and how they were fixed (look for these when a new runtime error appears):
- Mixed tabs/spaces: expand leading whitespace at 8 columns (Python 2 tab width), not 4.
- `/` on ints used as an index, size or `range()` bound: use `//` (e.g. `numPixel//2`, `len(x)//2`, `ndata//nproc`).
- `scipy.arange`, `scipy.cov`, `scipy.polyfit`, `scipy.polyval` no longer exist: use `numpy.*`.
- `from numpy import *` in numpy 2 shadows `max`, `min`, `round`, `pow`, `divmod`, `abs`, `bool`; files using it re-import them from `builtins`.
- `exec(saveStr)` cannot create function locals in Python 3: exec into a dict and read the names from it. `exec` that only assigns `self.*` works unchanged.
- Comparisons with `None` (`None > x` was `False` in Python 2) raise `TypeError`: add an explicit `is not None` check.
- `hashlib` takes bytes: `m.update(repr(x).encode())`, `m.hexdigest()`.
- `time.clock()` removed: `time.perf_counter()`.
- `scipy.interpolate.UnivariateSpline` requires increasing x: `StableCurve` sorts its input.

### Process Pool

`darkmapper.mapping.pool.map_jobs(fn, jobs)` runs the branch and particle batches on one `ProcessPoolExecutor`, created on first use and shut down at exit. Results come back in job order and worker exceptions are raised in the caller, except that with `failed_kind` a job raising `NoSolutionError` or `DegenerateInputError` gives a `pool.JobFailed` in its place, recorded as that fallback kind; the three batches use it (`particle_displacement`, `particle_localization`, `branch_candidate`) and drop the failed results. Workers are spawned (macOS and Windows), so job functions must be module-level. A job is the keyword-argument dict of its target function (`particle_filter._displace_job`, `_localize_job`), so a misnamed field fails at the call.

## Key Algorithms

### Navigation Loop

1. **Pose Estimation**: Extract robot pose from joint angles and contact sensors
2. **Map Integration**: Add new pose to map, detect overlaps with existing paths
3. **Branch Detection**: Determine if robot departed from known paths (requires sufficient distance, unique angle, featured curve)
4. **Path Planning**: Compute navigation path through map graph
5. **Behavior Execution**: Execute motion primitives to follow path
6. **Repeat**: Continue until target reached or max poses exhausted

### Path Comparison & Merging

Sibling paths (sharing same parent) are compared via:
1. Stitch parent path with section between child junctions excised
2. ICP alignment between stitched and original parent
3. Merge if angular offset < 0.5 rad and junction angle difference < π/4

Parent-child path comparisons use splice-based ICP fitting.

### Recursion Limit

The code sets `sys.setrecursionlimit(10000)` due to deep recursion in mapping algorithms.

## Testing

Check changes with the tests; do not run long simulations to verify a change. `tools/check.sh` runs `ruff check`, `ruff format --check`, `pyright` and `pytest` (about 70 s); `tools/check.sh --fast` skips the tests marked `slow` (about 20 s). Install the pre-commit hook that runs `--fast` once per clone: `git config core.hooksPath .githooks`. pytest fails a test after 120 s (`pytest-timeout`), so an unbounded loop shows as a failure. `tests/test_scenario.py` calls `darkmapper.cli.run_main` in-process for a 4-node snake run and a 10-pose arm run; `tests/robots` drives both robots. `tests/test_mapping_properties.py` feeds the geometry entry points arbitrary points (Hypothesis); `tests/test_fallbacks.py` and `tests/test_algorithm_fallbacks.py` test the recoveries in-process, the latter with in-process ideal-robot runs whose displacement or localization jobs are made to fail.

Float comparisons with recorded or reference values use the `close` fixture (`tests/conftest.py`): structure, bools, ints and strings exactly, floats to 1e-9 relative (`rel=` widens it for an ill-conditioned value, such as the second differences in skeleton widths and features). Bitwise equality holds only on the platform that recorded a fixture: Windows rounds some results in the last bit differently from macOS.

Edge cases: property tests use Hypothesis. `tests/conftest.py` has two profiles, selected with `HYPOTHESIS_PROFILE`: `dev` (the default, new examples each run) and `check` (derandomized, used by `tools/check.sh`). Code that cannot handle an input (too few or coincident points, a zero-length curve) raises `darkmapper.errors.DegenerateInputError` instead of hanging or returning an arbitrary value. `LocalNode` catches it at the node boundary: a failed occupancy hull uses the posture hull, a failed skeleton uses `perception.skeleton.posture_skeleton` (the stable posture as a featureless medial axis), each with a warning naming the node. Loops that retry or iterate get a cap; a bare `raise` outside an `except` block is a Python 2 leftover (`RuntimeError: No active exception to reraise`), so raise a named exception instead. pytest-timeout uses `timeout_method = "thread"` because the signal method cannot interrupt numba code; a timeout ends the whole pytest run.

Failure handling (`darkmapper.errors`, `darkmapper.fallbacks`): crash on bugs, recover from the world, fall back when an algorithm has no answer, end cleanly on OS errors, and record every recovery.
- Kinds: `DegenerateInputError` (the world gave an input the computation cannot handle; recovered from at the node boundary), `NoSolutionError` (valid input, no answer; recovered from per pool job and per stop pose step), `InvariantError` (a bug: never caught). Bugs are built-in exceptions or `InvariantError`.
- Algorithm fallbacks: a particle whose displacement fails keeps its guessed pose with weight 0; a particle whose localization fits all fail keeps its displaced pose with weight 0; failed branch candidates are dropped. When a whole step has no answer (no localization result, no branch candidate), `bayes_mapper.pose_step` restores the map's particles, node poses and paths from before the step (`stop_pose_kept`). Branching and path merging change the paths in place and have no fallback: a failure there ends the run.
- A recovery calls `fallbacks.fallback(kind, err, node, detail)` in its `except` block (one warning, one record), or `fallbacks.event(kind, node, detail)` when there is no exception. Strict mode (`DARKMAPPER_STRICT=1`, `darkmapper run --strict`) makes `fallback` raise `err`; `event` never raises. `tests/conftest.py` sets strict mode at import, so every test is strict; a test of a recovery sets `DARKMAPPER_STRICT=0` and runs it in-process.
- Pool workers' records come back with each result (`pool.map_jobs`). The run directory gets `fallbacks.json` (counts by kind and records) at every stop and at the end, and `run_status.json` at the end: `finished`, `error` (a bug: traceback, exit code 1), `os_error` (`OSError`, `MemoryError`, `BrokenProcessPool`: exit code 3, the pool shut down) or `interrupted`. Writing them is best effort.
- `DARKMAPPER_HANG_DUMP=<seconds>` writes every thread's stack to stderr after that long (`faulthandler`), so a run killed for taking too long shows where it was.
- `particles_all_zero` (every displaced particle has weight 0, particle 0 kept) is an event; it was at every arm stop until the odometry particles were fitted (`doc/failure-audit.md`).
- `doc/failure-audit.md`: every broad catch and generic raise the audit found, its kind and the action taken, and the bugs found. ruff `BLE001` and `S110` reject a blind or silent `except`.

Long runs: `tools/soak.py` runs `darkmapper run` per map and seed (`--config` passes a run config, e.g. with `[arm.randomize] enabled = true`) with a timeout per run (default 300 poses) and writes `runs/soak/<timestamp>/summary.json` with the status (`ok`, `error`, `os_error`, `timeout`), node count, fallback counts, traceback and the command that reproduces each failure. A timed-out run dumps its stacks at 90% of the timeout; `--strict` makes every fallback an error; the soak stops when the disk has less than `--min-free-gb` (2 GB) free. It takes hours; the user runs it.

`tests/fixtures/*.npz` and `perception.pkl.gz` are regression baselines, first recorded from the legacy code (posture sequence, per-node hull/medial axis/local maps/features, ICP calls, map state after 4 nodes; per-node map events and perception outputs). `perception.pkl.gz` was recorded before `LocalNode` delegated to `darkmapper.perception`, from the snake's per-frame node updates; those are gone since the snake port, so `record_fixtures.py` no longer writes it and the perception tests replay the committed file. `DARKMAPPER_SEED` (`darkmapper.config.seed`, 0 when unset) seeds the particle motion draws and the arm's odometry noise, so two runs or recordings from the same code are identical. To see whether a change alters a bounded run, record before and after and run `.venv/bin/python tools/compare_fixtures.py <before> <after>`. A difference is not a failure: when the change is meant to alter results, re-record the fixtures and give the reason in the commit message. Regenerate with `.venv/bin/python tools/record_fixtures.py` (runs `darkmapper.cli` with `max_poses=3` in a temp dir, about 20 s, 180 s cap where `SIGALRM` exists, so not on Windows; `--max-poses N` and `--map PATH` record other bounded runs, e.g. 10 poses on the dead-end map, about 60 s). These are snake runs. `tests/fixtures/arm/` is the arm set: `.venv/bin/python tools/record_fixtures.py --robot arm --max-poses 5 --map src/darkmapper/data/short_junction.txt --out tests/fixtures/arm` (3 stops, about 20 s). Check both sets when a change touches shared code. The refactor plan and the history of the work after it (arm robot, robustness, analysis studies) are in `doc/refactor-plan.md`.


## Documentation

High-level algorithm description: `doc/algorithm.txt`
Analysis studies (arm and snake), with proposed experiments X1–X8 (none implemented): `doc/analysis/README.md`; code in `tools/analysis/`, excluded from ruff, with its own dependencies (`uv pip install pandas openpyxl requests`). The project skill `proprioceptive-mapping-research` (`.claude/skills/`) is the guide for research questions about the mapper. `.claude/skills/` also has three of rerun's agent skills, copied unchanged from `rerun-io/rerun` `skills/` at commit `12a59fc11a0f` (December 2026): `rerun-blueprint` (viewer layout), `rerun-docs` (where rerun's docs and snippets are) and `rerun-robot-model` (`rerun.mjcf.MjcfTree`, a MuJoCo model with forward kinematics). They follow rerun's `main`, newer than the installed 0.45: `rr.Viewer.spawn`, which the blueprint skill's screenshot loop uses, is not in 0.45. They refer to the viewer MCP tools and to rerun skills not copied here (`rerun-data-model`, `rerun-chunk-processing`). Four skills from https://github.com/jacobeverist/robotics-agent-skills (copied with its `install.sh`): `mujoco` (MJCF, actuators, contact tuning and debugging, with references), `robotics-software-principles`, `robotics-design-patterns` and `robotics-testing`; `robotics-testing` assumes ROS in places and its CI section uses GitHub Actions, which this project does not use (its checks run locally).
Research papers: `doc/*.pdf`
Dissertation materials: `doc/Dissertation/`

## Important Notes

- The camera follows segment 9 of the robot during visualization
- Default test environment is the junction map in `src/darkmapper/data/`
- Default recursion limit is 10000 for deep mapping computations
- `random` is seeded with 0 in `robots/snake/navigator.py`; `DARKMAPPER_SEED` (default 0) seeds the particle draws
- Runtime coverage is the tests plus bounded runs of `darkmapper run` (see Migration Status)
- This project is the experimental code used in my PhD dissertation.   The goal of this project is to map confined environments when all sensors have failed.  Instead it uses proprioception and movement of the robot's body to explore, map, and navigate the environment.  This code was written before I understood how structure a python project and manage dependencies.  I put many of the libraries within the repo as zip files, tarballs, or auto-installers.  Most of the development was done in Windows so a lot of the build instructions expect that Visual Studio C++ is available.  The docs/ directory contains the dissertation, research papers, and presentations as part of my PhD studies.  The vendored libraries (formerly in ciba/) were removed; the `legacy-py3` git tag has the tree before removal.  All code is in `src/darkmapper`; `darkmapper run` is the entry point. The `legacy-final` git tag has the tree before `src/opaque`, `startSim.py` and the smoke test were removed.