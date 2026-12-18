# Glossary: What Each Word Means

This glossary gives each term used in the code, the docs and the run output of Opaque/DarkMapper one name, its definition, and the identifiers it appears under in the code (class, function, config key, file or rerun entity). `CLAUDE.md` describes how the parts work; this file says what the words mean.

## Principles

1. Domain is the structure. Terms are grouped by the part of the system they belong to (world, robot, motion, evidence, perception, mapping, estimation, exploration, run). The [Words With Several Meanings](#words-with-several-meanings) section lists the words that change meaning between domains.
2. The code's name wins. Where the code has a name for a thing (`Sweep`, `LocalNode`, `MapState`, `odom_guard`), the glossary uses it. Legacy camelCase names (`nodePoses`, `pathTerms`) are kept as they are in the code.
3. Every pose, point or vector states its frame. A value without a frame is ambiguous; the [Frames](#frames) section lists them and the column suffix each one carries.
4. Evidence and truth are separate. A term that only the simulator can know is marked as truth or ground truth; nothing that estimates, maps or decides reads it.

---

## The Domains

The data flow is a pipeline: World → Robot → Motion → Evidence → Perception → Mapping ↔ Estimation, with Exploration choosing the next motion from the map. Run covers configuration, output and failure handling; Cortex is an opt-in learner that only records.

Every term carries a stable ID: its domain prefix and a number (`RB3`, `MA12`). A removed term's ID is retired, not reused.

| Domain | ID prefix | Covers | Code |
|---|---|---|---|
| World | `WO` | the simulated environment: walls, maps, physics, ground truth | `darkmapper.sim`, `darkmapper.config`, `src/darkmapper/data/` |
| Robot | `RB` | the robot's body, its sensors and the hardware boundary | `darkmapper.robot`, `darkmapper.robots.*` |
| Motion | `MO` | what the robot does: sweeps, drives, probes, and the skills that run them | `robots/arm/behaviors.py`, `skills.py`, `robots/arm/probes.py` |
| Evidence | `EV` | what the robot sensed and inferred from a motion, and the matching truth | `darkmapper.evidence`, `robots/arm/contacts.py` |
| Perception | `PE` | one node's local map: occupancy, hull, medial axis, features | `darkmapper.perception`, `mapping/local_node.py` |
| Mapping | `MA` | the global map: nodes, paths, junctions, branching, merging | `darkmapper.mapping` |
| Estimation | `ES` | where the robot is: odometry, particles, localization | `darkmapper.estimation` |
| Exploration | `EX` | the behaviour tree that sequences stops, steps and path following | `darkmapper.explore` |
| Run | `RU` | configuration, run output, failure handling, tests | `darkmapper.cli`, `darkmapper.errors`, `darkmapper.fallbacks`, `tools/` |
| Cortex | `CX` | opt-in learners that record from the robot's sweeps | `darkmapper.cortex` |

## Words With Several Meanings

The same word names different things depending on the domain. Use the qualified form when the domain is not clear from context.

| Word | Meanings |
|---|---|
| node | a map node (MA1): one sweep's local map with a mapped pose; a tree node (EX2): one behaviour in the exploration tree; a graph node in `geometry/graph.py` |
| path | a map path (MA6): a chain of nodes with a spline-fitted skeleton; a navigation path (MA17): the route the robot follows to a destination; a file path |
| end | a target end (MO7): how one sweep target finished; a path end (MA14): the terminal point of a map path |
| stop | a stop (MA3): the nodes taken at one base pose; not a halt of the simulator |
| pose | a pose is `[x, y, heading]` in some frame; always say which (root pose, node pose, map pose, odometry pose, true pose) |
| contact | a contact event (EV12): a target end D1 declares as touching; a contact point (EV13): a placed point on a wall; a true contact (EV22): the simulator's wall contact |
| posture | the poses along the body's chain (RB10); the stable or corrected posture (PE7) is the one a node is oriented by |
| frame | a coordinate frame ([Frames](#frames)); a simulator frame, one control step (WO7) |
| probe | the snake probe (RB15), the legacy name of the snake robot; an arm probe (MO13), a motion that narrows a wide contact answer |
| face | the side a sweep covers (`True` front, `False` back; RB19); not a polygon face |
| outcome | how a motion ended (`skills.Outcome`, MO15); not a test result |

## Frames

Each pose, point and vector column in the evidence and truth stores ends in its frame's name.

| Suffix | Frame | Origin and use |
|---|---|---|
| `_node` | node frame | the root at the start of the node's first sweep; later poses by odometry. The frame of a node's local map, hull and medial axis |
| `_end` | end frame | the root at a target end; probe results are in it |
| `_base` | base frame | the arm's base, x toward the back; the mount force is in it |
| `_map` | map frame | the global map's frame. Not the world frame: the startup reset uses the robot's own estimate, and the first stop's localization can shift it |
| `_odom` | odometry frame | the frame the arm's odometry integrates in, starting at the run's start pose |
| `_world` | world frame | the simulator's frame; truth only |

For the arm robots the root is the base centre with yaw = base yaw + π, so the front arm points along −x (the snake's convention). For the snake the root is joint 19.

---

## `WO`: World

*The simulated environment and the facts only the simulator knows.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| WO1 | wall | a polyline the robot cannot pass; built as box geoms in the simulator | `sim/walls.py` |
| WO2 | map file | a text file holding a list of wall polylines (`[[x, y], ...]`, extra values per point ignored); the first wall is closed on load | `config.load_walls`, `--map` |
| WO3 | test maps | `curve_junction.txt` (the default: one curved tube without a branch, despite its name), `short_dead_end.txt`, `short_junction.txt` (a T-junction) | `src/darkmapper/data/`, `tools/make_test_maps.py` |
| WO4 | simulator | MuJoCo; Bullet until 2026 | `MuJoCoArm`, `MuJoCoSnake` |
| WO5 | ground truth | the simulator's root pose, posture, walls and contacts; read only by plots, rerun, saved state and evaluation | `GroundTruth`, `ArmGroundTruth`, `SnakeGroundTruth`, `MapState.gndPoses` |
| WO6 | timestep | one physics step, default 1/240 s; must divide the control period | `[arm] timestep` |
| WO7 | control step / frame | one control period, default 1/60 s; one `yield` of a motion generator and one tick of the tree | `[arm] control_dt`, `ArmIO.step` |
| WO8 | latency | control steps before a command reaches the actuators | `[arm] latency` |
| WO9 | plant randomization | relative spreads of the simulated plant's parameters, drawn once per run from the seed | `[arm.randomize]`, `RandomizeConfig`, `robots.arm.randomized` |
| WO10 | wall friction | friction coefficient between the robot and the walls; 0 is frictionless (the default) | `[arm] wall_friction` |

## `RB`: Robot

*The robot's body, its sensors and the boundary between control code and hardware.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| RB1 | arm robot | the default robot: a holonomic disk base with two planar 6-joint arms, links 0.15 m by 0.0375 m; the replacement for the snake | `--robot arm`, `ArmConfig`, `[arm]` |
| RB2 | base | the arm robot's disk; driven by velocity commands and held in place at zero command | `MuJoCoArm` |
| RB3 | front arm / back arm | the arm on the base's front edge pointing forward, and the one on the back edge pointing backward; the counterparts of the snake's front and back halves | `front_j<k>`, `back_j<k>` |
| RB4 | link | one rigid segment of an arm; link 0 is jointed to the mount | — |
| RB5 | joint | a revolute joint; joint i turns links i to n−1 | `joint_names` |
| RB6 | mount | where an arm attaches to the base | — |
| RB7 | ideal robot | the arm robot with an ideal sensor that returns every free cell within one arm length (0.9 m) reachable through free space; reads the simulator's walls, so it is the best case and not a sensor | `--robot ideal`, `IdealNavigator`, `robots/ideal/sensor.py` |
| RB8 | long-link arm robot | the arm robot with a few long links (default 2 links of 0.45 m by 0.05 m per arm, the same reach) | `--robot longarm`, `LongArmConfig`, `[longarm]` |
| RB9 | root | the origin of the node frame: the arm's base centre, the snake's joint 19 | `Body.est_root_pose` |
| RB10 | posture | the poses along the body's chain, front first; for the arm, 2 × num_links + 2 points from front tip to back tip | `Body.posture`, `GroundTruth.posture` |
| RB11 | footprint | the area the body covers at one instant: a list of quads (base square, link rectangles, snake segments) | `Body.footprint`, `Piece(part, item, quad)` |
| RB12 | tip | the distal end of an arm (or of the snake) | `Body.tip`, `Body.tip_poses` |
| RB13 | stable base | true when the robot has a base whose pose does not change during a stop (arm robots); then a node's frame is the root itself rather than the GPAC frame | `Body.stable_base`, `PoseData.stableBase` |
| RB14 | snake | the original robot, about 40 segments moving by concertina gaits; kept, not developed further | `--robot snake`, `robots/snake/` |
| RB15 | probe (snake) | legacy name for the snake robot and its interface | `MuJoCoProbe` (formerly `BulletProbe`) |
| RB16 | ArmIO | the hardware boundary: commands, `step()`, joint angles, targets, errors, efforts, odometry, base speed, mount force; control modules read and command the robot only through it | `robots/arm/io.py`, `doc/ros2.md` |
| RB17 | ArmTruth | the simulator-only side: base pose, link poses, wall contacts | `ArmTruth`, `SimArm` |
| RB18 | effort | a joint servo's torque reading, with noise drawn once per control step; for `xm430_pid` a quantized motor current returned in N m | `ArmIO.efforts`, `effort_noise` |
| RB19 | face | which arm a sweep uses: `True` front, `False` back; a stop sweeps in `faces` order | `ArmConfig.faces` |
| RB20 | actuator preset | the servo model: `ideal` (default), `xm430` (Dynamixel XM430-W350 from its datasheet), `xm430_pid` (its position mode as a PID on the encoder angle) | `[arm.actuator] preset`, `ActuatorConfig` |
| RB21 | mount force sensor | an opt-in force sensor at each arm's mount, read as x, y in the base frame | `[arm] mount_force`, `ArmIO.mount_force` |
| RB22 | odometry | the base's integrated displacement, with noise proportional to the displacement | `ArmIO.odometry`, `Body.odom_noise`, `odom_scale_error` |
| RB23 | navigator | a robot as the exploration tree uses it: `start`, `observe`, `move_along`, `reset_pose`, `frames` | `darkmapper.robot.Robot`, `ArmNavigator`, `SnakeNavigator` |

## `MO`: Motion

*What the robot does, and the skills that run it.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| MO1 | sweep | one arm moves through a fan of headings from −90° to 90° off its straight direction while the other is held straight; one sweep becomes one node | `Sweep`, `skills.sweep` |
| MO2 | fan | the list of joint targets of a sweep | `Sweep.fan(front)` |
| MO3 | heading | one direction of the fan, relative to the arm's straight direction | — |
| MO4 | fold / accordion | the arm's compact shape before turning to a heading: joints alternately +2.5 and −2.5 rad, within about 0.30 m of the mount | — |
| MO5 | straighten | after the turn, the arm straightens joint by joint from the base | — |
| MO6 | target | one set of joint angles in the fan | — |
| MO7 | target end | how one target finished: `SETTLED`, `CONTACT` or `TIMEOUT`; each is recorded once with its readings | `Sweep.ends`, `ArmNavigator.ends`, evidence table `ends` |
| MO8 | settle | every joint within the settle error of its target | `Outcome.SETTLED` |
| MO9 | drive | the base moves to a point with both arms straight, holding its starting yaw; 0.3 m per stop | `DriveTo`, `skills.drive_to` |
| MO10 | stall | a drive whose base stopped short of the goal | `BaseStallDetector`, `Outcome.STALLED` |
| MO11 | skill | a motion as a `py_trees` behaviour with a contract: precondition, invariant checked after every step, success outcomes, halt on interrupt; one tick is one simulator step | `skills.Skill`, `skills.Motion`, `skills.run` |
| MO12 | motion | a generator that sets commands for one simulator step per `yield` | `Motion` |
| MO13 | probe (arm) | an opt-in motion after a target end whose contact answer is wider than 5 cm, which moves the arm or base to narrow it | `[arm] probes`, `robots/arm/probes.py`, `skills.probe` |
| MO14 | probe kinds | `shift` (T4: a single contact on link 0, the base moves), `bend` (T3: a single contact on link 1 or beyond), `pair_shift` (two contacts) | `probes.KINDS`, `probes.choose` |
| MO15 | outcome | how a motion ended: `DONE`, `SETTLED`, `CONTACT`, `REACHED`, `STALLED`, `TIMEOUT`, `PRECONDITION_FAILED`, `INVARIANT_VIOLATED` | `skills.Outcome` |
| MO16 | gait (snake) | a snake locomotion behaviour: concertina step, path step, front extend | `AdaptiveStep`, `PathStep`, `FrontExtend` |
| MO17 | poke (snake) | the snake's sweep: the front or back half pushes toward the walls | `PokeWalls` |

## `EV`: Evidence

*What the robot sensed and inferred, kept apart from the simulator's account of the same sweeps.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| EV1 | observation | one sweep as data: start poses and posture, sampled footprints, contact tips, evidence and truth; what the navigator hands to the mapper | `darkmapper.robot.Observation` |
| EV2 | evidence store | what the robot sensed and inferred, as tables with one schema each | `evidence.Evidence`, `evidence.SCHEMAS`, `node<k>_evidence.npz` |
| EV3 | truth store | the simulator's side of the same sweeps, with the same rows; for evaluation only | `evidence.Truth`, `TRUTH_SCHEMAS`, `node<k>_truth.npz` |
| EV4 | sample | one row per footprint sample, every 4 frames: time, root, joint angles, targets, efforts, mount force | table `samples` |
| EV5 | free space | the area covered by the footprints of a sweep; the robot was there, so it holds no wall | table `footprints`, `map/sweep/free` |
| EV6 | external torque | the torque the environment applies at a joint, taken as minus the servo's effort at rest | `contacts.end_contacts` |
| EV7 | method | one way of turning readings into contact points; each writes its own table and is never merged with others | `evidence.METHODS`, table `contact/<method>` |
| EV8 | source | whether a method reads the robot's sensors (`sensor`) or the simulator (`simulator`, only `ideal`) | `Method.source`, `Evidence.methods(source=...)` |
| EV9 | M0 | the legacy stall cue: the swept tip at each contact the joint detector declares | method `m0`, `JointContactDetector` |
| EV10 | D1 | residual-threshold contact detection: a target end whose largest external joint torque exceeds a threshold (Haddadin et al. 2017, §III) | `[arm.actuator] contact_d1` |
| EV11 | M1 / M1+ | M1, residual-index link isolation: the most distal joint whose external torque exceeds a threshold, so the contacting link is that one or beyond (Haddadin et al. 2017, eq. 58); M1+, the surface of that link and the next outside the swept free space | `contacts.residual_link`, methods `m1_link`, `m1_wall` |
| EV12 | contact event | a target end that a detector (D1, M0) declares as touching | — |
| EV13 | contact point / candidate | a placed point on a wall; a method may return a set of candidates | `xy_node` |
| EV14 | M2 / M2p | torque-consistent contact search for one contact (M2) and for two where M2 has none (M2p) (Popov, Klimchik & Pashkevich 2021, eq. 4) | `contacts.fit_contact`, `fit_pair`, methods `m2`, `m2p` |
| EV15 | M2 with mount force | M2 and M2p fitted with the mount force as well as the torques | methods `m2_force`, `m2p_force`, `contacts.place`, `mount_force_ell` |
| EV16 | M4 | free-space consistency: drops candidates inside the space the sweep has already swept (Everist 2015, §2.2) | `contacts.outside_swept`, `outside_free`, layer `m4_dropped` |
| EV17 | answer / answer width | the candidates of one target end after M4, and their spread; a probe runs when it exceeds 5 cm | `contacts.end_contacts`, `EndContacts` |
| EV18 | ideal (method) | the ideal robot's contacts: walls bordering its free cells | method `ideal` |
| EV19 | precision / recall | the contact detector's scores against the simulator's labels, per robot and threshold | `tools/contact_pr.py` |
| EV20 | touching | truth column: whether the swept arm touches a wall at a sample or end | `Truth` tables |
| EV21 | link wall contacts | the simulator's contacts between links and walls, used as labels | `MuJoCoArm.link_wall_contacts` |
| EV22 | true contact | a wall contact read from the simulator, with its link and world point | truth table `contacts`, `SimArm.wall_contacts` |

## `PE`: Perception

*One node's local map, computed from its footprints and posture.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| PE1 | local node | the adapter that builds a node's local map from its sweeps and saves it | `LocalNode` |
| PE2 | occupancy map | a node's grid of free and unknown pixels from its footprints (uint8, indexed [y, x]) | `perception/local_maps.py` |
| PE3 | hull | the alpha shape around a node's free pixels; the posture hull stands in when it fails | `perception/hull.py`, `alpha_shape` |
| PE4 | medial axis / skeleton | the centre line of a hull by thinning, fitted with a spline | `perception/skeleton.py`, `computeMedialAxis` |
| PE5 | posture skeleton | the stable posture used as a featureless medial axis when the skeleton fails | `skeleton.posture_skeleton` |
| PE6 | GPAC frame | Gross Posture Approximation Curve frame. The GPAC is a smooth curve fitted through the body's segment positions; it follows the body's overall shape and ignores individual joint bends. The GPAC frame takes a position and heading from that curve (the arc-length midpoint of a smoothing spline through the posture rotated onto its principal axis, with the curve's heading there), so the node frame does not depend on one segment whose orientation changes as the body articulates. It describes the robot's posture, not the passage around it. The snake uses it; robots with a stable base use the root instead | `perception.posture.gpac_pose`, `LocalNode.localGPACPose` |
| PE7 | stable / corrected posture | the posture that orients a node's medial axes; for the arm, the straight base axis | `Observation.corrected_posture`, `ArmBody.axis_posture` |
| PE8 | width profile | the hull's width along the medial axis | — |
| PE9 | spatial feature | a point on the medial axis that helps localize along a tube: bloom, arch or bend | `--bloom`, `--bend` |
| PE10 | bloom | a single short wide run of the width profile near an end of the axis (an opening) | `use_bloom` |
| PE11 | arch | a single wide run in the interior of a straight stretch of the axis | `archPoint` |
| PE12 | bend | an inflection point where the axis turns sharply (angle second derivative at least 0.6) | `use_bend`, `inflectionPoint` |
| PE13 | bowtie | a hull whose width, summed over five sections of the axis, is smaller in the middle section than in the second and fourth, or exceeds 12 in at least four sections | `Skeleton.is_bowtie`, `skeleton.bowtie_value` |
| PE14 | featureless | a node whose medial axis has no spatial feature; a featureless tube lets fits slide along it | — |

## `MA`: Mapping

*The global map built from nodes.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| MA1 | node (map) | one sweep's local map with its mapped pose; a repeated sweep of the same arm in a stop is added to that arm's node | `nodeID`, `PoseData.nodes`, `NodeData` |
| MA2 | node pose | a node's frame in the map; for a stable base it is the estimated base pose, so a stop's two nodes share it | `MapState.nodePoses` |
| MA3 | stop | the nodes taken at one base pose, one forward and one backward; the first is the anchor | `PoseData.stops`, `integrateStop` |
| MA4 | pair | the two nodes of a stop | `pairDone` |
| MA5 | MapState | the map: node poses, paths, junctions, particles; one per run | `MapState`, `BayesMapper.mapState` |
| MA6 | path | a chain of nodes with a spline-fitted skeleton; paths branch from a parent at a junction | `mapping/paths.py` |
| MA7 | parent / child / sibling path | a child path branches from its parent; siblings share a parent | — |
| MA8 | junction | the point on the parent where a child path branches | `mapping/junctions.py` |
| MA9 | branch | a new child path, created when a node departs from known paths far enough, at a unique angle, on a featured curve | `mapping/branches.py`, `branch_points.py` |
| MA10 | departure | where a node's curve leaves a path: internal (within the path) or terminal (past its end) | `mapping/departures.py`, `getDeparturePoint` |
| MA11 | splice | a curve made by joining paths through their junctions, which a node is fitted against | `mapping/splices.py` |
| MA12 | path merge | joining two paths found to be the same: siblings when their ICP offset is under 0.5 rad and junction angles differ by less than π/4 | `mapping/paths.py` |
| MA13 | ICP | iterative closest point alignment of curves or points, minimized by Nelder-Mead | `geometry/icp.py`, `mapping/gen_icp.py` |
| MA14 | path end / path term | the terminal point and orientation of a path; candidate destinations, marked visited when a step toward one or the sweep after it is blocked | `mapState.pathTerms`, `pathTermsVisited` |
| MA15 | destination | the path end chosen to explore next | `MapUser.selectNextDestination` |
| MA16 | MapUser | the mapper interface the exploration tree calls | `MapUser.add_observation`, `localizePose` |
| MA17 | navigation path | the route through the map graph to a destination | `mapping/navigation.py` |
| MA18 | hypothesis ID | the ID of the map state, always 0; kept because file names and particles carry it | `hypothesisID`, `mapStateSave_<id>_<node>.json` |

## `ES`: Estimation

*Where the robot is.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| ES1 | estimate | the robot's own estimate of its root pose | `Body.est_root_pose` |
| ES2 | odometry pose / delta | the pose an observation carries from odometry, and the change since the previous pair | `Observation.odom_pose`, `PoseData.odomDeltas` |
| ES3 | particle | one hypothesis of a stop's pose on the map, with a weight | `estimation/pose_particles.py` |
| ES4 | displacement | moving the particles by the odometry delta (or the motion model) to the new stop | `particle_filter._displace_job` |
| ES5 | localization | fitting each particle's nodes to the paths and weighting it by the fit | `particle_filter._localize_job` |
| ES6 | max particle | the highest-weight particle, whose pose the map takes | `updateMaxParticle` |
| ES7 | odometry guard | keeps the odometry pose when the fit would move it more than 0.02 m or turn it more than 0.02 rad, because a featureless tube lets the fit slide | `odom_guard`, `ODOM_LOCALIZE_LIMIT`, `ODOM_HEADING_LIMIT` |
| ES8 | estimate reset | at the end of every stop, the estimate is set to the map's pose of the stop moved by the odometry since the stop's first sweep | `ArmNavigator.reset_pose`, `MapUser.getMaxPose` |
| ES9 | base moved in stop | an event when the base moved more than 1 cm or 0.02 rad during a stop | `base_moved_in_stop` |
| ES10 | motion model | the pose of a new pair from the previous one when there is no odometry (snake) | `estimation/motion.py` |
| ES11 | AverageContacts (snake) | the snake's pose from joint angles and stable reference nodes, in the insertion pose's frame | `estimation/contacts.py`, `ref_node.py` |
| ES12 | insertion pose (snake) | the pose of joint 19 when the probe is placed; the only simulator pose the snake's control reads | — |

## `EX`: Exploration

*The behaviour tree that sequences the robot's motions.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| EX1 | exploration tree | the `py_trees` tree built from a BehaviorTree.CPP v4 XML file | `explore.tree`, `explore.load`, `data/explore.xml`, `--tree` |
| EX2 | node (tree) | one behaviour in the tree: a composite (`Sequence`, `Fallback`), a decorator or a leaf | — |
| EX3 | leaf | a tree node that does work: a skill that moves the robot or a check that takes no simulator step | `explore.leaves`, `TreeNodesModel` |
| EX4 | Check | a leaf that reads state and takes no simulator step | `Check` |
| EX5 | Loop | runs its child again in the same tick until it fails (`KeepRunningUntilFailure`) | `Loop` |
| EX6 | tick | one pass through the tree; one simulator step | `skills.tick` |
| EX7 | step forward | a drive with no path; the robot steps forward until the step or the sweep facing the travel direction is blocked | `move_along(None)` |
| EX8 | travel direction | the direction the robot is moving along the tube | `observe(face, travel_dir)` |
| EX9 | blocked | a step that stalled, or a forward sweep that found a wall ahead | — |
| EX10 | run finished | the exception that ends a run, raised when the map has more nodes than `max_poses` | `RunFinished` |

## `RU`: Run

*Configuration, output and failure handling.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| RU1 | run | one `darkmapper run` invocation | `cli.run_main` |
| RU2 | run config | the run's settings, written to the run directory | `RunConfig`, `--config`, `config.toml` |
| RU3 | run directory | where a run writes its output | `runs/<timestamp>/`, `--out` |
| RU4 | max poses | the run ends once the map has more nodes than this | `--max-poses` |
| RU5 | seed | seeds the particle draws and the arm's odometry noise, so two runs of the same code are identical | `DARKMAPPER_SEED`, `config.seed` |
| RU6 | fallback | a recorded recovery from an exception: one warning, one record | `fallbacks.fallback`, `fallbacks.json` |
| RU7 | event | a recorded condition with no exception (e.g. `particles_all_zero`, `base_moved_in_stop`) | `fallbacks.event` |
| RU8 | strict mode | every fallback raises its exception; set in every test | `--strict`, `DARKMAPPER_STRICT=1` |
| RU9 | DegenerateInputError | the world gave an input a computation cannot handle; recovered from at the node boundary | `darkmapper.errors` |
| RU10 | NoSolutionError | valid input, no answer; recovered from per pool job and per stop pose step | `darkmapper.errors` |
| RU11 | InvariantError | a bug; never caught | `darkmapper.errors` |
| RU12 | stop pose kept | when a whole step has no answer, the map is restored to its state before the step | `bayes_mapper.pose_step` |
| RU13 | run status | how a run ended: `finished`, `error`, `os_error`, `interrupted` | `run_status.json` |
| RU14 | soak | many long runs over maps and seeds, with a summary of failures | `tools/soak.py`, `runs/soak/` |
| RU15 | fixture | a recorded baseline of a bounded run that the tests compare against | `tests/fixtures/`, `tools/record_fixtures.py`, `tools/compare_fixtures.py` |
| RU16 | pool | the process pool that runs branch and particle batches | `mapping/pool.py`, `pool.map_jobs`, `JobFailed` |

## `CX`: Cortex

*Opt-in learners that record from the robot's sweeps; the mapper and the tree do not read them.*

| ID | Term | Definition | Identifiers |
|---|---|---|---|
| CX1 | cortex | DCC circuits that learn from the robot's sweeps, one call per stop | `[cortex] enabled`, `Cortex.add_stop`, `cortex.npz` |
| CX2 | forward model | predicts each swept joint's next velocity bin from its error, velocity and effort | `ForwardModel` |
| CX3 | view model | learns a stop's view in a context and records its surprise | `ViewModel` |
| CX4 | view | the polar profile of a stop's footprints | `view_range` |
| CX5 | view context | what the view is predicted from: `place`, `prev` or `both` | `view_context` |
| CX6 | place code | a code of the odometry x, y and yaw | `PlaceCode` |
| CX7 | loop-closure candidate | the earlier stop whose view matches best among those whose place code overlaps by at least 0.5 | `loop_match`, `loop_score`, `LOOP_GATE` |

## See Also

- `CLAUDE.md`: how the parts work, run options, rerun entity paths.
- `doc/algorithm.txt`: the mapping algorithm.
- `doc/analysis/arm/contact_localization/CONTACT_METHODS.md`: the contact methods (D1, M0 to M4, probes) with their sources and results.
- `doc/failure-audit.md`: failure kinds and recoveries.
- `doc/Everist_Dissertation_2015.pdf`: the original method.
