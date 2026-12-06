# Dual-arm holonomic mapper: 2015 dissertation grounding and implementation trace

**Primary methodological reference:** Jacob Everist, _Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments_, PhD dissertation, University of Southern California, May 2015. [Accepted dissertation PDF](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/doc/Everist_Dissertation_2015.pdf). All dissertation citations below use **printed pages**; PDF-viewer page = printed page + 12.

**Revision inspected:** [`611f070e42aa523a3482bc8a4b0f0512774a04cb`](https://github.com/jacobeverist/opaque/tree/611f070e42aa523a3482bc8a4b0f0512774a04cb), the `main` head retrieved on 2026-12-06; commit time 17:54:35 UTC.

**Scope:** reading the accepted 2015 dissertation and inspecting the robot, controller, local mapping, odometry integration, particle registration and selected tests. Tests were read, not executed in this review. This supersedes the earlier analysis at `12e51e1`, whose single-arm framing and proposed interface work no longer describe the updated implementation. The accepted PDF governs methodological claims; the pinned repository governs implementation claims. The 2009 paper and incomplete `doc/Dissertation/` chapters are historical sources, not the baseline used here. No repository code or mini-app was changed.

## 1. Finding: the platform transition is already implemented

The repository now defaults to a **holonomic disk base with forward and backward probing arms**, through `RunConfig.robot_type = "arm"` and `cli.build_arm`. It is not a single-arm proposal awaiting a mapping interface.

The implementation preserves paired forward/back sensing and feeds the existing probabilistic mapper through a new `Body` protocol. Odometry replaces the snake's step/in-place guesses on the arm route. Local shape extraction, pose particles, path hypotheses and map-driven exploration remain active.

The next work is therefore to evaluate **the mapping behavior of this implemented system**, not repeat the robot abstraction or remove its paired observations. Relative to the dissertation, the platform changes stable support and the motion prior while retaining the core question: can proprioceptively sensed void space be assembled into a usable global map?

## 2. Accepted dissertation → current platform

The dissertation is not limited to the local sensing result of the earlier paper. It develops a complete pipeline: **obstacle exclusion → posture images → alpha hulls → spatial curves/landmarks → branching skeletons/splices → joint pose, membership and branch-transform search**.

| Dissertation stage and citation | Original role and assumption | What transfers; what changes |
|---|---|---|
| **Sensing space**, §2.2, pp. 16–28 | A robot body cannot intersect obstacles. Known linkage geometry, accurate joint angles and a reference pose establish body-occupied space as void. Posture images store **free and unknown**, not a fully observed obstacle map. Their boundaries can be walls or frontiers (p. 24). | Preserve sampled footprint evidence and distinguish it from inferred completion. Actual arm angles supply the new linkage geometry; disk/square approximation and pose error are implementation checks, not changes to the sensing principle. |
| **Alpha hull**, §2.2.3, pp. 26–28 | A concavity-sensitive summary fills blind spots but can lose sharp detail. | Keep raw evidence distinct from completed hulls. The dissertation describes circle radius r; the current alpha routine accepts squared circumradius. Numeric parameters are not interchangeable without conversion. |
| **Stable sensing**, §2.3, pp. 29–36; §5.12, pp. 96–98 | One half anchors while the other probes compliantly and progressively extends. Front/back images are separated partly because anchor handover can change the reference (p. 32). | A supported rigid base replaces alternating snake anchors. Two arms preserve forward/back probing, although the present fan targets and frame sampling differ from the original Curl/PokeWalls schedule. Paired observations remain meaningful even when the original reason for reference discontinuities changes. |
| **Spatial curves and void landmarks**, §§3.2–3.3, pp. 39–46 | Rasterized alpha hull → thinning/medial axis → MST/pruning → smoothed, extended spatial curves. Arch, bloom and bend encode local void-space features. Spatial curves correlate strongly laterally but weakly longitudinally (p. 42); arch/bloom assume constant pipe width (p. 43). | Retain descriptor roles while checking the coverage and shape produced by the arms. A smooth skeleton alone does not establish accurate pose or correct connectivity. |
| **Defining robot position**, §§4.2–4.3, pp. 51–61 | Stable reference segments support kinematic tracking. A posture-curve-generated frame represents an articulated robot whose individual segment headings vary. The posture curve describes the **robot**, unlike a spatial curve of sensed space. | A rigid chassis gives a natural root pose and odometry frame. Current GPAC compatibility is retained; it is not evidence that 39 measured joints or the snake's anchoring machinery are still required. |
| **Naive and Axis Methods**, §§6.2–6.3, pp. 107–119 | Pairwise curve overlap is followed by fitting observations to an aggregate global axis. Fixed past poses can corrupt later registration, and a single axis does not resolve branching environments. | Treat these as developmental baselines, not the final dissertation mapper or a reason to discard the existing global machinery. |
| **Junction Method**, Ch. 7, pp. 120–134 | Contained/extending/diverging observations, hierarchical branching skeleton maps and splices extend the axis representation to junctions. | Existing path/branch hypotheses and skeleton assembly continue this problem structure. Evaluate whether local arm observations support correct branch identity and connections. |
| **Search Method**, §8.2, pp. 136–152; Algorithm 18, p. 155 | Searches observation poses, skeleton memberships and parent/child branch transforms. Five phases: Motion Estimation; Add to Skeleton Map; Overlap Skeletons; Localization; Merge Skeletons. | Odometry changes the motion-estimation input. Current particle proposals, fitting and branch hypotheses still address mapping uncertainty. This is a role-level correspondence, not a claim of exact equivalence between the current code and every dissertation algorithm. |
| **Experimental objective**, §9.1, pp. 156–158; §9.2, p. 159 | Maps should support another robot navigating to a destination. Evaluation considers topology, pose/orientation error, junction types and parameter changes. | Assess usable global maps, not just local contours or trajectory endpoint error. Keep locomotion/exploration failures separate from mapping failures. |

### Consequential interpretation

The platform transition replaces much of Chapters 4–5's **snake support, locomotion and motion tracking**, while preserving Chapters 2–3's sensing logic and Chapters 6–8's global-mapping problem. It should not be described as replacing the dissertation's mapper with wheel odometry.

Two assumptions deserve explicit attention rather than a new architecture by default. First, body occupancy only certifies free space conditional on geometry, joint and reference accuracy (§2.2). Second, the search parameterization assumes poses on or near skeleton splices (§8.2.1, pp. 137–140). A holonomic base can move laterally, so off-axis operation is a relevant proposed test; source inspection alone does not show that it fails.

**Correction of the earlier source interpretation:** the pose-graph/TORO framing was drawn from incomplete draft material. It is not an adequate description of the accepted dissertation's Chapters 6–8, which develop the Axis, Junction and Search Methods. This review uses that accepted sequence as its methodological baseline, not a 2009-paper-only account.

## 3. What the code actually does

Paths below are relative to `src/darkmapper/` and link to the inspected revision.

| Stage | Implemented behavior | Source |
|---|---|---|
| Robot selection | Arm is the run default; snake remains selectable. `build_arm` passes configuration, wall map and seed into the simulator and navigator. | [config.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/config.py), [cli.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/cli.py) |
| Robot model | Planar x/y/yaw base with force-limited velocity actuators; two six-link arms with force-limited position servos. Default base radius 0.12 m, link length 0.15 m, width 0.0375 m; straight reach 1.02 m from base center per side. | [sim/mujoco_arm.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/sim/mujoco_arm.py) |
| Platform interface | `Body` separates estimated/actual poses, geometry, footprints, tips and odometry from the mapper. `ArmBody` sets `has_odometry=True`; no snake stability monitor is supplied. | [robot.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/robot.py), [darkmapper/robots/arm/body.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/robots/arm/body.py) |
| Local sensing cycle | Front sweep followed by back sweep, each producing a node. The inactive arm is commanded straight. Targets span −90° to +90° in 15° increments, using a folded coil and progressive extension, then return straight. | [darkmapper/robots/arm/behaviors.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/robots/arm/behaviors.py), [darkmapper/robots/arm/navigator.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/robots/arm/navigator.py) |
| Sampling and contact | Footprints sampled every four simulation frames. A target contact is declared after five successive frames of low joint motion with joint error above 0.3 rad; settling and a 120-frame target limit also advance the sweep. | `arm_behaviors.Sweep.step` |
| Local free space | `LocalNode.update` requests actual arm-angle-derived `Body.footprint` rectangles, not snake servo reconstruction. Full occupancy includes both arms and a square base approximation; directional sweep includes the selected arm. `LocalMaps.add_footprint` rasterizes the rectangles. | [mapping/local_node.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/mapping/local_node.py), [perception/local_maps.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/perception/local_maps.py) |
| Inter-stop motion | `map_user.odometryDelta` (a module-level function) forms relative raw-odometry poses including local GPAC transforms. On the odometry route, `forceUpdate` stores this delta instead of invoking `getStepGuess`, and places the back node at the front node's estimated root instead of invoking `getInPlaceGuess`. | [mapping/map_user.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/mapping/map_user.py#L418-L461) |
| Particle prior and registration | `BayesMapper` retains odometry deltas. Particle displacement composes them with the previous mapped pair pose, adds noise, and gives both observations a shared pose. Medial/path fits still update placement, subject to a 0.05 m translation-change guard on the odometry route. | [mapping/bayes_mapper.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/mapping/bayes_mapper.py), [estimation/particle_filter.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/estimation/particle_filter.py), [estimation/pose_particles.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/estimation/pose_particles.py#L1116-L1123) |
| Feedback and exploration | Each stop localizes the pair, resets the body's estimate to `getMaxPose`, and saves state. The base initially advances by 0.3 m goals; after blockage it uses map paths and unvisited ends. Path ends are treated as sensing frontiers, not automatically walls. | `ArmNavigator._stop`, `_run`, `point_along` |
| Global map | Existing hull/medial descriptors, branching map hypotheses, particles, path skeletons and hierarchical global assembly are reused. This is not merely an odometry-only drawing. | [mapping/paths.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/mapping/paths.py), [mapping/skeletons.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/src/darkmapper/mapping/skeletons.py) |

### Frame and compatibility details that must not be lost

- **Root convention:** root is the base center with yaw equal to base yaw + π, preserving the snake convention that front lies at negative local x. `est_base_pose` converts back to forward-facing yaw.
- **Real versus compatibility geometry:** there are 12 arm-joint angles by default. `ArmBody.posture` instead supplies 39 straight, evenly spaced compatibility poses across the tip-to-tip span. They support inherited GPAC/posture processing; they are **not** measured arm joints. Actual curved-arm footprints come from `_links` and `arm_angles`.
- **Correction versus raw odometry:** `ArmBody.est_root_pose` composes a correction with raw odometry. `reset_pose` changes that correction, not the odometry history, so subsequent motion continues from the mapped estimate.

## 4. Corrections to the earlier transition document

| Earlier advice | Current evidence and revised interpretation |
|---|---|
| Build a platform-independent local-map/relative-motion interface. | `Body`, `ArmBody`, `LocalNode` and the odometry fields already implement this separation. Inspect and test it rather than propose it anew. |
| Decouple or eliminate forward/back pairs for a single arm. | The platform has two probing arms. Paired nodes are intentional, physically meaningful and supported downstream. Do not remove them by default. |
| Replace snake step/in-place guesses with wheel odometry. | Already done on the `has_odometry` branch; snake routines remain for the snake route. |
| GPAC could be removed in favor of a base frame. | A rigid base-centered root already exists while GPAC compatibility remains. Removing GPAC is an optional later simplification, not a prerequisite. |
| Determine whether the mapper has ambiguity protection. | A specific 0.05 m guard already limits translation changes from map fitting. Its adequacy is an evaluation question, not an absent feature. |
| Straight postures necessarily trigger the old unbounded PCA failure. | Current `geometry/pca.py` bounds NIPALS iteration and handles rank deficiency. The earlier mini-app adapter's guard describes its older pinned source, not this revision. |

## 5. Limits and checks grounded in this implementation

These are interpretation and evaluation priorities, not demonstrated runtime failures.

1. **Simulated odometry is not yet a wheel/contact model.** `_integrate_odometry` uses actual simulated base displacement, converts it to body coordinates, adds componentwise noise proportional to each increment, and integrates it. The CLI configuration defaults to `odom_noise=0.02`; direct `ArmParams()` defaults to zero. This is a synthetic motion sensor, not actual encoder integration or calibrated wheel slip. Ground truth is therefore involved in sensor generation even though the estimator consumes the odometry API. Do not claim complete truth independence for this simulator.
2. **The localization guard is heuristic.** `ODOM_LOCALIZE_LIMIT=0.05` rejects excessive translation changes; it is not covariance-based gating or a full observability test, and this check does not separately bound yaw. Particle proposals additionally use standard deviation `odomNoise*abs(delta_component)+0.001`; distinguish proposal spread from the simulated sensor-noise process.
3. **The base footprint over-approximates free evidence.** Physics uses a disk, but `ArmBody.footprint` adds its circumscribing square. Square corners are not established free merely by occupation of the disk. At radius 0.12 m the nominal square-minus-disk area is about 0.0124 m² before overlap with arms or other samples. This warrants an evidence-geometry check, not an automatic claim that every corner is globally falsely mapped.
4. **Contact location remains inferred.** A stalled arm with joint error triggers a rectangle beyond that arm's tip, rasterized only at the free-space frontier. An intermediate-link contact is not thereby a measured tip contact. Retain that distinction in obstacle claims.
5. **The physics deliberately simplifies deployment.** Motion is planar; contacts are frictionless, robot self-collision is disabled, and zero base command uses simulator-pose feedback to resist arm reactions. These choices serve isolation of mapping but do not validate hardware stability or collision behavior.
6. **Topology needs temporal evaluation.** The side-branch test explicitly accepts a branch present at any saved stop and notes later merging. It establishes a test of branch discovery, not persistent topological correctness or loop-closure accuracy. Merging is also an intentional dissertation operation (§8.2.6, pp. 151–152): do not score every merge or lost intermediate branch identifier as a failure. Check whether the resulting map preserves distinct routes and valid connections.

## 6. Existing tests versus evidence established here

The repository contains the following relevant checks. None were run in this review; they were run afterwards at `611f070` with `tools/check.sh` and pass (80 tests), which establishes the assertions below and nothing beyond them:

| Test file | What its assertions cover |
|---|---|
| [tests/sim/test_mujoco_arm.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/tests/sim/test_mujoco_arm.py) | Holonomic target-pose motion; arm obstruction and joint error; nonzero versus zero synthetic odometry noise. |
| [tests/robots/test_arm.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/tests/robots/test_arm.py) | Frame/reset behavior; driving and blockage; front/back sweeps and hulls; arms remaining on their sides; two stops yielding four nodes with odometry displacement and shared pair poses. |
| [tests/test_scenario.py](https://github.com/jacobeverist/opaque/blob/611f070e42aa523a3482bc8a4b0f0512774a04cb/tests/test_scenario.py) | An arm scenario producing 12 nodes with a side branch present in at least one saved map state. This is not a final-map accuracy threshold. |

## 7. Dissertation-grounded evaluation, if pursued

**Original experimental basis:** Chapter 9 prioritizes a new robot using a previously built map for navigation (p. 157), alongside visual topology checks and pose/orientation error. It varies turns and Y/T/cross junctions, entrance offsets and physical/sensing parameters; it also examines static-posture sensing and variable-width pipes, disabling width-dependent spatial features for the latter (pp. 156–158). Orientation error is discussed separately because Cartesian drift can accumulate in featureless straight pipes (p. 159). These are the methodological anchors, not new results for the arm platform.

**Proposed controlled comparison:** keep the implemented robot and probing cycle fixed. Compare the **same recorded arm and odometry observations** under (A) raw odometry placement and (B) the existing particle/map corrections. Because the mapper feeds corrections back into navigation, independent closed-loop reruns will not automatically supply the same observations; use replay or otherwise distinguish mapping effects from changed exploration.

**Proposed platform-specific extensions—not measures claimed as implemented or all reported in the dissertation:** report local free-space fidelity, relative-stop pose error, global falsely free area and temporal branch/connectivity correctness. Add route feasibility for the full robot's travel configuration and, for the dissertation's functional objective, a separate map-reuse navigation test. Separate an arm-explored passage from one traversable with the base and the arms commanded straight during travel. Do not copy the dissertation snake's physical settings or action-displacement prior into the arm evaluation.

Use simulator truth as evaluation reference while explicitly documenting its role in odometry generation. First establish this baseline before adding a new SLAM backend, sensing modality or visualization tool.

## Artifact boundary

The self-occupancy replay (`tools/analysis/self_occupancy/`, report in `doc/analysis/snake/self_occupancy/`) still replays the older full-snake fixture at `12e51e1`. It is a historical local-evidence illustration, **not** a view of this dual-arm implementation or validation of its global mapper. The 2009 tube-mapping model (`doc/analysis/snake/tube_mapping_2009/`) is a separate synthetic study of the snake contour method. Proposed experiments for the arm platform are recorded in `doc/analysis/proposed_experiments.md`.
