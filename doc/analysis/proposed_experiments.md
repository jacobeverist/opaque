# Proposed experiments

None of these is implemented. Each records the question, the comparison, what to measure and where it comes from, so it can be scoped and run later. Before starting one, agree the question and the decision it informs. Run bounded configurations only (`--max-poses` ≤ 10 in development; long runs through `tools/soak.py`).

Sources: `arm/holonomic_mapping_transition.md` (§5 limits, §7 evaluation), dissertation Ch. 9 (pp. 156–159), and the open T-junction behaviour noted in CLAUDE.md.

## E1. Does map fitting improve on odometry placement? (arm)

- **Question:** for the same arm observations, does the particle/map correction reduce pose error and give a better map than placing each node at its raw odometry pose?
- **Comparison:** (A) raw odometry placement of the local evidence; (B) the implemented particle/map corrections. Both use one recorded run, replayed, because the navigator follows corrected poses and two closed-loop runs would collect different data.
- **Measures:** relative-stop pose error and absolute pose error against simulator truth, Cartesian and heading reported separately (dissertation p. 159 notes Cartesian drift in featureless straight sections); falsely free area against the wall map.
- **Needs:** a recorder for node observations and odometry per stop, and a replay entry point into the mapper. Simulator truth generates the odometry (`MuJoCoArm._integrate_odometry`), so state that truth is used for sensor generation and evaluation.

## E2. Is branch topology kept over time? (arm, T-junction)

- **Question:** on `short_junction.txt`, the side branch becomes a second path at the third stop; at the fourth the branch node moves about 0.4 m and at the fifth the paths merge. Is the merged map still a correct T (distinct routes, valid connection), or is the branch lost?
- **Comparison:** the map after each stop against the reference topology of the wall map.
- **Measures:** per-stop branch count, junction position error, whether each reference route is represented; merging itself is a dissertation operation (§8.2.6, pp. 151–152) and is not scored as a failure.
- **Needs:** reference topology for the test maps; per-stop map state (already saved as JSON per node).

## E3. How much free space does the square base add? (arm)

- **Question:** `ArmBody.footprint` marks the base as its circumscribing square, while the simulated base is a disk of radius 0.12 m. How much area is marked free that the robot never occupied, and does it change hulls, skeletons or registration?
- **Comparison:** square base against disk (polygon) base in the footprint, same recorded observations.
- **Measures:** square-minus-disk area remaining after union with arm samples (nominal 0.0124 m² per stop before overlap); change in alpha hull, medial axis and fitted poses.

## E4. Footprint union and alpha-hull accounting for the arm (arm)

- **Question:** what does the alpha hull add beyond the observed footprint union, and what observed area does it drop, for arm sweeps?
- **Comparison:** exact Shapely union of sampled arm footprints against the node's alpha hull; repeat over alpha values.
- **Measures:** unsupported fill area, omitted observed area, components and holes; the same accounting as the snake replay (`snake/self_occupancy/`, 0.454 m² added and 0.050 m² dropped there).
- **Needs:** the replay's union and accounting logic adapted to `Body.footprint` rectangles; the snake replay's stable-half anchoring does not apply (the base is the reference).

## E5. Heading corrections in the odometry guard (arm)

- **Question:** `ODOM_LOCALIZE_LIMIT` (0.05 m) rejects map-fit corrections by translation only (`pose_particles.py`, `particle_filter.py`); heading corrections are not bounded. Do heading corrections cause errors in featureless sections?
- **Comparison:** current guard against a guard that also bounds the heading change, on recorded runs (E1's replay).
- **Measures:** heading error and its effect on Cartesian error downstream.

## E6. Lateral offset and the splice assumption (arm)

- **Question:** the dissertation's search parameterizes poses on or near skeleton splices (§8.2.1, pp. 137–140). A holonomic base can stop off the corridor axis. Does localization degrade with lateral offset?
- **Comparison:** runs whose stops are offset laterally by fixed amounts against centred stops, same map.
- **Measures:** pose error against offset; branch and merge decisions.

## E7. Can another robot navigate with the map? (arm)

- **Question:** the dissertation's functional objective (Ch. 9, p. 157): does a map built in one run let a second run reach a destination?
- **Comparison:** a second run that plans on the saved map and drives the base (arms straight) against the reference route.
- **Measures:** success, path length against reference; separate failures of mapping from failures of driving or of the travel configuration (base plus straight arms) fitting the passage.

## E8. When does scan-to-scan registration help? (tube model)

- **Question:** under which odometry error magnitude, scan noise and corridor shape does local registration reduce endpoint drift, and when does it increase it?
- **Tool:** `tools/analysis/tube_mapping_2009/tube_mapping_model.py`, scoped in `snake/tube_mapping_2009/README.md`.
- **Steps:** check registration on noise-free input first (corrected error must not exceed raw); check whether the 6-iteration fit cap or the search bounds explain the selected case where correction made the error worse; then replace the slip law with the arm's odometry model (noise proportional to each increment) and screen odometry noise, scan noise, tube curvature and straight-section length.
- **Measures:** raw and corrected endpoint error, reported together; Morris ranking of the factors.
- **Limits:** results describe the registration step under the model's assumed closures, not the current mapper or a physical robot.
