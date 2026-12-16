# Failure audit (December 2026)

Every place in `src/darkmapper` that caught a broad exception or raised a generic one, classified
by the policy in `CLAUDE.md` (Failure handling): crash on bugs, recover from the world, fall back
when an algorithm has no answer, end cleanly on OS errors, and record every recovery. The audit
started from 26 live `except Exception` blocks and 41 `raise RuntimeError`; none remain in the
mapper. ruff `BLE001` (blind except) and `S110` (except-pass) now keep it that way: a broad
catch needs a `noqa` with its reason (one in the tests: the renderer's missing-context error,
whose type depends on the OpenGL backend).

| Kind | Exception | Who catches it |
|---|---|---|
| Bug | built-ins, `InvariantError` | nobody: the run ends with `run_status.json` `error` |
| World (degenerate input) | `DegenerateInputError` | `LocalNode` (hull, skeleton), branch point search |
| No answer | `NoSolutionError` | branch point search; the snake's curve-fit loops |
| OS | `OSError`, `MemoryError`, `BrokenProcessPool` | `cli.run_main`: exit code 3 |

## Bugs found

1. **Odometry particles were never weighted** (`particle_filter.displaceParticle`). The path fit
   and its weight sat inside the `else:` of the step guess, so a stop with an odometry pose (the
   arm, `--robot ideal`) left every particle at weight 0: the `particles_all_zero` event at every
   stop after the first, and the map pose was particle 0's. The fit now runs for odometry poses
   too, kept only when it moves the pose less than `ODOM_LOCALIZE_LIMIT` (0.05 m, now 0.02) and turns it
   less than `ODOM_HEADING_LIMIT` (0.05 rad, now 0.02) (`odom_guard`; localization in `pose_particles`
   uses the same guard). Pose error of 10-pose arm runs against ground truth (mean / max, m, 3
   seeds):

   | map | before | fit, no heading limit | fit with `odom_guard` |
   |---|---|---|---|
   | short_junction | 0.187 / 0.467 | 0.069 / 0.336 | 0.092 / 0.336 |
   | short_dead_end | 0.020 / 0.049 | 0.019 / 0.042 | 0.015 / 0.036 |
   | curve_junction (30 poses) | 0.021 / 0.077 | 0.123 / 0.268 | 0.025 / 0.115 |

   Without the heading limit the fit turns the pose along the featureless curved tube (yaw error
   up to 13.5 degrees); with it, no run has a `particles_all_zero` event (before: 5 per
   short run, 15 per curve run).

   Measured again after the arm robots' nodes took the base as their frame (December 2026; the table above is from GPAC node frames). Same runs, node 0 aligned, mean / max over 3 seeds; "tight" sets both limits to the value given:

   | map | GPAC frames, guard 0.05 | base frame, no guard | base frame, no heading limit | base frame, guard 0.05 | tight 0.02 | tight 0.01 |
   |---|---|---|---|---|---|---|
   | short_junction | 0.066 / 0.222 | 0.291 / 0.929 | 0.024 / 0.093 | 0.012 / 0.043 | 0.009 / 0.023 | 0.009 / 0.023 |
   | short_dead_end | 0.015 / 0.046 | 0.255 / 0.650 | 0.022 / 0.050 | 0.013 / 0.040 | 0.006 / 0.015 | 0.006 / 0.015 |
   | curve_junction (30 poses) | 0.012 / 0.035 | 0.581 / 1.710 | 0.143 / 0.832 | 0.062 / 0.243 | 0.008 / 0.023 | 0.015 / 0.039 |

   The guard is still needed with the base frame. At 0.05 one curve_junction seed (2) has a 0.24 m error: at the second stop the localization moves the pose 0.042 m sideways, inside the limit, and the later stops keep the offset. Under GPAC frames the fit wobbled with the posture, which a 0.05 limit absorbed; with the base frame the odometry is more accurate than the fit across the tube, and a 0.02 limit gives the smallest errors on all three maps. 60-pose runs (seed 0, max error, m): arm short_junction 1.21 at 0.05 and 0.05 at 0.02, curve_junction 0.28 and 0.05; ideal curve_junction 0.29 and 0.03; longarm curve_junction 0.29 and 0.08. Both limits are now 0.02.
2. **Merging a path emptied its sibling** (`paths.mergePath`): the soak's `TypeError: list
   indices must be integers or slices, not str` at node 48 (short_junction, seed 1). Two
   branches added at one stop share their nodes; merging one moves the nodes out of every path
   (`moveNode`), and the other, now empty, crashed the next `generatePaths`. Fixed on main
   (#48, `paths.delEmptyPaths`) while this audit reproduced it; the audit's copy of the failing
   run (bbb4a39, seed 1) gets past node 48 and finishes 62 nodes with the fix.
3. **`SplineFit` looped forever on coincident points** (2 to 5 points at one place): each pass
   of the subdivision loop deduplicated back to one point. A candidate for the curve_junction
   soak timeouts (not confirmed: rerun the soak, which now dumps stacks). Now
   `DegenerateInputError`. Found by `tests/test_mapping_properties.py`.
4. **`ensureEnoughPoints` divided by zero on a repeated point**, and appended its end point twice
   when a segment's length was a multiple of the spacing. Repeated points are dropped first and
   the subdivision stops short of the end point.
5. **A silent `KeyError` hid a `TypeError`** (`paths.computeAllSplices2`) and **a `None` index
   reached a list** (`skeletons`, after a `list.index` failure was swallowed): the catches are
   now the expected `KeyError` / `ValueError` only, with the `None` case skipped.
6. **`selectCommonOrigin` / `selectLocalCommonOrigin` raised `IndexError`** before their own
   "no pairs" check when a curve was shorter than the end margins (`if True:` placeholders where
   the guard should be). Now `DegenerateInputError`.
7. **Stale values in the localization log**: `maxSplicedPaths` labelled every splice with the
   last loop variable (`arcTuple` for `maxTuple`), and a log line read `splices_G` before
   setting it and `landmarks_G` from the last splice of a previous loop. Found by pyright, now
   run on every module (the 5 excluded ones had 21 errors; the rest were typing only).

8. **Merging a path left its children's control terms in the deleted path's frame** (`paths.delPath`). Reparenting a child to the merge target re-expressed its `controlPose` but not `controlTerm1_P` / `controlTerm2_P`, the points on the parent skeleton between which `generatePaths` takes the child's control curve. Read on the new parent's skeleton in the old coordinates, both terms fell outside it and snapped to the same skeleton node, and `getSkeletonPath` failed with `KeyError: None` (ideal robot, short_junction, seed 1, node 12, merging path 2 with child path 3 into path 0). Found by a strict 40-pose ideal run. Test: `test_deleting_a_parent_keeps_its_childs_control_terms_in_place`.
9. **The occupancy hull kept the arm instead of the swept region** (`geometry.polygons.alpha_shape`). When the alpha shape splits into several loops it kept the one with the most vertices. With the arm robot the occupancy map holds the straight, unused arm as a thin strip; when that strip does not touch the swept region, the strip (42 vertices, almost no area) beat the region (39 vertices, about 1.4 by 0.6 m). The node got a 0.5 m by 3 cm hull, a 0.13 m medial axis, and `splices.getMultiDeparturePoint`, which reads 10 samples from each end of the axis, raised `IndexError` in a displacement job (ideal robot, curve_junction, seed 0, node 27, without strict mode). It now keeps the loop with the largest area. Test: `test_alpha_shape_keeps_the_largest_area_of_split_components`.
10. **One degenerate side path discarded a node's whole skeleton** (`perception.skeleton.compute_skeleton`). Widths are computed for every leaf-to-leaf path. A short side path (11 pixels) whose clipped end runs 1.4 m across the hull gives 10 points 0.025 m apart and one point 1.4 m away; the degree-5 spline through them oscillates (arc length 141 m for a 1.6 m path) and `MedialSpline.u_steps` raised `DegenerateInputError`, so the node fell back to the posture skeleton although its main path was fine (curve_junction, ideal robot, 1 to 2 nodes per 40 poses). The failing path is now dropped with a `medial_path` fallback and the node keeps its other paths. Test: `test_a_long_path_without_widths_is_dropped`.
11. **`splices.orientPathLean` raised scipy's `ValueError` on an empty path** (a k-d tree of no points), although `getMultiDeparturePoint`, which takes its result, handles an empty path. It now returns `[]`. Found by `test_orient_path`.
12. **`icp_geometry.computeEnclosingCircle` raised `IndexError` on one point or on equal points**, as the legacy code did. It now returns the circle of radius 0 at that point, and raises `DegenerateInputError` on no points. Found by `test_enclosing_circle`.

`MapState.checkInvariants` (strict mode, after every stop) checks the path and particle bookkeeping: each path's `nodeSet` matches its `localNodePoses` without repeats, every branch path has nodes and a parent chain to path 0, every node in a path has a pose, the stop's nodes are in a path, and particle weights and poses are finite. It raises `InvariantError` at the stop that broke the map, where bug 2 surfaced two steps later.

## Sites, by action

- **Narrowed to the expected exception**: `map_state.getGlobalJunctionPose` (`KeyError`),
  `paths.computeAllSplices2` (`KeyError`), `skeletons` (`ValueError` from `list.index`, twice),
  `legacy_pose` (`ValueError` from `acos`/`asin` rounding), the snake curve fits
  (`NoSolutionError` from `computeX` past the curve's end, 4 loops).
- **Replaced by a lookup**: `map_state.pathTermVisited` (unknown path end: `unknown_path_term`
  event), `skeletons` junction descriptions (`setdefault`), `pose_particles` result table
  (`setdefault`).
- **Converted to `DegenerateInputError`**: `spline_fit` (`splprep` failure, fewer than 2 points,
  coincident points), `functions.closestSegPoint` (zero-length segment),
  `functions.findClosestPoint`, `icp_geometry.findClosestPointInB`,
  `splices.findClosestPointInA`, `departures` (empty paths), `skeleton_paths.ensureEnoughPoints`,
  `skeletons.getSegPaths`, `origins` (curves too short).
- **Converted to `NoSolutionError`**: `motion.makeMedialOverlapConstraint`,
  `branch_points.getSkeletonBranchPoint`, `departures.getSimpleSoupDeparture`, the snake's
  `computeX` and `getPointOfDist`.
- **Recovered with `fallbacks.fallback`**: `branch_points` divergence check (`branch_divergence`:
  treated as no divergence) and branch point search (`branch_point`: retried with any departure
  angle); with `LocalNode`'s hull and skeleton fallbacks from PR 1.
- **Converted to `InvariantError`** (bugs, never caught): u outside [0, 1] in the spline fits,
  impossible branches in `map_process`, `map_user.getMaxHyp`, `pose_particles` "no maximum
  particle", `skeletons` segment ends, `stable_curve.horizontalizePosture`, the snake behaviors'
  and probe's unexpected states, `branch_points.trimBranch` without a tip distance.
- **Removed** (nothing inside could raise, or it only re-raised): `spline_fit` and `stable_curve`
  jitter and unwrap blocks, `stable_curve` principal axes, `paths.delPath`.

## Other findings

- The 6 legacy-match tests that failed on Windows were last-bit differences in numpy's rounding
  (the fixtures were recorded on macOS); fixed on main (#48, the `close` fixture).
- Running three or more arm runs at once on a 24 GB Windows machine ends them with
  `BrokenProcessPool` (`os_error`, exit code 3): each run has its own process pool. Run soaks and
  evaluations one at a time.
- **A new side branch slides back along the tube by about the junction width** (not changed; recorded for a decision on the mapper). On short_junction, 6 of 7 bounded runs (ideal, arm and longarm robots, 40 and 60 poses) move the branch path 0.2 to 0.4 m back at the stop after it is created, carrying its nodes from a 0.04 m error to 0.4 to 0.6 m; a later merge into the parent keeps the wrong poses. The branch position is the maximum of `normLandmark` over a grid of 5 arc distances 0.2 m apart, recentred every stop. Its `landmarkCost` (`branches.py`, the same formula as `landmarks.computeConsistency`) sums normalized distances over every pair of landmarks within `LANDMARK_THRESH` (7.0 m, so every pair on these maps; narrowing it to 1.0 m changed nothing) and ignores the landmark kind (`pointName`). Before the junction the nodes report a `bloomPoint` at its near edge (world x 2.41 to 2.49 on short_junction, seed 2) and past it an `archPoint` at its far edge (x 2.75 to 2.81), so the cost is lowest with the branch moved back until the two features coincide. `odom_guard` keeps the robot pose but not the branch position. Options: pair only landmarks of the same kind; for odometry stops, keep the branch at its grid position. Re-measured after the base frame for nodes (December 2026): in the 60-pose short_junction runs the branch path stays within 0.13 m of the junction centre (ideal, longarm; guard 0.05 and 0.02) and no stop moves it back by the junction width; the slide came with the GPAC node frames. The 6-link arm has a different failure: at its sixth stop (after the robot turns back from the far wall) the branch path is refit to run along the main tube (its far end 0.27 m from the tube axis instead of 0.94 m), and with the 0.02 guard it is merged into the parent at the eighth stop, so the final map has one path. Not diagnosed.
- **Pose error of 60-pose bounded runs against ground truth** (node 0 aligned, newest node at the last stop): short_dead_end 0.004 to 0.056 m (ideal, arm, longarm), curve_junction 0.19 to 0.36 m (gradual drift, no stop moves mapped nodes by more than 0.15 m), short_junction 0.01 to 0.42 m (the branch slide above). These were measured with GPAC node frames. With the base frame (December 2026, seed 0, mean / max, m), guard 0.05: short_dead_end 0.01–0.08 / 0.02–0.10, curve_junction 0.06–0.09 / 0.28–0.29, short_junction ideal 0.04 / 0.12, longarm 0.08 / 0.20, arm 0.44 / 1.21 (drift of about 0.05 m per stop after the robot turns back, with the branch refit above). With the guard at 0.02: short_dead_end 0.00–0.02 / 0.01–0.03, curve_junction 0.01–0.04 / 0.03–0.08, short_junction 0.02 / 0.04–0.05 (ideal, arm) and 0.11 / 0.24 (longarm).

## Algorithm fallbacks (PR 3)

A pool job that finds no answer no longer fails its batch (`pool.map_jobs(..., failed_kind=)`,
`pool.JobFailed`): a failed displacement leaves its particle at its guessed pose with weight 0,
failed localization fits and branch candidates are dropped, and a particle left without a
localization result keeps its displaced pose with weight 0. Before, `localizePoseParticles`
copied particles by their position in the sorted results, not their ID, which was right only
while every particle had a result. A pose step that has no answer at all keeps the stop's poses
from before it (`bayes_mapper.pose_step`, `stop_pose_kept`). Branching and path merging change
the paths in place, so they have no fallback. ICP (`gen_icp`) still never reports
non-convergence.
