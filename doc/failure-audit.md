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
   too, kept only when it moves the pose less than `ODOM_LOCALIZE_LIMIT` (0.05 m) and turns it
   less than `ODOM_HEADING_LIMIT` (0.05 rad) (`odom_guard`; localization in `pose_particles`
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
2. **Merging a path emptied its sibling** (`paths.mergePath`): the soak's `TypeError: list
   indices must be integers or slices, not str` at node 48 (short_junction, seed 1). Two
   branches added at one stop share their nodes; merging one moves the nodes out of every path
   (`moveNode`), and the other, now empty, crashed the next `generatePaths`. Paths a merge
   empties are now deleted into their parent. Test:
   `test_merging_a_path_deletes_the_sibling_it_empties`.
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

- The 6 legacy-match tests that failed on Windows (`test_pose_matches_legacy`, the hull, posture
  and skeleton legacy tests, `test_batched_local_offsets_match_the_per_point_conversion`) were
  last-bit differences in numpy's transcendental functions: the fixtures were recorded on macOS.
  They now compare with `rtol=1e-9` (`close` in `tests/conftest.py`), `atol=1e-9` for the
  angle derivatives behind the spatial features, which magnify rounding.
- Running three or more arm runs at once on a 24 GB Windows machine ends them with
  `BrokenProcessPool` (`os_error`, exit code 3): each run has its own process pool. Run soaks and
  evaluations one at a time.

## Left for PR 3

Pool jobs that raise `NoSolutionError` / `DegenerateInputError` still fail their whole batch, and
the stop has no fallback (keep the guessed pose; skip a branch or merge). ICP (`gen_icp`) still
never reports non-convergence.
