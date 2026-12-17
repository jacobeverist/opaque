# Alternative arm contact methods: results

This report records the stages of the contact-methods plan: alternative detection and localization methods for arm–wall contact, compared offline, then one mapper consumer (wall versus frontier labels on hull boundaries). The methods and their sources:

| Name | Source |
|---|---|
| M0 Tip-ahead stall cue (legacy) | this repository: `JointContactDetector` and `obstacle_quad`; evaluated in [REPORT.md](REPORT.md) |
| B_free Self-occupancy only | Everist 2015 dissertation, §2.2, pp. 16–28 (boundaries are walls or frontiers, p. 24) |
| B_reach Reach-limited free space | this project's rule, from the same dissertation section |
| M1 Residual-index link isolation | Haddadin, De Luca & Albu-Schäffer, "Robot Collisions: A Survey on Detection, Isolation, and Identification", IEEE T-RO 33(6), 2017, §IV-B, eqs. 57–58 (R1) |
| M2 Torque-consistent contact-point search | Popov, Klimchik & Pashkevich, "Real-Time Estimation of Multiple Potential Contact Locations and Forces", IEEE RA-L 6(4), 2021, eqs. 1 and 4 (R8); friction-cone QP from Pang, Umenberger & Tedrake, ICRA 2021, eqs. 1–2 (R7) |
| M3 Velocity-constraint localization | Wang, Bhatia, Mason & Johnson, "Contact Localization using Velocity Constraints", IROS 2020, §IV, eqs. 5–9 (R9) |
| M4 Free-space consistency filter | Everist 2015, §2.2 |
| D1 Residual-threshold contact detection | Haddadin et al. 2017, §III (R1) |

R-numbers refer to [CONTACT_LOCALIZATION_LITERATURE.md](CONTACT_LOCALIZATION_LITERATURE.md). [CONTACT_METHOD_CATALOG.md](CONTACT_METHOD_CATALOG.md) lists every method of the study, including the later ones, with its source and how it works. The cited methods assume a measured joint-torque residual. Here the residual is the servo-law torque `clip(kp·(command − angle), ±τmax) − damping·velocity`, from encoders and commands, or the simulated `arm_efforts()`. That substitution is this project's adaptation. It holds for P-only position servos with known gains in a simulator without gravity, and it does not hold for an integral term or for raw motor current.

Model note (December 2026): every recording and route in this study was made before the arm robots collided with themselves. The links then passed through each other and through the base, and the 6-link sweep folded into a coil that intersects itself in 56 of its 84 front targets. The robot now collides with itself and the 6-link sweep folds into an accordion (`behaviors._reach`). The recordings and routes were re-run on the new model: "Re-run with self-collision and the `src` pipeline" in CONTACT_METHODS.md gives the changes; the tables in the earlier sections are from the old model. The long-link geometry recordings are unchanged (bit-identical sensors), so its results stand.

## Stage 0: facts about the recorded data

Revision: `contact-methods` branch from `main` at `98044f838`. Script: `tools/analysis/contact_methods/stage0_facts.py`, reading the study's committed workbook and contact geometry and the local `sweep_traces.npz`. The study's 31 targeted tests pass on this revision (Python 3.13, macOS).

- Contacts per declared event, at the declaration endpoint, on the swept arm: 283 of 290 events touch one link at one location; 7 touch two links at two locations more than 2 cm apart. The multi-contact rate is 2.4%, below the plan's 30% gate, so M2 starts with the single-contact search and adds the two-contact search only if held-out events need it.
- The held arm and the base never touched a wall at any recorded endpoint, in any sweep. The contact recordings of the study give no case for the risk of held-arm contacts; new recordings keep the check.
- Base drift from the frozen node anchor is 0.9 to 1.2 cm in every sweep, including the no-wall control (0.9 cm), so most of it comes from the arm's own motion, not from wall contact.
- `|command − actual|` equals the stored `error` exactly in all 47,932 frames, so the signed command error, and with it the sign of the servo-law torque, is available from the existing traces.

Limits: one seed, ideal actuators, frictionless walls, the study's four wall poses and one no-wall pose.

## Stage 1: recordings

Script: `tools/analysis/contact_methods/record.py` with the case list `tools/analysis/contact_methods/cases.json`. Each case sweeps the front arm, then the back arm, without a reset, as in the study. The script writes `sensors.npz` (what a method may read: commands, measured angles, `arm_efforts()` read before `mj_forward`, odometry, target ends, estimated root pose at each sweep's start), `truth.npz` (base and link poses, per-link wall contact, native contact points) and `manifest.json` (run id to case and split, servo parameters, revision, versions). Run and case names are only in the manifest. `Sweep` and `ArmBody` read the simulator through the study's `SensorOnly` adapter.

Recording `runs/methods-ideal-01/` (gitignored; regenerate with `record.py --out <dir>`): ideal actuator, seed 0, 17 cases, 34 sweeps, 168,358 frames.

| Split | Cases | Maps | Notes |
|---|---|---|---|
| dev | 4 wall poses, 2 no-wall poses | `short_dead_end`, `short_junction`; no walls | the study's four poses; no-wall poses calibrate thresholds |
| test | 10 wall poses, 1 no-wall pose | the short maps (new poses, one reversed), `curve_junction` (5 poses along the curved tube) | held out: thresholds are frozen before these are scored |

- The recorder reproduces the study's `straight_mid` front sweep: 4,997 frames, identical commands, measured angles within 3.5e-14 rad (the study ran on Linux, this on macOS).
- A start pose must be collision-free with both arms straight, 1.02 m either side of the base centre, which excludes poses near the short maps' end walls and in the curved tube's bends. The straight-tube poses (`dev_straight_mid`, `dev_straight_near_end`, `test_dead_end`) give identical target ends: the 0.4 m tube is uniform there, so they are one geometry, not three trials.
- Seeds change only the odometry noise in the ideal preset, so the trials differ by pose and map.

Checks: `tools/analysis/contact_methods/test_contact_methods.py` (sensor rows carry no truth keys, target ends cover both sweeps, efforts are within the torque limit and saturate against walls, a start inside a wall is refused).

## Stage 2: offline comparison

Scripts: `tools/analysis/contact_methods/methods.py` (the methods), `evaluate.py` (scoring), parameters `params.json`. Inference reads `sensors.npz` and the manifest's servo and geometry parameters; `truth.npz` is loaded after inference, to score. The parameters were set on the dev split and committed (`params.json`, commit "Contact methods stage 2") before the held-out split was scored once:

| Parameter | Value | How it was set |
|---|---|---|
| `m1_torque` | 0.05 N m | dev wall runs |
| `m2_keep`, `m2_floor`, `m2_force` | 0.02 N m, 0.1 N m, 0.5 N | dev wall runs |
| `d1_torque` | 0.4 N m | above the largest static torque at any target end of the dev no-wall runs, 0.343 N m |
| `d1_speed` | 0.12 rad/s | the current detector's stall speed, 0.002 rad per frame at 60 Hz |

Implementation notes:
- Torque: `tau_ext = -(clip(kp·(command − angle), ±2 N m) − 0.5·velocity)` per swept-arm joint, velocity from encoder differences. At dev CONTACT ends the fit residual at the true contact point has median 0.015 N m and 90th percentile 0.028 N m, against a median torque norm of 2.6 N m, which confirms the sign and frame conventions.
- M2 samples link sides and distal end caps every 1 cm. A first version with only face normals misfit 126 of 290 dev events, mostly link 5 of the coiled arm, because the wall touches a link corner and pushes along the wall's normal, which lies anywhere between the two face normals. Each corner is now sampled with normals every 10° across that right angle.
- Points whose force line passes within 1 mm of every loaded joint are dropped from the fit (their force estimate is unbounded).
- D1 declares a contact at a target end when the swept arm moved slower than `d1_speed` and some joint's torque stayed above `d1_torque` in each of the last 5 frames. It is a quasi-static stand-in for the momentum observer of Haddadin et al. 2017, which needs a dynamics model.
- Localization is scored at the last frame of every end that M0 or D1 declares and that touches a wall. Truth points are the native contact points of the latest window frame with a swept-arm contact, in the root frame of the true base pose, so the scores are body-relative.

### Results, held-out split (thresholds frozen)

Detection over target ends (label: a swept-arm link touches a wall in one of the target's last 5 frames):

| Detector | Touching ends detected | Recall | False alarms in non-touching ends |
|---|---:|---:|---:|
| M0 legacy stall detector | 701 / 1008 | 0.695 | 0 / 840 |
| D1 residual threshold at rest | 961 / 1008 | 0.953 | 0 / 840 |

D1 detects every end M0 detects plus 260 of the 268 touching TIMEOUT ends; neither detects the 39 touching SETTLED ends, whose torques are within the settle band (under 0.4 N m).

Localization over the 961 detected touching ends ("distal": the contact involves link 5; "intermediate": links 0–4 only). Coverage: a candidate within 2 cm of a native contact point. Extent: the widest distance between two candidates.

| Method | Class | Events | Resolved | Covered (of resolved) | Exact link | Link set contains truth |
|---|---|---:|---:|---:|---:|---:|
| M0 tip-ahead quad | intermediate | 368 | 368 | 0.014 | 0.000 | 0.000 |
| M0 tip-ahead quad | distal | 593 | 593 | 0.668 | 1.000 | 1.000 |
| M0 + M4 free-space filter | intermediate | 368 | 247 | 0.016 | 0.000 | 0.000 |
| M0 + M4 free-space filter | distal | 593 | 491 | 0.807 | 1.000 | 1.000 |
| M1 residual-index link | intermediate | 368 | 368 | | 0.954 | 0.954 |
| M1 residual-index link | distal | 593 | 593 | | 0.815 | 0.815 |
| M2 torque-consistent point search | intermediate | 368 | 329 | 0.976 | 0.649 | 0.880 |
| M2 torque-consistent point search | distal | 593 | 589 | 0.993 | 0.899 | 0.993 |
| M2 + M4 | intermediate | 368 | 324 | 0.975 | 0.660 | 0.875 |
| M2 + M4 | distal | 593 | 589 | 0.993 | 0.948 | 0.993 |

- M2 candidate sets are small: median extent under 1 mm (several samples at one corner, with different normals), 90th percentile 2 cm, maximum 10 cm; median 4 samples.
- By geometry, M2 coverage is 1.000 on the short maps' new poses and 0.987 (distal) and 0.950 (intermediate) in the curved tube, which no dev pose resembles.
- M2 leaves 43 events unresolved (4 distal, 39 intermediate). 23 of them touch two links at once (19 links 1 and 4, 4 links 2 and 5), which a single-contact fit cannot explain; the method abstains on them instead of placing a point.
- "Exact link" for M2 counts a single-link candidate set; sets at a joint include the two links that meet there, which is why its exact-link rate is below its coverage.
- M1 names the contacting link for 95.4% of intermediate events and 81.5% of distal ones, and its bound (contacting link at or beyond the predicted one) holds for 99.2% of all events.
- The effort track (M2e, `arm_efforts()`) gives the same coverage as the servo-law track to three decimals. In this simulator the actuator force is the same servo law, so this is not evidence about current sensing on hardware.
- Placing M2's candidates in the world with the sweep-start root estimate (the frozen node anchor, as the mapper does) adds the base drift: median world gap 1.0 cm, 90th percentile 1.3 cm, maximum 9 cm.

The dev split gives the same picture (M2 coverage 1.000 in both classes; D1 recall 0.953 with 0 false alarms; M0 0.000 intermediate, 0.674 distal).

Gate (plan, held-out): M2 coverage at least 0.90 on resolved events (0.976 and 0.993), median extent at most 5 cm (under 1 mm), intermediate coverage within 10 points of distal (1.7 points): passed. D1 at least 10 points more recall than M0 at 1% false alarms or less (25.8 points, 0 false alarms): passed. M3 (velocity constraints) is therefore not built.

Limits: ideal actuators (P servo with known gains, no friction loss, exact encoders), frictionless walls, no gravity, one seed, and target ends rather than physical contact episodes. The servo-law torque does not transfer to a servo with an integral term or to raw motor current. Stage 3 tests the xm430 preset and wall friction.

## Stage 3: robustness

Two recordings with the Stage 1 cases, each changing one setting (`tools/analysis/contact_methods/xm430.toml`: `[arm.actuator] preset = "xm430"`; `friction.toml`: `[arm] wall_friction = 0.5`). The parameters of `params.json` are unchanged, except D1's threshold, which each recording sets by the same rule from its own dev no-wall runs (`evaluate.py --calibrate-d1`: the smallest multiple of 0.1 N m above their largest static torque). The friction recording also scores M2f, M2 with a friction cone of μ = 1 (Pang et al. 2021, eqs. 1–2; `fit_contact(mu=1.0)`), which allows a tangential force up to the normal force.

The xm430 preset sets kp 40, a 4.1 N m limit, joint damping 0.85, armature 0.0125, joint friction 0.05 N m, 4096-count encoders (0.0015 rad, 0.06 N m of servo torque per count) and effort noise 0.02 N m; the datasheet does not give kp, armature, friction or noise, so these are unfitted guesses (`config.py`).

Held-out results:

| Recording | D1 threshold | M0 recall | D1 recall | M0 false alarms | D1 false alarms |
|---|---:|---:|---:|---:|---:|
| ideal (Stage 2) | 0.4 N m | 0.695 | 0.953 | 0 / 840 | 0 / 840 |
| xm430 | 0.1 N m | 0.520 | 0.936 | 0 / 838 | 0 / 838 |
| wall friction 0.5 | 0.4 N m | 0.691 | 0.925 | 37 / 828 | 12 / 828 |

| Recording | Method | Resolved (all events) | Covered, intermediate | Covered, distal | Extent, 90th percentile |
|---|---|---:|---:|---:|---:|
| ideal | M2 | 0.955 | 0.976 | 0.993 | 0.02 m |
| xm430 | M2 | 0.696 | 0.979 | 0.995 | 0.02 m |
| xm430 | M2e (effort) | 0.724 | 0.981 | 0.984 | 0.02 m |
| wall friction 0.5 | M2 | 0.901 | 0.994 | 0.993 | 0.02 m |
| wall friction 0.5 | M2f (μ = 1) | 0.961 | 0.997 | 0.991 | 0.12 m |

- xm430: more targets end in TIMEOUT (443 touching, against 268 ideal), because the motor damping slows the arm, so the legacy detector's recall falls to 0.520 while D1 keeps 0.936. M2 still covers the contact in 98–99% of the events it resolves but resolves 70% of them: joint friction and encoder quantization add torque errors of the order of the 0.1 N m residual floor frozen on the ideal recording. A residual floor scaled to the servo's torque resolution is the evident next change; it was not made, because it would be tuned on held-out results.
- xm430 effort track: `arm_efforts()` carries the noise but not the encoder quantization, and resolves slightly more events (0.724 against 0.696). This is still the simulator's servo law, not measured motor current.
- Wall friction: every false alarm of both detectors (37 M0, 12 D1) is at a target end where the held arm touches a wall; the label counts only the swept arm's links. With friction the held arm presses on the tube wall while the swept arm pushes; in the frictionless recordings this never occurred (Stage 0). These are contacts on the wrong arm rather than detections without contact. The legacy detector reads both arms' joints, D1 only the swept arm's.
- Wall friction: frictionless M2 resolves 90% of events with unchanged coverage; the friction-cone fit resolves 96% at the cost of wider sets (90th percentile 12 cm, because a cone admits more points).

Gate (plan): report each degradation, no retuning on held-out data. Done; the degradations are the xm430 resolution rate of M2 and the held-arm contacts under friction.

## Stage 4: event records and the wall/frontier consumer

Source change (commit "Arm sweep: record each target end in the observation"): `Sweep` takes an optional `on_end` callback; the arm's `observe` records time, outcome, angles, targets and efforts of every target end in `Observation.events`, and `LocalNode.events` keeps them. Nothing in mapping or estimation reads them; the arm and snake fixtures re-recorded after the change are identical to the committed ones, and `tools/check.sh` passes.

Script: `tools/analysis/contact_methods/route.py`. It runs `darkmapper run` (arm, ideal actuators, 8 poses, 10 nodes) in-process per route and labels each node's hull vertices (`LocalNode.a_vert`) as wall or frontier:

| Rule | Wall when | Source |
|---|---|---|
| B_free | never | self-occupancy only (Everist 2015, §2.2) |
| B_reach | the vertex is nearer the swept arm's mount than 0.8 m (reach 0.9 m minus 0.1 m) | this project's rule |
| M0 | within 5 cm of a CONTACT end's tip-ahead quad | legacy cue |
| M2 | within 5 cm of an M2 candidate after M4, from the node's event records | Popov et al. 2021, eq. 4 |
| B_reach\|M2 | either rule | chosen on the dev routes |

The event records hold only the end state, so M2 here takes the velocity as zero and uses D1 in a one-frame form: a CONTACT or TIMEOUT end whose largest static servo torque exceeds 0.4 N m. Truth: a vertex placed in the world through the node's true root pose is a wall within 5 cm of a map wall and open beyond 15 cm (between: not scored). A path end (`mapState.pathTerms` at the end of the run, placed in the world by the least-squares alignment of mapped to true node poses) is closed when a 0.4 m ray from it, pointing away from the nearest node, meets a wall; a rule calls it closed when one of its wall vertices lies within 0.4 m ahead and 0.15 m to the side.

Routes: dev, `short_dead_end` (starts (1.0, 0, 0) and (0.8, 0.02, 0.05)) and `short_junction` ((1.65, 0, 0) and (1.4, −0.02, −0.04)), seeds 0 and 1; held-out, `curve_junction` from (1.65, 0, 0), seeds 0 and 1. The seed changes only the odometry noise, so the two held-out routes are nearly the same route. Mapped node positions after alignment are within 0.5 cm of the true ones on the held-out routes and on two of the dev routes; the other two dev routes (short_dead_end seed 1, short_junction seed 0) have node errors of 0.28 m and 0.16 m (an earlier version of this report gave 0.7 cm for every route). Those errors came from the mapper's GPAC node frames and are removed by the base frame for nodes (see "Stage 4 routes with the base frame for nodes" below).

Hull vertices:

| Split | Rule | Scored vertices | Wall precision | Wall recall | F1 |
|---|---|---:|---:|---:|---:|
| dev | B_reach | 4548 | 0.731 | 0.809 | 0.768 |
| dev | M0 | 4548 | 0.979 | 0.465 | 0.630 |
| dev | M2 | 4548 | 1.000 | 0.482 | 0.651 |
| dev | B_reach\|M2 | 4548 | 0.756 | 0.922 | 0.831 |
| held-out | B_reach | 2289 | 0.709 | 0.823 | 0.762 |
| held-out | M0 | 2289 | 1.000 | 0.503 | 0.670 |
| held-out | M2 | 2289 | 1.000 | 0.541 | 0.702 |
| held-out | B_reach\|M2 | 2289 | 0.737 | 0.944 | 0.828 |

Path ends (all ends unvisited at the end of the runs):

| Split | Rule | Ends | Truly closed | Called closed | Correct | False closed |
|---|---|---:|---:|---:|---:|---:|
| dev | B_free | 10 | 4 | 0 | 6 | 0 |
| dev | B_reach | 10 | 4 | 2 | 8 | 0 |
| dev | M0, M2, B_reach\|M2 | 10 | 4 | 4 | 8 | 1 |
| held-out | B_free | 4 | 1 | 0 | 3 | 0 |
| held-out | B_reach, M2, B_reach\|M2 | 4 | 1 | 1 | 2 | 1 |
| held-out | M0 | 4 | 1 | 2 | 3 | 1 |

- Every vertex M2 or M0 calls a wall is within 5 cm of a true wall on the held-out routes (precision 1.000), but each contact marks only a few vertices, so on its own a contact rule finds about half of the wall boundary. Reach explains the rest of the boundary with more errors; the union keeps B_reach's precision and raises recall from 0.823 to 0.944.
- Path ends are too few to rank the rules: 14 ends in all, 4 held-out. The held-out false closed end (route seed 1) is called closed by every rule except B_free; the ray truth is weak in a curved tube, where a 0.4 m ray from an open end can meet the outer wall of the bend. Counterfactual drives toward ends a rule called closed were not run.

Gate (plan): the best method beats B_reach on held-out vertex F1 (B_reach|M2 0.828 against 0.762: passed) and on end classification with zero or reported false closed ends (2 of 4 correct for both, one false closed end each: not passed; the end sample does not separate them).

### Stage 4 routes with the base frame for nodes

The dev and held-out routes were run again (`runs/route-02`, `runs/route-test-02`) after the arm robots' nodes took the base as their frame. The route rules are unchanged. The largest node error per route is 0.004–0.031 m on dev (before: 0.004–0.276 m) and 0.007–0.023 m held-out (before: 0.004–0.005 m).

- Hull vertices: held-out identical to the table above (the vertex labels use true poses, and the held-out hulls are the same). Dev, 4574 scored: B_reach F1 0.764, M0 0.622, M2 0.655, B_reach\|M2 0.828 (before 0.768, 0.630, 0.651, 0.831).
- Path ends: the maps differ, so the ends and their truth differ. Dev (10 ends, 3 truly closed): B_free 7 correct and 0 false closed, B_reach 8 and 1, M0 7 and 2, M2 8 and 1, B_reach\|M2 8 and 1. Held-out (4 ends, 2 truly closed): B_free and B_reach 2 correct and 0 false closed, M2 and B_reach\|M2 1 and 1, M0 0 and 2.
- The vertex gate result holds. The end gate is not passed either way, and with 4 held-out ends a change of one end changes the ranking; the end sample still does not separate the rules.

## Geometry scenarios

Nine maps (`tools/analysis/contact_methods/scenarios.py maps`, written to `tools/analysis/contact_methods/maps/`; figure `contact_geometries.png`), three base starts each, all with the straight arms clear of the walls at the start (`cases_geometry.json`). Each map targets one property of the methods:

| Scenario | Geometry | Property tested |
|---|---|---|
| narrow_tube | 0.30 m tube, dead end | coiled arm touching both walls (multi-contact) |
| wide_tube | 0.80 m tube, dead end | contacts at the tip, many targets settle free |
| room | 2.4 m square off a 0.4 m tube | walls mostly beyond reach, few contacts |
| l_bend | 90° corner, 0.4 m legs | inner corner vertex pressing on link sides |
| oblique_end | dead end at 45° | contact normals oblique to the arm |
| sawtooth | one wall of 0.10 m teeth, 0.20 m pitch | many vertex contacts |
| post | 0.1 m spur to the centre line of a 0.8 m tube | convex obstacle inside reach |
| funnel | taper from 0.8 m to 0.3 m | varying width |
| y_junction | 0.4 m branch at 45°, acute corner | junction mouth, acute corner |

Recorded with the ideal actuators, the xm430 preset and wall friction 0.5 (`geometry-<variant>-01`, 58 sweeps and about 300,000 frames each). Every case is scored, as a split of its own (`evaluate.py --split <scenario>`), with the parameters frozen in Stage 2; D1's threshold for xm430 and friction is set by the Stage 3 rule from two no-wall cases of the same recording (0.1 N m for xm430, 0.4 N m for friction). Nothing was tuned on these recordings. Table: `scenarios.py summary RUN_DIR...`.

Ideal actuators ("covered": candidate within 2 cm of a native contact point, of resolved events; "multi": share of declared touching events with two or more contacting links):

| Scenario | Touching ends | M0 recall | D1 recall | Intermediate share | Multi | M0 covered | M2 resolved | M2 covered |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| narrow_tube | 369 | 0.631 | 0.916 | 0.396 | 0.018 | 0.435 | 0.964 | 1.000 |
| wide_tube | 198 | 0.591 | 0.934 | 0.492 | 0.022 | 0.519 | 0.978 | 1.000 |
| room | 31 | 0.516 | 0.871 | 0.222 | 0.074 | 0.556 | 0.926 | 1.000 |
| l_bend | 307 | 0.710 | 0.935 | 0.404 | 0.000 | 0.394 | 1.000 | 1.000 |
| oblique_end | 307 | 0.710 | 0.961 | 0.369 | 0.027 | 0.431 | 0.959 | 1.000 |
| sawtooth | 298 | 0.581 | 0.839 | 0.472 | 0.076 | 0.416 | 0.944 | 1.000 |
| post | 218 | 0.606 | 0.876 | 0.382 | 0.063 | 0.429 | 0.942 | 0.994 |
| funnel | 264 | 0.625 | 0.932 | 0.480 | 0.041 | 0.500 | 0.984 | 0.983 |
| y_junction | 290 | 0.717 | 0.959 | 0.410 | 0.018 | 0.406 | 0.971 | 1.000 |

M2 resolution (share of declared touching events with a candidate set) by plant; coverage of resolved events is 0.97 or more in every cell:

| Scenario | ideal M2 | xm430 M2 | xm430 M2e | friction M2 | friction M2f (μ = 1) |
|---|---:|---:|---:|---:|---:|
| narrow_tube | 0.964 | 0.600 | 0.597 | 0.752 | 0.852 |
| wide_tube | 0.978 | 0.826 | 0.898 | 0.895 | 0.994 |
| room | 0.926 | 0.818 | 0.909 | 0.783 | 1.000 |
| l_bend | 1.000 | 0.657 | 0.721 | 0.920 | 0.993 |
| oblique_end | 0.959 | 0.718 | 0.742 | 0.915 | 0.961 |
| sawtooth | 0.944 | 0.643 | 0.661 | 0.794 | 0.885 |
| post | 0.942 | 0.692 | 0.744 | 0.899 | 0.995 |
| funnel | 0.984 | 0.759 | 0.797 | 0.895 | 0.979 |
| y_junction | 0.971 | 0.693 | 0.733 | 0.924 | 0.978 |

D1 and M0 recall by plant:

| Scenario | ideal M0 / D1 | xm430 M0 / D1 | friction M0 / D1 |
|---|---|---|---|
| narrow_tube | 0.631 / 0.916 | 0.551 / 0.905 | 0.496 / 0.805 |
| wide_tube | 0.591 / 0.934 | 0.323 / 0.870 | 0.571 / 0.923 |
| room | 0.516 / 0.871 | 0.129 / 0.710 | 0.484 / 0.742 |
| l_bend | 0.710 / 0.935 | 0.541 / 0.934 | 0.699 / 0.908 |
| oblique_end | 0.710 / 0.961 | 0.552 / 0.945 | 0.682 / 0.922 |
| sawtooth | 0.581 / 0.839 | 0.493 / 0.950 | 0.570 / 0.797 |
| post | 0.606 / 0.876 | 0.433 / 0.899 | 0.561 / 0.843 |
| funnel | 0.625 / 0.932 | 0.433 / 0.923 | 0.583 / 0.898 |
| y_junction | 0.717 / 0.959 | 0.528 / 0.931 | 0.563 / 0.896 |

Findings:
- Localization: in all 27 scenario and plant combinations, M2's candidates cover the true contact in 97% or more of the events it resolves. What varies with geometry and plant is how often it resolves.
- Ideal plant: M2 abstains on 0 to 7.4% of events. Most abstentions are events with two contacting links (in sawtooth 13 of 14, in post 8 of 11), which the single-contact fit cannot explain. Sawtooth and post have the highest multi-contact shares (7.6% and 6.3%), still well below the 30% at which the plan would build a two-contact fit.
- xm430: M2 abstains on 17 to 40% of events, and most abstentions are single-link CONTACT ends (narrow_tube 65 of 134, l_bend 66 of 97). This is the residual floor set on the ideal plant, as in Stage 3, rather than geometry; narrow_tube also has the most multi-link events here (34).
- Friction: frictionless M2 abstains on 8 to 25%, mostly single-link CONTACT ends; the friction-cone fit M2f resolves 85 to 100% with coverage 0.97 or more. narrow_tube and sawtooth stay lowest (0.852, 0.885), where multi-link events are 13% of events.
- The legacy tip-ahead quad covers the contact in 36 to 56% of declared events in every geometry; about 40% of declared events touch only links 0 to 4 in every geometry except the room (22%).
- D1: recall 0.84 to 0.96 on the ideal plant, against 0.52 to 0.72 for the legacy detector. Its misses are touching SETTLED ends (light contacts below the 0.4 N m threshold) except in sawtooth, where 40 of 48 are TIMEOUT ends: the arm does not come to rest against the teeth, so the rest condition fails. With friction, TIMEOUT misses rise in narrow_tube (55) and sawtooth (57) for the same reason. The room has few contacts (31), so its rates are coarse.
- False alarms: none for either detector on the ideal plant; D1 has 5 in funnel and 5 in wide_tube with xm430 (threshold 0.1 N m), the first D1 false alarms in a frictionless recording, and M0 one in y_junction with friction.

### Figures

`tools/analysis/contact_methods/render.py` draws, in the world frame, the walls, the swept arm (true link poses every 60 frames, grey) and the true contact points (black). Method outputs are body-relative and are drawn through the true root pose at each event, so the figures show localization error without base drift.

- `figures/geometry/ideal/<scenario>.png`, one per scenario on the ideal plant, three panels:
  - detection: each touching target end's true contact, coloured by the detectors that declared it (M0 and D1, D1 only, M0 only, missed);
  - M0: the tip-ahead quad of each declared contact, green when it covers the true contact within 2 cm, red when not;
  - M2: the candidates (blue), a line from each true contact to the nearest candidate, and a cross for each contact M2 left unresolved.
- `figures/geometry/overview_geometry-<plant>-01.png`, all nine scenarios in one figure, with the M2 panel for ideal and xm430 and the M2f panel (friction cone) for friction.

What the figures show:
- M0's red quads sit in the middle of the tube, 0.15 m beyond a tip that has coiled back from the wall. Its green quads are contacts at the arm's full reach.
- D1's misses (red, detection panel) are spread along the walls in most maps. In sawtooth they cluster in the valleys between teeth, where targets end in TIMEOUT.
- M2's unresolved contacts in xm430 (crosses) are spread over every wall, not tied to one feature, which agrees with the residual floor as the cause. In the ideal sawtooth they sit in the valleys, where two links touch.
- A few M2 candidate sets in sawtooth also contain points inside the tube, away from every wall: the set holds a second explanation of the torque besides the true contact. M4 removes those that lie in swept space.

Not covered: route runs on these maps, other plants (randomized parameters, latency), and the long-link robot.

## xm430 residual floor

Stage 3 and the geometry scenarios showed M2 leaving 17 to 40% of xm430 events unresolved, most of them single-link contacts. The cause was the residual floor of 0.1 N m frozen on the ideal plant, which sat close to xm430's own torque errors. The floor is now set from the servo's parameters (`methods.torque_error`, `evaluate.m2_limits`):

- per-joint error bound e = kp · π / encoder_counts (half a count, servo-law track) or the effort noise (effort track), plus the joint's dry friction `frictionloss`;
- e is 0 for the ideal servo, 0.081 N m for xm430 (servo law) and 0.07 N m (effort);
- M2 floor = 0.1 N m + m2_floor_noise · √6 · e; band = 0.02 N m + m2_keep_noise · √6 · e.

On the xm430 dev split of `methods-xm430-01`:

| Variant | M2 resolved | Covered | Extent, median | Extent, 90th percentile |
|---|---:|---:|---:|---:|
| frozen floor (before) | 0.658 | 0.991 | 0.000 m | 0.020 m |
| floor scaled (m2_floor_noise 1) | 0.986 | 0.994 | 0.000 m | 0.012 m |
| floor and band scaled (both 1) | 0.986 | 1.000 | 0.040 m | 0.095 m |

The floor-only variant is frozen in `params.json` (`m2_floor_noise` 1.0, `m2_keep_noise` 0.0), because scaling the band widens the sets without resolving more events. The ideal and friction plants have no quantization or joint friction, so their results are unchanged; their re-evaluated `events.csv` files are byte-identical.

Held-out split of `methods-xm430-01` (Stage 3 cases): M2 resolves 344 of 348 intermediate events (covered 0.977) and 593 of 597 distal ones (covered 0.985), against 0.696 of all events before. M2e resolves 344 and 592.

Geometry scenarios, xm430 (the plant's other columns in the earlier tables do not change):

| Scenario | M2 resolved before | M2e before | M2 resolved | M2e resolved | M2 covered | M2 extent, 90th percentile | M2+M4 resolved |
|---|---:|---:|---:|---:|---:|---:|---:|
| narrow_tube | 0.600 | 0.597 | 0.952 | 0.946 | 0.962 | 0.012 m | 0.830 |
| wide_tube | 0.826 | 0.898 | 1.000 | 1.000 | 1.000 | 0.020 m | 0.916 |
| room | 0.818 | 0.909 | 1.000 | 1.000 | 1.000 | 0.010 m | 0.773 |
| l_bend | 0.657 | 0.721 | 0.996 | 0.989 | 0.982 | 0.020 m | 0.820 |
| oblique_end | 0.718 | 0.742 | 1.000 | 1.000 | 0.993 | 0.020 m | 0.897 |
| sawtooth | 0.643 | 0.661 | 0.887 | 0.876 | 0.980 | 0.020 m | 0.643 |
| post | 0.692 | 0.744 | 0.959 | 0.949 | 0.989 | 0.012 m | 0.805 |
| funnel | 0.759 | 0.797 | 0.992 | 0.992 | 0.979 | 0.030 m | 0.805 |
| y_junction | 0.693 | 0.733 | 0.996 | 0.996 | 1.000 | 0.020 m | 0.870 |

- xm430 now resolves at or above the ideal plant's rate in every scenario except narrow_tube (0.952 against 0.964) and sawtooth (0.887 against 0.944). Those two have the most two-link events on xm430 (10% and 15%), which a single-contact fit cannot explain.
- The M4 free-space filter now removes the only candidates of 8 to 36% of xm430 events. In l_bend, 50 events lose all their candidates, all of them correct (gap 0); 38 of the 50 are TIMEOUT ends. The base drifts more during an xm430 sweep (90th percentile of the largest displacement within a sweep 3.8 cm, against 1.8 cm on the ideal plant, maximum 7.5 cm), and M4 places all of a sweep's footprints at the sweep's start pose, so earlier footprints come to cover the current contact. M4 needs the base motion within a sweep (odometry) before it can be used on this plant.
- `figures/geometry/overview_geometry-xm430-01.png` is re-rendered with the new floor.

## M4 with odometry, and the momentum observer (D2)

Two changes, frozen on the Stage 1 dev splits of all three plants (commit "exact M4 with odometry, D2 momentum observer, frozen on dev") and then scored once on the held-out split and the 27 geometry evaluations.

### M4 on exact footprints placed by odometry

The Stage 2 filter rasterized every footprint of a sweep at the sweep's start pose and rejected a point whose 5 cm pixel and its 8 neighbours were all free. It failed in two ways. With xm430 the base drifts more during a sweep (above), so earlier footprints cover the current contact. On the ideal plant the decision depended on which side of a pixel edge a wall contact fell: the tube walls at y = ±0.2 lie on pixel edges, and a sub-millimetre shift of the start pose emptied 8 correct dev sets.

The filter now keeps every sampled footprint rectangle (base and both arms), placed at its frame's odometry root pose relative to the sweep start, and rejects a point carried into the start frame by its own frame's odometry when it lies at least `m4_margin` inside one rectangle (`evaluate.outside_swept`, `sweep_poses`). Odometry matches the true base displacement within 1 mm on all three plants. The margin must be below half a link width (1.875 cm), since no point lies farther inside a link rectangle; at 2 cm the filter rejects nothing.

| Dev split | M2 resolved | M2+M4, pixel test | M2+M4, exact, 0.5 cm | M2+M4, exact, 1 cm (frozen) |
|---|---:|---:|---:|---:|
| ideal | 0.967 | 0.967 | 0.916 | 0.967 |
| xm430 | 0.986 | 0.864 | 0.938 | 0.980 |
| friction | 0.983 | 0.909 | 0.957 | 0.983 |

Geometry scenarios, all 27 evaluations, over the sets M2 resolves:

| Plant | Resolved sets | Wrong sets (no candidate within 2 cm) | Wrong sets M4 empties | Correct sets M4 empties |
|---|---:|---:|---:|---:|
| ideal | 2095 | 20 | 14 | 26 |
| xm430 | 2094 | 32 | 23 | 30 |
| friction | 1888 | 26 | 15 | 15 |

With odometry M4 no longer empties large numbers of correct xm430 sets: the gap between M2 and M2+M4 per xm430 scenario is 0.3 to 7.4 points, against 8 to 36 with the pixel test. M4 removes about 60% of M2's wrong sets and about 1.3% of its correct ones. M2's sets are rarely wrong (1 to 1.5%), so M4 changes little for M2; it matters for the M0 quads, which lie in swept space for about 20% of dev events.

### D2: generalized-momentum observer

D1's misses are not light static contacts. At the touching SETTLED ends of the dev splits the swept arm still moves at about 3.6 rad/s, and many missed TIMEOUT ends move as well. The static estimate counts the torque that accelerates the arm as contact torque, so D1 needs the arm at rest, and no threshold on the static estimate separates these ends from free motion.

D2 is the generalized-momentum observer of Haddadin, De Luca & Albu-Schäffer 2017 (§III-C, eqs. 29–31):

r = K (p(t) − p(0) − ∫ (τ_act + τ_passive − bias + Ṁ q̇ + r) dt), p = M(q) q̇

M, the bias forces (Coriolis and centrifugal) and the passive (damping) forces are evaluated on the robot's own model without walls (`build_mjcf`), at the measured arm angles and the odometry base pose (`methods.momentum_residual`).
- Velocities are backward differences, and Ṁ q̇ is the change of M over one control period times q̇.
- τ_act is the servo law.
- K = 20 per second (a 50 ms time constant), set before any score.
- Joint dry friction is not modelled.

At rest r equals the static estimate (median difference 0.001 N m on a dev wall sweep). In free motion its 99th percentile is 0.78 N m, against 3.0 N m for the static estimate.

D2 declares a contact at a target end when some joint's |r| stays above `d2_torque` through the last 5 frames, with no rest condition. `d2_torque` follows D1's rule on the same recording's no-wall runs: 0.2 N m for ideal and friction, 0.4 N m for xm430. M2o is M2 fitted on r instead of the static estimate. Localization events now include the ends only D2 declares.

Held-out split (Stage 1 cases):

| Plant | M0 recall | D1 recall | D2 recall | D1 false alarms | D2 false alarms |
|---|---:|---:|---:|---:|---:|
| ideal | 0.695 | 0.953 | 0.973 | 0 / 840 | 16 / 840 |
| xm430 | 0.520 | 0.936 | 0.969 | 0 / 838 | 3 / 838 |
| friction | 0.691 | 0.925 | 0.980 | 12 / 828 | 4 / 828 |

Geometry scenarios, D2 recall (D1 in brackets):

| Scenario | ideal | xm430 | friction |
|---|---|---|---|
| narrow_tube | 0.940 (0.916) | 0.919 (0.905) | 0.954 (0.805) |
| wide_tube | 0.965 (0.934) | 0.979 (0.870) | 0.969 (0.923) |
| room | 0.903 (0.871) | 0.935 (0.710) | 0.903 (0.742) |
| l_bend | 0.974 (0.935) | 0.977 (0.934) | 0.975 (0.908) |
| oblique_end | 0.974 (0.961) | 0.977 (0.945) | 0.977 (0.922) |
| sawtooth | 0.973 (0.839) | 0.970 (0.950) | 0.978 (0.797) |
| post | 0.977 (0.876) | 0.972 (0.899) | 0.982 (0.843) |
| funnel | 0.951 (0.932) | 0.958 (0.923) | 0.955 (0.898) |
| y_junction | 0.986 (0.959) | 0.983 (0.931) | 0.990 (0.896) |

- D2's recall is above D1's in every scenario and plant. The largest gains are where the arm does not come to rest against the wall: sawtooth on the ideal plant (+13 points) and with friction (+18), narrow_tube with friction (+15), and the room with xm430 (+23).
- D2's false alarms (16 held-out on ideal, 13 in the ideal narrow_tube) are SETTLED ends whose swept arm touched a wall 5 to 7 frames before the end, just outside the 5-frame label window. They are contacts reported 1 to 2 frames late because of the observer's time constant, not detections without any contact. Counted strictly they are 1.9% of the ideal held-out non-touching ends, above the plan's 1% limit. A faster observer, or a label window that allows for the lag, would decide this; neither was tuned on held-out data.
- With D2 the localization events include moving contacts. M2o resolves at least as many as M2 in 22 of the 27 geometry evaluations, and covers the contact in 95 to 100% of the events it resolves. Its lowest resolution rates are with friction in narrow_tube (0.676) and sawtooth (0.738), where two-link contacts and friction combine; the friction-cone fit (M2f) addresses the friction part.
- The observer uses the simulator's own model, so model error is zero here. On hardware M, the bias forces and the damping need identification, and the servo law is assumed known.

Figures: `figures/geometry/ideal/<scenario>.png` (detection panel: D1, D2 only, M0 only, missed; right panel: M2o) and the three overviews (M2o, or M2f for friction) are re-rendered.

## Two-contact fit (M2p)

M2p fits two simultaneous compressive contacts where the single-contact observer fit (M2o) has no answer (`methods.fit_pair`). For every pair of surface samples at least 3 cm apart it solves the two forces that best explain the observer residual (a 2 × 2 least-squares solve), and keeps the pairs with both forces at least 0.5 N, a residual within 0.02 N m of the best pair and under the floor. These are the frozen M2 settings; the 3 cm gap was set before any score. Several contacts appear as several minima of the residual in Popov et al. 2021, and Pang et al. 2021 show that the solution need not be unique. A stricter score counts a two-link event as fully placed when every contacting link has a candidate within 2 cm.

Events M2p recovers (M2o unresolved), over the held-out split and the 27 geometry evaluations:

| Plant | Recovered events | Two-link among them | Covered | Both contacts placed, two-link | Candidates farther than 5 cm from any contact | Extent, median |
|---|---:|---:|---:|---:|---:|---:|
| ideal | 135 | 83 | 0.948 | 0.663 | 36% | 0.165 m |
| xm430 | 103 | 60 | 0.903 | 0.700 | 30% | 0.155 m |
| friction | 441 | 181 | 0.939 | 0.718 | 41% | 0.170 m |

- With M2p, resolution rises to 0.92–1.00 per scenario (M2o: 0.68–1.00), and coverage of all resolved events stays at 0.95–1.00.
- The recovered sets are wider than M2o's (median extent 16 cm against under 1 mm) and a third of their points are false. A pair of points explains six joint torques too easily: many pairs fit, and the kept pairs often join the true contact to a wrong second point. M2p is a lower-confidence answer: it says where one contact is in about 93% of the cases it adds, and where both are in about 70% of the two-link ones.
- The largest gains are with friction, where a tangential force looks like a second contact: in narrow_tube resolution rises from 0.676 to 0.934 and in sawtooth from 0.738 to 0.916. The friction-cone fit (M2f) resolves 0.914 overall with tighter sets.

## Uncertainty

`scenarios.py ci` gives 95% intervals by resampling cases (a case's two sweeps and all their target ends together, 2000 resamples), because target ends of one case are correlated. Full tables: `runs/bootstrap.md` (not committed); the main differences:

| Set | Cases | D1 recall | D2 recall | D2 − D1 | M0 covered | M2o covered |
|---|---:|---|---|---|---|---|
| ideal geometries | 27 | 0.919 (0.901–0.935) | 0.966 (0.957–0.974) | 0.047 (0.030–0.067) | 0.437 (0.415–0.458) | 0.993 (0.988–0.997) |
| ideal held-out | 11 | 0.953 (0.934–0.969) | 0.973 (0.958–0.987) | 0.020 (0.011–0.029) | 0.421 (0.406–0.435) | 0.981 (0.961–0.996) |
| xm430 geometries | 27 | 0.919 (0.905–0.932) | 0.964 (0.952–0.976) | 0.045 (0.033–0.059) | 0.432 (0.408–0.455) | 0.981 (0.972–0.989) |
| xm430 held-out | 11 | 0.936 (0.922–0.951) | 0.969 (0.958–0.979) | 0.034 (0.022–0.045) | 0.418 (0.403–0.432) | 0.974 (0.948–0.992) |
| friction geometries | 27 | 0.868 (0.840–0.892) | 0.971 (0.962–0.981) | 0.103 (0.077–0.135) | 0.427 (0.403–0.450) | 0.989 (0.983–0.995) |
| friction held-out | 11 | 0.925 (0.912–0.938) | 0.980 (0.970–0.989) | 0.055 (0.041–0.068) | 0.425 (0.410–0.437) | 0.979 (0.957–0.996) |

- D2's recall gain over D1 excludes zero in every set; the smallest lower bound is 0.011 (ideal held-out).
- M2o's coverage interval stays above 0.94, and M0's below 0.46, in every set.
- M2o's resolution rate varies most with friction (0.831, interval 0.769–0.887, on the geometries), because it depends on a few cases (narrow_tube, sawtooth).

## Harder plants and the long-link arm

Four more recordings of the geometry cases, scored with the frozen parameters and the D1 and D2 calibration rule on each recording's own no-wall runs:

| Recording | Config | Differs from what the methods assume |
|---|---|---|
| random0, random1 | `xm430_random.toml` (xm430 with `[arm.randomize]`), `DARKMAPPER_SEED` 0 and 1 | link mass, kp, torque limit, damping, armature, joint friction, wall friction, odometry noise and scale, and 0–2 steps of command latency, drawn once per recording; the methods read the nominal xm430 values (`record.py` writes the drawn ones under `plant`) |
| latency | `xm430_latency.toml` (xm430, `latency = 2`) | nothing: the 2-step delay is known to the methods |
| longarm | `record.py --robot longarm` (2 links of 0.45 m by 0.05 m per arm, ideal servos) | nothing; 2 joint torques per arm instead of 6 |

The two draws (nominal → drawn): random0 link mass 0.2 → 0.231 kg, kp 40 → 40.9, damping 0.85 → 1.00, armature 0.0125 → 0.0159, joint friction 0.05 → 0.028 N m, latency 0 → 2; random1 link mass 0.2 → 0.187 kg, kp 40 → 41.8, damping 0.85 → 0.63, armature 0.0125 → 0.0099, joint friction 0.05 → 0.065 N m, latency 0 → 2.

Pooled over the 27 cases, 95% case-bootstrap intervals (`runs/bootstrap-robust.md`):

| Recording | D2 threshold | D1 recall | D2 recall | D2 − D1 | M0 covered | M2o resolved | M2o covered | M2p covered |
|---|---:|---|---|---|---|---|---|---|
| random0 | 0.4 N m | 0.937 (0.924–0.948) | 0.966 (0.953–0.979) | 0.029 (0.019–0.044) | 0.433 | 0.958 | 0.990 (0.984–0.994) | 0.988 |
| random1 | 1.4 N m | 0.925 (0.913–0.936) | 0.928 (0.916–0.940) | 0.003 (−0.005–0.012) | 0.426 | 0.964 | 0.929 (0.920–0.938) | 0.925 |
| latency | 0.5 N m | 0.912 (0.897–0.925) | 0.961 (0.950–0.972) | 0.049 (0.035–0.066) | 0.429 | 0.962 | 0.980 (0.971–0.989) | 0.978 |
| longarm | 0.1 N m | 0.989 (0.980–0.996) | 0.992 (0.986–0.997) | 0.003 (0.000–0.008) | 0.902 (0.861–0.941) | 0.602 (0.533–0.684) | 0.819 (0.727–0.906) | 0.891 (0.815–0.949) |

- Unknown latency and the random0 draw change little: D2 keeps its gain over D1, and M2o covers the contact in 99% of resolved events.
- random1 loses D2's gain. Its damping is 25% below nominal, the observer uses the nominal damping, and in free motion the difference (up to about 1 N m at the sweep's joint speeds) raises the no-wall calibration to 1.4 N m. M2o's coverage falls to 0.929 for the same reason, since the observer residual carries the damping error into the fit. The static estimate at rest does not depend on damping, so D1 and the static M2 are unaffected. D2 and M2o need the damping identified, not only the servo gains.
- The long-link arm touches the tube with both links at once in 49–55% of events in the tubes, junctions and bends (`multi_link`; 0–15% in wide_tube, post and funnel). With 2 joint torques per arm, a single contact cannot explain those events, so M2o resolves 0.46–0.53 of them; M2p places both contacts in 86–100% of the two-link events. 95% of its contacts involve the last link, where M1 names the link every time and the 0.45 m tip-ahead quad covers the contact in 0.947 of events, because the long link's tip is where it meets the wall. In the single-contact scenarios (wide_tube, post) M2p's coverage falls to 0.56–0.67, against M2o's resolved events; a two-point fit to two torques is underdetermined.
- D2 on the long-link arm has 1–13 false alarms per scenario at its 0.1 N m threshold (l_bend 13); see "D2 false alarms on the long-link arm".
- `evaluate.table` classed every long-link event as intermediate, because the distal class tested for link 5; it now tests the arm's last link.

## Routes on the geometry maps

`route.py --split geometry` runs one 14-pose route (16 nodes) on each of the nine maps, from about 1 m before the map's feature, with the route rules as frozen on the dev routes (Stage 4). All nine runs finished (`runs/route-geometry-01`, before the mapper fix below). The aligned mapped node poses are within 1–8 cm of the true ones, except the room (0.34 m) and y_junction (0.36 m), where the mapper misplaces nodes (see "Node misplacement on the room and y_junction routes"); the vertex labels use each node's true pose and are not affected.

Hull vertices, all nine routes (17,890 scored vertices):

| Rule | Wall precision | Wall recall | F1 |
|---|---:|---:|---:|
| B_reach | 0.661 | 0.815 | 0.730 |
| M0 | 0.984 | 0.446 | 0.613 |
| M2 | 1.000 | 0.458 | 0.628 |
| B_reach\|M2 | 0.688 | 0.922 | 0.788 |

Path ends (19): B_free 12 correct and 0 false closed, B_reach 11 and 3, M0 11 and 4, M2 10 and 4, B_reach\|M2 11 and 4.

- The vertex result of the short-map routes holds on the new geometries. M2's wall points are within 5 cm of a wall in every case, and adding them to the reach rule raises recall from 0.815 to 0.922 and F1 from 0.730 to 0.788.
- Path ends still do not separate the rules: B_free, which never calls an end closed, is correct for 12 of 19. The truth for an end (a 0.4 m ray from the end, away from the nearest node, meets a wall) is weak. For example, the wide_tube end stops short of the dead end, so the ray misses it, while every contact rule calls it closed. An end truth from the map's free space, such as the free distance along the tube's medial axis beyond the end, would be needed before end classification can rank the rules.

The routes were run again (`runs/route-geometry-02`) after the mapper fix described in "Node misplacement on the room and y_junction routes". All nine finished, and the largest node error per route is 0.017–0.054 m (room 0.017, y_junction 0.041). The route rules are unchanged; the maps differ, so the scored vertices and path ends differ too:

| Rule | Wall precision | Wall recall | F1 |
|---|---:|---:|---:|
| B_reach | 0.662 | 0.822 | 0.733 |
| M0 | 0.983 | 0.456 | 0.623 |
| M2 | 0.999 | 0.450 | 0.620 |
| B_reach\|M2 | 0.688 | 0.927 | 0.790 |

Hull vertices: 17,786 scored. Path ends (24, 10 truly closed): B_free 14 correct and 0 false closed, B_reach 13 and 3, M0 14 and 4, M2 14 and 3, B_reach\|M2 13 and 4. The vertex conclusions hold; the ends still do not separate the rules.

## D2 false alarms on the long-link arm

`diagnose.py d2 runs/geometry-longarm-01`, nine scenarios pooled. The long-link recording has 53 D2 false alarms over 338 non-touching ends, all at SETTLED ends. None has a held-arm or base contact. The swept arm last touched a wall 7 to 39 frames before the end (median 14), and the residual in the end window is 0.10–0.18 N m, just above the 0.1 N m threshold. 48 of them are at targets 13 and 27, which straighten the arm (command 0 on both joints at target 13).

The cause is not observer lag. After the contact ends, the residual decays to about 0 within 10 frames, at the observer's 50 ms time constant. Then it rises to 0.13–0.26 N m within one frame, with no contact. A replay of narrow_tube_0 in MuJoCo shows no contact pair and zero constraint force on the arm joints in those frames. On the same frame, joint 1's servo leaves saturation (−2.0, −1.1, −0.67 N m over three control periods). The observer integrates the servo torque once per control period (1/60 s) by the right-endpoint rule, at the angles after the step. The simulator applies the servo law at every 1/240 s substep. When the torque changes by Δτ within a period, the integral is off by about Δτ·dt/2, which the gain K turns into a residual step of about K·Δτ·dt/2 = 20 × 0.84 × 0.0083 ≈ 0.14 N m. This transient occurs when the arm springs back from a contact. The no-wall calibration runs (free_a, free_b) never release from a contact, so their largest end residual is 0.082 N m. D1's threshold rule then sets 0.1 N m, 0.018 above that maximum.

| Observer integral | No-wall end maximum | 0.10 N m | 0.15 N m | 0.20 N m | 0.30 N m |
|---|---:|---|---|---|---|
| right endpoint (as scored) | 0.082 N m | 0.992 / 53 | 0.991 / 22 | 0.991 / 0 | 0.989 / 0 |
| trapezoid | 0.035 N m | 0.995 / 33 | 0.994 / 2 | 0.991 / 0 | 0.988 / 0 |

Entries are recall / false alarms over the nine long-link scenarios (1174 touching, 338 non-touching ends).

- At 0.2 N m the long-link arm has no false alarms and loses 1 point of recall in 1000. This threshold is read from the evaluation data, so it is a measured trade-off, not a frozen setting.
- The trapezoid rule removes 20 of the 53 false alarms at 0.1 N m without lowering recall, but does not remove them all: the servo torque within a period is not linear between two samples when it saturates. On the 6-link ideal recording at its 0.2 N m threshold it changes 22 false alarms to 21 (recall 0.966 to 0.967), so the earlier tables are not rescored.
- A fix that does not depend on the evaluation data is a calibration set that contains releases from contact, for example no-wall runs after a scripted push against a fixed post, or a threshold margin proportional to the servo's torque step (K·τmax·dt/2 = 0.33 N m here; at 0.3 N m the long-link arm has no false alarms and recall 0.989). Neither is chosen here.
- The 6-link ideal recording's false alarms (22 over the nine scenarios) were explained earlier as contacts reported 1 to 2 frames late. That explanation was not rechecked against this mechanism.

## Node misplacement on the room and y_junction routes

`diagnose.py pairs runs/route-geometry-01` lists the stops whose two nodes are more than 5 cm apart in the true or the mapped GPAC poses (`mapState.gndPoses`, `nodePoses`), with the paths holding each node. Only the room and y_junction have such stops, and the 0.34 m and 0.36 m errors are those stops. In both routes the nodes' base poses from odometry (`estPose` in the node files) are within 4 cm of the true base poses, so the error is in the mapper's GPAC poses, not in odometry. The two routes have different causes (before the fix below).

- y_junction, stops [12, 13] and [14, 15]: the true GPAC poses of each pair differ by 0.29 m and 0.37 m, and the mapped ones are equal. A node's GPAC pose is its base pose offset by a frame computed from its own posture (`LocalNode.localGPACPose`). Near the junction the front and back sweeps give different postures and so different offsets. For an odometry stop the particle filter sets the second node's GPAC pose equal to the first's (`particle_filter.py` `currPose3 = currPose2`, lines 162 and 443; `pose_particles.py` `newPose1 = newPose0`, line 1063). That is right for the base pose, which the pair shares, but not for the GPAC pose. The comment there says "the pair's nodes were taken at one base pose".
- room, stops [8, 9] and [12, 13]: the true GPAC poses of each pair are equal, and the mapped ones are 0.40 m and 0.41 m apart. Stop 6 starts a branch path (path 1) at the doorway, and nodes 8 and 12 join path 1 while their partners 9 and 13 join path 0. When a branch's control pose is re-placed, `pose_particles.updateMaxParticle` (lines 165–198) moves every node of the path with it, so 8 and 12 move with the branch and their partners do not. Between saves nodes 6–8 move by up to 0.4 m. At the last save path 1 merges into path 0, and the split poses remain.

The vertex labels and figures of this study use each node's true pose and are not affected.

Fix (in `src/darkmapper`). The GPAC frame gives a frame of reference to an articulated body with no stable base, the snake. A robot with a base uses the base as its node frame and estimates the pose of that frame's origin.
- `Body.stable_base`: True for `ArmBody` (arm, ideal and long-link robots), False for `SnakeBody`. With it `LocalNode.localGPACPose` is zero, so an arm node's pose is its base pose and the two nodes of a stop share it exactly. This removes the y_junction error.
- `PoseData.stableBase` (set by `MapUser` from the body): `updateMaxParticle` keeps each node's mapped pose when a path is placed again and re-expresses the node's pose in the path's new frame. The node pose comes from odometry, corrected by the map fit only within `odom_guard`, so re-placing a branch moves the branch's frame, not the base poses of its nodes. This removes the room error. Two other approaches were tried first. Sending the second node to the first node's path removed the room error, but a new branch then held both sweeps of a stop in the room, a round hull whose skeleton is one or two pixels, and path generation failed (`skeletons._shoot_junction_candidates` on an empty tree). Doing that only for existing paths left the split at the stop where a branch starts, and re-placing that branch moved the node by 0.77 m.
- Snake fixtures are unchanged. The arm fixtures (`tests/fixtures/arm`) are re-recorded: node frames and node and particle poses are now in the base frame.
- After the fix, `diagnose.py pairs runs/route-geometry-02` finds no split stop on any route, and the largest node error per route is 0.017–0.054 m.

## Figures of the two-contact fit and the long-link arm

Every figure of this study, with its legend and an explanation, is in `FIGURES.md`.

`render.py --method m2p` draws M2p in the right panel: blue candidates where M2o resolved the event, purple where the pair fit added it.

- `figures/geometry/overview_geometry-ideal-01_m2p.png` and `overview_geometry-friction-01_m2p.png`: the nine scenarios. With friction the purple sets fill the narrow_tube, sawtooth and funnel, where M2o had no answer; most lie along the links between the two contacts, which is the 30–41% of points farther than 5 cm from any contact.
- `figures/geometry/overview_geometry-longarm-01.png` (M2o) and `overview_geometry-longarm-01_m2p.png` (M2p); per scenario with the detection and M0 panels in `figures/geometry/longarm/<scenario>_m2p.png`. In the tubes the long-link arm wedges across the tube with both links touching. The added sets cover both links end to end, so a pair fit with two torques per arm places the contacts only to the links (median extent 0.03 m overall, 90th percentile 0.79 m). In the same figures the M0 quad at the tip covers every contact in narrow_tube.

## PID servo and current reading (servo realism)

Every method above reads the torque from the servo law of a P-only position servo, `clip(kp·(cmd − q), ±τmax)`. The XM430's position mode is a PID on the encoder angle whose output sets the motor current, and its effort reading is that current in counts (ROBOTIS XM430-W350 e-Manual: Position P/I/D Gain at addresses 84/82/80, Present Current at 126, 2.69 mA per count).

Source change: actuator preset `xm430_pid` (`config.ACTUATOR_PRESETS`): the xm430 values with `controller = "pid"` (torque motors driven by a PID in `MuJoCoArm._pid` at every physics step, on the quantized angle, integral clamped so `ki` times it stays within the 4.1 N m limit), `ki` 40 N m/(rad s) (a guess, like `kp`), and an effort reading that is a motor current with a linear torque constant of 4.1 / 2.3 N m/A, quantized to 2.69 mA and returned in N m. The default actuators are unchanged (arm and snake fixtures identical).

Analysis change: `methods.servo_act` replicates the PID from the commands and measured angles, with the integral summed at the 60 Hz control period (the simulated servo sums it at 240 Hz) and starting at zero at each sweep; the servo-law track (M1, M2, D1, D2, M2o, M2p) uses it when the manifest gives `ki`. `evaluate.py --naive` drops the integral term, as if the servo were P only. M2e reads the current. `torque_error` counts half a current count. A unit test checks the replica against the simulated torque at a wall (within 0.05 N m; the P-only law misses it by more than 0.5 N m).

Recordings: `methods-xm430pid-01` (Stage 1 cases), `geometry-xm430pid-01`, and for the long-link arm `geometry-longarm-xm430-01` (`xm430_longarm.toml`) and `geometry-longarm-xm430pid-01` (`xm430_pid.toml`). Frozen parameters; D1 and D2 thresholds by the calibration rule on each recording's own no-wall runs. Pooled over events (geometry: the 27 cases; methods: the held-out split):

| Recording | Torque source | D1 recall / false | D2 recall / false | M1 exact link | M2 resolved / covered | M2e resolved / covered | M2o resolved / covered |
|---|---|---|---|---:|---|---|---|
| methods xm430 (P servo) | servo law | 0.936 / 0 | 0.969 / 3 | 0.912 | 0.982 / 0.977 | 0.981 / 0.975 | 0.983 / 0.974 |
| methods xm430_pid | PID replica | 0.926 / 0 | 0.968 / 0 | 0.748 | 0.976 / 0.968 | 0.972 / 0.968 | 0.975 / 0.982 |
| methods xm430_pid | P-only law | 0.756 / 26 | 0.787 / 26 | 0.724 | 0 | 0.970 / 0.963 | 0 |
| geometry xm430 (P servo) | servo law | 0.919 / 11 | 0.964 / 1 | 0.935 | 0.959 / 0.989 | 0.956 / 0.990 | 0.962 / 0.986 |
| geometry xm430_pid | PID replica | 0.904 / 0 | 0.956 / 0 | 0.759 | 0.952 / 0.955 | 0.958 / 0.953 | 0.952 / 0.958 |
| geometry xm430_pid | P-only law | 0.743 / 125 | 0.775 / 125 | 0.722 | 0 | 0.940 / 0.947 | 0 |
| longarm ideal | servo law | 0.989 / 16 | 0.992 / 53 | 1.000 | 0.633 / 0.782 | 0.634 / 0.781 | 0.623 / 0.798 |
| longarm xm430 (P servo) | servo law | 0.952 / 15 | 0.985 / 17 | 0.995 | 0.648 / 0.477 | 0.646 / 0.462 | 0.648 / 0.485 |
| longarm xm430_pid | PID replica | 0.940 / 0 | 0.982 / 0 | 0.949 | 0.646 / 0.701 | 0.642 / 0.761 | 0.651 / 0.726 |
| longarm xm430_pid | P-only law | 0.934 / 30 | 0.977 / 37 | 0.957 | 0.244 / 0.125 | 0.614 / 0.777 | 0.239 / 0.127 |

- With an integral term the P-only law does not give the torque: at a wall the integral winds up to the torque limit while `kp` times the angle error stays below it, so M2 and M2o resolve no event on the 6-link arm and D1 and D2 lose about 0.18 of recall with 26–125 false alarms. Code that reads torque from the angle error needs the servo's gains, including `ki`.
- With the gains known, the replica keeps M2, M2o and D2 within about 0.03 of the P-servo results on the 6-link arm. The current reading (M2e) does as well without the gains.
- M1 names a link beyond the contacting one in 183 of 987 held-out events with the replica, against 9 with the P servo (too proximal: 70 against 79). This is consistent with the integral holding the joints beyond the contact off zero (dry friction of 0.05 N m and encoder steps keep a small error that the integral turns into torque above M1's 0.05 N m threshold); not checked further.
- The long-link arm's M2 coverage is low on every plant (0.78 ideal, 0.48 xm430 P servo, 0.70 PID); its resolution stays near 0.64 because about 40% of its events touch with both links. Why the xm430 P servo covers less than the PID on this arm is not diagnosed. M2p resolves every event on all three and covers 0.67–0.87.
- What the simulation still leaves out: the current loop's dynamics, the motor's nonlinear torque-current curve, and the bus timing. `ki` and `kp` are guesses until a system identification.

## Active probing

Plan gate: on the long-link arm, raise the share of events with a resolved contact (0.46–0.53 for M2o in the tubes) to at least 0.8, with coverage of at least 0.9 and at most 10% more sweep frames.

Script: `tools/analysis/contact_methods/probe.py`. It sweeps the geometry cases (`cases_geometry.json`, 27 cases with walls) like `record.py`. After each target end that D1 declares a contact (threshold by the calibration rule on an existing recording of the same robot and plant) and no single contact explains, the arm is commanded to four offsets from its measured angles (±0.1 rad on the swept arm's first joint, ±0.1 rad on its last), each held until the joints stop (at most 90 frames), then the sweep continues. The torque is the effort reading, so the script runs on any plant. Sources:

- Lee & Park, "An active sensing strategy for contact location without tactile sensors using robot geometry and kinematics", Autonomous Robots 36, 2014 (R10): a contact with a fixed obstacle persists as the arm moves a little, and the robot's own geometry removes hypotheses. Here, every link surface sample keeps its identity across the configurations, and a sample whose position at the end a link occupied during the sweep or a probe is dropped (M4's rule, with the footprints placed by odometry; without the odometry the base's small motion against the wall made the rule drop true contacts).
- Pang, Umenberger & Tedrake, ICRA 2021 (R7): an active test separates hypotheses, assuming no new contact during it. Here, when a probe releases all contacts but one, that configuration's single-contact answer restricts the end's two-contact search (M2p) to pairs with one of its samples. Probes that touch a link not touching at the end are counted (truth, evaluation only).

Results (`runs/probe-*`; "base": the end alone, with the sweep's footprints; "probe": with the probes; covered: a candidate within 2 cm of a contact point; all: every contacting link covered; false: share of candidates more than 5 cm from every contact point; extent: largest distance between candidates, 90th percentile):

| Robot, servo | Events | Probed | Single resolved, base → probe | Covered (all), base → probe | False, probed events, base → probe | Extent, probed events, base → probe | New contact | Probe frames / sweep frames |
|---|---:|---:|---|---|---|---|---:|---:|
| long-link, ideal | 1177 | 527 | 0.552 → 0.552 | 0.940 (0.918) → 0.940 (0.918) | 0.641 → 0.587 | 0.82 → 0.82 m | 0.000 | 0.370 |
| long-link, xm430_pid | 1119 | 485 | 0.567 → 0.567 | 0.912 (0.878) → 0.905 (0.848) | 0.535 → 0.545 | 0.82 → 0.81 m | 0.003 | 0.261 |
| 6-link, ideal | 2098 | 80 | 0.962 → 0.962 | 0.984 (0.978) → 0.983 (0.977) | 0.167 → 0.153 | 0.21 → 0.26 m | 0.006 | 0.019 |

Gate: not passed. Probing does not raise the long-link arm's single-contact resolution, the two-contact sets stay about 0.8 m wide, and the probes cost 26–37% of the sweep's frames.

- Why, on the long-link arm: with two joints per arm a static measurement gives two torques. A pair of contacts has two unknown forces, so every pair of samples fits each configuration exactly, and the forces change between configurations, so combining configurations adds no constraint. A probe gives a single-contact answer in 524 of the 527 probed events on the ideal plant, but a contact isolated on the first link loads only the first joint: one torque cannot place it along the 0.45 m link, so the whole link remains (traced on narrow_tube_0). Localizing along the first link needs a third torque or geometry, not more motion of the same two joints.
- On the 6-link arm almost every event already has a single-contact answer (0.962); the 80 probed events gain nothing, and 4.5% of the probes on two-contact events touch a new link, the case Pang et al. assume away.
- The footprint rule alone (the "base" column, with odometry placement) lowers false candidates on the long-link arm's two-contact events from 0.707 to 0.601 on narrow_tube_0, without probes.

## Path-end truth from free space, and contact evidence at path ends

Stage 4's end truth, a 0.4 m ray from the end, calls an end before a bend closed when the ray meets the outer wall. `route.py` now labels an end by its free extent: the longest 16-connected grid path through free space (0.025 m cells, the ideal sensor's `darkmapper.robots.ideal.sensor.sense`) from the end, aligned to the world, to a point ahead of it (away from the nearest node) that lies more than 0.3 m from every node, up to 1.0 m. Closed under 0.3 m, open from 0.8 m, between not scored. An end outside the free space is moved to the nearest free point. A unit test covers a dead end (closed), a tube (open) and an end before the l_bend corner (open; the ray calls it closed). Eight routes were added (4 dev on the short maps, 4 held-out on curve_junction, other starts and seeds). The ends that the ray and the free extent label differently: 1 of 17 scored on dev, 1 of 12 held-out, 2 of 12 on the geometry routes.

Routes `runs/route-{dev,test,geometry}-04` (node errors at most 0.022 m; the room route of the geometry split failed, see below). Hull vertices, B_reach|M2 against B_reach: dev F1 0.820 against 0.755 (9,220 vertices), held-out 0.834 against 0.771 (6,725), geometry 0.807 against 0.749 (15,442).

Path ends ("any": a rule calls an end closed when one of its wall vertices lies within 0.4 m ahead and 0.15 m to the side, as in Stage 4; "all": when every hull vertex of every node in that window is a wall):

| Split | Scored ends | Truly closed | B_reach: called / false closed | M2: called / false closed | B_reach\|M2: called / false closed | Any rule, "all": called |
|---|---:|---:|---|---|---|---:|
| dev | 17 | 7 | 4 / 0 | 8 / 2 | 8 / 2 | 0 |
| held-out | 12 | 0 | 1 / 1 | 5 / 5 | 5 / 5 | 0 |
| geometry | 12 | 3 | 2 / 0 | 4 / 2 | 4 / 2 | 0 |

- The contact rules call ends closed that are open: 5 of the 12 open held-out ends on curve_junction have a contact wall vertex in the window ahead of them (which wall it belongs to was not examined). Requiring every vertex in the window to be a wall calls no end closed: every scored end's window holds at least one frontier vertex.
- B_reach alone has the fewest false closed ends (1 of 41 scored) and finds 6 of the 10 truly closed ends.

Contacts in the mapper (plan stage D) were tried as an opt-in, `[arm] contact_blocked`: after the mapper made the node of the sweep facing the travel direction, the sweep was blocked when every hull vertex in a 0.3 m wide corridor ahead of the arm's mount, out to its reach, was a wall under B_reach|M2. On short_dead_end (12 poses) it marked the sweeps at the dead end blocked from the second stop, but the run made the same drives as without it: a drive carries both arms straight ahead, so it stalls at the dead end at the same stop where the sweep's evidence first calls it closed. Saving drives would need ends judged closed before driving toward them, and the end tables above show that the contact rules then close open ends. The opt-in was not kept.

Gate (plan): no open end marked closed on held-out routes, and fewer frames per run. Not passed.

The room route of the geometry split failed in path generation with `TypeError: 'NoneType' object is not subscriptable` in `skeletons._shoot_junction_candidates`, the empty-skeleton case of a round space recorded in "Node misplacement on the room and y_junction routes". The route-geometry-02 run before the base frame for nodes completed this route; the base frame and the 0.02 odometry guard change the poses and hulls the room's paths are built from, and this run reaches the case.

## Toy problem: when probing can place a contact

`tools/analysis/contact_methods/toy_probe.py` (test `test_toy_probe_cases`) is the smallest setting where the question can be answered exactly: a planar arm of two 0.45 m links on a base, one round post (radius 0.02 m), frictionless quasi-static contact, joint servos as springs (20 N m/rad) with torque noise 0.005 N m. The measured torque is `K (q_cmd - q)`. A hypothesis is a post centre fixed in the world, sampled every 5 mm on both sides of each link at the contact configuration; it is kept when, at every configuration, no link penetrates it and, where a contact is measured, it touches a link and a non-negative force along the contact normal explains the torque within 3 sigma per joint (Lee & Park 2014; Haddadin et al. 2017, Sec. VI).

| Case | Setting | Probes | Static: kept, extent | Probed: kept, extent |
|---|---|---|---|---|
| T1 | contact on link 0 | joint 1 ±0.3 rad, joint 0 +0.1 rad | 90, 0.445 m | 89, 0.440 m |
| T2 | contact on link 1, arm bent (q1 about 0.96 rad) | joint 0 +0.1 rad | 8, 0.035 m | 4, 0.015 m |
| T3 | contact on link 1, arm straight (q1 about -0.015 rad) | joint 1 +0.3 rad, contact kept | 12, 0.055 m | 4, 0.015 m |
| T4 | T1's contact | base moved 0.08 m sideways, link 0 re-touches the post | 90, 0.445 m | 5, 0.020 m |

Every kept set contains the post. What the cases show:

- T1: a contact on the first link loads one joint, so each configuration gives one torque for two unknowns (place along the link, force). Moving either joint while the contact holds adds a new force with each configuration, and moving link 1 does not touch the contact. No joint probe places it. This is the long-link arm's case in the "Active probing" section.
- T2: two loaded joints determine a single contact from one configuration; probing only narrows it within the noise.
- T3: with the arm straight, the two torques are proportional for every place on link 1 (the moment arms differ by the link-0 offset, which is zero across the line of a straight arm), so one configuration places the contact only as well as the noise allows. A probe that bends joint 1 while the contact holds makes the system well conditioned. Sweep targets end with the arm straightened joint by joint, so the long-link arm's link-1 contacts are often near this singularity; that matches the 2–5 candidates spread up to 0.25 m in the probing study.
- T4: moving the base gives a second line through the post: the link touches the post at the same world point from both base poses (Lee & Park 2014). This needs base motion sideways to the link (motion along the link line gives the same line) and the base displacement, which the arm has from odometry (noise 0.02 per metre, about 1.6 mm over 0.08 m; not modelled in the toy).

For the arms in the simulator: link-0 contacts of the long-link arm need T4 (or a third joint, or a base force reading), not more joint probes; link-1 contacts at straight postures need a T3 probe that bends the last joint into the contact. The probing study's probes were fixed offsets of ±0.1 rad from the measured angles, which release a straight arm's contact as often as they bend into it, and it had no base motion.

### The toy's probes in the simulator

`probe.py --mode geometric` runs T3 and T4 on the geometry cases (27 cases with walls). It probes a single-contact answer wider than 5 cm. The loaded link is the last joint whose torque exceeds D1 (M1). Choosing it from the candidates' links instead sent link-0 contacts to T3, because samples at the near end of link 1 also explain a load on joint 0 alone.
- T3: the loaded link's joint is commanded 0.2 rad into the contact.
- T4: joint 0 backs off 0.15 rad, the base moves 5 cm away from the wall (odometry), joint 0 is commanded 0.4 rad past its end angle to re-touch, then both return.

An end candidate is kept when the probe configuration has a candidate within 1.5 cm at the same wall point, in the end frame by odometry. For T3, the same link surface sample also counts. A probe is not used when it moves no joint (the arm at its torque limit) or when it loads a joint beyond the contacted link (a new contact, which the robot can see in its torques).

Runs `runs/probe-{longarm,longarm-xm430pid,ideal}-geometric-01`:

| Robot, servo | Probe | Events | Covered, before → after | False | Extent median | Extent 90th | Frames per probe |
|---|---|---:|---|---|---|---|---:|
| long-link, ideal | T4 shift | 49 | 1.000 → 1.000 | 0.746 → 0.385 | 0.451 → 0.153 m | 0.451 → 0.232 m | 167 |
| long-link, ideal | T4, new contact seen, not used | 8 | 0.750 → 0.750 | | 0.450 → 0.450 m | | 197 |
| long-link, ideal | T3 bend | 3 | 0.667 → 0.667 | 0.375 → 0.375 | 0.095 → 0.095 m | | 11 |
| long-link, xm430_pid | T4 shift | 35 | 1.000 → 0.714 | 0.710 → 0.551 | 0.450 → 0.153 m | 0.451 → 0.242 m | 160 |
| long-link, xm430_pid | T3 bend | 7 | 0.857 → 0.143 | 0.429 → 0.000 | 0.110 → 0.000 m | | 17 |
| 6-link, ideal | all | 4 | | | | | |

Probe frames per sweep frame: 0.145 (long-link ideal), 0.055 (xm430_pid), 0.001 (6-link).

- T4 places link-0 contacts on the ideal long-link plant as the toy predicts: the 0.45 m candidate set (the whole link) shrinks to 0.15 m and keeps the contact in all 49 events. The remaining width is set by the match tolerance and the small angle between the two link lines: a 5 cm shift turns the line by about 0.2 rad, and 2 × 1.5 cm / sin(0.2) is about 0.15 m. A larger shift or a second shift would narrow it further.
- On the PID servo, 8 of the 35 used shifts touched another link without loading a joint beyond link 0 above D1, which is 1.3 N m on this plant against 0.1 N m on the ideal one, and those lose the contact. T3 bends there end with one wrong candidate.
- The probes reach few events. In the tube cases almost every single-contact answer is narrower than 5 cm already. T3 applies to 3 events, because a straight-arm link-1 contact pressing at 2.0 N m (the torque limit) cannot bend further. The 448 two-contact events are untouched: neither probe applies to a pair, which the toy did not cover.

## Link first, then a localization sub-task per link

The idea: detect which link a contact is on from the torques at rest, which costs nothing beyond the sweep, then run the localization sub-task suited to that link.

### Step 1: link isolation on the current reading

`tools/analysis/contact_methods/link_isolation.py` scores M1 (Haddadin et al. 2017, eq. 58) on detected touching target ends against the outermost truth link, per torque track and threshold. Threshold chosen on the dev split of `methods-xm430pid-01`; the geometry recordings have no wall in dev, so they are scored at that threshold (0.05 N m). The torque per joint is its smallest magnitude over the rest window with the last frame's sign.

| Recording | Track | Exact | Too proximal | Too distal | Link in {M1, M1+1} |
|---|---|---:|---:|---:|---:|
| methods xm430 (P servo), held-out | servo law | 0.902 | 0.091 | 0.007 | 0.988 |
| methods xm430_pid, held-out | PID replica | 0.773 | 0.148 | 0.078 | 0.914 |
| methods xm430_pid, held-out | current | 0.796 | 0.195 | 0.010 | 0.981 |
| geometry xm430_pid (2073 ends) | current | 0.813 | 0.170 | 0.016 | 0.978 |
| geometry long-link xm430_pid (1110) | current | 0.996 | 0.000 | 0.004 | 0.996 |
| geometry long-link ideal (1161) | current | 1.000 | 0.000 | 0.000 | 1.000 |

The current reading removes the PID servo's too-distal errors (0.078 to 0.010): it has no integral to replicate. The remaining errors on the 6-link arm are too proximal by one link, so the set {M1, M1+1} holds the outermost contacting link in 0.98 of events. On the long-link arm M1 is exact in 0.996–1.000.

### Step 2: dispatch (`probe.py --mode dispatch`)

M1 (current, rest window, 0.05 N m) routes each detected end. Probing is used only where the count of loaded joints m = M1 + 1 cannot place the contacts from one configuration (N·m ≥ 2C, frictionless):
- a single-contact answer wider than 5 cm on link 0: the T4 base shift and re-touch;
- a two-contact answer wider than 5 cm with m < 4: a pair shift. The base moves 5 cm sideways, the ended target re-touches, and an end pair is kept when the same two surface samples form a kept pair at the probe and each still lies on its wall line (a link corner pressing a flat wall);
- everything else keeps its static answer (M2, M2p).
A probe is not used when M1 changes during it (another link touched). Three variants were dropped on the first two narrow-tube cases or the full runs:
- restricting candidates to M1's link and the next lowered single-contact coverage (0.927 to 0.852 on one-link events);
- the T3 bend kept the contact in 0.22 of 23 long-link events;
- the pair shift along the tube kept both contacts in none of 54 events with fixed wall points. The true contact points moved 5 cm with the base, sliding along the flat walls, so a shift along a wall adds nothing.
A sideways shift with fixed wall points narrowed pairs (0.79 to 0.48–0.57 m) but kept both contacts in only 0.65–0.67.

Runs `runs/probe-{longarm,longarm-xm430pid,ideal,xm430pid}-dispatch-01` (27 geometry cases):

| Robot, servo | Sub-task | Events | Covered (all links), before → after | False | Extent median | Frames per event |
|---|---|---:|---|---|---|---:|
| long-link, ideal | single shift | 45 | 1.000 → 1.000 | 0.722 → 0.393 | 0.451 → 0.153 m | 165 |
| long-link, ideal | pair shift | 393 | 0.941 → 0.878 | 0.474 → 0.344 | 0.732 → 0.733 m | 147 |
| long-link, xm430_pid | single shift | 30 | 1.000 → 0.533 | 0.627 → 0.535 | 0.450 → 0.156 m | 162 |
| long-link, xm430_pid | pair shift | 361 | 0.861 → 0.643 | 0.376 → 0.146 | 0.618 → 0.476 m | 231 |
| 6-link, ideal and xm430_pid | none probed (count rule) | 2097, 2089 | unchanged: 0.980, 0.944 | | | 0 |

Probe frames per sweep frame: 0.96 (long-link ideal), 0.86 (long-link PID), 0.00 and 0.005 (6-link).

### Step 3: gate for moving sub-tasks into `src`

Gate: a sub-task moves into `src` (behind an opt-in) when, on both the ideal and the PID long-link plants, it narrows its events while keeping both contacts covered in at least 0.9 of them. Result:
- Single shift: passes on the ideal plant, fails on the PID plant (0.533), where shifts touch other links that the PID's torques do not separate.
- Pair shift: fails on both (0.878, 0.643), and nearly doubles the sweep's frames.
- Link isolation itself (M1 on the current reading) is reliable on both arms. It has no consumer in `src`: the mapper does not read contact links.

Nothing was moved into `src`. What would change this: a consumer for contact links in the mapper; separating the PID plant's new contacts during a shift (a base force reading, or a smaller shift); a pair sub-task that keeps both contacts.

## Unblocking step 3: a consumer for the link, sequential arrival, a mount force sensor

### A consumer: wall labels from the link alone

`route.py` gained two rules that use only M1 (Haddadin et al. 2017, eq. 58): M1 labels a hull vertex a wall when it lies within 5 cm of the surface of the link M1 names, and M1+ uses the surfaces of that link and the next one out. In both rules, link surface inside the swept free space is removed first (M4). B_reach|M1+ is either rule. The torque is the one M2 uses here (servo law from the end state, ideal actuators). `--robot longarm` runs the same routes with the long-link arm. Runs `runs/route-m1-{arm,longarm}-{dev,test}`, 8 poses per route, no route failed.

Hull vertices, F1 (wall precision of M1 and M1+ in parentheses):

| Robot | Split | B_reach | M2 | M1 | M1+ | B_reach\|M2 | B_reach\|M1+ |
|---|---|---:|---:|---:|---:|---:|---:|
| 6-link | dev (9,220) | 0.755 | 0.662 | 0.799 (1.000) | 0.827 (0.997) | 0.820 | 0.838 |
| 6-link | held-out (6,725) | 0.771 | 0.690 | 0.821 (1.000) | 0.849 (1.000) | 0.834 | 0.850 |
| long-link | dev (7,489) | 0.668 | 0.267 | 0.693 (0.980) | 0.692 (0.978) | 0.743 | 0.772 |
| long-link | held-out (5,552) | 0.662 | 0.304 | 0.797 (1.000) | 0.797 (1.000) | 0.759 | 0.783 |

- Placing the contact only on a link labels more of the wall than M2's points: held-out recall rises from 0.526 to 0.738 on the 6-link arm and from 0.179 to 0.662 on the long-link arm, with precision still 1.000. M4 removes the swept side of the link, so the link surface left is the side facing the wall.
- On the long-link arm M2's points label little (F1 0.30), because M2 leaves most long-link events unresolved or wide, and wide candidates are not kept.
- Path ends do not separate the rules. The M1 rules call the same ends closed as M2, give or take one end per split, and on held-out curve_junction they call 6 of the 12 open ends closed on both arms.
- For this consumer the link is enough. Narrowing the contact point within the link (the sub-tasks) cannot raise wall precision, which is already 1.000.

Figure `figures/routes/m1_wall_labels.png` (`tools/analysis/contact_methods/route_figure.py`, runs `runs/route-m1-fig-{arm,longarm}`: routes 2 and 4 of `route.py`, short_junction dev and curve_junction held-out, seed 0). It shows the hull vertices of every node in the world, through the true node poses: M2's wall labels (left) against M1+'s (right), for both arms.
- Green: labelled wall and within 5 cm of a wall.
- Orange: a wall vertex left unlabelled.
- Red: labelled wall but more than 15 cm from every wall.

What the figure shows:
- On the long-link arm, M2 labels a few scattered vertices along the tube walls (recall 0.17–0.18). M1+ labels most of each wall the arm touched (0.53–0.69).
- On the 6-link arm, M1+ fills in the gaps between M2's points (recall 0.51–0.55 to 0.70–0.73).
- The red vertices are all in the short_junction side branch, where the arm reached into the branch. There the contacted link's surface outside the swept space includes vertices inside the branch, away from its walls (16 on the long-link arm, 6 on the 6-link arm). These are the dev split's precision losses (0.938 and 0.988). The held-out curve_junction route has none.

### Sequential arrival

`tools/analysis/contact_methods/sequential.py` takes the two-contact events of a recording: an end where the single fit has no answer and the two-contact fit has one, on the effort track. The method follows Manuelli & Tedrake 2016 (R5) and Han & Kim 2023 and 2025 (R6, R13): find the first loaded frame of the target, place the first contact by the single fit there, and keep only the end pairs with one sample on that contact's link and on its wall line or at its point. No extra motion is needed.

| Recording | Pair events | One true contact at the first contact's frame | Covered (all links), before → after | Extent median |
|---|---:|---:|---|---|
| geometry long-link ideal | 451 | 0.071 | 1.000 → 0.126 | 0.731 → 0.453 m |
| geometry long-link xm430_pid | 444 | 0.175 | 1.000 → 0.279 | 0.726 → 0.453 m |

The assumption does not hold on this arm. In the truth, the second contacting link starts touching in the same frame as the first in at least half of the pair events, even going back across targets to the last frame with no contact. Only 21% have a gap of 6 frames or more. The two contacts are about 0.475 m apart (link 0 on one wall, link 1 on the other), so this is not one contact at the elbow. In the events where the first frame does hold one true contact, coverage still falls (32 events on the ideal plant, 1.0 to 0.50; 77 on PID, 1.0 to 0.35), because the first contact moves between onset and the end. An earlier version took the last frame the single fit explains. With two joints that frame already holds both contacts (one true contact in 0.078 of events), because a single contact explains almost any two-joint torque. Not pursued.

### A force sensor at the arm mount

`record.py` now writes `mount_force`: the wall force on each arm in the base frame, computed as minus link 0's `cfrc_int` force. This is what a force sensor between the base and the arm reads. At rest it matches the sum of the contact forces on the arm within 0.04 N. In the plane, the mount moment is joint 0's torque, so the sensor adds two equations: the force's x and y (Buondonno & De Luca 2016, R3; Iskandar et al. 2021, R4).

`tools/analysis/contact_methods/mount_force.py` refits each detected end with these two rows added. Before means the single fit, then the pair fit, on the torques. After means the same fits with the force rows, scaled by ELL (m) and with Gaussian noise of SIGMA_F = 0.1 N per component (a guess).
- ELL weights force against torque. The geometry recordings have no wall runs in dev, so ELL is chosen leave-one-map-out from {0.01, 0.02, 0.03, 0.05, 0.1} m: for each map, the value with the most events covered on the other eight maps.
- The choice was 0.05 on the ideal plant (0.1 for post) and 0.02 on the PID plant.
- M4 is not applied, the same before and after.

Recordings `runs/geometry-longarm-ft-01` and `runs/geometry-longarm-xm430pid-ft-01` (27 geometry cases, as `geometry-longarm-*-01`):

| Plant | Class | Events | Covered (all contacts), before → after | False | Extent median | Extent 90th |
|---|---|---:|---|---|---|---|
| ideal | one link, M1 = 0 | 55 | 1.000 → 1.000 | 0.701 → 0.000 | 0.453 → 0.000 m | 0.453 → 0.049 m |
| ideal | one link, M1 ≥ 1 | 641 | 0.484 → 0.690 | 0.357 → 0.286 | 0.030 → 0.040 m | 0.050 → 0.296 m |
| ideal | two or more links | 465 | 0.938 → 0.925 | 0.703 → 0.426 | 0.731 → 0.475 m | 0.831 → 0.483 m |
| xm430_pid | one link, M1 = 0 | 50 | 0.980 → 1.000 | 0.732 → 0.018 | 0.453 → 0.000 m | 0.453 → 0.080 m |
| xm430_pid | one link, M1 ≥ 1 | 613 | 0.780 → 0.706 | 0.306 → 0.232 | 0.020 → 0.020 m | 0.106 → 0.273 m |
| xm430_pid | two or more links | 448 | 0.929 → 0.955 | 0.711 → 0.441 | 0.721 → 0.476 m | 0.821 → 0.483 m |

- Link 0, one contact: one reading places it on both plants (covered 1.000, extent 0 at the median). This replaces the base shift (165 frames per event, 0.533 covered on PID) with no motion.
- Two contacts: both contacts stay covered (0.925 and 0.955) and false candidates fall from 0.70 to 0.43–0.44. The extent of 0.475 m is the distance between the two contacts, so each contact's candidates form a tight cluster. Before, the pair answer spread over 0.73 m.
- One contact on link 1: the torques already place it, and the force rows widen some answers (90th percentile 0.05–0.11 m to 0.27–0.30 m). It is better left to the torques. M1 routes it.
- Gate (both plants, ≥ 0.9 covered while narrowing): passed by the mount force for link-0 contacts and for pairs, and not needed for link-1 contacts. Not yet tested: the 6-link arm, a sensor bias or drift, and wall friction (with friction each contact adds a tangential force, one more unknown).

### What this leaves for `src`

- A consumer exists that needs only the link: M1+ wall labels raise held-out hull-vertex F1 over M2 on both arms with precision 1.000. It is the cheapest change, it needs no new sensor, and it does not need the sub-tasks.
- Sequential arrival does not apply to this arm's sweeps.
- A mount force sensor places link-0 contacts and pairs from one reading on both plants. In `src` this would be a sensor in `MuJoCoArm` (a MuJoCo `force` sensor on a site at each arm's mount) read through `ArmIO`, plus the fit. On hardware it is a force sensor under each arm.

## In `src`: the methods, the mount force sensor and the probes, opt-in

- `src/darkmapper/robots/arm/contacts.py` holds the fits (`methods.py` and `evaluate.py` re-export them). `darkmapper run --rerun` shows D1, M1, M1+, M2, M2p and M4 per node from the target-end records; the mapper does not read them.
- Mount force (`[arm] mount_force = true`): a MuJoCo `force` sensor on a site at each arm's mount, read through `ArmIO.mount_force()`. It equals the reading `record.py` takes from `cfrc_int` to 1e-9 N at the same state. `end_contacts` uses it for link-0 contacts and for ends the torques leave unanswered, with `mount_force_ell` (default 0.05, this study's choice on the ideal plant).
- Probes (`[arm] probes`): T4 (`shift`), T3 (`bend`) and the pair shift (`pair_shift`), as `probe.py --mode dispatch` chooses them, run inside the sweep as skills. Differences from `probe.py`: M4 uses the footprints the sweep sampled so far, not the probe configurations' rectangles; D1 is the one-frame form of the end record (the record has no rest window); after a base move the base returns to the sweep's start pose by odometry, not to the target end's pose (see CLAUDE.md, arm robot). With the mount force, ends it placed are not probed: the probes refit the torques alone.
- On short_junction, 4 poses, long-link arm, ideal plant, all three probes (seed 0; distances through the nodes' true poses): 117 probes and about 24,000 probe frames; the pair shift moves candidates from a median 0.104 m to 0.058 m from the walls and left no candidate in 44 of 114 events (since December 2026 such a probe is not used and the end keeps its own answer); 2 shifts, from 0.114 m to 0.085 m. With the mount force on, one end is probed (a bend). The 6-link arm probes no end on this route. One route; not a scored evaluation (no truth contact points are recorded in a run).

## Re-run with self-collision and the `src` pipeline

December 2026. The arm robots now collide with themselves, and the 6-link sweep folds into an accordion instead of the self-intersecting coil (CLAUDE.md, arm robot). Every recording was made again on this model with the earlier commands (`record.py`; suffix -02, the earlier ones -01) and evaluated with `evaluate.py --calibrate-d1`, as before. The probes and the mount force were scored through the code in `src` (`src_probe.py`, below), not through the study's `probe.py`.

### 6-link arm: detection and localization

Methods recordings, test split; M2p+M4 pooled over the intermediate and distal classes:

| Plant | D1 threshold (calibrated) | Touching ends | D1 recall | D2 recall | M2p+M4 resolved | M2p+M4 covered |
|---|---|---|---|---|---|---|
| ideal, -01 | 0.4 | 1008 | 0.953 | 0.973 | 0.998 | 0.982 |
| ideal, -02 | 0.1 | 1333 | 0.785 | 0.953 | 0.986 | 0.886 |
| xm430_pid, -01 | 1.8 | 1019 | 0.926 | 0.968 | 0.997 | 0.989 |
| xm430_pid, -02 | 1.4 | 1312 | 0.871 | 0.942 | 0.949 | 0.945 |

- The accordion reaches farther from the mount than the coil (about 0.30 m against 0.16 m), so more target ends touch a wall: about 30% more on both plants. The added ends are mostly ones that time out or settle while touching (ideal: 491 timeouts touching against 268, 134 settled against 39), which D1 detects less often. `contact_pr.py` shows the same drop for the run's detector (recall 0.76 to 0.54; CLAUDE.md).
- The geometry recordings (ideal, friction, xm430, xm430_pid, latency, two randomized seeds; 63 plant and map pairs) follow the same pattern: D1 recall falls on 56 pairs, by up to 0.22, and rises on 7, by up to 0.13; M2p+M4 covered per pair goes from 0.94 to 1.00 to 0.86 to 1.00.
- Link isolation (`link_isolation.py`, xm430_pid) improves: held-out exact link from 0.75 to 0.81 to 0.99 (methods) and 0.96 (geometry), with the threshold chosen on dev. The cause was not checked; the coil laid links over each other, which is one candidate.

### Long-link arm

The long-link recordings (ideal, xm430, xm430_pid) are bit-identical to -01, apart from the mount force column now recorded in every run: its targets never touched themselves. Its evaluations, link isolation and mount force results (`mount_force.py`, identical to the -ft-01 recordings) stand.

### Routes

`route.py` on the -05 run directories (6-link arm; the long-link routes are identical to the earlier ones):

| Split | Rule | Wall recall before | Wall recall after | Path ends correct before | Path ends correct after |
|---|---|---|---|---|---|
| dev | M1+ | 0.707 | 0.803 | 13 of 17 | 9 of 17 |
| dev | B_reach | 0.803 | 0.798 | 14 of 17 | 10 of 17 |
| test | M1+ | 0.738 | 0.837 | 6 of 12 | 6 of 12 |
| geometry | B_reach | 0.820 | 0.821 | 11 of 12 | 8 of 14 |

Wall precision of M1+ stays 0.997 to 1.000. The hull vertices gain recall because more sweep ends touch the walls. The path-end calls get worse: B_reach calls 3 open ends closed on dev (none before) and 4 on geometry, The cause was not checked. The path-end rules were set on the coil and have not been tuned again.

### The `src` pipeline on the geometry cases

`tools/analysis/contact_methods/src_probe.py` runs each geometry case through `navigator.observe`, as a run does, with `[arm] probes` and optionally `[arm] mount_force`, and scores each detected touching end against the simulator's contact points at the end (truth read every control step, used only to score): before is the end's own answer (`end_contacts`, with M4), after is the probe's points when a probe was used. Covered: every touching link has a candidate within 2 cm of one of its contact points; false: share of candidates more than 5 cm from every contact point.

It found two bugs in `src`, both fixed:

- M4 drew the sweep's footprints at the base pose of the current end. The base turns up to 0.02 rad during a long-link sweep, which moves a footprint at full reach by more than the 1 cm margin, so M4 removed wall points the arm had touched (14 of 80 in one narrow-tube sweep). Footprints are now placed by odometry in the sweep's first frame, as the study's M4 did ("M4 with odometry, and the momentum observer (D2)"). On narrow_tube_0 without probes, covered rose from 0.73 to 1.00.
- A probe that kept none of the candidates was marked used, replacing the end's answer with nothing (4 of the 10 probes on the 6-link arm). Such a probe is now not used.

Results with both fixes (all geometry cases, all three probes):

| Robot, plant | Setup | Ends | Covered | False | Probe frames per sweep frame |
|---|---|---|---|---|---|
| long-link, ideal | no probes | 1166 | 0.860 | 0.340 | 0 |
| long-link, ideal | probes | 1157 | 0.804 to 0.803 | 0.336 to 0.279 | 0.72 |
| long-link, ideal | mount force and probes | 1166 | 0.840 | 0.133 | 0.001 |
| long-link, xm430_pid | no probes | 1164 | 0.819 | 0.331 | 0 |
| long-link, xm430_pid | probes | 1176 | 0.692 to 0.683 | 0.277 to 0.198 | 0.63 |
| long-link, xm430_pid | mount force and probes | 1164 | 0.749 | 0.167 to 0.164 | 0.010 |
| 6-link, ideal | probes | 2783 | 0.839 | 0.076 | 0.006 |
| 6-link, xm430_pid | probes | 2821 | 0.873 to 0.872 | 0.038 to 0.039 | 0.000 |

- Before the second fix the long-link probes kept no candidate in 37 of 492 used probes (ideal) and 76 of 405 (xm430_pid), and probing lowered covered from 0.804 to 0.790 and from 0.692 to 0.631.
- The mount force halves the false share for 0.1 to 1% more frames; the probes cut it by 17% (ideal) and 29% (xm430_pid) for 63 to 72% more frames, at about the same coverage. The pair shift does most of it: on xm430_pid its used probes go from 0.411 to 0.136 false. 31 (ideal) and 64 (xm430_pid) pair shifts keep no candidate and are not used.
- The covered share before probing differs between runs with and without probes (0.804 against 0.860): a probe pushes the base, and the rest of the sweep touches other places.
- The 6-link arm's ends are narrow (median extent 1 cm or less), so the dispatch rarely probes (about 10 of 2800 ends).

