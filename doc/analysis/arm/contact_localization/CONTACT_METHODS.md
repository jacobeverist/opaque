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

R-numbers refer to [CONTACT_LOCALIZATION_LITERATURE.md](CONTACT_LOCALIZATION_LITERATURE.md). The cited methods assume a measured joint-torque residual. Here the residual is the servo-law torque `clip(kp·(command − angle), ±τmax) − damping·velocity`, from encoders and commands, or the simulated `arm_efforts()`. That substitution is this project's adaptation. It holds for P-only position servos with known gains in a simulator without gravity, and it does not hold for an integral term or for raw motor current.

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
