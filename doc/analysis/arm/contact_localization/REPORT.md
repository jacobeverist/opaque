# Arm stalls versus actual wall contacts

## Finding

**The declared stall events coincided with arm–wall collisions in these sweeps, but the mapper's rectangles ahead of the arm tip often did not overlap the actual collision locations.** All 290 declarations coincided with active-arm wall contact. However, 112/290 declarations (38.6%) involved only intermediate links, and the median distance from the proposed tip-ahead rectangle to the nearest recorded contact point was **11.8 cm**.

The existing boundary clipping removed **167/290 cues (57.6%)** entirely. It reduced some misplaced markings, but did not make every retained cue a reliable wall-location measurement.

## What is detected, and where is the obstacle mark placed?

“Contact during a sweep” and “contact at the tip” are **not two separate sensing mechanisms**. A sweep is a sequence of commanded arm postures. During that motion, the controller can declare a stall from joint measurements. The mapper then uses the swept arm's tip pose to place an obstacle cue; the stall signal itself does not identify the colliding link or contact point.

The current process is:

1. **Command a sweep target.** `Sweep` sends desired joint angles and reads measured angles and absolute command errors.
2. **Declare a stall event from joint motion and error.** At the study's 60 Hz control rate, `JointContactDetector` requires five consecutive frames in which no arm joint moves more than 0.002 rad per frame and at least one joint's absolute command error exceeds 0.3 rad. The check spans both arms' joint arrays; it does not estimate which link is touching a wall. `Sweep` reports this as a `CONTACT` outcome and ends that target.
3. **Compute the swept arm's tip pose from proprioception.** The contact callback records `ArmBody.tip(face)`: the distal endpoint and heading of the front or back arm being swept. This is a kinematic location, **not a measured contact location**.
4. **Propose an obstacle rectangle ahead of that tip.** `LocalMaps.add_contact` uses `obstacle_quad` to extend a rectangle along the distal link's heading. For this model it extends 15 cm beyond the tip and 7.5 cm to either side. The same placement rule is used regardless of which link actually collided.
5. **Clip the proposed rectangle to the local-map boundary.** After accumulating the sweep footprints, `LocalMaps` retains only rectangle pixels allowed by its computed boundary mask. A stall event may therefore contribute some obstacle pixels or none.

**Separately, for evaluation only**, MuJoCo supplies the actual colliding link, wall and contact points. Those labels are compared with the declared events and proposed/retained marks; they are not inputs to the controller or mapper.

| Term in this report | Meaning |
|---|---|
| Declared sweep contact / stall event | A joint-motion-and-error condition reported as `CONTACT`; not a contact-point measurement. |
| Actual wall contact | A native MuJoCo collision between a wall and an arm link, at the recorded collision point(s). |
| Arm tip | The distal endpoint of link 5, computed from measured joint angles. |
| Distal-link contact | The wall touches some part of link 5; it may touch its side or proximal end, **not necessarily its tip**. |
| Proposed tip-ahead rectangle | The mapper's candidate obstacle region ahead of the computed tip. |
| Retained obstacle pixels | The part of that candidate region that survives boundary clipping. |

For example, link 2 can touch a junction corner while links 3–5 extend beyond it. The controller may correctly declare a stall, yet the rectangle ahead of link 5's tip may be far from the corner. Conversely, contact involving link 5 does not establish that the wall touches the endpoint used to position the rectangle.

Thus this study asks two separate questions: **did a declared stall coincide with a real wall collision, and did the mapper place its obstacle cue near that collision?** It does not assume that every sweep collision occurs at the tip, and it does not classify events as true endpoint contacts merely because link 5 was involved.

## Revision and scope

Used the latest `jacobeverist/opaque` **main revision at task start**, verified directly from GitHub:

- Upstream revision: [`4bf503d69be9e781e5299fb2329907d69999956e`](https://github.com/jacobeverist/opaque/commit/4bf503d69be9e781e5299fb2329907d69999956e), merge of PR #70, `sim-realism`.
- Analysis additions are committed separately in the retained repository; upstream controller, detector, simulator and mapping sources are unchanged.
- Python 3.14.4; MuJoCo 4.1.0. These are the recorded runtime versions, not a claim to reproduce the repository lockfile environment.

The older suggested paths have moved: the current arm implementations are under `src/darkmapper/robots/arm/`; obstacle rasterization is in `perception/local_maps.py`.

Ran **10 sweeps, 840 targets and 47,932 control frames**: front then back arm at each of four wall-map poses, plus front/back no-wall controls. Each sweep used the existing 84-target, 15° fan with progressive unfolding. The model has six 15 cm links per arm, ideal actuators, 60 Hz control, 240 Hz physics, default 0.02-per-metre odometry noise, and seed 0. No parameter tuning or controller changes were made.

| Case | Map | Base start `(x,y,yaw)` |
|---|---|---|
| straight_mid | short_dead_end.txt | (1.0, 0, 0) |
| straight_near_end | short_dead_end.txt | (1.5, 0, 0) |
| junction_approach | short_junction.txt | (2.0, 0, 0) |
| junction_mouth | short_junction.txt | (2.4, 0, 0) |
| no_wall_control | No walls | (0, 0, 0) |

The two straight poses produced effectively translated side-wall interactions, not independent evidence about dead-end contact. Front/back sweeps within a case were sequential, without resetting the robot.

## Event detection

A target is labelled wall-contact-positive when a swept-arm link contacts a wall in any of its final five control endpoints, matching the current repository's contact-evaluation convention. The window does not cross target boundaries.

| Measure | Result |
|---|---:|
| Declared contacts | 290 |
| Declarations with active-arm wall contact | 290/290 |
| False declarations under this endpoint-window definition | 0 |
| Wall-positive target ends | 387 |
| Detected wall-positive target ends | 290/387 = **74.9%** |
| Wall-positive ends without declaration | 97: 79 timeouts, 18 settled |
| No-wall-control declarations | 0/168 targets |

All declarations had contacts at the exact declaration endpoint; none needed the earlier frames of the matching window. Per-run recall ranged from 69.2% to 76.0%.

Median time from the **first active-arm contact within the target** to declaration was **0.833 s**, ranging from 0.400 to 1.417 s. This is not a causal sensor reaction time: contacts can occur while the arm is moving and folding, before the detector's stopped-with-error condition holds. Target-end recall is likewise not recall of every physical contact episode.

## Contact-location discrepancy

All distances below are planar and use the nearest native MuJoCo contact point among simultaneous active-arm contacts at the declaration endpoint. They are deliberately optimistic nearest-point distances, not maximum error or a match to a single uniquely inferred physical contact.

| Across 290 declared events | Median | Maximum |
|---|---:|---:|
| Mapped tip to contact | **14.2 cm** | 30.3 cm |
| Whole proposed rectangle to contact | **11.8 cm** | 17.7 cm |
| Rectangle centroid to contact | **21.3 cm** | 26.8 cm |

Only **62/290** proposed rectangles reached a contact point within 1 mm. **120/290** came within 2.5 cm; the same 120 were within 5 cm.

Intermediate-link cases explain an important part of the discrepancy:

| Latest contact geometry | Events | Median tip–contact distance | Median rectangle–contact gap |
|---|---:|---:|---:|
| Includes distal link 5 | 178 | 1.88 cm | 0.96 cm |
| Intermediate links only | 112 | 15.44 cm | 15.42 cm |

These categories come from simulator collision labels, not from the stall detector. “Includes distal link 5” means at least one contact involved that link; other links may also have been touching. “Intermediate links only” means no recorded contact involved link 5. Neither category establishes whether the distal endpoint itself touched a wall. The distal-link group also contains large errors when that link is folded back.

A representative junction failure is `junction_approach:front:70`: link 2 contacts the junction corner (`wall0_5;wall0_6`), while the tip is 30.3 cm from the contact and its proposed rectangle misses it by 17.7 cm. The largest-miss figure shows this configuration and other distinct cases.

## What actually survives into the local obstacle map?

I used the existing `LocalMaps` footprint accumulation, final boundary computation and obstacle clipping, rather than treating every proposed rectangle as a committed obstacle.

- **123/290 events retain pixels; 167 retain none.** Only 3/112 intermediate-only events retain pixels, versus 120/178 events that include distal-link contact.
- Among the **123 retained events only**, median nearest retained-pixel-centre distance to the matched contact is **2.59 cm**, maximum **22.36 cm**. This conditional result must not be reported as overall event-location accuracy.
- Deduplicating pixels within each local map gives **192 retained pixel centres** across the eight wall sweeps. Of these, **23 (12.0%)** are over 5 cm from every actual wall-box polygon; the largest wall gap is **15 cm**, at the junction approach.
- The three retained intermediate-only junction cues place pixels inside the open branch, away from the corner that actually stopped the arm. This is a concrete false-obstacle-location mechanism even though the contact declaration itself is correct.

The grid is preserved exactly: its `pixel_size` parameter is 0.05 m, but the current legacy coordinate implementation gives **0.025 m centre spacing**. These are pixel-centre distances; they do not include half-cell uncertainty.

## Implication for the global map

**A stall event is useful as evidence that some part of the arm is constrained; it does not, by itself, justify placing the responsible wall ahead of the arm tip.** In these cases, events involving the distal link often yield useful near-wall pixels, while intermediate-link-only events frequently yield discarded marks or, at the junction, misplaced surviving marks. This distinction concerns the mapper's placement rule, not a separate type of contact sensor.

The results support treating tip-ahead cues as uncertain or conditional on further contact localization. They do **not** yet justify a deployable proprioceptive rule that identifies the colliding link: the link classifications used here are simulator truth for evaluation only. Global-map registration, topology, and downstream contour quality were not run or scored.

## Truth separation and validation

`Sweep` and `ArmBody` receive a sensor-only adapter that denies access to contact labels, contact points, model data, true base pose and true link poses. The evaluator separately reads native MuJoCo contact pairs/points. No geometry-intersection approximation was needed.

Contacts were refreshed with `mj_forward` at control endpoints to align them with the logged state. A numerical test verified that this observation step did not change the integrated trajectory. Maximum base translation from a sweep's frozen node anchor was 1.17 cm; maximum mapped-tip versus true-tip discrepancy was 2.27 cm, much smaller than the worst contact-localization errors. The frozen observation-start frame matches the existing local observation convention.

**31 tests passed**: 25 existing simulator/skill tests and six evaluator checks. Native link labels matched the repository contact API at every endpoint. All 12 full-frame trace arrays were byte-identical across repeated runs in the recorded environment. The workbook reopened without spreadsheet error values.

Limits: one seed, default ideal actuators and frictionless walls, two map geometries, endpoint rather than every-physics-substep contact logging, repeated correlated targets, no hardware validation and no global-map evaluation. No confidence interval over independent trials is claimed.

## Files and reproduction

All links below are relative to this report's folder.

- [contact_events.xlsx](contact_events.xlsx) — nine sheets: summary, all events, all targets, native event contact pairs, command/actual/error per event joint, retained event pixels, unique-pixel scores, runs, and metric dictionary.
- [contact_location_overlays.png](contact_location_overlays.png) — wall geometry, swept free space, native contacts, proposed rectangles and retained local-map pixels.
- [contact_displacement.png](contact_displacement.png) — localization error versus geometry and within-target timing.
- [largest_contact_misses.png](largest_contact_misses.png) — actual link configurations illustrating misplaced tip cues.
- [sweep_traces.npz](sweep_traces.npz) — full-frame sensor, command and evaluation-state arrays; approximately 23 MB.
- [contact_geometry.jsonl.gz](contact_geometry.jsonl.gz) — all native endpoint contact points, link/wall identifiers and signed gaps.
- [local_maps.npz](local_maps.npz) — occupancy, sweep, boundary and obstacle rasters with anchors for all ten sweeps.
- [run_manifest.json](run_manifest.json) — exact source revision, source hashes, runtime versions, configuration and model parameters.
- [analysis_summary.json](analysis_summary.json) — machine-readable per-run target-end scores.
- [CONTACT_LOCALIZATION_README.md](../../../../tools/analysis/CONTACT_LOCALIZATION_README.md) — reproduction commands and complete data schema.
- [contact_localization.py](../../../../tools/analysis/contact_localization.py) — reproducible analysis script.
- [contact_localization_config.json](../../../../tools/analysis/contact_localization_config.json) — sweep configuration.
- [contact_localization_requirements.txt](../../../../tools/analysis/contact_localization_requirements.txt) — pinned dependencies.
- [test_contact_localization.py](../../../../tools/analysis/test_contact_localization.py) — evaluator validation tests.
