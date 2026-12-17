# Contact methods: identifiers, sources and how they work

As of 2026-12-17.

Twenty-two contact methods have been built or considered for the arm robot. Two run in `src` today; the rest are evaluated offline in `tools/analysis/contact_methods/`. Results and run names are in [CONTACT_METHODS.md](CONTACT_METHODS.md). R-numbers refer to [CONTACT_LOCALIZATION_LITERATURE.md](CONTACT_LOCALIZATION_LITERATURE.md).

## Summary

| Identifier | Name | Source | Answers | Status |
|---|---|---|---|---|
| M0 | Tip-ahead stall cue | This repository (`JointContactDetector`, `obstacle_quad`) | Detection, point | In src |
| B_free | Self-occupancy only | Everist 2015, §2.2 | Wall or frontier | In src |
| B_reach | Reach-limited free space | This project, from Everist 2015, §2.2 | Wall or frontier | Evaluated in tools |
| D1 | Residual threshold at rest | Haddadin et al. 2017, §III (R1) | Detection | Evaluated in tools |
| D2 | Generalized-momentum observer | Haddadin et al. 2017, §III-C, eqs. 29–31 (R1) | Detection | Evaluated in tools |
| M1 | Residual-index link isolation | Haddadin et al. 2017, §IV-B, eqs. 57–58 (R1) | Link | Evaluated in tools |
| M1+ | M1 plus the next link out | This project, adapting M1 | Link | Evaluated in tools |
| M2 | Torque-consistent contact-point search | Popov et al. 2021, eqs. 1 and 4 (R8) | Point | Evaluated in tools |
| M2e | M2 on the effort reading | As M2 | Point | Evaluated in tools |
| M2o | M2 on the momentum-observer residual | As M2 and D2 | Point | Evaluated in tools |
| M2f | M2 with a friction cone | Pang et al. 2021, eqs. 1–2 (R7) | Point | Evaluated in tools |
| M2p | Two-contact fit | Popov et al. 2021 (R8); Pang et al. 2021 (R7) | Two points | Evaluated in tools |
| M3 | Velocity-constraint localization | Wang et al. 2020, §IV, eqs. 5–9 (R9) | Point | Not built |
| M4 | Free-space consistency filter | Everist 2015, §2.2 | Filter on points | Evaluated in tools |
| Probe | Fixed-offset joint probes | Lee & Park 2014 (R10); Pang et al. 2021 (R7) | Point | Gate failed |
| T3 | Bend into the contact | Lee & Park 2014 (R10) | Point | Gate failed |
| T4 | Base shift and re-touch | Lee & Park 2014 (R10) | Point on link 0 | Gate failed |
| Dispatch | Link first, then a sub-task per link | This project; counting rule from R1, R7 | Point, two points | Gate failed |
| Sequential | Sequential arrival | Manuelli & Tedrake 2016 (R5); Han & Kim 2023, 2025 (R6, R13) | Two points | Gate failed |
| Mount F | Force sensor at the arm mount | Buondonno & De Luca 2016 (R3); Iskandar et al. 2021 (R4) | Point, two points | Gate passed, tools only |
| Labels | Wall labels on hull vertices (B_reach\|M2, M1, M1+, B_reach\|M1+) | This project, Stage 4 | Wall or frontier | Evaluated in tools |
| Ends | Path-end rules and `contact_blocked` | This project, Stage 4 and plan stage D | Closed or open end | Gate failed |

"Evaluated in tools" means scored offline on recordings or bounded routes, with no change to mapping. A gate is the pass criterion set before the held-out score.

Model note (December 2026): every recording and route in this study was made before the arm robots collided with themselves. The links then passed through each other and through the base, and the 6-link sweep folded into a coil that intersects itself in 56 of its 84 front targets. The robot now collides with itself and the 6-link sweep folds into an accordion (`behaviors._reach`). The recordings and routes were re-run on the new model: "Re-run with self-collision and the `src` pipeline" in CONTACT_METHODS.md gives the changes; the tables in the earlier sections are from the old model. The long-link geometry recordings are unchanged (bit-identical sensors), so its results stand.

## Torque input and contact detection

Every method after M0 starts from an estimate of the external joint torque on the swept arm, called the residual. The cited papers assume a measured joint torque. This robot has position servos, so the residual comes from one of three sources, and the choice is this project's adaptation.

| Torque source | How it is computed | Holds when |
|---|---|---|
| Servo law | `tau_ext = -(clip(kp·(command − angle), ±τmax) − damping·velocity)`, from commands and encoders | P-only servo with known gains |
| PID replica | `methods.servo_act` re-runs the servo's PID (with `ki`) from commands and measured angles, integral reset at each sweep | The servo's gains, including `ki`, are known |
| Current reading | Present Current times the torque constant (4.1/2.3 N m/A), 2.69 mA per count; the M2e track | Any servo that reports current |

On the `xm430_pid` plant the P-only law gives no usable torque, because the integral winds up at a wall. The replica and the current reading both keep M2 within about 0.03 of the P-servo results.

### M0: tip-ahead stall cue

Source: this repository, `JointContactDetector` and `obstacle_quad`.

During a sweep each joint is commanded toward a target. When some joint's error exceeds 0.3 rad while the arm is stopped, the target ends as a contact. The contact is then placed as a quad just ahead of the arm's tip. It is the detector the robot runs today.

Held-out recall is 0.695 on the ideal plant, with no false alarms. The quad covers the true contact in 0.67 of distal events and 0.01 of contacts on inner links, because the wall often touches a link behind the tip.

### D1: residual threshold at rest

Source: Haddadin, De Luca & Albu-Schäffer 2017, §III (R1).

At each target end, D1 checks that the swept arm moves slower than 0.12 rad/s. It then declares a contact when some joint's residual stays above a threshold in each of the last 5 frames. The threshold is the smallest multiple of 0.1 N m above the largest static torque in the no-wall dev runs (0.4 N m ideal, 0.1 N m xm430).

It is a quasi-static stand-in for the paper's observer: at rest the residual is the external torque, but in motion it also contains the torque that accelerates the arm. Held-out recall is 0.953 on the ideal plant with no false alarms.

### D2: generalized-momentum observer

Source: Haddadin et al. 2017, §III-C, eqs. 29–31 (R1).

```math
r = K \left( p(t) - p(0) - \int_0^t \left( \tau_{act} + \tau_{passive} - b + \dot M \dot q + r \right) dt \right), \quad p = M(q)\,\dot q
```

The observer compares the arm's momentum p with the momentum the actuator and model forces would produce. The difference r is a first-order filtered estimate of the external torque, valid during motion. M(q), the bias forces b and the damping come from the robot's own MuJoCo model without walls (`methods.momentum_residual`). Velocities are backward differences; K is 20 per second.

D2 declares a contact when some joint's |r| stays above its threshold (0.2 N m ideal, 0.4 N m xm430) through the last 5 frames, with no rest condition. Held-out recall is 0.973 on the ideal plant. Its 16 false alarms there are contacts reported 1 to 2 frames late because of the filter lag. On hardware M, the bias forces and the damping would need identification.

## Link isolation

### M1: residual-index link isolation

Source: Haddadin, De Luca & Albu-Schäffer 2017, §IV-B, eqs. 57–58 (R1).

A force on link k produces torque only at joints 0 to k, because joints beyond k do not lie between the force and the base. M1 therefore names the contacting link as the last joint whose residual magnitude exceeds 0.05 N m. On the current reading the torque per joint is its smallest magnitude over the rest window, with the last frame's sign.

With several contacts it names the outermost one. It can name a link too close to the base when the outer contact's force line passes near a joint, so that joint's torque falls under the threshold.

| Plant, arm | Exact link | Link in {M1, M1+1} |
|---|---:|---:|
| xm430 P servo, 6-link, held-out | 0.902 | 0.988 |
| xm430_pid, 6-link, current, held-out | 0.796 | 0.981 |
| xm430_pid, long-link, current, geometry | 0.996 | 0.996 |
| ideal, long-link, current, geometry | 1.000 | 1.000 |

### M1+: M1 and the next link out

Source: this project's adaptation of M1.

M1's errors on the 6-link arm are almost all one link too close to the base. M1+ takes the set {M1, M1 + 1}, which holds the outermost contacting link in 0.98 of events on every plant. It is used by the wall-label consumer, which labels the surface of both links.

## Contact point location

### M2: torque-consistent contact-point search

Source: Popov, Klimchik & Pashkevich 2021, eqs. 1 and 4 (R8).

A point contact at p on the arm with a force f along the surface normal n gives the joint torque below. J_p is the Jacobian of p, and f is a scalar that must be compressive.

```math
\tau_{ext} = J_p^{T} n \, f, \quad f \ge 0
```

M2 samples every link's sides and end caps every 1 cm, with corner normals every 10° across each right-angle corner. For each sample it solves the one-unknown least-squares fit for f and keeps the samples whose fit residual is within 0.02 N m of the best and under a 0.1 N m floor, with f at least 0.5 N. The kept samples are the candidate set. A sample whose force line passes within 1 mm of every loaded joint is dropped, because its force is unbounded.

When no sample fits, M2 reports no answer instead of a point. On the ideal 6-link plant it resolves 0.955 of held-out events and covers the true contact (a candidate within 2 cm) in 0.976 to 0.993 of them, with a median candidate spread under 1 mm. On the long-link arm it resolves about 0.64 of events, because about 40% touch both links.

### M2e: M2 on the effort reading

Same fit, with the torque from `arm_efforts()` (the simulated current) instead of the servo law. On the `xm430_pid` plant it needs no servo gains and matches the PID replica within 0.01.

### M2o: M2 on the momentum-observer residual

Same fit, with the D2 residual r. It also covers events where the arm is still moving at the target end, which D1 and the static residual cannot use. Coverage stays at 0.95 to 1.00 over the 27 geometry cases.

### M2f: M2 with a friction cone

Source: Pang, Umenberger & Tedrake 2021, eqs. 1–2 (R7).

With wall friction the contact force can have a tangential part up to μ times the normal part. M2f fits a force inside that cone (μ = 1) instead of along the normal. Under wall friction 0.5 it resolves 0.961 of events against M2's 0.901, with wider sets (90th percentile 12 cm against 2 cm), because a cone admits more points.

### M2p: two-contact fit

Sources: Popov et al. 2021 (R8) for several minima of the residual; Pang et al. 2021 (R7) for non-unique solutions.

M2p runs where M2o has no answer. For every pair of samples at least 3 cm apart it solves the 2 × 2 least-squares fit for two compressive forces. It keeps pairs with both forces at least 0.5 N and a residual within 0.02 N m of the best pair and under the floor.

It places one contact in about 93% of the events it adds and both contacts in about 70% of two-link events. Its sets are wide (median 16 cm) and about a third of their points are false, because two forces explain a few joint torques too easily. On the long-link arm, with two joints, every pair fits exactly, and the pair sets spread over about 0.73 m.

### M3: velocity-constraint localization (not built)

Source: Wang, Bhatia, Mason & Johnson 2020, §IV, eqs. 5–9 (R9).

A link pressed against a fixed point can only move in ways that keep the contact point's normal velocity at zero. From joint velocities alone, each frame of sliding motion gives one linear constraint on the contact's place on a known link. It needs no torque. The paper assumes the link is known and that the arm keeps moving. It was not built because M2 passed its gate in Stage 2.

## Free-space filter and baselines

### M4: free-space consistency filter

Source: Everist 2015 dissertation, §2.2.

Space the robot's body has occupied is free, so no wall can lie there. M4 keeps every sampled footprint rectangle of a sweep (base and both arms), each placed at its frame's odometry pose relative to the sweep start. It drops a candidate point that lies at least 1 cm inside any rectangle. The margin must be below half a link width (1.875 cm), since no point lies farther inside a link.

It removes about 60% of M2's wrong sets and about 1.3% of its correct ones over the geometry cases. It matters more for M0's quads, about 20% of which lie in swept space, and for whole-link surfaces in M1 and M1+, where it removes the side of the link that swept through free space.

### B_free: self-occupancy only

Source: Everist 2015 dissertation, §2.2, pp. 16–28 (boundaries are walls or frontiers, p. 24).

The mapper's own model: a node's map is the union of its footprints, and the hull boundary is either wall or frontier with no way to tell which. Every other labelling rule is compared against it.

### B_reach: reach-limited free space

Source: this project's rule, from the same dissertation section.

A hull vertex of the swept arm's node is labelled wall when it lies nearer the arm's mount than 0.8 m (reach 0.9 m minus a 0.1 m margin, `route.REACH_MARGIN`). The sweep fans the arm over every heading on its side, so free space that ends well inside reach ended because something blocked the arm. Vertices near the edge of reach stay frontier. Held-out hull-vertex F1 is 0.771 on the 6-link arm and 0.662 on the long-link arm.

## Methods for the contacts M2 cannot place

These target the long-link arm, whose two joints per arm give two torques per reading. A count rule frames them. N readings of m loaded joints give N·m equations, and C frictionless contacts need 2C unknowns per reading (place and force). One reading places the contacts only when m ≥ 2C. A link-0 contact loads one joint (m = 1), and a pair of contacts on a two-joint arm needs m = 4.

### Probe: fixed-offset joint probes

Sources: Lee & Park 2014 (R10), a contact with a fixed obstacle persists under small motion; Pang, Umenberger & Tedrake 2021 (R7), an active test separates hypotheses if no new contact appears.

After a target end that D1 declares and no single contact explains, the arm moves to four offsets (±0.1 rad on the first joint, ±0.1 rad on the last), holding each until the joints stop. Candidates must stay consistent across the configurations, and samples the arm swept through are dropped. Gate failed: long-link single-contact resolution stayed at 0.55, pair sets stayed about 0.8 m wide, and the probes cost 26–37% of the sweep's frames. Each new configuration adds two equations and two new forces, so it adds no constraint.

### T3: bend into the contact

Source: Lee & Park 2014 (R10), through the toy problem (`toy_probe.py`).

With the arm straight, the two joint torques are proportional for every place on link 1, so one reading cannot place the contact. T3 commands the loaded link's joint 0.2 rad further into the contact, which makes the fit well conditioned. Gate failed: it applied to 3 to 7 events, because a straight link pressing at the torque limit cannot bend further, and on the PID plant it kept the contact in 1 of 7.

### T4: base shift and re-touch

Source: Lee & Park 2014 (R10).

A link-0 contact loads only joint 0, so one reading leaves the whole 0.45 m link. T4 backs joint 0 off, moves the base 5 cm away from the wall by odometry, and re-touches. The link touches the same wall point from both base poses, so the two link lines cross at the contact. On the ideal plant it narrows the set from 0.45 m to 0.15 m and keeps the contact in all 49 events. Gate failed on the PID plant: 0.533 covered, because some shifts touch another link below the PID plant's higher D1 threshold (1.3 N m).

### Dispatch: link first, then a sub-task per link

Source: this project; the counting rule above, from R1 and R7.

M1 routes each detected end. A single-contact answer wider than 5 cm on link 0 gets T4. A two-contact answer wider than 5 cm with m < 4 gets a pair shift: the base moves 5 cm sideways, the target re-touches, and a pair is kept when the same two samples form a kept pair again and each stays on its wall line. Everything else keeps M2 or M2p. Gate failed: the pair shift kept both contacts in 0.878 (ideal) and 0.643 (PID) and nearly doubled the sweep's frames.

### Sequential arrival

Sources: Manuelli & Tedrake 2016 (R5); Han & Kim 2023 and 2025 (R6, R13).

If contacts arrive one at a time, the first can be placed by the single fit at its onset frame, while it is alone. The end's pair answer is then limited to pairs with one sample on that contact's link and wall line. It needs no extra motion. Gate failed: on this arm both contacts usually start in the same frame (only 21% are 6 or more frames apart), and coverage fell from 1.0 to 0.13 (ideal) and 0.28 (PID).

### Mount F: force sensor at the arm mount

Sources: Buondonno & De Luca 2016 (R3); Iskandar et al. 2021 (R4).

A force sensor between the base and each arm reads the total wall force on that arm. In the plane it adds two equations (fx, fy); its moment duplicates joint 0's torque. For a contact at point p with normal n and force f, the rows added to the fit are:

```math
\begin{bmatrix} \tau_{ext} \\ \ell \, F_{mount} \end{bmatrix} = \begin{bmatrix} J_p^{T} n \\ -\ell \, n \end{bmatrix} f
```

The force rows are scaled by a length ℓ so they compare with torques in N m (0.05 m on the ideal plant, 0.02 m on PID, chosen leave-one-map-out). The analysis simulates the sensor as minus link 0's `cfrc_int` force, with 0.1 N noise per component (a guess).

Gate passed on both long-link plants. Link-0 contacts are placed from one reading (covered 1.000, median extent 0). Pairs stay covered (0.925 ideal, 0.955 PID) while false candidates fall from 0.70 to about 0.43. Contacts on link 1 are better left to the torques. Not tested: the 6-link arm, sensor bias or drift, and wall friction. On hardware it is a force/torque sensor under each arm mount that reads at least the two in-plane force components.

## Consumers: wall labels and path ends

A consumer turns contacts into something the mapper uses. Both consumers below run in `tools/analysis/contact_methods/route.py` on bounded routes. The mapper in `src` does not read them.

### Labels: wall labels on hull vertices

Source: this project (Stage 4), with M1 from Haddadin et al. 2017 (R1) and M4 from Everist 2015.

Each rule labels a node's hull vertex wall or frontier, scored against vertices within 5 cm of a true wall:
- M2: wall when within 5 cm of an M2 candidate point.
- M1: wall when within 5 cm of the surface of the link M1 names, after M4 removes the surface inside swept free space.
- M1+: the same, with the surfaces of links M1 and M1 + 1.
- B_reach|M2 and B_reach|M1+: wall by either rule.

| Arm | B_reach | M2 | M1+ | B_reach\|M2 | B_reach\|M1+ |
|---|---:|---:|---:|---:|---:|
| 6-link, held-out F1 | 0.771 | 0.690 | 0.849 | 0.834 | 0.850 |
| Long-link, held-out F1 | 0.662 | 0.304 | 0.797 | 0.759 | 0.783 |

M1+ has held-out wall precision 1.000 on both arms. Its only false walls on dev are in the short_junction side branch, where the contacted link's surface reaches into the branch (dev precision 0.938 long-link, 0.988 six-link).

### Ends: path-end rules and contact_blocked

Source: this project (Stage 4 and plan stage D).

A path end is called closed when its window (0.4 m ahead, 0.15 m to the side) holds a wall vertex ("any") or holds only wall vertices ("all"). Truth is the free extent beyond the end, the longest free-space path from it: closed under 0.3 m, open from 0.8 m. On held-out curve_junction the "any" rule calls 5 to 6 of the 12 open ends closed under every labelling rule, and "all" calls no end closed.

The `[arm] contact_blocked` opt-in set `obs.blocked` when the corridor ahead of the mount was all wall. It saved no drives, because a drive stalls at the dead end at the same stop where the sweep first calls it closed, so it was not kept.

A rule not yet built: call an end open when a continuous run of frontier vertices across the window is at least the tube width (about 0.3 m).

## References

- Everist, J. "Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments." PhD dissertation, University of Southern California, 2015. Repository: `doc/Everist_Dissertation_2015.pdf`.
- R1: Haddadin, S., De Luca, A. and Albu-Schäffer, A. "Robot Collisions: A Survey on Detection, Isolation, and Identification." IEEE Transactions on Robotics 33(6), 2017, pp. 1292–1312.
- R3: Buondonno, G. and De Luca, A. "Combining Real and Virtual Sensors for Measuring Interaction Forces and Moments Acting on a Robot." IROS 2016, pp. 794–800.
- R4: Iskandar, M., Eiberger, O., Albu-Schäffer, A., De Luca, A. and Dietrich, A. "Collision Detection, Identification, and Localization on the DLR SARA Robot with Sensing Redundancy." ICRA 2021, pp. 3111–3117.
- R5: Manuelli, L. and Tedrake, R. "Localizing External Contact Using Proprioceptive Sensors: The Contact Particle Filter." IROS 2016, pp. 5062–5069.
- R6: Han, S. W. and Kim, M. J. "Proprioceptive Sensor-Based Simultaneous Multi-Contact Point Localization and Force Identification for Robotic Arms." ICRA 2023, pp. 12099–12105.
- R7: Pang, T., Umenberger, J. and Tedrake, R. "Identifying External Contacts from Joint Torque Measurements on Serial Robotic Arms and Its Limitations." ICRA 2021, pp. 6476–6482.
- R8: Popov, D., Klimchik, A. and Pashkevich, A. "Real-Time Estimation of Multiple Potential Contact Locations and Forces." IEEE Robotics and Automation Letters 6(4), 2021, pp. 7025–7032.
- R9: Wang, S., Bhatia, A., Mason, M. T. and Johnson, A. M. "Contact Localization using Velocity Constraints." IROS 2020, pp. 7351–7358.
- R10: Lee, H. and Park, J. "An active sensing strategy for contact location without tactile sensors using robot geometry and kinematics." Autonomous Robots 36, 2014, pp. 109–121.
- R13: Han, S. W. and Kim, M. J. "CDM: Contact Diffusion Model for Multi-Contact Point Localization." ICRA 2025.
- ROBOTIS XM430-W350 e-Manual: control table (Position P/I/D Gain, addresses 84/82/80; Present Current, address 126, 2.69 mA per count).
