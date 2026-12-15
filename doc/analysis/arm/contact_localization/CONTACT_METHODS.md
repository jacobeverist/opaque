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
