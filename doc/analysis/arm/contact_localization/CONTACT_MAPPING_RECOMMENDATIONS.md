# What to implement next: proprioceptive contact in service of global mapping

**15 December 2026 · Research recommendations, not a completed implementation or new experiment**

Based on the [literature review](CONTACT_LOCALIZATION_LITERATURE.md), [assumption catalog](CONTACT_LOCALIZATION_ASSUMPTIONS.md), and [existing sweep evaluation](REPORT.md). R-numbers below refer to the review. Recommendations are proposed adaptations unless explicitly identified as existing results.

## 1. Recommendation in one sentence

**Start with an interpretable mapper that preserves swept-body free-space evidence and treats a detected obstruction as uncertain evidence about the contacting body region; add point localization only when it demonstrably improves the global map.**

The research objective is not necessarily to recover every contact force or an exact contact point at every instant. It is to reconstruct usable environmental shape and connectivity from the robot's own state and interactions. A useful test is:

> What is the least contact information needed to improve the self-occupancy map, its contours, and their alignment across observations?

That is different from choosing the survey's most accurate reported contact-point predictor. More detailed sensing can help, but it also adds modeling, calibration and deployment obligations.

## 2. What the existing results justify—and what they do not

In the existing limited simulation study, all **290 declared events** coincided with an active-arm wall collision. However, **112/290** involved intermediate links only, and the proposed tip-ahead rectangle had a median **11.8 cm** gap to the nearest actual contact. Target-end detection recall was **74.9%** under the study's specific definition.

This suggests that **the event-to-map interpretation is an immediate problem**, not just the detector. It does not establish reliable hardware detection: those trials used one seed, ideal actuators and frictionless walls, and did not score a global map. Nor does it establish that improving detector recall alone will improve mapping.

The accepted 2015 dissertation remains the methodological baseline for self-occupancy mapping, contour formation and global alignment. This plan adds contact evidence and tests its interaction with that baseline; it does not assume that global proprioceptive mapping must be invented from scratch.

## 3. Ranked implementation choices

| Priority | Candidate | Why it fits | Implementation difficulty / scientific difficulty |
|---|---|---|---|
| **1** | Compare current tip cues against a swept-body/free-space-only baseline | Isolates whether contact marks currently help or harm the map | Low for local replay; moderate for a controlled global comparison |
| **2** | Separate obstruction detection, contact hypotheses and map commitment | Removes the unjustified inference that a stall means a wall ahead of the tip | Low for event records and abstention; moderate for useful hypothesis management |
| **3** | Score candidate surface points using pre-stall motion | Uses existing angle/command histories and known planar geometry | Low–moderate to compute; substantial validation needed for unknown links/base motion |
| **4** | Short, safe, reversible probing actions | Can reveal whether competing contact explanations respond differently | Simple action sequence; harder safety, contact-switching and interpretation |
| **Conditional** | Grid search with calibrated torque/current-derived residuals | Interpretable way to reject points whose forces cannot explain joint loads | Moderate if signals/models are reliable; difficult if effort is inaccessible or poorly calibrated |
| **Later** | Small temporal candidate filter, then multiple-contact hypotheses | Adds memory without immediately building a large learned model | Moderate for one contact; high for switching/multiple contacts and uncertain base motion |
| **Not first** | Learned surface fields or diffusion localization | Relevant longer-term comparisons, not the smallest experiment | High data/transfer/evaluation burden; sensor prerequisites differ |

“Low difficulty” means a small, understandable software change—not guaranteed physical validity or a quick hardware integration.

### First: a baseline that does not invent an occupied point

Keep accumulating the robot's measured swept-body geometry. Under the rigid-body, stationary-environment model, space actually occupied by the robot is evidence against an external obstacle occupying the same space. Geometry/pose uncertainty requires conservative margins, and discrete samples must not be mistaken for a fully observed continuous sweep. Flexible or moving objects need additional caution.

Then compare:

1. Current swept-body mapping plus tip-ahead obstacle cues.
2. The same pipeline **without positive obstacle cues from stalls**.
3. Later, the same pipeline with uncertainty-aware contact evidence.

This is not a claim that a free-space-only map is sufficient. It tests whether the current positive cues add value. **The boundary of explored free space is not automatically a wall:** it can also be the limit of what the robot has explored.

### Second: represent what a stall actually establishes

Use separate event fields such as:

- An obstruction was detected, with a timestamp and detection confidence.
- Candidate contacting links/surface regions, possibly broad or unresolved.
- Whether motion/base estimates were informative enough to localize it.
- Whether the event warrants a positive map update, further inspection, or abstention.

Under the appropriate detection and environment assumptions, an unresolved event says roughly **“at least one of these candidate body regions was constrained,” not “all these regions are occupied.”** Assigning an occupied probability independently to every candidate would spread one ambiguous event into many invented obstacles.

A practical first version can retain candidates outside the occupancy raster and abstain from a positive update. A principled integration of alternative hypotheses into the map is a later step. Repeated events may add information, but correlated stalls must not be counted as independent confirmations.

### Third: a simple encoder-based candidate scorer

For each candidate point on each link surface:

1. Compute its estimated movement during the **moving interval before the stall**, using joint measurements and available base-motion estimates.
2. Ask whether that movement is compatible with contact against a stationary wall—for example, small velocity into/out of a smooth contacting surface while sliding remains possible.
3. Retain plausible candidates and their uncertainty rather than selecting one by default.

This borrows the interpretable velocity constraint in R9. **The published method assumes the contacting link is known.** Scoring every link and deciding between them is our proposed adaptation, not an already established solution.

Important limits:

- When the whole arm stops, almost every point has zero velocity; the test becomes uninformative.
- A stationary intermediate link can leave many points on it equally plausible.
- Corners/edges and deformed surfaces need care when defining the relevant surface normal.
- Unobserved base movement can produce the wrong point velocity.

Do not hard-reject candidates solely because of an uncertain base estimate. Report when the constraint fails to reduce the candidate region. Existing swept free-space evidence can provide consistency checks under the same stationary/rigid assumptions, but it must not be replaced by a known wall map.

### Fourth: brief active tests, not unrestricted exploration

If hardware limits and clearance permit, compare a small backoff with a small, reversible change in one joint or a short joint pattern. Observe measured—not merely commanded—motion and the change in obstruction evidence.

The goal is to answer a limited question, such as **“does this change rule out one of the two candidate links?”** It is not initially to estimate all contact forces. A movement may reduce one contact but create another; this is especially likely in a pipe. Safe force/travel limits are prerequisites, and a fully wedged configuration is not a suitable place to assume a harmless perturbation.

R7/R10 motivate active discrimination; R11 supplies a particularly relevant warning about switching between opposite tube walls. Without torque sensing, predicting how each candidate should respond is itself a hypothesis requiring validation.

### Conditional branch: use effort information if it is trustworthy

If measured joint torques or defensibly calibrated current-derived effort are available, start with a small planar surface grid, not a particle filter or neural network:

- At each candidate point, fit the contact force that best explains the joint-load residual.
- Apply the chosen contact assumptions, such as compressive forces and an explicit friction model.
- Keep all sufficiently consistent candidates; do not interpret the best fit as unique truth.

This follows the force-consistency logic of R7/R8. The search is understandable and inspectable. The harder part is obtaining an external-load residual that is not dominated by gearbox friction, controller behavior, payload or base acceleration. Command error alone is not a calibrated torque measurement.

For additional F/T sensing, an **individual arm-root** sensor is mechanically more relevant to unknown contacts along the arm than a wrist sensor. But mounting it, compensating weight/motion and evaluating the information gain is a separate instrumentation experiment—not low-cost software work.

## 4. Smallest useful experimental program

Run these in stages; do not begin with a full cross-product of every assumption.

### Experiment A — Does the current contact cue improve the map?

**First pass:** replay existing sensor histories to compare local map updates with and without tip-ahead cues. This can isolate map-update behavior without changing physical trajectories.

**Then:** collect a short multi-observation route through a straight passage, a bend and a junction, including a revisit. Compare the same registration/contour pipeline with alternative contact treatments. The existing sweep dataset does not itself establish this global result.

**Main outcomes:** false occupied space in traversable passages, missed or spurious branches, boundary error where boundaries are actually observed, and revisit consistency. Also measure coverage: an empty or heavily abstaining map must not win merely because it contains few false obstacles. Record registration failures rather than scoring only successful alignments.

**Decision:** if removing tip cues improves topology or consistency, first repair their interpretation. If both maps are poor for the same reason, identify that bottleneck before building a complicated contact estimator.

### Experiment B — Can simple proprioceptive evidence distinguish useful contact regions?

Use controlled cases: no obstacle, distal contact, intermediate-link contact, sliding contact, full stall, and a two-wall configuration. Begin with a stable base and nominal geometry.

Compare the existing detector, a per-arm interpretation of motion/command-error histories, and the candidate scorer above. Calibrate detection on separate no-contact/calibration trials and evaluate on held-out interactions; do not tune and report on the same trajectories.

**Measure:** false alarms, missed physical contact episodes, which-link errors, candidate-region size, true-contact coverage, and unsupported candidates. Detection before full stall can be useful, but should be evaluated as a different endpoint from target-end stall detection.

**Decision:** proceed with candidate localization only if it shrinks uncertainty usefully without systematically excluding intermediate contacts.

### Experiment C — How much does imperfect base stability matter?

Repeat selected B cases with a genuinely stable base, a base that holds imperfectly, and controlled changes in translation/orientation. Inference uses only its allowed onboard estimates; true base motion is logged separately for evaluation.

**Separate three errors:** contact location relative to the body, compensation for motion during inference, and final placement in the world map. Wheel odometry is not proof of zero lateral slip or rocking.

**Decision:** determine whether better base estimation is needed, or whether conservative map updates tolerate the observed uncertainty. Do not try to solve base slip and exact contact position jointly before showing that this is necessary.

### Experiment D — Do small probing actions help under confinement?

Compare identical initial contact situations with and without a short permitted probing sequence. Progress from one wall to a corner and then opposing walls; include sticking/sliding variation.

**Measure:** reduction of candidate ambiguity, false localization, newly created contacts, base displacement, safety-limit activations, and improvement in the resulting map. Information gained at the cost of jamming or repeatedly shifting the base is not a successful mapping action.

### Experiment E — Stress only the assumptions that matter most

After A–D, vary a small number of realistic friction, stiffness, actuator and geometry-error conditions, with multiple independent placements/runs. Change one factor at a time initially. Later use selected combinations to expose interactions, such as high friction plus base slip.

All maps supplied to the inference system must come from permitted sensing/history, not simulator wall truth. Native contacts, true pose and obstacle geometry remain evaluation-only. Ground-truth reference maps can quantify errors but must not become runtime contact hints.

## 5. What is inapplicable, conditional, or simply premature?

| Approach or claim | Assessment for this task |
|---|---|
| “A stall means a wall ahead of the tip” | **Not justified.** Existing results already show intermediate-link counterexamples |
| Wrist-F/T tool-contact localization as an unknown whole-arm solution | **Not sufficient.** Relevant for distal tool/hand contacts, not direct observation of every earlier link |
| Known-link localization methods as complete solutions | **Partial components.** Useful baselines, but require additional link identification or explicit hypotheses |
| Velocity localization after complete immobilization | **Uninformative in general.** Use preceding motion; do not equate zero speed everywhere with localization |
| Single-contact model for a tightly wedged arm | **Conditionally invalid.** It can fit a misleading effective point when two contacts are present |
| One contact per link under arbitrary pipe contact | **Too restrictive as a universal model.** May still be a deliberately limited starting benchmark |
| Frictionless/convex-obstacle models in general pipes | **Useful controlled baselines, not general deployment assumptions.** Opposing walls, concavity and sticking need tests |
| Full multi-contact particle filtering | **Relevant but not the first implementation.** Adds contact-count, convergence and correspondence problems before the basic map benefit is established |
| Liang-style motion learning [R12] | **Relevant later.** Stronger match than tool-only localization, but needs robot/controller-specific data and mobile/confined validation |
| CDM [R13] as an immediate drop-in | **Premature and sensor-dependent.** Needs joint effort plus base F/T, geometry/model adaptation and substantial training/evaluation work |
| Tactile skins, whiskers, vision/ranging as runtime localization | **Outside the chosen sensing scope**, even if they simplify the task |

An approach that is unsuitable as a complete solution can still be a useful component or restricted-case baseline. Failure of a baseline's assumption is not proof that its underlying idea has no value.

## 6. What is easy, and what is genuinely hard?

**Relatively straightforward software:** logging, separating event confidence from location confidence, removing unconditional tip cues, replay comparisons, candidate surface grids, forward kinematics, interpretable scores and explicit abstention.

**Moderate:** robust velocity estimates, no-contact calibration, root-motion compensation, safe short probes, a single-contact temporal filter, and reproducible global-map comparisons. The accepted mapping implementation may already supply parts of this; actual integration effort requires code inspection.

**Hard:** separating base motion, transmission effects and contact using weak signals; distinguishing simultaneous/opposing contacts; tracking contacts that slide/switch; uncertain contact-to-map association; making useful global updates without turning alternatives into false occupied walls; morphology/material transfer.

**Fundamentally not always possible:** recovering one unique contact configuration from a single ambiguous sensor snapshot. The appropriate success condition sometimes is “retain uncertainty and choose a safe next observation,” not “output the correct unique point.”

## 7. Which gaps should this research fill?

These are **capability gaps relative to this platform and objective**. The focused survey does not establish that no prior work addresses them, so they are not yet priority/novelty claims.

### Required for a credible mapping result

1. **Evidence semantics:** show how an obstruction event becomes an honest map constraint, without assuming it identifies the tip or every point in a candidate region.
2. **Self-occupancy/contact integration:** combine swept-body free-space evidence with uncertain boundary/contact evidence, and show what each contributes to contours and global alignment.
3. **Mobile-root robustness:** measure the effect of imperfect stability and declare when evidence is too uncertain to commit. A full joint estimator of base motion and contact is optional unless simpler treatment fails.
4. **Confined-contact handling:** support the interactions the system actually encounters—or reliably recognize when a single-contact model is inadequate. Exact reconstruction of every force is not required for that recognition.
5. **Global usefulness:** demonstrate passage/branch correctness, contour quality, revisit consistency and useful coverage, not just local nearest-contact error.

### Potentially strong, bounded research question

> Can self-occupancy plus ambiguous proprioceptive contact evidence produce more reliable global passage geometry and topology than tip-based cues or self-occupancy alone, despite imperfect base stability?

A valuable answer could use simple inference. The contribution would be the representation, evidence integration and demonstrated robustness—not necessarily a new neural architecture or a universal contact solver.

### Not required at the outset

- Recovering contact forces when the mapper does not use them.
- Supporting arbitrary articulated robot morphologies.
- Solving every material/contact law simultaneously.
- Reproducing every surveyed estimator.
- Adding F/T hardware before measuring what current signals can and cannot resolve.
- Replacing the accepted dissertation's global mapping methods without evidence that they are the bottleneck.

**Recommended next task:** a controlled **map-update ablation**—current tip cues versus no positive contact cues—followed by a small moving-window, all-link candidate scorer if the comparison establishes the need. This is the shortest path from the survey to a falsifiable result about the actual mapping objective.
