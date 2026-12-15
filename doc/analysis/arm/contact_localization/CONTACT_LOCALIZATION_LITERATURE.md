# Inferring arm–environment contacts from proprioception

**Problem formulation, taxonomy and focused literature review · revised 14 December 2026**

**Companion:** [Assumption catalog by approach](CONTACT_LOCALIZATION_ASSUMPTIONS.md) — base stability, morphology, sensing, materials/contact laws, temporal assumptions and transfer limits, with explicit/validation/inferred/unverified labels.

## 1. The problem being investigated

An articulated probing arm is commanded to move through an initially unknown environment. Its joints move differently from the commanded or predicted free-space motion, and may eventually stall. The robot observes its own motion and internal loads, but does not directly observe the wall or the place where the wall touches it.

**The contact-inference problem is to reconstruct which parts of the arm are touching the environment, where those contacts lie on the robot surface, and potentially their forces, using proprioceptive measurement histories and a model of the robot.** The downstream mapping problem is to transform those inferred contacts into spatial constraints on the environment.

For the present platform, that means distinguishing, for example, these explanations of the same stopped sweep:

- The distal end touched a wall.
- An intermediate link touched while the distal end remained in free space.
- Two links contacted different walls of a junction.
- Several contact locations remain consistent with the available measurements.
- Tracking error arose from actuator/model effects rather than environmental contact.

A stall declaration alone does not distinguish these possibilities. Nor does knowing the contacting link automatically determine the point along that link.

### Inputs, unknowns and forward models

Possible observations are joint angles `q`, joint velocities, joint torques or calibrated motor-current estimates, motion commands, and internal force/torque (F/T) measurements at the wrist, arm root or other structural locations. Geometry, kinematics, dynamics, calibration and base pose/motion estimates supply the robot model. Not every method requires every input.

At time `t`, an unknown contact configuration can be written as:

`C(t) = { (link_i, surface_point_i, force_i, local_moment_i) }`, for `i = 1, …, K(t)`.

Here `K(t)` is the number of physical contacts. Some methods assume it is one; others estimate it. Most reviewed methods assume a **point contact with zero local moment**; an extended contact patch requires a different model or an explicitly defined equivalent contact centroid.

For point contacts, a common **forward** model is:

`external_joint_torque ≈ Σ_i J_i(q, point_i)^T force_i`.

The external-torque quantity is normally a residual after removing modeled gravity, inertia and other internal effects—not the raw measured joint torque. An F/T sensor observing a particular subassembly adds force and moment constraints, schematically, in one common frame:

`external_force = Σ_i force_i`

`external_moment = Σ_i (point_i − sensor_origin) × force_i`.

The sum includes contacts whose loads pass through that sensor's mechanical load path; coordinate transformations, sensor sign conventions and dynamic compensation are necessary in an implementation.

**The inverse problem runs these relations backwards:** find the contact locations, link identities, number of contacts and forces that could have generated the observations. Different contact configurations can generate identical measurements, so the scientifically appropriate answer may be a **set or probability distribution**, not a single point. Adding measurements, robot-surface constraints or informative motion can reduce ambiguity but does not universally remove it.

For encoder-based methods, the forward constraint is instead about motion: a persistent smooth contact with a stationary obstacle has zero relative normal velocity, even if tangential sliding continues. Geometry and motion history then restrict the candidate points. A fully stopped arm generally provides much less kinematic information than the preceding sliding/yielding motion.

### From a robot contact to an environmental map

Contact inference and mapping are distinct stages:

`measurements → contact hypotheses on links → world-frame contact constraints → accumulated environmental map`.

For a point represented in link coordinates:

`world_point = world_from_base × base_from_link(q) × link_point`.

Base-pose uncertainty therefore affects the mapped location even when link-relative localization is accurate. A contact point also does not by itself reveal an entire wall, wall normal, or obstacle rectangle. Those require additional geometric assumptions or accumulated observations. The robot's swept self-occupancy supplies complementary **free-space** evidence, rather than being interchangeable with contact evidence.

## 2. Sensing scope and why placement matters

This review uses the researcher's intended scope: **proprioceptive sensing includes joint sensing and internal structural F/T sensing, including wrist F/T sensors.** It excludes dedicated environmental sensing such as bump switches, whiskers, tactile skins, vision and range sensors as runtime contact-localization inputs.

Base/root and in-chain F/T methods are included as related proprioceptive configurations, not as assertions that those sensors are already installed on the present robot. Some authors call wrist F/T feedback “tactile”; that terminology alone does not exclude a paper. Conversely, a paper labelled “proprioceptive” is not automatically suitable for the platform: its actual sensor placement and modeling requirements still matter.

| Sensing configuration | What it contributes | What it does **not** establish by itself |
|---|---|---|
| Encoders, velocities and commands | Kinematic constraints; tracking deviations; contact-induced motion changes | A unique unknown link/point from a stall flag |
| Joint torque sensors or calibrated effort estimates | Distributed generalized-load constraints along the chain | A full Cartesian wrench at every link, or universal uniqueness |
| Wrist F/T | Wrench transmitted through the hand/tool assembly distal to the wrist sensor | Direct observation of arbitrary upstream forearm/elbow contacts |
| F/T at an individual arm root | Resultant load transmitted from that arm, including proximal-link contacts | Separation of arbitrary simultaneous contacts on that arm |
| Multiple in-chain F/T sensors | Wrenches for mechanically separated subassemblies; subtraction/isolation of load contributions | Arbitrarily many contacts within one unsplit sensor region |
| F/T under an entire platform | Loads transmitted through that mounting interface | A clean individual-arm contact wrench without separating other loads/support reactions |

The wrist limitation is a load-path statement for a serial open chain. Upstream contact can indirectly change motion/control signals, but that is not the same as its contact wrench being directly measured at the wrist. Closed chains and additional external constraints require their own load-path analysis.

For an ideal planar arm with in-plane contact forces, a six-axis F/T sensor provides primarily `Fx`, `Fy` and `Mz` contact information. One should not count all six channels as six independent in-plane constraints. On a moving base, root-wrench compensation must include base motion and other modeled loads.

**Consequence for this project:** allowing wrist F/T expands the literature legitimately, but a sensor at each arm root is the more directly relevant additional load-path measurement for unknown contacts anywhere along the probing arms. That is an inference from mechanics and the reviewed methods, not a hardware recommendation already validated on this platform.

## 3. Taxonomy by the part of the problem being solved

The first three collision-inference stages correspond to the detection/isolation/identification terminology organized by Haddadin et al. [R1]. Here link identification and within-link localization are separated explicitly because papers often assume one while solving the other.

| Subproblem | Required output | Representative literature | Frequent assumption or gap |
|---|---|---|---|
| **Detection** | Contact/no-contact and onset time | R1; detector/residual components of R4–R6 | Detection need not identify any link or point |
| **Link identification** | Contacting link or candidate links | R4–R8, R11–R13 | Distal nonzero torque heuristics can fail; R9–R10 assume the link known |
| **Within-link localization** | Surface coordinate on a specified link | R2, R9–R10; components of R4–R13 | Knowing the link is not equivalent to locating the contact |
| **Force/wrench identification** | Force, direction and possibly local moment | R2, R4–R8, R11 | Many methods assume local moment zero; CDM [R13] does not output identified forces |
| **Contact count and simultaneous multi-contact** | Several physical contact locations and their assignment/count | R4–R6, R13 | Sensor-region restrictions, sequential onset, or a maximum number of contacts |
| **Ambiguity/identifiability** | Alternative explanations or posterior modes | R7–R8, R13 | Several candidates for one contact must not be mistaken for several actual contacts |
| **Active disambiguation** | Motion selected to reduce contact uncertainty | R7, R10–R11 | Contact persistence, no new contacts, safe/informative motion |
| **Coupled contact and body/tool pose** | Contact location plus uncertain grasped-object pose | R14 | Known object geometry; this is not arbitrary arm-link localization |
| **Environmental reconstruction** | Accumulated occupied boundary/free-space constraints in a map frame | R10, R12 | Local contact accuracy does not establish global map accuracy |

A controller using contact estimates is another downstream layer. Estimating contact is not equivalent to demonstrating stable contact-aware navigation or useful global reconstruction.

## 4. Taxonomy by inference approach

These categories overlap: a particle filter can use a wrench-fitting likelihood, learned methods can use geometry, and active motion can improve either family.

| Approach | Mechanism | Typical sensing | Main strengths and limits |
|---|---|---|---|
| **Residual/observer-based** | Remove expected internal dynamics; estimate external generalized loads | Joint position/velocity and effort; optionally structural F/T | Useful detection/force-estimation foundation, not automatically a point localizer; calibration and model error matter |
| **Wrench geometry / intrinsic contact sensing** | Intersect force line of action with a known robot/tool surface; or solve for an equivalent contact centroid | Compensated multi-axis F/T | Interpretable and efficient for a single contact; geometry/contact model determines uniqueness |
| **Kinematic/geometric constraints** | Use zero normal velocity or intersections of successive link geometries | Encoders/velocities and robot geometry | No torque sensor necessary; motion must be informative and link identity may be assumed |
| **Optimization and hypothesis sets** | Fit forces for candidate surface points and retain feasible explanations | Joint-load residuals, optionally F/T | Exposes cross-link ambiguity; a low fitting error does not prove the chosen point is true |
| **Bayesian/Monte Carlo filtering** | Evolve candidate surface contacts; weight by wrench likelihood; manage contact sets | Joint residuals and/or structural F/T | Uses temporal persistence and geometry; convergence/contact-count assumptions can fail |
| **Discriminative learning** | Regress contact coordinates or classify links/surface fields | Joint state, commands, motion errors and/or effort | Fast inference and useful learned priors; training coverage and uncertainty representation matter |
| **Generative distribution learning** | Sample a multimodal contact distribution conditioned on sensor history and geometry | Joint residuals plus base F/T in R13 | Can represent alternatives rather than average them; does not create missing physical information |
| **Active sensing** | Perturb the robot to make competing contact hypotheses predict different observations | Compatible with kinematic or load sensing | Can resolve otherwise ambiguous cases; contact switching in confined passages is a major risk |

### 4.1. Assumptions to track for each approach

The [detailed assumption catalog](CONTACT_LOCALIZATION_ASSUMPTIONS.md) now records the requirements separately for all eight approach families above. It distinguishes **explicit paper assumptions**, **validation/training conditions**, **implementation or transfer requirements**, and **unverified conditions**. A tabletop experiment is not treated as proof that a method mathematically requires a fixed base; conversely, a general formulation is not treated as evidence of mobile-root robustness.

The principal dimensions are:

- **Base/support state:** fixed, successfully held, moving with known state, or moving with unobserved slip/rocking. The present robot attempts to remain stable but does not always succeed. Wang et al. [R9] explicitly include body twist, so fixed-base operation is not universal across the reviewed methods.
- **Morphology and model knowledge:** link lengths/widths and uniformity, joint count/types/axes, planar/spatial motion, mesh/surface accuracy, rigidity and inertial parameters. Knowing robot geometry differs from knowing environmental geometry. Exact numerical link dimensions have not been comprehensively audited for every paper.
- **Measurements and actuation:** motor- versus link-side position, measured versus derived velocity, torque versus current versus effort commands, structural F/T placement, controller behavior, transmission friction/backlash, saturation, calibration and synchronization.
- **Contact and environment:** multiplicity, one-contact-per-link restrictions, self-contact, point versus area contact, local moments, friction, compliance/damping, fixed versus movable obstacles, and isolated obstacles versus enclosing/jamming passages.
- **Time, observability and inference:** quasi-static versus dynamic/impact conditions, persistent versus migrating contacts, sequential versus simultaneous onset, feasible exploratory motion, identifiability, priors/training coverage and numerical convergence.
- **Map and evidence semantics:** base-pose uncertainty, registration across time, output as physical point versus centroid versus candidate distribution, failure-conditioned metrics and hardware validation coverage.

An important distinction is **environmental friction versus internal transmission friction**: the first changes the contact law, while the second can contaminate the inferred external load. Both require tracking. Likewise, material compliance changes the interaction law and possibly the effective surface geometry; it is not merely extra sensor noise.

## 5. Comparative index: sensors, outputs and evidence

**Notation:** “alternative” means competing explanations of the same contact; “multi-contact” means several physical contacts coexist. “Known link” is an input assumption, not a demonstrated localization result. Full details and primary links follow.

| Ref. | Paper | Runtime sensing / approach | What it solves | Evidence and principal boundary |
|---|---|---|---|---|
| R1 | Haddadin et al., 2017 | Joint proprioception; model-based residual/observer survey | Detection, isolation, identification framework | Survey with experimental comparisons; not a new general multi-contact mapper |
| R2 | Bicchi et al., 1993 | Internal F/T; intrinsic wrench geometry | Contact point or equivalent centroid, force and normal moment | Foundational theory and numerical studies; known sensorized body surface |
| R3 | Buondonno & De Luca, 2016 | Base F/T + joint residual; real/virtual sensor fusion | Unknown contact position and wrench | Simulation per repository abstract; full text not retrieved in this update |
| R4 | Iskandar et al., 2021 | Base + wrist F/T and integrated joint effort; extended observer | Region-separated wrench identification and contact localization | Real SARA experiments; not arbitrary multi-contact decomposition within one region |
| R5 | Manuelli & Tedrake, 2016 | Generalized torque residual; CPF | Surface contacts and forces; contact-set management | Simulated Atlas validation also uses foot F/T; sequential contact arrival |
| R6 | Han & Kim, 2023 | Joint torque + base F/T; MCP-EP | Multiple links/points and forces; contact-set management | Simulation; up to one contact per link, sequential arrival; residual singularities remain |
| R7 | Pang et al., 2021 | Joint torque residual; search + active tests | Alternative single-contact link/point/force hypotheses | No universal disambiguation guarantee; assumes no new contacts during test |
| R8 | Popov et al., 2021 | Joint torque; hierarchical mesh search | Multiple alternative single-contact points across links | Simulation and real KUKA; not simultaneous multi-contact reconstruction |
| R9 | Wang et al., 2020 | Joint position/velocity; velocity constraints | Point localization on a **known** contacting link | Planar hardware evidence; needs continuing motion, not a fully stopped arm |
| R10 | Lee & Park, 2014 | Encoders; active geometry | Localization on a **known** contacting link; contour accumulation | Real seven-DOF arm; informative/persistent contact geometry needed |
| R11 | Bimbo et al., 2019 | Joint position/torque; active particle filter | Link, point, force and stiffness for one contact region | Simulation + qualitative hardware; explicit narrow-tube/contact-switching warning |
| R12 | Liang & Kroemer, 2021 | Motion, tracking errors, commands, free-space reference simulation; learning | Per-link contact fields and obstacle mapping | Simulated point-error evaluation; hardware mapping without true contact-point labels |
| R13 | Han & Kim, 2025, CDM | Joint torque + base F/T; conditional diffusion | Single/dual contact distributions and single/dual state classification | Hardware + simulation; principally sequential dual-contact; not force identification |
| R14 | Sipos & Fazeli, 2022 | Joint sensing / wrist F/T; coupled particle filters | Contact on grasped tools and uncertain tool pose | Real single/dual-arm systems; no arbitrary unknown contacting arm-link search |
| R15 | Fu et al., 2025, UniTac | Joint position/torque; learned coordinate regression | Single-contact point in robot coordinates | Real touch data; sparse labelled positions/configurations, not confined multi-contact mapping |

## 6. Reading notes, grouped by approach

### A. Detection foundations and mechanically placed F/T sensing

#### R1 — Collision-event framework and model-based residuals

**Sami Haddadin, Alessandro De Luca and Alin Albu-Schäffer. “Robot Collisions: A Survey on Detection, Isolation, and Identification.” IEEE Transactions on Robotics 33(6), 2017, pp. 1292–1312.**

[DOI](https://doi.org/10.1109/TRO.2017.2723903) · [Saved postprint](literature/papers/Haddadin_etal_2017_collision_survey.pdf)

Provides the organizing distinction between detecting a collision, isolating its location/link and identifying its physical load. It reviews and experimentally compares model-based proprioceptive algorithms, including momentum residuals and the complications of joint/transmission flexibility. Its discussion makes clear why nominal tracking deviations and raw motor currents are not automatically reliable contact-localization signals.

**Use here:** foundation for specifying exactly what an estimator outputs. Its collision-safety framing should not be mistaken for evaluation of environmental map quality. **Read:** saved PDF pp. 1–3, especially the collision-event pipeline; later sections for residual methods and flexible-joint extensions.

#### R2 — Intrinsic contact sensing from a measured wrench

**Antonio Bicchi, J. Kenneth Salisbury and David L. Brock. “Contact Sensing from Force Measurements.” International Journal of Robotics Research 12(3), 1993, pp. 249–262.**

[DOI](https://doi.org/10.1177/027836499301200304) · [Saved author-hosted manuscript](literature/papers/Bicchi_etal_1993_intrinsic_contact_sensing.pdf)

Defines contact sensing as recovering the contact location, force and possible moment from **internal** force/moment measurements and a known body surface. For one zero-moment point contact, a nonzero resultant force `f` and moment `m` define a line:

`point = (f × m) / ||f||² + λ f`.

Intersecting this line with a known convex surface and requiring a compressive rather than adhesive force can identify the physical intersection under the stated assumptions. More general soft-finger contact is represented by a contact centroid with a normal moment.

**Critical distinction:** an equivalent centroid for an extended or distributed contact is not a reconstruction of every physical contact point. A rigid hand/tool mounted on a wrist F/T sensor fits the mechanical idea; one wrench does not uniquely label an unknown link anywhere along an articulated chain.

**Read:** saved manuscript pp. 2–8, especially §§2–4. The saved 44-page manuscript is not paginated like the journal article.

#### R3 — Base F/T plus a model-based virtual sensor

**Gabriele Buondonno and Alessandro De Luca. “Combining Real and Virtual Sensors for Measuring Interaction Forces and Moments Acting on a Robot.” IROS 2016, pp. 794–800.**

[DOI](https://doi.org/10.1109/IROS.2016.7759142) · [Repository abstract](https://iris.uniroma1.it/handle/11573/934820)

The repository abstract explicitly describes combining a robot-base F/T sensor with a joint-residual virtual sensor to estimate an unknown external wrench and contact position, including simulations of a moving seven-revolute-joint robot. This is a direct predecessor of the base-sensor approaches below.

**Verification limit:** metadata and the primary repository abstract were checked, but two author-hosted PDF routes timed out and the repository copy is restricted. No PDF is saved, and no additional accuracy or detailed multi-contact claims are inferred here from this paper.

#### R4 — Distributed F/T and an extended observer on a real arm

**Maged Iskandar, Oliver Eiberger, Alin Albu-Schäffer, Alessandro De Luca and Alexander Dietrich. “Collision Detection, Identification, and Localization on the DLR SARA Robot with Sensing Redundancy.” ICRA 2021, pp. 3111–3117.**

[DOI](https://doi.org/10.1109/ICRA48506.2021.9561677) · [Saved preprint](literature/papers/Iskandar_etal_2021_SARA_sensing_redundancy.pdf)

Integrates structural F/T sensors into a momentum observer as mechanically constrained virtual joints. The aim is dynamically compensated, decoupled external-wrench estimates without separately differentiating joint positions twice. Contact points are obtained by intersecting force lines with robot geometry.

**Actual instrumentation matters:** the SARA validation has a six-axis F/T sensor at the base, another at the wrist, and intermediate joint-effort instrumentation. The paper reports `6 + 4 + 6 = 16` signals, with additional user-interface sensing discussed in its framework. It is not a wrist-only arm-localization result.

**Multi-contact boundary:** the construction isolates wrenches at specified interaction regions—structure, end effector and potentially user interface—by transformations and subtraction. It should not be read as identifying arbitrarily many independent contacts anywhere inside one region. Zero local moment is needed for the line-of-action point localization, though a full wrench can still be estimated when a point cannot be localized. “Singularity-free” wrench estimation does not imply universal geometric uniqueness of all contact points.

**Read:** PDF p. 3 for the extended observer; pp. 4–5 for region isolation, geometry and assumptions; p. 6 for actual hardware.

### B. Force-consistency optimization and probabilistic contact hypotheses

#### R5 — Contact Particle Filter (CPF)

**Lucas Manuelli and Russ Tedrake. “Localizing External Contact Using Proprioceptive Sensors: The Contact Particle Filter.” IROS 2016, pp. 5062–5069.**

[DOI](https://doi.org/10.1109/IROS.2016.7759743) · [Saved PDF](literature/papers/Manuelli_Tedrake_2016_contact_particle_filter.pdf)

Samples candidate robot-surface points and solves friction-constrained force-fitting QPs. The resulting likelihoods weight contact particles; multiple particle sets represent multiple physical contacts. This is an important baseline for jointly inferring point and force rather than simply thresholding a stall.

**Sensing and evidence:** its published simulated Atlas evaluation also uses six-axis foot F/T measurements to subtract support wrenches. That is no longer an exclusion under the broadened internal-F/T scope, but remains an important hardware distinction from a joint-only fixed-base arm. It is not real-robot validation. The filter assumes sequential arrival of new contacts and can collapse onto an incorrect explanation.

**Read:** PDF p. 2 for force fitting; p. 5 for validation sensing; pp. 7–8 for limitations.

#### R6 — Multi-Contact Particle Filter with Exploration Particles (MCP-EP)

**Seo Wook Han and Min Jun Kim. “Proprioceptive Sensor-Based Simultaneous Multi-Contact Point Localization and Force Identification for Robotic Arms.” ICRA 2023, pp. 12099–12105.**

[DOI](https://doi.org/10.1109/ICRA48891.2023.10161173) · [Saved PDF](literature/papers/Han_Kim_2023_multi_contact_particle_filter.pdf) · [Primary HTML](https://arxiv.org/html/2303.03903v1)

Combines joint-torque residuals with a **base F/T** residual in one contact-force fitting problem. Mesh preprocessing makes within-link particle updates efficient; exploration particles search adjacent links so a population can recover after concentrating on the wrong link. The base wrench adds information for proximal contacts that very few joint-torque channels observe.

**What it solves:** contact points, forces and particle-set/contact-count management for several coexisting contacts. This is actual multi-contact inference, not merely alternative positions for one contact.

**Limits:** the validation is simulation; contact forces arrive sequentially; at most one contact per link is assumed. Single, dual and triple contact cases are reported. The authors explicitly retain singular examples in which different point/force combinations explain the same measurements, despite the base F/T sensor. Therefore it is a relevant algorithmic baseline, not a proof that two wall contacts are always identifiable.

**Read:** §§II-B–II-C for the additional wrench constraints; §III for exploration/contact management; §IV for validation assumptions.

#### R7 — Identifiability limits and active falsification

**Tao Pang, Jack Umenberger and Russ Tedrake. “Identifying External Contacts from Joint Torque Measurements on Serial Robotic Arms and Its Limitations.” ICRA 2021, pp. 6476–6482.**

[DOI](https://doi.org/10.1109/ICRA48506.2021.9561761) · [Saved PDF](literature/papers/Pang_etal_2021_identifiability_limits.pdf)

Uses rejection sampling and optimization to find **alternative** single-contact point/force explanations across links. Small motions are then selected to falsify some candidates, for example by moving away from one while moving into another.

A force line can pass close to a joint axis, making the associated torque small even when that link is in contact. Thus selecting the most distal nonzero joint residual is not universally reliable. The active test assumes approximately fixed obstacles and no new contacts, and has no universal disambiguation guarantee.

**Use here:** the strongest reference for separating a confidently fitted answer from a physically identifiable one. **Read:** PDF pp. 1–3 and 5–6.

#### R8 — Fast search retaining alternative contact locations

**Dmitry Popov, Alexandr Klimchik and Anatol Pashkevich. “Real-Time Estimation of Multiple Potential Contact Locations and Forces.” IEEE Robotics and Automation Letters 6(4), 2021, pp. 7025–7032.**

[DOI](https://doi.org/10.1109/LRA.2021.3095902) · [Saved PDF](literature/papers/Popov_etal_2021_multiple_potential_contacts.pdf)

Uses a preprocessed hierarchical surface-mesh representation to retain candidate points/forces consistent with joint torques, including candidates on different links. The formulation starts with a robot at rest and one point contact; contact detection is assumed solved. Validation includes simulation and real KUKA experiments.

**Important:** “multiple potential” means multiple possible explanations of **one** collision, not simultaneous reconstruction of several physical contacts. Useful when an estimator should preserve alternatives instead of making a premature map mark. **Read:** saved PDF pp. 2–3 for the formulation, then the search and validation sections.

### C. Kinematic localization and active exploration

#### R9 — Velocity constraints without torque sensing

**Sean Wang, Ankit Bhatia, Matthew T. Mason and Aaron M. Johnson. “Contact Localization using Velocity Constraints.” IROS 2020, pp. 7351–7358.**

[DOI](https://doi.org/10.1109/IROS45743.2020.9341751) · [Saved PDF](literature/papers/Wang_etal_2020_velocity_constraints.pdf)

Finds candidate surface points with zero normal velocity during compliant contact with a stationary obstacle; tangential sliding is permitted. Planar motion can reduce candidates to isolated points, whereas spatial motion generally leaves a curve without additional information. Experiments include planar Minitaur and direct-drive-hand hardware.

**Assumptions that cannot be omitted:** §IV assumes the contacting link is known and the robot does not stop completely. For a moving base, its twist must be included in link velocity. Applying the constraint to all links and then selecting among them would be a new adaptation, not an already demonstrated solution from the paper.

**Use here:** interpret measurements during yielding/sliding rather than relying only on post-stall frames. **Read:** PDF pp. 2–3 and 6–7.

#### R10 — Encoder-only active geometric localization

**Hooman Lee and Jaeheung Park. “An active sensing strategy for contact location without tactile sensors using robot geometry and kinematics.” Autonomous Robots 36, 2014, pp. 109–121; online 2013.**

[DOI](https://doi.org/10.1007/s10514-013-9368-6) · [Saved PDF](literature/papers/Lee_Park_2014_active_contact_localization.pdf)

Uses successive link-surface geometries during compliant motion to constrain a persistent contact; active orientation changes improve localization. It includes point/edge and more general convex-contact examples, a real seven-DOF encoder-only experiment, and accumulation of environmental contours.

**Assumed rather than solved:** the contacting link is known (§2). The persistence/geometric assumptions need reconsideration for long wall sliding, contact switching and simultaneous contacts. **Use here:** an important route from self-motion to contact geometry without effort sensing, especially around corners, but not a standalone unknown-link identifier. **Read:** saved PDF p. 4 for link identity and p. 10 for hardware/contours.

#### R11 — Active joint-torque particle filtering

**Joao Bimbo, Claudio Pacchierotti, Nikos G. Tsagarakis and Domenico Prattichizzo. “Collision Detection and Isolation on a Robot using Joint Torque Sensing.” IROS 2019, pp. 7604–7609.**

[DOI](https://doi.org/10.1109/IROS40897.2019.8967998) · [Saved PDF](literature/papers/Bimbo_etal_2019_joint_torque_collision_localization.pdf)

Tracks link identity, mesh position, force magnitude and contact stiffness in a particle filter while making small exploratory motions. It assumes one contact region, a convex obstacle, negligible friction and linear contact stiffness. In the described measurement model, joint acceleration is also taken as approximately zero during contact. The real KUKA demonstration is qualitative; simulated errors are not established hardware accuracy.

**Especially relevant limitation:** §IV-A explicitly discusses an arm inside a narrow tube. A small motion can transfer contact to the opposite side, invalidating the predicted contact evolution and preventing successful localization when individual measurements are ambiguous.

**Use here:** active across-link inference is relevant, but the motion model must accommodate wall-contact switching. **Read:** saved PDF pp. 3 and 6–7.

### D. Learned contact fields, point estimates and distributions

#### R12 — Contact fields from motion and command errors

**Jacky Liang and Oliver Kroemer. “Contact Localization for Robot Arms in Motion without Torque Sensing.” ICRA 2021, pp. 6322–6328.**

[DOI](https://doi.org/10.1109/ICRA48506.2021.9562058) · [Project](https://sites.google.com/view/ct-loc) · [Saved PDF](literature/papers/Liang_Kroemer_2021_without_torque_sensing.pdf)

Learns per-link contact predictions and a contact-distance field on each link surface. Inputs include encoder-derived joint/link motion, command-tracking errors and deviations from a parallel **collision-free reference simulation**. Domain randomization varies dynamics/controller parameters. Runtime environmental geometry and torque observations are not supplied as contact-sensing inputs.

**Additional assumptions to preserve:** the paper explicitly assumes obstacles are **stiff, rigid and stationary**. Geometry/kinematics and link-specific surface parameterizations are supplied. Predictions cover a specified subset of the Panda links, excluding the first two base links; this is not a demonstrated unknown-contact solution for every structural part. Randomized dynamics/gains do not establish transfer to new link dimensions, joint architecture, unobserved base motion or compliant/movable pipe walls.

**Why it remains a leading match:** contact occurs during arm motion, localization is not restricted to the distal link, the representation permits multiple contacts, and predictions feed an obstacle map. However, representational capacity is not guaranteed arbitrary multi-contact reconstruction.

**Evidence:** the quoted **3.0 cm** contact-distance result is simulated validation. The real-world study evaluates voxel maps and explicitly lacks true contact-point labels. It should not be read as hardware point-localization accuracy. **Read:** PDF pp. 2–6.

#### R13 — Contact Diffusion Model (CDM): multi-contact uncertainty with base F/T

**Seo Wook Han and Min Jun Kim. “CDM: Contact Diffusion Model for Multi-Contact Point Localization.” ICRA 2025.**

[DOI](https://doi.org/10.1109/ICRA55743.2025.11127780) · [Saved PDF](literature/papers/Han_Kim_2025_contact_diffusion_model.pdf) · [Primary HTML](https://arxiv.org/html/2502.06109v1)

**This paper moves from the previous report's exclusions into the main review.** It uses joint torques and a six-axis F/T sensor **at the base**, both within the broadened sensing scope.

A conditional diffusion model generates contact-point samples from load histories and robot geometry. Signed-distance-field conditioning encourages points to lie on robot surfaces. Historical single-contact predictions help constrain later dual-contact inference; a learned single/dual contact-state classifier controls their use. The purpose is to represent a multimodal posterior rather than eliminate physically inherent ambiguity.

**Outputs and boundaries:** localization and single/dual state classification, **not identified contact forces**; force identification is future work. The formulation/experiments focus on up to two contacts, at most one per link, principally with sequential onset. Null-conditioning permits operation without a previous single-contact estimate, but should not be confused with broad hardware validation of every simultaneous-onset case.

**Hardware:** a Kinova Gen3 with joint torques and an ATI Mini85 at the base; simulation-trained model with real single/dual-contact validation. Sensor placement is materially different from wrist-only sensing.

**Metric qualification:** the abstract's **0.44 cm single-contact and 1.24 cm dual-contact errors** are the paper's **M-RMSE**: for each true point, the distance to its nearest generated sample, averaged over contacts. This measures coverage of the true contact by the sample set, not the accuracy of one uniquely selected contact point. Table III also reports cluster-center errors: **0.68 cm** for single contact and **2.61 / 2.85 cm** for the two dual-contact clusters. The two metrics answer different questions. Table III contains 100 single and 100 dual trials; values were checked against the PDF page image.

**Compute qualification:** reported 15.97 ms inference is on the paper's evaluation system, which includes an RTX 3090, not a demonstrated rate on the present robot computer.

**Use here:** newly prominent for retaining alternative contact regions in a multi-wall setting. Learned priors and a good sample-coverage score still do not prove a unique wall contact. **Read:** §§II–III for sensing/posterior; PDF pp. 5–6 for metrics and hardware.

#### R15 — UniTac: a direct learned single-contact coordinate

**Wanjia Fu, Hongyu Li, Ivy X. He, Stefanie Tellex and Srinath Sridhar. “UniTac: Whole-Robot Touch Sensing Without Tactile Sensors.” arXiv:2507.07980, 2025; project page lists the CVPR 2026 Sense of Space Workshop.**

[arXiv](https://arxiv.org/abs/2507.07980) · [Project](https://ivl.cs.brown.edu/research/unitac.html) · [Saved PDF](literature/papers/Fu_etal_2025_UniTac.pdf)

Learns a mapping from joint positions and torques to one contact coordinate in the robot frame, using labelled real-robot touch data. It reports an average **8.0 cm** localization error on a Franka. The described training samples ten surface locations over 25 configurations, keeping the end effector approximately in the same area.

**Boundary:** single-contact inference, not validated simultaneous contacts or narrow-passage mapping. A learned single coordinate does not establish physical uniqueness of the measurements. Useful as a relatively simple learning baseline; less directly matched to probing/mapping than R12. The previously checked project page labels code “Coming Soon”; no released implementation was verified. **Read:** §§3–4 and the stated single-contact limitation.

### E. Wrist F/T for contact on grasped tools and coupled pose estimation

#### R14 — CPFGrasp and SCOPE

**Andrea Sipos and Nima Fazeli. “Simultaneous Contact Location and Object Pose Estimation Using Proprioception and Tactile Feedback.” IROS 2022.**

[DOI](https://doi.org/10.1109/IROS47612.2022.9981762) · [Saved PDF](literature/papers/Sipos_Fazeli_2022_SCOPE.pdf) · [Code/data](https://github.com/MMintLab/scope) · [Primary HTML](https://arxiv.org/html/2206.01245v2)

**Why this belongs in the broadened scope despite “tactile” in the title:** the relevant tactile signal is a six-axis F/T measurement, not a skin or bump array. CPFGrasp extends surface-particle/wrench fitting to a grasped object treated as a rigid extra link. SCOPE couples contact filtering with uncertain object-pose filtering, using contact consistency, nonpenetration and force alignment between two held objects.

**What it does not solve:** it does not search for an unknown contacting forearm/elbow link. Candidate contacts are on known grasped-object surfaces. In the demonstrated pose sampling, uncertainty is restricted to a planar subset of the in-hand transform, not arbitrary unbounded six-DOF object pose.

**Actual experiments:** two Panda arms. In the bimanual SCOPE experiment, one uses a wrist-mounted ATI Gamma while the other uses an F/T estimate from joint torques. The single-arm CPFGrasp experiment instead uses the opposing table-mounted ATI sensor signal, transformed to the end-effector frame; that particular experiment is not pure onboard sensing. The distinction is explicit in §IV-A.

**Use here:** a useful example of wrist-F/T-based contact localization and joint inference of contact plus uncertain geometry pose. Its bimanual interaction constraints are informative, but two arms independently touching unknown walls do not automatically share the same equal-and-opposite interaction constraint. **Read:** §§III-A, III-C–III-D and IV-A.

## 7. What the broadened review implies for the probing arms

These are project-specific interpretations, not algorithms already validated on this platform.

1. **Separate the required outputs before choosing a method.** The immediate gap is unknown-link and within-link localization. A within-link estimator supplied with the wrong link cannot repair a distal-link default. Later layers are contact count, temporal correspondence, global placement and boundary reconstruction.
2. **Match sensing to the body region.** Wrist F/T is legitimate proprioception but is most directly useful for distal hand/tool contacts. Root/in-chain F/T is the relevant addition for force information about proximal probing links. Instrumentation under a mobile chassis is not automatically equivalent to an individual-arm root sensor.
3. **Keep motion and load-based routes distinct.** R9/R10/R12 offer kinematic or encoder/command-based information. R4/R6/R13 exploit added load-path information. More elaborate inference does not substitute for missing observability.
4. **Treat multi-contact as its own model class.** R7/R8 preserve alternatives for one contact; R5/R6/R13 model several physical contacts, with explicit restrictions. Two walls touching the same link can violate the one-contact-per-link assumption even when the number of contacts is only two.
5. **Preserve contact-switching hypotheses in confined spaces.** Active probing can resolve ambiguity, but the narrow-tube warning in R11 is particularly pertinent: a movement intended to inspect one contact can create another or move contact to the opposite wall.
6. **Evaluate uncertainty, not just point error.** Useful metrics include link accuracy, missed contacts, contact-count errors, surface/world point error, candidate coverage, false-candidate mass and map consistency. CDM's nearest-sample score alone would reward a widely spread cloud unless paired with precision/concentration measures.
7. **Keep simulation truth outside inference.** Simulated wall labels/contact geometry are suitable training labels or evaluation truth only when explicitly declared. They must not leak into runtime candidate selection or map updates.
8. **Map evidence conservatively.** Contact hypotheses constrain occupied boundaries; swept self-occupancy constrains free space. Neither the inferred force direction nor a selected contact point alone licenses placing a fixed rectangle ahead of the distal tip.

### Suggested reading paths

- **Problem definition and identifiability:** R1 → R2 → R7.
- **Across-link inference with base/structural F/T:** R4 → R6 → R13.
- **Without added effort/F/T sensing:** R9 → R10 → R12, noting known-link assumptions in the first two.
- **Wrist sensing and distal tool contacts:** R2 → R14.
- **Confined-contact failure modes:** R11 → R7 → the assumptions of R6/R13.

The central conclusion is not that one sensing configuration universally solves contact localization. It is that **link identity, surface location, contact multiplicity, force, uncertainty and world-map placement are separable inference obligations**, and the reviewed methods cover different subsets of them.

## 8. Search coverage, exclusions and saved sources

This is a focused, primary-source-led review, not a systematic or exhaustive survey. The update searched Academia.edu and the web for intrinsic contact sensing, wrist/base F/T localization, redundant structural sensing, and multi-contact inference; it followed references between R4/R6/R13 and checked scholarly metadata where necessary. Relevant sections of **14 saved primary PDFs** were inspected across the original search and this update. R3 is explicitly abstract-only. Publication years refer to the works, not search-engine crawl dates.

External sensing used **only for evaluation labels** is distinguished from runtime inputs. Conversely, the opposing instrumented table in R14 supplies an inference input in one experiment, so it is not described merely as ground truth.

Excluded runtime modalities remain tactile skins, bump sensors, whiskers, vision and ranging. Papers using these to localize contact are not made eligible just because they also include joint or wrist sensing. This review concerns rigid articulated arms; continuum/soft-arm pressure, shape and tendon-sensing methods are an adjacent problem class, not interchangeable demonstrations for rigid links.

A recent detection-only example is **CoPRE (2026)**, [primary full text](https://arxiv.org/html/2609.27381). Its joint-motion/command/motor-signal sensing is within scope, but the paper explicitly leaves localization and force accuracy untested; it is not included in the localization comparison. Generic force-controlled assembly or vision-language-action papers are likewise not evidence of unknown arm-link point localization.

### Saved PDFs

The existing eight PDFs are retained. Six were added in this update:

- [Haddadin_etal_2017_collision_survey.pdf](literature/papers/Haddadin_etal_2017_collision_survey.pdf) — **new**, R1, detection/isolation/identification framework.
- [Bicchi_etal_1993_intrinsic_contact_sensing.pdf](literature/papers/Bicchi_etal_1993_intrinsic_contact_sensing.pdf) — **new**, R2, intrinsic F/T contact geometry; author-hosted manuscript.
- [Iskandar_etal_2021_SARA_sensing_redundancy.pdf](literature/papers/Iskandar_etal_2021_SARA_sensing_redundancy.pdf) — **new**, R4, base/wrist/in-chain sensing and extended observer.
- [Manuelli_Tedrake_2016_contact_particle_filter.pdf](literature/papers/Manuelli_Tedrake_2016_contact_particle_filter.pdf) — R5, CPF and its validation setup.
- [Han_Kim_2023_multi_contact_particle_filter.pdf](literature/papers/Han_Kim_2023_multi_contact_particle_filter.pdf) — **new**, R6, multi-contact points and forces with base F/T.
- [Pang_etal_2021_identifiability_limits.pdf](literature/papers/Pang_etal_2021_identifiability_limits.pdf) — R7, identifiability and active tests.
- [Popov_etal_2021_multiple_potential_contacts.pdf](literature/papers/Popov_etal_2021_multiple_potential_contacts.pdf) — R8, alternative single-contact solutions.
- [Wang_etal_2020_velocity_constraints.pdf](literature/papers/Wang_etal_2020_velocity_constraints.pdf) — R9, kinematic localization on a known link.
- [Lee_Park_2014_active_contact_localization.pdf](literature/papers/Lee_Park_2014_active_contact_localization.pdf) — R10, active geometric localization and contours.
- [Bimbo_etal_2019_joint_torque_collision_localization.pdf](literature/papers/Bimbo_etal_2019_joint_torque_collision_localization.pdf) — R11, active filtering and narrow-tube limitation.
- [Liang_Kroemer_2021_without_torque_sensing.pdf](literature/papers/Liang_Kroemer_2021_without_torque_sensing.pdf) — R12, learned motion-based fields and mapping.
- [Han_Kim_2025_contact_diffusion_model.pdf](literature/papers/Han_Kim_2025_contact_diffusion_model.pdf) — **new**, R13, multimodal single/dual localization with base F/T.
- [Sipos_Fazeli_2022_SCOPE.pdf](literature/papers/Sipos_Fazeli_2022_SCOPE.pdf) — **new**, R14, tool contact and pose inference with wrist/joint sensing.
- [Fu_etal_2025_UniTac.pdf](literature/papers/Fu_etal_2025_UniTac.pdf) — R15, learned single-contact coordinate.

R3 has a verified DOI/repository link above but no saved PDF. No simulations or controller changes were performed for this literature update.
