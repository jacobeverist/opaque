# Assumption catalog for proprioceptive contact inference

**14 December 2026 · Companion to [the literature review](CONTACT_LOCALIZATION_LITERATURE.md)**

## Purpose and evidence labels

The task is to infer contacting arm links, surface points, contact multiplicity and possibly forces from proprioceptive histories, then transform that evidence into an environmental map. An algorithm can solve only a subset of this task, under conditions that do not necessarily hold inside a confined passage.

This catalog separates:

- **[E] Explicit:** an assumption or condition stated in the inspected primary text.
- **[V] Validation:** a property of a reported experiment or training setup; not necessarily a mathematical requirement.
- **[I] Implementation/transfer requirement:** follows from the model or its use on a different robot; not presented as an explicit author claim.
- **[U] Unverified:** not established by the present reading. Unknown must not be recorded as “unrestricted.”

R1–R15 identify papers in the [review's comparative index](CONTACT_LOCALIZATION_LITERATURE.md#5-comparative-index-sensors-outputs-and-evidence). The review links the saved PDFs and source sections. Family-level requirements below are not universal assumptions shared by every member of a family.

**Current-platform fact supplied by the researcher:** the mobile robot attempts to provide a stable probing base, but does not always succeed. Consequently, “fixed base” is a condition to verify, not a default fact.

## 1. What to record for every method

Here, a **dimension** simply means **one question we should ask about every method**. It does not mean a physical measurement such as length or width. Each question identifies something the method may be taking for granted.

For each question, record: **What does the method assume? Does it measure that condition or just trust it? Was it tested when the condition changed? What goes wrong if the assumption is false?** “Not checked” must remain different from “does not matter.”

### 1.1. Does the base really stay still? — Base/support state

This asks what happens to the part of the robot where the arm is attached. Is it bolted down, held in place by the wheels, or allowed to move? If it moves, does the algorithm know how far and how fast it moves or turns?

**Example:** the arm pushes a wall and the chassis slides backward. The joints alone do not describe the arm's movement relative to the wall. An algorithm that assumes a stationary chassis may explain that response using the wrong contact location. A command to hold position is not proof that the base stayed still.

### 1.2. What kind of arm is the method designed for? — Robot morphology

This asks about the **physical construction**: how many links and joints there are, how long and wide the links are, whether they are identical, and which directions the joints can move. Does the arm bend only in a plane, or move in three dimensions?

**Example:** a method demonstrated on a seven-joint industrial arm is not automatically demonstrated on six equal-length planar probing links. Changing the design changes both where contact can occur and what the joints can reveal about it.

### 1.3. How accurately must the algorithm know the arm's shape? — Knowledge of geometry

This is different from the preceding question. That asks **what the arm is**; this asks **what the algorithm knows about it**. Does it use accurate dimensions and joint locations, an approximate shape, or a shape learned from data? Does that description include covers, protrusions and cables?

**Example:** the algorithm knows a link's length but assumes it is thinner than it really is. It can identify the correct link and still place the contact at the wrong surface location.

### 1.4. What does the algorithm expect a freely moving arm to do? — Rigid-body/dynamic model

To recognize the effect of a wall, many methods first predict what the arm would do **without** the wall. That prediction may depend on link weights, where their weight is concentrated, gravity, and how much force is needed to start, stop or turn them. Some methods also assume the links and joints do not bend appreciably.

**Example:** adding a heavy tip changes the joint effort even in empty space. If the model does not know about that weight, it may interpret the extra effort as contact. This is separate from knowing the arm's outer shape.

### 1.5. What information do the joints actually provide? — Joint observations

This asks what is genuinely measured at each joint: angle, speed, turning force (torque), electrical current, or something else. It also asks whether the number is measured directly, calculated from other readings, or merely requested by the controller.

**Example:** asking a motor to produce a certain torque is not the same as measuring the torque it actually delivers. Likewise, measuring the motor's angle may not exactly reveal the link's angle if the connection between them flexes or has play.

### 1.6. How do the motors and their controller behave? — Actuation/transmission/controller

A command passes through software, a motor and usually gears or other mechanical connections before moving a link. This question asks what the method assumes about that chain: can a joint be pushed backward, does it stick, is there looseness, and what happens when the motor reaches its effort limit?

**Example:** a joint can fail to reach its target because it is pushing a wall, but also because its gears stick or the motor cannot provide enough effort. Changing how strongly the controller holds position can change the signals produced by exactly the same wall contact.

### 1.7. Which contacts can each force sensor actually feel? — Structural load paths

**A force sensor measures the push, pull or twisting carried through its mounting. It does not automatically measure every force acting anywhere on the robot.** This dimension asks whether a particular contact's force is carried through the sensor, and what other forces are mixed into the same reading.

For example:

- **A sensor between the wrist and a tool:** when the tool presses a wall, that push is carried through the sensor into the arm, so the sensor can measure it.
- **The same sensor when an earlier arm link touches a wall:** that link's push can be supported through the arm back toward the base without passing through the wrist sensor. The wrist sensor is therefore not a direct measurement of that contact.
- **A sensor between one entire arm and the chassis:** pushes on different parts of that arm can contribute to its reading. But two simultaneous pushes are combined; the sensor does not automatically report them separately.
- **A sensor supporting both arms:** a reading may contain contributions from both. The algorithm needs some way to distinguish them.
- **An extra bracket or support:** if it carries some of a push around the sensor, the sensor may measure only part of what the algorithm expects.

A simple analogy is a luggage scale inserted into a strap: it measures the pull carried through that strap, not every force on the suitcase. “Load path” is the mechanical term for **the route by which a push or pull is supported through the structure**.

These examples explain which forces are directly measured. Movement of the robot can also affect readings, so practical methods may need to remove the effects of weight and acceleration.

### 1.8. How many things are touching, and where? — Contact topology

This asks about the **arrangement of contacts**, before asking for their exact positions. Is there only one contact? Can several links touch at once? Can one link touch two walls? Can the arm touch itself or another part of the robot? Is the touching link already given to the algorithm?

**Example:** an arm wedged across a pipe can have two separate contacts on the same link. A method that allows several contacts but only one per link still does not describe that situation correctly.

### 1.9. What can happen at the touching surfaces? — Local contact law

This asks what kinds of forces and movement the method allows **at a contact**. Is it treated as a single point or a larger patch? Can the surfaces slide, roll, stick together or resist twisting? “Zero local moment,” for example, means the model allows a push at the contact point but no additional twisting action at that point.

**Example:** a small rounded tip sliding along a wall behaves differently from the flat side of a link pressed firmly against it. Treating both as one freely sliding point can discard important differences.

### 1.10. What are the robot and the obstacles made of? — Materials and surface condition

This asks how the physical surfaces respond: hard or soft, springy or slow to recover, rough or slippery, dry or wet. It concerns both the robot and its surroundings, including protective coverings and wear.

**Example:** a rubber-covered link can compress and grip a wall where a hard plastic link would slide. The nominal arm shape and commanded motion may be the same, but the measured forces and the way contact moves can differ. The previous dimension describes the simplified interaction rule; this one asks whether the real materials fit that rule.

### 1.11. What sort of surroundings are assumed, and what is already known? — Environmental geometry and prior knowledge

This asks whether the robot encounters isolated objects, corners, enclosing walls or a tight passage, and whether their shapes and locations are supplied in advance. It also asks whether an obstacle stays put when pushed.

**Example:** pushing one fixed beam in open space leaves room to move away or probe around it. Inside a pipe, that same movement may immediately hit the opposite wall. A loose object may move instead of stopping the arm.

### 1.12. What happens over time? — Motion/time regime

This asks whether the method is intended for an arm that is stopped, moving slowly, moving quickly or striking an obstacle. Does it need a sustained contact? If it combines several readings, does it assume they all describe the same contact? Can new contacts begin together, or only one after another?

**Example:** the arm touches the left wall and then the right wall. Combining those readings as though they came from one persistent contact can produce a false location. “Quasi-static” means motion is slow enough that acceleration effects are treated as negligible—not necessarily that nothing moves.

### 1.13. Are the measurements accurate and taken at matching times? — Measurement quality and timing

This asks about noise, slowly changing sensor offsets, how frequently readings arrive, delays, and whether different sensors' readings describe the same instant. Smoothing a noisy reading can also delay it.

**Example:** pairing a torque reading from before a collision with a joint-angle reading from after it can make a correct contact explanation look wrong. More frequent readings do not necessarily fix a persistent delay or an incorrect sensor offset.

### 1.14. Can these measurements actually distinguish the possible contacts? — Observability and excitation

This asks whether the available evidence is sufficient **even if the sensors and algorithm work correctly**. Could two different contact locations produce the same readings? Can a safe movement make their responses different? “Excitation” means making a movement or applying an effort that reveals useful differences.

**Example:** a force directed nearly through a joint's turning axis can produce very little torque there. Contact may be real even though that sensor barely changes. Another example is two opposing pushes whose combined force is small. Adding an inference algorithm cannot recover a distinction absent from its observations.

### 1.15. What possibilities does the algorithm start with, and what does it search? — Inference priors and numerics

An algorithm rarely considers every conceivable explanation equally. It may begin with likely contact locations, search only selected surface points, or rely on examples seen during training. It may also stop searching after a limited amount of computation. A “prior” is a starting expectation, not a new measurement.

**Example:** if training included only distal-link contacts, or the search never considers a cable sticking out from a link, the algorithm can confidently choose the wrong explanation. We should ask whether a possibility was ruled out by evidence or simply never considered.

### 1.16. Can a contact on the arm be placed correctly in the map? — Map-frame assumptions

Finding a contact relative to a link is one task; locating it relative to the room or pipe is another. This asks whether the robot knows its own position and orientation well enough, and whether observations from different times can be aligned correctly.

**Example:** the algorithm correctly locates a contact halfway along link 3, but the base has slipped since the last observation. The point can then be placed incorrectly in the global map. This differs from the first dimension: base motion can affect both contact inference itself and the later mapping step.

### 1.17. What exactly is the answer, and what does “accurate” mean? — Output meaning and evaluation

Does the method return one physical point, several possible points, a region, or one representative location for a whole contact patch? Does its accuracy score count missed contacts and wrong links, or only successful cases?

**Example:** returning a hundred candidate points with one close to the real contact is different from returning one correct point. A test that scores only the closest candidate can look good even when many other candidates would put false obstacles in the map.

### 1.18. Can the robot actually use the method in this situation? — Practical feasibility

This asks whether the required movements, sensing, computation and preparation are available and safe. A method can be sound in principle but require more clearance, computing power or calibration than the robot has.

**Example:** an algorithm may resolve contact by moving the arm sideways. That is not a usable action when the arm is already tightly wedged between two walls. Similarly, an inference time measured on a powerful laboratory computer is not automatically the rate available onboard.

### Joint and internal-state information beyond the four usual labels

Record the actual channel, units, origin and processing—not just “proprioception”:

- **Position:** motor encoder, link encoder, absolute/relative angle, joint-zero calibration. With elastic transmissions, motor angle need not equal link angle.
- **Velocity/acceleration:** directly sensed, firmware-estimated or numerically differentiated; derivative/filter delay matters. Differentiating position does not create an independent measurement.
- **Effort:** link-side torque sensor, motor-side torque estimate, series-elastic deflection, strain measurement, or current-to-torque conversion. They are not interchangeable.
- **Drive signals:** measured phase/current-related quantities, current/torque setpoints, PWM/voltage-related commands, saturation/status flags. A command is an input to the system, not evidence that the requested effort was realized.
- **Controller context:** desired trajectories, gains, impedance/admittance mode, limit states, integrator state if accessible, and contact-free reference predictions.
- **Other internal sensing:** structural F/T; motor/link dual encoders; elastic-element deflection; IMU acceleration/angular velocity; temperature for calibration. These are possible channels, **not requirements of every reviewed method**.
- **Base sensing:** wheel encoders/odometry and optionally inertial state. Wheel rotation alone does not observe arbitrary lateral skid or every small chassis rock.

## 2. Base stability: five different assumptions, not one binary flag

1. **Physically fixed and correctly modeled:** the root has negligible motion and deformation over the inference window.
2. **Not mechanically fixed, but actually stationary:** active holding succeeds sufficiently well; this must be verified against a tolerance.
3. **Moving with adequately known state:** base pose/twist and, where needed, acceleration are included in the observation model.
4. **Moving with imperfectly observed state:** estimates exist, but their uncertainty must enter contact inference and map registration.
5. **Moving but treated as fixed:** unobserved root motion can be misattributed to contact, compliance or a different contact location.

**Not all reviewed approaches assume a fixed base.** Wang et al. [R9] explicitly formulate link velocity using a measured/estimated body twist [E]. The Atlas validation in R5 is another reason not to assign one fixed-base assumption to all proprioceptive methods. Conversely, a tabletop-arm demonstration is not evidence of robustness to an unobserved moving root.

Three effects must be distinguished:

- **Kinematics:** world contact-point velocity includes root translation/rotation as well as joint motion. Omitting root motion corrupts a zero-normal-velocity test.
- **Dynamics:** base acceleration and changing gravity orientation can change joint/F/T signals without a new wall contact. The required compensation depends on the model and motion regime.
- **Mapping:** an otherwise correct link-relative contact is transformed by the wrong world pose.

For small pose errors, world-point error includes approximately `translation_error + rotation_error × lever_arm`, in addition to joint and contact-localization errors. Base rotation is therefore especially important for a long probing arm. An endpoint that looks stable does not establish stability over the earlier window used by a filter or network.

## 3. Assumptions by inference approach

### A. Residual/observer-based inference — R1, R3–R6

- **Base and robot:** [I] generalized coordinates and dynamics must represent the relevant support/base motion; joint-only fixed-root dynamics do not automatically cover an unobserved moving root. Link inertial parameters, gravity, payload and friction must be known, identified or handled by the residual's uncertainty model.
- **Geometry:** [I] joint configuration/kinematics are required; subsequent point localization additionally needs surface geometry. Uniform links are not an inherent observer requirement. Actual numerical morphology is model-specific.
- **Sensors/control:** [I] correctly interpreted and synchronized joint position/velocity and effort; structural F/T when used. A momentum observer avoids explicitly differentiating position twice, but does not eliminate dynamic-model or sensor errors.
- **Environment/material:** [I] unmodeled internal friction, flexible mounts or payload changes must not be indiscriminately treated as external contact. An external-load residual alone generally says little about whether the obstacle is a wall, loose object or another robot part.
- **Contact/inference:** [I] detection thresholds trade off small contacts against false positives. A detected external generalized load does not uniquely determine its surface location or contact count.
- **Failure to watch:** base rocking or servo friction creates a residual; the downstream solver forces it into a false wall-contact explanation.

### B. Wrench geometry / intrinsic contact sensing — R2, R4

- **Base:** [I] the measured wrench must refer to the intended rigid subassembly and be compensated for gravity/inertia as appropriate. A world-fixed base is not a mathematical necessity for instantaneous body-relative wrench geometry if the correct external wrench is available; world placement still requires pose.
- **Geometry:** [E, R2] known body surface and contact model; convexity provides the stated uniqueness result under the paper's conditions. [I] link widths/cross sections, not just lengths, determine line–surface intersections. Nonconvex articulated assemblies can admit several intersections. No universal uniform-link requirement follows.
- **Sensors:** [I] sufficient independent, calibrated force/moment components; known frame transforms and load paths; nonzero resultant force for the simple line formula.
- **Contact/material:** [E] the simple force-line construction assumes one pure-force, zero-local-moment point contact. R2 treats a broader soft-finger model using an equivalent centroid/normal moment; that does not recover each point in a distributed patch. Compressive versus adhesive force matters when choosing intersections.
- **Multiplicity:** [E/I] R4 separates specified interaction regions using redundant sensing; it is not unrestricted decomposition of several contacts within the same region.
- **Failure to watch:** a finite wall patch, opposing contacts or a nonconvex surface yields an ambiguous or physically misleading single inferred point.

### C. Kinematic/geometric constraints — R9, R10

- **Base:** [E, R9] an accurate body-twist estimate is explicitly included. [I] R10-style inter-frame geometry must also be registered consistently if the root moves; invariance to unobserved base motion is not established.
- **Morphology/knowledge:** [E, R9] rigid links, accurate robot geometry and actuator position/velocity; primarily planar derivation, with spatial extension discussed. [I] dimensions and axes enter forward kinematics/surface normals; equal lengths or widths are not necessary in principle. Spatial motion may leave a candidate curve rather than a unique point.
- **Known inputs:** [E] both R9 and R10 assume the contacting link is known. [E, R9] contact onset/detection is supplied and useful motion continues after collision.
- **Environment/contact:** [E, R9] stationary external obstacle, with rolling/sliding permitted; the arm must remain compliant enough not to stop entirely. [E/I, R10] the geometric intersection mechanism needs the applicable persistence/contact-geometry assumptions. A fixed corner and a migrating contact on a curved wall are different cases.
- **Material:** [I] deformation and stick–slip can invalidate the modeled surface/motion constraint. These methods do not automatically require frictionless contact; permitting sliding is not the same as assuming zero friction.
- **Failure to watch:** the whole arm stops, or root motion is mistaken for sliding at a candidate point; geometry intersections combine changing contacts as if they were one persistent contact.

### D. Optimization and alternative hypothesis sets — R7, R8

- **Base:** [I] force-fitting uses a valid residual and Jacobian for the modeled system. Incorporating a moving base is not the same as demonstrating robustness to unmeasured slip; mobile-root tolerance is [U] in this review.
- **Geometry/morphology:** [E] known robot surfaces and kinematics define candidate points and their load mappings. Nonuniform links can be represented, but changing joint axes/count changes the inverse problem and its rank. Extra joints distal to a contact do not automatically add independent contact-torque information.
- **Sensors:** [E] joint coordinates and external joint-torque information, with sufficient precision to distinguish candidate residuals. [I] motor current is a substitute only after a defensible actuator/transmission model and calibration.
- **Contact/environment:** [E] R7/R8 concern alternative explanations of a **single** physical contact with negligible local moment. R8 begins with a robot at rest; its static formulation is not a guarantee for impacts. Known environmental maps are not the same requirement as known robot geometry.
- **Observability/numerics:** [E] several positions/forces can fit the same measurements. Candidate search coverage, mesh resolution and tolerances constrain what alternatives are found. A single optimizer's minimum is not a uniqueness certificate.
- **Failure to watch:** real dual-wall contact is forced into a single-contact model, or a plausible but wrong location survives because the true geometry was absent from the mesh.

### E. Bayesian/Monte Carlo filtering — R5, R6, R11, R14

- **Base:** [I] consistency of the observation/motion model over time matters; model errors shared across frames are not necessarily independent sensor noise. A filter can become confidently wrong about an unmodeled moving root.
- **Geometry:** [E] candidates are constrained to known meshes/surfaces. In R6, preprocessing is per link and exploration particles address cross-link search. [I] changing morphology requires new geometry/kinematics and possibly precomputation; this is not necessarily retraining a learned model.
- **Sensors:** [E] R5 uses a generalized-torque residual; R6 adds base F/T; R11 uses position/torque; R14 uses object wrenches and robot state. They do not share one common sensor package.
- **Contact topology/time:** [E] R5/R6 assume sequential arrival of new contacts; R6 assumes at most one per link. R11 assumes one contact region. R14 searches known tool surfaces rather than an unknown arm link.
- **Friction/material:** [E] R5/R6 use friction-constrained force fitting; this is **not frictionless**. R11 assumes negligible friction, a convex obstacle, and linear contact stiffness. Its measurement approximation also takes joint acceleration as approximately zero during contact. These are different physical assumptions within the same computational family.
- **Prior/convergence:** [I] particles must cover viable explanations and converge before decisions rely on them; resampling can eliminate a correct mode. Contact birth/death thresholds and correspondence across time are part of the assumptions.
- **Failure to watch:** a new wall contact or switching to an opposite pipe wall is absorbed into the previous particle set, producing false certainty. R11 explicitly warns about the narrow-tube case [E].

### F. Discriminative learning — R12, R15

- **Base/control:** [V/I] predictions reflect the training robot, controller and motion distribution. Handling unobserved base slip, new gains, gear friction or payload requires evidence or adaptation; it cannot be inferred from the label “model-free.”
- **Morphology:** [E] R12 uses known robot meshes/kinematics, link-specific cylindrical surface parameterizations and a free-space reference simulation. R15 learns a coordinate mapping from joint state/effort. [I] a trained model should not be assumed to transfer unchanged to different link widths, lengths, joint count or axes. Encoding geometry is not the same as demonstrating morphological generalization.
- **Sensors:** [E] R12 uses encoder-derived motion and command/reference errors without torque observations; R15 uses joint positions and torques. Data rates, derived feature frames and missing-channel behavior must match deployment [I].
- **Environment/material:** [E, R12] obstacles are assumed **stiff, rigid and stationary**. [V] training uses randomized beam arrangements and motions of a seven-DOF Panda, not a demonstrated enclosing-pipe benchmark. Inertial parameters and controller gains are randomized; this does not establish robustness to every friction, material or morphology variation.
- **Contact/training labels:** [I] the definition of a labelled contact, excluded weak/short contacts, number of contacts and available link coverage shape the learned problem. R12 excludes the first two base links from its prediction set [E]; “across-link” is not literally every structural part. R15 is single-contact [E].
- **Failure to watch:** an unusual pipe interaction, mobile-root motion or flexible wall produces out-of-distribution features, yet the regressor still emits a definite point.

### G. Generative distribution learning — CDM, R13

- **Base/sensing:** [E] joint torques plus a base six-axis F/T sensor, joint configuration/kinematic state and time histories; external-load estimation uses dynamics/observers. [I] mobile-root dynamics and its sensing must be included if material. Fixed-base-to-mobile-root robustness is [U] here.
- **Geometry/morphology:** [E] known link surfaces represented through SDF conditioning. [V] evaluated on a seven-DOF Kinova Gen3. [I] the trained model is not established to accept arbitrary link lengths/widths or a different planar joint architecture without changes and new validation.
- **Contact:** [E] zero-local-moment point contacts, up to two, at most one per link in the formulation; training/real experiments principally use sequential dual contact. Null-conditioning permits inference without a prior single contact, not a blanket guarantee for simultaneous onset.
- **Environment/material:** [V] simulated contact-force histories and noise form the training data; real contact trials test transfer. [I] these trials do not establish an unconstrained distribution of compliant, moving or jammed pipe-wall interactions. Relevant friction/material coverage is [U] unless explicitly checked.
- **Statistics/output:** [I] the learned conditional distribution reflects its training prior. Multiple modes do not remove physical non-identifiability, and a nearest-sample score does not establish calibrated probability or low false-candidate mass. Contact force identification is not an output [E].
- **Failure to watch:** true contact lies somewhere in a broad generated cloud, yielding a good coverage score while the implied map contains many unsupported obstacle regions.

### H. Active sensing — R7, R10, R11

- **Base:** [I] realized root and joint motion, not just commanded motion, must be known well enough to distinguish the hypotheses' predictions. A base displacement can defeat the intended test.
- **Geometry/control:** [I] the robot can execute safe, sufficiently different probing motions; joint limits, saturation and available clearance permit excitation. A narrow pipe can make a theoretically discriminating motion infeasible.
- **Sensors:** depends on the underlying method—encoders for R10, load information for R7/R11. Adequate bandwidth and contact response are necessary to compare predictions with observations [I].
- **Environment/time:** [E, R7] approximately fixed obstacle and no new contacts during the test. [E/I] the chosen motion/contact-evolution model must apply; frictional hysteresis, a shifting obstacle or detachment/recontact may change the problem mid-test.
- **Contact/material:** the method-specific contact law still applies: R11's friction/stiffness/convexity assumptions are not relaxed simply because exploration is active. No universal guarantee that an admissible motion resolves all candidates is supplied by R7 [E].
- **Failure to watch:** the robot creates a second contact while trying to falsify the first, then interprets the response using an obsolete single-contact hypothesis.

## 4. Paper-specific assumption checks worth preserving

These are the most consequential distinctions established in the current reading, not a claim that all remaining assumptions were audited.

| Paper(s) | Condition to preserve in comparisons | What remains unverified or requires a new test |
|---|---|---|
| R1, residual survey | Algorithms differ in rigid/flexible joint treatment and required signals | No universal sensor/model configuration applies to the whole survey |
| R2, intrinsic sensing | Known surface; contact/centroid model; convexity and compressive-force conditions for the stated uniqueness result | Whole articulated-arm uniqueness and arbitrary multi-contact decomposition do not follow |
| R3, real/virtual sensors | Repository abstract specifies base F/T + virtual residual | Full-text assumptions are [U]; do not fill them by analogy |
| R4, SARA | Base/wrist and integrated effort sensing; known geometry; separately observable interaction regions | General contacts sharing one unsplit region; transfer to an unobserved moving root |
| R5, CPF | Surface/force likelihood; sequential contact arrival; simulated Atlas uses support F/T | Confined mobile-arm hardware robustness |
| R6, MCP-EP | Base F/T + joint torque; sequential contact arrival; one per link; simulation validation | Opposing contacts on one link; unknown root motion; hardware material variation |
| R7, identifiability | Single-contact alternatives; active test assumes fixed obstacle/no new contacts | Guaranteed discrimination in a confined junction |
| R8, mesh search | Static single-contact inverse problem, retaining alternative points | Dynamic/multi-contact equivalence is not established |
| R9, velocity | Known link, accurate geometry, body twist, contact onset, continuing motion; stationary obstacle | Unique contact under full stall, uncertain body twist or general spatial motion |
| R10, active geometry | Known link; applicable geometric/contact-persistence conditions; encoder-only hardware | Unknown-link solution and arbitrary contact migration |
| R11, active PF | Convex obstacle, one region, negligible friction, linear stiffness, approximately zero joint acceleration in the described measurement model | High-friction wedging and switching opposite walls; explicit narrow-tube concern |
| R12, motion learning | Stiff/rigid/stationary obstacles; known meshes; reference simulation; a specified subset of links | New morphology, proximal excluded links, mobile-root motion, compliant/moving walls |
| R13, CDM | Joint + base F/T; known SDF geometry; point contacts; restricted multiplicity/history; sample-distribution output | Calibrated uncertainty, new planar morphology, broad confined-material transfer |
| R14, SCOPE | Known tool geometries; point/no-moment contact; constrained pose sampling; one onboard wrist F/T in bimanual setup | General unknown arm-link contacts; single-arm experiment uses opposing table F/T as an input |
| R15, UniTac | Joint position/torque; single contact; particular labelled location/configuration distribution | Broad morphological/material generalization and confined multi-contact inference |

**Numerical morphology audit status:** this catalog does not claim to have extracted every paper's individual link lengths, widths, mass properties or joint-axis table. The reviewed model/mesh requirements and known experimental architectures are recorded; missing numerical specifications remain [U]. “Known geometry” must not be rewritten as “identical links” or “arbitrary geometry without recalibration.”

## 5. Priorities for this mobile, confined probing platform

The following are proposed assumption-stress axes, **not experiments run in this update**:

1. **Root stability and observation:** truly fixed versus holding successfully, known translation/rotation, unobserved drift/skid, and rocking/mount compliance. Separate inference error from world-registration error.
2. **Contact topology:** tip, intermediate link, multiple links, two contacts on one link, self-contact, and simultaneous front/back arm contact. The two arms can share base motion without touching the same obstacle.
3. **Friction/compliance:** sliding versus stick–slip and jamming; stiff wall versus compliant/damped wall or link covering; loose obstacle versus fixed enclosure. Vary robot-side and environment-side properties separately.
4. **Geometry and model mismatch:** link dimensions, asymmetric widths, joint-zero/axis error, mesh simplification, payload and mount calibration. Differentiate physically changing the robot from merely supplying a wrong model of it.
5. **Actuator and sensing mismatch:** measured versus command-derived effort, motor/link encoder differences, friction/backlash, torque saturation, delay and sensor bias.
6. **History and action feasibility:** brief versus sustained contacts, contact switching, full stall, insufficient clearance for active tests, and recovery after an incorrect candidate becomes dominant.
7. **Map-use criterion:** candidate coverage **and** unsupported occupied space, correct link/count, world-point error, free-space contradiction, and consistency across revisits—not only a favorable error conditional on already-correct detections.

The central additional assumption to track is **identifiability under the actual sensor/load-path and motion configuration**. An accurate forward model, a large neural network or a converged filter can still leave two physically different contact situations indistinguishable.
