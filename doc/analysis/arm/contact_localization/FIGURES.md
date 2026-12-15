# Contact methods: the figures

This report explains every figure of the arm contact study: the four figures of the original study (`REPORT.md`, PR #71) and the figures of the contact-method comparison (`CONTACT_METHODS.md`, PRs #72–#75). For each figure it states what is drawn, the legend, and what the figure shows. The numbers quoted come from the evaluations behind the figures (`tools/analysis/contact_methods/evaluate.py`, frozen parameters in `params.json`).

## Terms

| Term | Meaning |
|---|---|
| sweep | one arm fans from −90° to +90° off its straight direction while the other arm is held straight; a sequence of joint targets |
| target end | the end of one sweep target: settled, contact (stall) or timeout; the unit every rate is counted over |
| touching end | a target end at which a link of the swept arm touches a wall in the simulator (ground truth) |
| true contact | the simulator's contact point between a link and a wall, used only for scoring |
| declared | a touching end that a detector (M0, D1 or D2) declared a contact; the localization panels score these, and the M0 quad is computed for each of them, also where M0's own detector missed it |
| covered | a method's output lies within 2 cm of a true contact point of the event |
| resolved | the method returned at least one candidate; an unresolved event is one where the method abstains |
| multi-link | an event where two or more links touch at once |

Methods, as named in `CONTACT_METHODS.md`:

| Name | What it is | Source |
|---|---|---|
| M0 | legacy rule: stall detector (joint error > 0.3 rad with the arm stopped) and a 0.15 m obstacle quad beyond the swept arm's tip | this repository |
| D1 | contact when the servo-law torque estimate exceeds a threshold at rest | Haddadin, De Luca & Albu-Schäffer, IEEE T-RO 2017, §III |
| D2 | contact when the generalized-momentum observer residual exceeds a threshold, moving or at rest | Haddadin et al. 2017, §III-C, eqs. 29–31 |
| M2o | torque-consistent contact-point search on the observer residual: every surface point whose compressive force explains the joint torques | Popov, Klimchik & Pashkevich, IEEE RA-L 2021, eq. 4 |
| M2f | M2 with the force inside a friction cone, μ = 1 | Pang, Umenberger & Tedrake, ICRA 2021, eqs. 1–2 |
| M2p | two-contact fit, used only where M2o has no answer: pairs of surface points whose two forces explain the torques | this study, after Popov et al. 2021 and Pang et al. 2021 |

Recordings: `ideal` (kp 20, ±2 N m servos), `xm430` (Dynamixel XM430-W350 model: kp 40, ±4.1 N m, friction, 4096-count encoders, effort noise), `friction` (ideal servos, wall friction 0.5), `longarm` (2 links of 0.45 m by 0.05 m per arm instead of 6 of 0.15 m by 0.0375 m, ideal servos). Each geometry recording is 9 maps × 3 base starts × 2 sweeps.

## 1. The original study

### 1.1 Tip quads against native contacts

![Swept free space, native contacts, tip quads and retained obstacle pixels for four base poses, front and back sweeps](contact_location_overlays.png)

Figure 1. Four base poses on the short test maps (rows: `straight_mid`, `straight_near_end`, `junction_approach`, `junction_mouth`), front sweep left and back sweep right, in world coordinates (m).

Legend: grey bars, walls; cyan dots, free space swept by the arm; dark blue dots, native contact points from the simulator; orange outlines, the M0 tip-ahead obstacle quads, one per declared stall; red squares, obstacle pixels that remain in the node's local map after the boundary clipping.

What it shows: the stalls are real contacts (every declared stall has a native contact), but the quads are placed beyond the tip, while most native contacts lie along the arm at the tube walls. In the straight tube the four central diamond-shaped quads sit at the centre line, 0.15–0.2 m from any wall: the coiled arm stalls with its middle links on the walls and its tip pointing along the tube. Only the quads at the wall-facing ends of the fan touch a wall. The retained red pixels lie on the walls in those cases, and inside the junction branch in `junction_approach` front, where the quad was placed in free space.

### 1.2 Displacement of the tip cue

![Tip-quad error against tip distance, against time in target, and by contact class](contact_displacement.png)

Figure 2. Localization error of the tip cue for the declared stalls of the study. Colours: the four base poses.

- Left: distance from the tip quad to the nearest native contact (y) against distance from the tip to the nearest native contact (x). The points lie near the diagonal: the quad's error is the tip's distance from the contact. A cluster near zero (tip on the wall) and one at 0.12–0.155 m (the contact one or more links behind the tip) show two kinds of stall.
- Centre: tip-to-contact distance against time since the first contact within the target. There is no trend with time, so the error is not from a late or early declaration.
- Right: box plot of tip-to-contact distance for stalls whose contact includes the distal link and for intermediate-only stalls (orange line median, green triangle mean, circles outliers). Distal stalls have a median of about 0.02 m; intermediate-only stalls about 0.15 m, one link length.

### 1.3 The largest misses

![Arm configurations of the four stalls with the largest quad-contact gaps](largest_contact_misses.png)

Figure 3. The four declared stalls with the largest gap between the tip quad and the nearest native contact (0.155–0.177 m).

Legend: grey bars, walls; light blue chain, the held arm; teal chain, the swept arm, joints numbered 0 (base) to 5 (tip); dark blue dot, the native contact; orange square, the tip quad with its tick pointing back to the tip.

What it shows: in the top-left case the contact is on link 2 while links 3–5 run on into the junction; the quad is placed beyond the tip, 0.177 m from the contact. In the other three the contact is at the joint between links 4 and 5, on the wall, and link 5 is folded back toward the tube centre; the quad is placed one link beyond that folded tip, inside the tube. These intermediate-link contacts motivated the torque-based methods.

## 2. The geometry scenarios

![The nine scenario maps with base starts and reach circles](contact_geometries.png)

Figure 4. The nine maps (`tools/analysis/contact_methods/maps/`), in metres.

Legend: black lines, walls; red circles, the base at each of the three starts, with a red arrow for the base heading; dotted blue circles, the reach of the straight arms (1.02 m from the base centre) at each start.

| Map | Geometry | What it tests |
|---|---|---|
| narrow_tube | 0.30 m tube, dead end | coiled arm touching both walls |
| wide_tube | 0.80 m tube, dead end | contacts near the tip, many targets settle free |
| room | 2.4 m square off a 0.4 m tube | walls mostly out of reach |
| l_bend | 90° corner | the inner corner pressing on link sides |
| oblique_end | dead end at 45° | contact normals oblique to the arm |
| sawtooth | one wall of 0.10 m teeth at 0.20 m pitch | vertex contacts, two flanks at once |
| post | 0.1 m spur to the centre line of a 0.8 m tube | a convex obstacle inside reach |
| funnel | taper from 0.8 to 0.3 m | varying width |
| y_junction | 0.4 m branch at 45° | junction mouth, acute corner |

## 3. Per-scenario figures, ideal servos

Each figure has three panels in world coordinates over the same background.

Common legend: black lines, walls; light grey lines, the true posture of the swept arm every 60 frames (one second), so the grey fans show where each sweep went; black dots, true contact points.

- Left panel, detection: one dot per touching end at its true contact, coloured by the detector that found it: teal D1 (D1 found it; on every recording D1 includes M0's declarations), blue D2 only, yellow M0 only, red missed by all three. The title gives the touching-end count and the recall of M0, D1 and D2.
- Centre panel, M0: the tip-ahead quad of each declared touching end, teal when it covers the true contact, red when it does not.
- Right panel, M2o: blue dots, the candidate points of each declared touching end; orange line, from a true contact to its nearest candidate (visible only when the candidate is more than a few millimetres off); red cross, a declared contact for which M2o abstained.

Method outputs are body-relative and are drawn through the true base pose at the event, so the figures show localization error without base drift.

Panel numbers for the nine figures (declared touching ends):

| Map | Touching | D1 | D2 only | missed | Declared | M0 covered | M2o resolved | M2o covered | M2p added | M2p covered |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| narrow_tube | 369 | 338 | 9 | 22 | 347 | 156 | 327 | 326 | 20 | 346 |
| wide_tube | 198 | 185 | 6 | 7 | 191 | 99 | 185 | 185 | 6 | 191 |
| room | 31 | 27 | 1 | 3 | 28 | 16 | 26 | 25 | 2 | 27 |
| l_bend | 307 | 287 | 12 | 8 | 299 | 120 | 298 | 295 | 1 | 296 |
| oblique_end | 307 | 295 | 4 | 8 | 299 | 129 | 286 | 285 | 13 | 298 |
| sawtooth | 298 | 250 | 40 | 8 | 290 | 107 | 262 | 262 | 24 | 281 |
| post | 218 | 191 | 22 | 5 | 213 | 90 | 196 | 195 | 17 | 212 |
| funnel | 264 | 246 | 5 | 13 | 251 | 125 | 247 | 243 | 4 | 247 |
| y_junction | 290 | 278 | 8 | 4 | 286 | 121 | 282 | 278 | 4 | 282 |

### 3.1 narrow_tube

![narrow_tube, ideal servos](figures/geometry/ideal/narrow_tube.png)

Figure 5. Detection: almost every dot is teal; the 22 red misses lie on the walls at the centre of each fan, where the coiled arm slides along the wall without stopping. M0: the teal quads beyond the walls at the ends of each fan are correct; the red quads in the centre of the tube are the coiled-arm stalls of Figure 1, with the tip pointing along the tube. M2o: candidates sit on the wall at each contact; the short blue streaks across the tube near x = 0.25 and 0.5 are events whose candidate set runs along a link. The red crosses at the walls are the two-wall events, where the arm presses on both walls and no single contact explains the torques.

### 3.2 wide_tube

![wide_tube, ideal servos](figures/geometry/ideal/wide_tube.png)

Figure 6. The 0.8 m tube leaves many targets free, so there are fewer touching ends. M0 covers 99 of 191: the teal quads are at the walls, and the red quads form two rows inside the tube at y ≈ ±0.25, where the tip has folded back from a contact on an earlier link. M2o covers 185 of 191; its 6 abstentions are on the lower wall.

### 3.3 room

![room, ideal servos](figures/geometry/ideal/room.png)

Figure 7. Inside the room only two targets reach a wall (the top wall at y = 1.2); every other contact is in the entrance tube and at the doorway corners. Two of the three misses, the red dots at (0, ±0.57), are contacts with the room's wall beside the door, missed by all detectors: the arm brushes the wall and keeps moving. M0's red quads in the tube centre are the coiled-arm case again. M2o abstains at the doorway corners, where the arm touches both the tube end and the corner.

### 3.4 l_bend

![l_bend, ideal servos](figures/geometry/ideal/l_bend.png)

Figure 8. Contacts lie on both legs; the few red misses are on the horizontal leg and at the dead end of the vertical leg (1.2, 2.3). M0's red quads lie on the centre line of both legs (coiled arm). M2o resolves 298 of 299 and covers 295; its one abstention is at (0.15, 0.2).

### 3.5 oblique_end

![oblique_end, ideal servos](figures/geometry/ideal/oblique_end.png)

Figure 9. The 45° end is touched at only a few points near its lower corner; most contacts are on the two tube walls. M0's red quads again lie along the centre line. M2o covers 285 of 299, with abstentions spread over both walls.

### 3.6 sawtooth

![sawtooth, ideal servos](figures/geometry/ideal/sawtooth.png)

Figure 10. Detection: the blue D2-only dots cluster in the tooth valleys of the lower wall, around x = −0.3 to 0.8. There the tip enters a valley and wedges between two flanks while still moving, which D1 (at rest) misses and D2 (moving) finds. M0: the red quads in the middle of the tube are stalls with contacts on the teeth behind the tip. M2o: the red crosses are in the same valleys, where the arm touches two flanks; these are the events M2p was built for (Figure 15).

### 3.7 post

![post, ideal servos](figures/geometry/ideal/post.png)

Figure 11. The spur from the lower wall reaches the centre line at x = 0.9–1.0. M0's red quads are spread through the tube: the arm wraps around the spur and the tip points away from the contact. M2o's crosses lie on the lower wall at x = 0.5–1.3, where the arm touches the spur and the lower wall at once.

### 3.8 funnel

![funnel, ideal servos](figures/geometry/ideal/funnel.png)

Figure 12. Contacts follow both tapered walls. D1's misses (red) are on the taper. M0's red quads fill the middle of the funnel and the narrow end. M2o's four abstentions are on the taper, at x ≈ 0.45 and 1.1.

### 3.9 y_junction

![y_junction, ideal servos](figures/geometry/ideal/y_junction.png)

Figure 13. The branch at 45° with its obtuse corner at (0.9, 0.2) and acute corner at (1.5, 0.2). M0's red quads run up the centre of the branch. M2o covers the contacts in both legs; its abstentions are at the two corners of the branch mouth, where the arm touches the corner and a wall.

## 4. Overviews of the six-link arm

Each overview repeats the right panel of the per-scenario figures for all nine maps in a 3 × 3 grid, with the same legend (grey arms, black true contacts, blue candidates, orange nearest-candidate error, red cross unresolved). Panel titles give resolved and covered counts of the declared touching ends.

### 4.1 M2o, ideal servos

![M2o overview, ideal servos](figures/geometry/overview_geometry-ideal-01.png)

Figure 14a. The nine right panels of Section 3 side by side. The crosses concentrate in three places: the centre of narrow_tube, the valleys of sawtooth and the base of the post. Each is a place where the arm touches two surfaces at once.

### 4.2 M2o, xm430 servos

![M2o overview, xm430 servos](figures/geometry/overview_geometry-xm430-01.png)

Figure 14b. The same with the XM430 servo model, with the floor of M2 scaled to the encoder resolution and joint friction (`CONTACT_METHODS.md`, "xm430 residual floor"). The pattern matches Figure 14a. The few long orange lines (wide_tube near x = 0.3 and 0.5, post at x = 0.2–1.6) are events where the candidates are inside the tube, 0.2–0.3 m from the contact: friction and quantization leave a residual that a wrong point explains as well. New crosses appear at the dead ends of l_bend and y_junction and at the room's entrance.

### 4.3 M2f, wall friction 0.5

![M2f overview, wall friction 0.5](figures/geometry/overview_geometry-friction-01.png)

Figure 14c. With wall friction 0.5 the contact force has a tangential part. The friction-cone fit M2f is drawn (M2o assumes a normal force). Its abstentions are many more: narrow_tube 83 of 377 and sawtooth 55 of 309 unresolved, at the centre of the tube and in the valleys. Friction makes one contact look like several to a normal-force fit, and the cone admits more points, so the candidate sets are wider (the blue streaks along links in narrow_tube and oblique_end).

## 5. Two-contact fit (M2p)

The right panel draws M2p. Blue candidates are those of events M2o resolved (M2p keeps M2o's answer there); purple candidates are those of events M2o left unresolved and M2p added. The title counts resolved and covered for M2p as a whole.

### 5.1 Ideal servos

![M2p overview, ideal servos](figures/geometry/overview_geometry-ideal-01_m2p.png)

Figure 15. Every red cross of Figure 14a is now a purple set, except four in sawtooth. The purple sets in narrow_tube are blobs spanning the tube at the centre of each fan: points on both walls and on the link between them. In sawtooth they rise as vertical streaks from the valleys, in post they follow the arm around the spur. Most purple sets include the true contacts (346 of 347 covered in narrow_tube) but also many points between them; over all events M2p adds, 36% of the points are more than 5 cm from any contact.

### 5.2 Wall friction 0.5

![M2p overview, wall friction 0.5](figures/geometry/overview_geometry-friction-01_m2p.png)

Figure 16. With friction the pair fit adds the most: purple fills the centre of narrow_tube, the valleys of sawtooth, the funnel's taper and the base of the post. In narrow_tube M2f resolves 294 of 377 (Figure 14c) and M2p, building on M2o, 352; the remaining crosses are at the centre of narrow_tube and in sawtooth. A tangential force on one contact is explained as two normal forces, which is one reason the sets are wide.

## 6. Long-link arm

The same three-panel figures and overviews for the arm with two 0.45 m links per arm. The grey fans have fewer, straighter lines (2 links per arm). Panel numbers (declared touching ends):

| Map | Touching | D1 | D2 only | missed | Declared | M0 covered | M2o resolved | M2o covered | M2p added | M2p covered |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| narrow_tube | 156 | 156 | 0 | 0 | 156 | 156 | 72 | 72 | 84 | 156 |
| wide_tube | 107 | 102 | 0 | 5 | 102 | 85 | 100 | 66 | 2 | 68 |
| room | 29 | 29 | 0 | 0 | 29 | 29 | 14 | 14 | 15 | 29 |
| l_bend | 155 | 153 | 1 | 1 | 154 | 135 | 70 | 70 | 84 | 154 |
| oblique_end | 154 | 154 | 0 | 0 | 154 | 154 | 70 | 70 | 84 | 154 |
| sawtooth | 153 | 152 | 1 | 0 | 153 | 130 | 81 | 73 | 72 | 145 |
| post | 129 | 127 | 0 | 2 | 127 | 104 | 111 | 55 | 16 | 71 |
| funnel | 134 | 131 | 2 | 1 | 133 | 114 | 105 | 81 | 28 | 109 |
| y_junction | 157 | 157 | 0 | 0 | 157 | 144 | 78 | 73 | 79 | 152 |

### 6.1 M2o overview

![M2o overview, long-link arm](figures/geometry/overview_geometry-longarm-01.png)

Figure 17. Two patterns appear that the six-link arm does not show.

- In narrow_tube, l_bend, oblique_end, sawtooth and y_junction about half the declared contacts are crosses. The long arm cannot coil: in a tube up to 0.4 m wide it wedges across with link 1 on one wall and the tip on the other. Two contacts on two links leave a residual of about 1.8 N m that no single contact explains, so M2o abstains.
- In wide_tube, funnel and post the resolved sets are long blue chains along both links (the V shapes at x = 0.1 and 0.5 in wide_tube). With two joint torques, one contact point and one force are weakly constrained, and points along most of the arm fit within the 0.02 N m keep tolerance. The coverage counts are therefore loose: a set along the whole arm covers the contact without placing it.

### 6.2 M2p overview

![M2p overview, long-link arm](figures/geometry/overview_geometry-longarm-01_m2p.png)

Figure 18. Every cross of Figure 17 is now purple. In the tubes the purple sets are X shapes spanning the tube: each is both links, end to end, of a wedged arm. The pair fit finds the two contacts on the right links (every two-link event in narrow_tube, l_bend and oblique_end is covered at both contacts) but cannot place them along the link: two torques per arm give one equation per unknown force and none for the positions. In the room the purple chain from (1.4, 0.4) to (1.55, 1.2) is the arm, both links, at the events that touch the top wall.

### 6.3 Per-scenario figures

The per-scenario figures use the M2p right panel. In the centre panel the long-link quads are 0.45 m long rectangles, one link length beyond the tip.

![narrow_tube, long-link arm](figures/geometry/longarm/narrow_tube_m2p.png)

Figure 19. narrow_tube. Detection: D1 and D2 find every touching end (D1 1.00), because the long links give larger joint torques. M0: every quad is teal, 156 of 156: the tip of a wedged long link is on the wall, so the quad at the tip covers the contact. M2p: the X-shaped purple sets of Figure 18. For this arm and tube the legacy tip cue is the better single answer, because it covers every contact with one 0.45 m rectangle while M2p's sets span both links.

![wide_tube, long-link arm](figures/geometry/longarm/wide_tube_m2p.png)

Figure 20. wide_tube. The red M0 quads in the tube centre are stalls with link 1 on the wall and the tip in free space. The blue V-shaped M2o sets along both links cover 68 of 102; the purple sets at the lower left are two-contact events at the start of a sweep.

![post, long-link arm](figures/geometry/longarm/post_m2p.png)

Figure 21. post. The arm reaches over and around the spur. M2p resolves all 127 but covers 71: the purple chains follow the arm from the upper wall around the spur to the lower wall, and the orange lines from the upper-wall contacts to blue candidates on the arm show events where the nearest candidate is 0.1–0.3 m away.

![room, long-link arm](figures/geometry/longarm/room_m2p.png)

![l_bend, long-link arm](figures/geometry/longarm/l_bend_m2p.png)

![oblique_end, long-link arm](figures/geometry/longarm/oblique_end_m2p.png)

![sawtooth, long-link arm](figures/geometry/longarm/sawtooth_m2p.png)

![funnel, long-link arm](figures/geometry/longarm/funnel_m2p.png)

![y_junction, long-link arm](figures/geometry/longarm/y_junction_m2p.png)

Figure 22. room, l_bend, oblique_end, sawtooth, funnel and y_junction. In the tube-like maps (l_bend, oblique_end, sawtooth, y_junction) the pattern is narrow_tube's: wedged arm, X-shaped M2p sets and teal M0 quads at the tip. In funnel the arm wedges only in the 0.3 m end; in the wide section the M2o chains along the links return.

## 7. What the figures do not show

- Base drift: candidates are drawn through the true base pose. The methods use odometry; `CONTACT_METHODS.md` gives the effect of drift on the free-space filter M4, which no figure draws.
- The free-space filter M4: no panel applies it.
- The randomized-plant and latency recordings, and the route runs on the nine maps (hull-vertex wall labels and path ends): their results are tables in `CONTACT_METHODS.md`, with no figures.
- Uncertainty: the counts in the panel titles are single recordings; the case-bootstrap intervals are in `CONTACT_METHODS.md`, "Uncertainty".

## Reproducing the figures

```bash
R=doc/analysis/arm/contact_localization/runs
F=doc/analysis/arm/contact_localization/figures/geometry
P=tools/analysis/contact_methods/render.py
.venv/bin/python $P $R/geometry-ideal-01 --out $F/ideal                        # Section 3
.venv/bin/python $P $R/geometry-ideal-01 --overview --out $F                   # Figure 14a
.venv/bin/python $P $R/geometry-xm430-01 --calibrate-d1 --overview --out $F    # Figure 14b
.venv/bin/python $P $R/geometry-friction-01 --calibrate-d1 --mu 1.0 --overview --out $F   # 14c
.venv/bin/python $P $R/geometry-ideal-01 --method m2p --overview --out $F      # Figure 15
.venv/bin/python $P $R/geometry-friction-01 --calibrate-d1 --mu 1.0 --method m2p --overview --out $F  # 16
.venv/bin/python $P $R/geometry-longarm-01 --calibrate-d1 --overview --out $F  # Figure 17
.venv/bin/python $P $R/geometry-longarm-01 --calibrate-d1 --method m2p --overview --out $F  # 18
.venv/bin/python $P $R/geometry-longarm-01 --calibrate-d1 --method m2p --out $F/longarm     # 19-22
```

The recordings (`runs/`) are not committed; `tools/analysis/contact_methods/record.py` writes them (`CONTACT_METHODS.md`, "Geometry scenarios"). Figures 1–3 come from the original study (`tools/analysis/CONTACT_LOCALIZATION_README.md`) and Figure 4 from `scenarios.py maps`.
