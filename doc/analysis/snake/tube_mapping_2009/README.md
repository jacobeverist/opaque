# Tube mapping stress test (2009 contour method, synthetic)

## What it is

A kinematic model, with no physics engine, of the mapping loop in Everist & Shen (2009): a 40-link snake in a stable sinusoidal posture (70° amplitude) moves through a synthetic sinusoidal tube 20 m long and 0.40–0.45 m wide. At each keyframe it

1. forms a scan of three curves (peak, trough, centerline) from contact points sampled on the analytic tube walls, perturbed by joint-angle noise propagated through forward kinematics;
2. integrates a raw odometry increment: the true keyframe-to-keyframe displacement plus joint-noise error plus a slip term from an assumed friction law;
3. corrects the increment by fitting the current scan to the previous one (Powell search over x, y, θ on summed nearest-curve distances, bounded around the odometry guess);

and compares the raw and corrected endpoint positions with the true one. Morris screening ranks seven factors (segment length and width, wall friction, tube width, joint amplitude, joint noise, slip multiplier) by their effect on the corrected endpoint error, and a 7×7 grid maps the error over two chosen factors. The default run is 114 cases.

## What is assumed, not measured

- The slip law `slip_fraction = multiplier · (0.025/(μ+0.08) + 0.007μ + 2.5·max(0, D−reach)/D)` and the per-increment slip draws are invented closures with no calibration.
- Contacts come from the analytic walls, not from a contact model or a sensed body; an insufficient reach blends the curves toward the straight body.
- Tube width is constant within a run.
- The fit is capped at 6 iterations and 90 objective evaluations per keyframe.

## What it found

In the selected case the correction made the endpoint error worse (1.355 m corrected against 0.346 m raw over 20 m), so the model does not reproduce the paper's reported improvement. Whether that comes from the scan construction, the fit cap or the bounds has not been examined. The sensitivity ranking is therefore conditional on the assumed closures and is not a result about the robot.

## Valid uses

The model is useful as a fast harness for one question: under what odometry error, scan noise and corridor shape does local scan-to-scan registration reduce endpoint drift, and when does it increase it? It runs in seconds per case, isolates the registration step from robot dynamics, and makes the error laws explicit, so they can be replaced.

Use it for:
- screening which error sources the registration step is sensitive to, before spending simulator time;
- testing the registration step's failure modes (featureless straight sections, bounded search, under-converged fits) in isolation;
- trying the arm platform's odometry model (noise proportional to each increment, as in `sim/mujoco_arm.py`) in place of the slip law.

Do not use it for:
- statements about physical slip, friction or anchoring, which it assumes;
- statements about the current mapper, which registers medial axes of alpha hulls with particles and branch hypotheses, not three-curve contours;
- reproducing the 2009 paper's numbers.

A study using it should state the replaced closures, check the registration step on noise-free input first (corrected error should not exceed raw error), and report raw and corrected errors together. `doc/analysis/proposed_experiments.md` records one such study.

## Files and reproduction

`report.md` (generated report), `run_config.json` (the run's settings), `exports/` (per-case JSON, sensitivity workbook, figures; `robot_proprioception_geometry.png` shows the modeled posture; the script does not regenerate it).

```bash
python tools/analysis/tube_mapping_2009/tube_mapping_model.py --out runs/tube_mapping_2009 --config doc/analysis/snake/tube_mapping_2009/run_config.json
```

Source: Everist, J. & Shen, W.-M. (2009). Mapping opaque and confined environments using proprioception. IEEE ICRA. DOI 10.1109/ROBOT.2009.5152592.
