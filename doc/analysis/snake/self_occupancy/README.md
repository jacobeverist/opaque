# Self-occupancy replay (snake, `12e51e1`)

Replays the recorded snake fixture `tests/fixtures/posture_sequence.npz` (181 of 541 samples, 39 joints), unions the sampled link footprints exactly with Shapely, rasterizes them on a 0.03 m grid and applies `alpha_shape`, reporting how much area the alpha hull adds beyond the observed union (0.454 m²) and how much observed area it drops (0.050 m²). It uses the pinned repository functions `free_space_quads`, `alpha_shape` and `stabilized_root_pose`; it does not run local-node segmentation, contact probing, GPAC, ICP or global mapping.

It applies to the snake only: stable-half anchoring requires exactly 39 joints. It is not a view of the dual-arm robot.

Files: `report.md` (method, results, limits), `validation.md` (software checks), `occupancy_config.json` (the run's settings), `joint_history_template.json` (input schema example), `exports/` (exports: per-sample results, GeoJSON contours in a local metric frame, map figure, metrics workbook).

Reproduce, from the repository root:

```bash
cd tools/analysis/self_occupancy
python fetch_reference.py        # pinned source and fixture into reference/ (ignored by git); needs network
python occupancy_model.py --output ../../../runs/self_occupancy --config ../../../doc/analysis/snake/self_occupancy/occupancy_config.json
```

The fixture is unchanged since `12e51e1` (same SHA-256). `perception/local_maps.py` and `perception/posture.py` have changed since then, so the replay fetches the pinned versions rather than importing the installed package.
