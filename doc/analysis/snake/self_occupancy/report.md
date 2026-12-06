# Proprioceptive self-occupancy replay

This rebuild supersedes the earlier synthetic tube-contour/Morris demonstration. The earlier tube-mapping report and exports (`doc/analysis/snake/tube_mapping_2009/`) are a separate study and do not validate this occupancy workflow.

## Reference and input
- Repository: https://github.com/jacobeverist/opaque, pinned commit `12e51e1778b6aa0387a200ba4b0f57964aca322e`.
- Input: opaque recorded simulator fixture: tests/fixtures/posture_sequence.npz; SHA-256 `fe7e0e13dbc3c4057fa68e0e8a7f3afa9627d3fa1b609dfb4d9ce8d42e8d1780`.
- 181 selected samples from 541; 40 links; 39 measured servo angles.
- Inclusive sample window 0–180, stride 1; coordinates in metres, root heading in radians.
- Link dimensions 0.15 × 0.15 m. Demo length is in the fixture; width 0.15 m is a configurable assumption (repository config default 0.15 m), not fixture metadata.

## Implemented pipeline
1. Load only joint observations and sample IDs (optional user-supplied root poses). Never load simulator `gnd_poses`, commands, environment walls or synthetic contact events.
2. Register the selected local episode using **stable** anchoring. Stable mode uses the pinned repository's `stabilized_root_pose`/`StableCurve` to hold the better-matching half to the first selected posture. This is conditional local registration, not a global SLAM recreation.
3. Use unmodified pinned `free_space_quads` to construct every rectangular link from the internal root joint; union the sampled footprints exactly with Shapely. No interpolation between records is assumed.
4. Rasterize cell centers on a regular 0.03 m grid; record the first-observed sample of each cell. This explicitly differs from the repository's legacy `Grid` half-spacing and offset; no raster bitwise-parity claim is made.
5. Apply pinned `alpha_shape` with seeded 10⁻⁶ m jitter to all free-cell centers; selected alpha = 0.2 m² (squared circumradius). Preserve the source function's longest-loop convention. Do not count alpha-only fill as measured free space. The app does not run full local-node segmentation, contact probing, GPAC, ICP or global mapping.

## Results
| Quantity | Value |
|---|---:|
| Exact sampled footprint union | 4.23985 m² |
| Raster center estimate | 4.23810 m² |
| Alpha hypothesis area | 4.64355 m² |
| Unsupported alpha fill (still unknown) | 0.45405 m² |
| Observed footprint area omitted by alpha | 0.05035 m² |
| Exact-union components / holes | 1 / 2 |

The area estimates are deterministic geometry, not uncertainty bounds. The alpha sweep varies only squared circumradius while holding observed cell centers fixed; it is not a physical sensitivity analysis. Display boundaries are simplified by gridSpacing/6 with topology preservation; GeoJSON retains unsimplified union geometry in a local metric frame (not longitude/latitude).

## Interpretation limits
- Free space is conditional on accurate link geometry, angles and registration; a free/unknown frontier is not a measured wall.
- Only recorded sample footprints are accumulated. Between-sample motion is not interpolated or claimed free.
- Alpha is a squared circumradius in m². Its single longest loop can discard components or fill unknown holes; added area is never counted as observed free space.
- The demo is a committed simulator recording, not a physical-robot experiment. No environment geometry, command angles, contact events or gnd_poses are consumed.
- Stable-half anchoring holds the better-matching half to the FIRST selected posture. This is a local anchoring assumption, not global odometry or a guarantee against slip; select a single anchored episode.

## Your data
Use NPZ or JSON with `joints` (samples × joints), optional `frame` (strictly increasing), optional `root_poses` (samples × 3: x m, y m, heading rad). Alternatively use CSV/XLSX with consecutive q0,q1,... columns, optional frame, and optional root_x,root_y,root_heading. The controls specify angle units and link geometry; input metadata does not override them. Demo angles are always radians. StableCurve mode requires exactly 39 joints. For other link counts choose fixed or supplied-pose registration. The JSON template is deliberately straight/zero, for schema illustration only.

Repository lineage: the modern port includes the dissertation-era free/unknown occupancy and alpha-shape approach. It is not equivalent to the 2009 paper's stable-pose peak/trough spline contour pipeline. The frontier here is not called a wall. No explicit repository license was found at the pinned revision. The adapter is `tools/analysis/self_occupancy/occupancy_model.py`; `fetch_reference.py` fetches the pinned source and fixture into `reference/` (ignored by git).
