# Reproduce the arm-contact localization study

## Source and environment

- Upstream: <https://github.com/jacobeverist/opaque>
- Branch checked: `main`
- Upstream commit: `4bf503d69be9e781e5299fb2329907d69999956e` (merge of PR #70, sim-realism).
- Existing simulator, detector, body kinematics, sweep targets and local-map code were **not edited**. This study adds only analysis files.
- Runtime: Python 3.14.4, MuJoCo 4.1.0; remaining versions are pinned in [contact_localization_requirements.txt](contact_localization_requirements.txt).
- This is a headless batch study, not a UI application. On Academia Co-scientist, its installed dependencies are recorded in `apps/arm-contact-localization/requirements.txt`.

The entire checked-out project is retained under `opaque/`, with its original Git history tip and a separate analysis commit. No archive is necessary.

## Run

From the retained repository root (`opaque/`), in an environment with the pinned requirements installed:

```bash
PYTHONPATH=src NUMBA_CACHE_DIR=/tmp/arm-contact-numba \
  python3 tools/analysis/contact_localization.py --output ..

PYTHONPATH=src NUMBA_CACHE_DIR=/tmp/arm-contact-numba \
  python3 -m pytest tests/sim/test_mujoco_arm.py \
  tests/robots/test_arm_skills.py \
  tools/analysis/test_contact_localization.py -q -o addopts=''
```

The default output is the user-requested folder immediately above `opaque/`. Running again overwrites this study's generated result files there. Change `--output` to preserve them. `--config` selects another JSON configuration.

## Analysis files

- [contact_localization.py](contact_localization.py) — batch sweeps, event matching, native contact logging, geometry scoring, maps, workbook and plots.
- [contact_localization_config.json](contact_localization_config.json) — poses, maps, seed, angular step and matching window.
- [test_contact_localization.py](test_contact_localization.py) — six evaluator checks, including denied access to simulator truth and a numerical observer-effect check.
- [contact_localization_requirements.txt](contact_localization_requirements.txt) — pinned direct runtime and testing dependencies.

## Data schema

The Excel workbook contains `summary`, `events`, `targets`, `event_pairs`, `event_joints`, `event_pixels`, `pixel_summary`, `runs`, and `dictionary` sheets. All geometry is in metres; joint data are radians; timestamps and delays are seconds. Rows are exported analysis measurements, not an editable spreadsheet model.

`contact_geometry.jsonl.gz` contains **all** native wall-contact points at control endpoints, including base and inactive-arm contacts. Each row records run, frame, target, time, link, arm, wall name, geom IDs, xyz and signed gap. Multiple contact points differing only in height can share their 2D location.

`sweep_traces.npz` has 47,932 rows, indexed by `run`, `frame`, and `target`. `time` is seconds within each case (continues across front/back sweeps); `command`, `actual`, and `error` are N×12 radian arrays. `base` and `odometry` are N×3 `(x,y,yaw)` arrays. `links` is N×12×3 `(joint x,joint y,link heading)` simulator truth. `active_wall` and `any_wall` are endpoint labels. These arrays are evaluation outputs and are never fed back to sensing.

`local_maps.npz` uses keys `<case>__<arm>__<field>` with fields `anchor`, `occ`, `sweep`, `boundary`, and `obstacle`. The anchor is the frozen observation-start root pose in world coordinates (base yaw + pi). Raster values and grid coordinates preserve the repository's implementation. Grid parameter `0.05` gives **0.025 m centre spacing**, not 0.05 m. Use `Grid.points` to recover pixel centres.

`run_manifest.json` records configuration, model parameters, versions, source hashes and per-run frame counts. `analysis_summary.json` is the compact machine-readable target-end summary.

## Validation completed

- 31 tests passed: 25 existing simulator/skill tests plus six study tests.
- All 12 full-frame trace arrays were byte-identical across repeated runs in the recorded environment.
- Excel workbook reopened successfully; no spreadsheet error values.
- The native-contact extractor's link sets agreed with `MuJoCoArm.link_wall_contacts()` at every endpoint.
- No initial collision in any case.

This does not establish cross-platform bitwise reproducibility, real-servo performance, continuous-time collision recall or global-map accuracy. Source and dependency pins make those distinctions explicit.
