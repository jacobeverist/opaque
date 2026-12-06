# Opaque/DarkMapper

This repository contains the experimental code and simulation framework developed for my PhD dissertation research entitled, [Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments](doc/Everist_Dissertation_2015.pdf).

The project investigates how snake-like robotic probes can explore, map, and navigate through unknown confined environments when all external sensors have failed, relying solely on proprioception (joint angles and body contact) and physical interaction with the environment.

## Research Overview

Traditional robotic mapping relies on exteroceptive sensors (cameras, LIDAR, sonar) that can fail in harsh environments—collapsed buildings, deep caves, narrow pipes, or disaster zones. This research demonstrates that a flexible snake robot can build accurate maps using only:

- **Proprioceptive sensing**: Joint angles and actuator states
- **Tactile feedback**: Contact detection from body-environment interaction
- **Motion planning**: Adaptive locomotion gaits and exploration behaviors

The system uses a **physics-based simulator** (MuJoCo; Bullet in the original work) to validate navigation algorithms that enable exploration and mapping through probabilistic pose estimation, Bayesian mapping, and particle filtering.

### Key Contributions

- Novel mapping approach using only proprioception and body contact
- Particle filter-based localization without external landmarks
- Adaptive motion primitives for snake robot navigation
- Junction detection and branching path representation
- ICP-based path alignment and loop closure

## Documentation

- **Final Dissertation**: `doc/Everist_Dissertation_2015.pdf` - Submitted and Accepted Dissertation
- **Dissertation Defense**: `doc/defense/` - PowerPoint Slide Deck
- **Dissertation Materials**: `doc/Dissertation/` - Writing Materials, incomplete
- **Related Research Papers**: `doc/*.pdf` - Published conference/journal papers
- **Algorithm Overview**: `doc/algorithm.txt` - High-level algorithm description
- **Developer Guide**: `CLAUDE.md` - Detailed codebase documentation

## Quick Start

### Prerequisites

The code was developed on Windows with Visual Studio C++ and Python 2. It now runs on Python 3.13; the setup below is tested on macOS (Apple Silicon) with Homebrew.

- Python 3.13 and [uv](https://docs.astral.sh/uv/)

Physics runs on MuJoCo (`mujoco` from PyPI); the Bullet wrapper was removed (see the `legacy-py3` tag).

No compiler is needed. CGAL, OpenCV, Ogre3D, python-graph, pca_module and the Cython modules were replaced:

- Geometry (joint chain poses, stability windows, ICP, alpha shapes, medial axis, graphs, principal axes) is in `src/darkmapper/geometry/`, in numpy and numba.
- Ogre3D visualization was replaced by the MuJoCo viewer (`--viewer`, `--record`).

### Setup

```bash
uv sync --python 3.13     # .venv with darkmapper, mujoco and numba
```

On macOS the viewer (`mjpython`) needs a venv on the python.org framework Python: uv's own Python builds fail in `mjpython` with `Library not loaded: @executable_path/../lib/libpython3.13.dylib`. Use `uv sync --python /Library/Frameworks/Python.framework/Versions/3.13/bin/python3.13`, or `uv venv --clear --python <that path>` and `uv sync` to rebuild an existing venv.

### Running

**Run** (headless; node and map state files and the config used go to `runs/<timestamp>/`; add `--plots` for the debug plots):
```bash
.venv/bin/darkmapper run --max-poses 10
```

**Watch the robot**: `--viewer` opens the MuJoCo viewer following the robot, segments shaded red by joint error; on macOS the viewer needs `mjpython`. `--record run.mp4` writes a video instead, for headless runs. `--rerun spawn` (or `--rerun run.rrd`) logs the walls, actual and estimated posture, node poses, paths, particles, hulls and medial axes to rerun.io.
```bash
.venv/bin/mjpython -m darkmapper.cli run --max-poses 10 --viewer
.venv/bin/darkmapper run --max-poses 10 --record run.mp4 --rerun spawn
```

**Robots**: the default robot is a disk base with a front and a back arm (see Robot Model); `--robot snake` runs the snake. `src/darkmapper/data/short_junction.txt` is a T-junction; in 10 poses the robot maps its side branch as a second path:
```bash
.venv/bin/darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 10
```

### Command-Line Options

- `--config <file.toml>`: run settings (`darkmapper.config.RunConfig`); the options below override it
- `--map <path>`: wall map file (default: the junction map in `src/darkmapper/data/`)
- `--max-poses <int>`: stop once the map has more nodes than this (default: 300)
- `--num-particles <int>`: pose particles per map hypothesis (default: 40)
- `--bloom` / `--no-bloom`, `--bend` / `--no-bend`: bloom and bend spatial features
- `--start-offset <float>`: probe start displacement
- `--robot snake|arm`: robot (default: arm)
- `--out <dir>`: run directory

## Project Structure

```
opaque/
├── src/                    # All source code
│   └── darkmapper/        # sim, viz, geometry, perception, mapping (Bayesian mapping, path graphs), estimation (pose from proprioception, particle filter), control (probe, navigator, behaviors), cli (`darkmapper run`), config, data (wall maps)
├── tests/                 # pytest suite, fixtures recorded from bounded runs
├── tools/                 # fixture recording and comparison, geometry benchmarks
├── doc/                   # Dissertation, papers, presentations
├── CLAUDE.md              # Detailed developer documentation
└── README.md              # This file
```

## Architecture Overview

### Robot Model

The snake robot consists of **~40 segments**, each with:
- Configurable length, width, and height
- Joint angle control with torque limits
- Contact sensors for tactile feedback
- Simulated with **MuJoCoProbe** on `darkmapper.sim.MuJoCoSnake` (MuJoCo physics)

The arm robot (`--robot arm`) is a holonomic disk base (0.12 m radius) with two planar arms of 6 joints, links 0.15 m long and 0.0375 m wide, simulated by `darkmapper.sim.mujoco_arm`. The front arm is mounted on the front edge pointing forward and the back arm on the back edge pointing backward (1.02 m from the base centre to each straight tip), like the snake's front and back halves. At each stop the front arm sweeps ahead into one map node and the back arm sweeps behind into another; joint errors above 0.3 rad mark contacts. Between stops the base drives about 0.3 m, and noisy wheel odometry is the motion prior. The mapper reads both robots through `darkmapper.robot.Body`.

### Mapping System

The mapping architecture uses a sophisticated probabilistic approach:

1. **Pose Estimation** (`darkmapper/estimation/contacts.py`): Extract robot configuration from joint angles and contact points
2. **Bayesian Mapping** (`darkmapper/mapping/bayes_mapper.py`): Incremental map building with uncertainty
3. **Particle Filter** (`darkmapper/estimation/pose_particles.py`): Localization within the map
4. **Path Graphs** (`darkmapper/mapping/map_state.py`, `paths.py`, `junctions.py`): Represent environment as branching paths with junctions
5. **ICP Alignment** (`darkmapper/mapping/gen_icp.py`): Iterative Closest Point for path matching
6. **Branch Detection** (`darkmapper/mapping/branch_points.py`, `branches.py`): Identify when robot departs from known paths

**Key Concept**: Poses are organized into **paths** that branch at **junctions**. The system detects new branches when the robot explores previously unmapped areas, using spline-fitted skeletons to represent paths and ICP to align overlapping segments.

### Navigation Behaviors

Hierarchical motion primitives (`darkmapper/control/behaviors/`), run by `darkmapper/control/navigator.py`:
- **AdaptiveStep**: Adaptive stepping for general navigation
- **PathStep**: Follow computed paths through the map
- **PokeWalls**: Tactile wall exploration
- **Concertina gaits**: Snake-like locomotion patterns
- **FrontExtend**, **HoldPosition**: Basic movement primitives

### Parallelization

The system uses Python `multiprocessing` extensively for computationally intensive operations:
- ICP computation across pose pairs
- Particle filter updates
- Branch detection and path comparison

Process pools are automatically cleaned up on exit.

## Python 3 Migration

The code was converted with `2to3` in 2025 and made to run on Python 3.13, numpy 2 and scipy 1.16 in 2026. Changes beyond `2to3`:

- Mixed tab/space indentation expanded at 8 columns, the width the Python 2 code relied on.
- Integer division restored with `//` where Python 2 `/` produced an integer index or size (`numPixel/2`, `len(x)/n`, multiprocessing chunk sizes).
- Removed scipy aliases (`scipy.arange`, `scipy.cov`, `scipy.polyfit`, `scipy.polyval`) replaced with numpy.
- Builtins `max`, `min`, `round`, `pow`, `divmod`, `abs`, `bool` restored after `from numpy import *`, because numpy 2 exports them and numpy 1.x did not.
- `exec()` of saved state reads its variables from an explicit namespace, because Python 3 `exec` cannot bind function locals.
- `StableCurve` sorts spline input by x, because current scipy rejects decreasing x in `UnivariateSpline`.
- Python 2 ordering of `None` below numbers kept explicitly where a value can be `None`.

See `CLAUDE.md` for developer notes.

## Testing

`tools/check.sh` runs ruff, the format check, pyright and pytest (about 90 s); `tools/check.sh --fast` skips the slow tests (about 10 s). Run `git config core.hooksPath .githooks` once per clone to run the fast checks before each commit. The tests are unit, property (Hypothesis) and fixture tests, both robots in the test maps (`tests/control`), and bounded runs in-process (`tests/test_scenario.py`). `tools/soak.py` runs long runs per map and seed and records each failure with the command that reproduces it.

## Known Limitations

- **Visualization**: the legacy code runs headless; the new `darkmapper` package will use the MuJoCo viewer and rerun.io (see `doc/refactor-plan.md`).
- **Ported geometry**: the alpha shape and medial axis are Python ports of the CGAL and OpenCV versions. The alpha shape returns the longest boundary loop when the alpha shape has several; the C++ version traced only the loop through its first vertex. Results may differ from the dissertation runs at the pixel level.
- **Runtime coverage**: bounded runs cover 12 nodes on the junction map and path following on the dead-end map (`src/darkmapper/data/short_dead_end.txt`). With the arm robot, 10 poses on `short_junction.txt` reach branching.

## Citation

If you use this code in your research, please cite:

```bibtex
@phdthesis{everist_phd_2015,
  author = {Jacob Everist},
  title = {Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments},
  school = {[University of Southern California]},
  year = {2015},
  note = {Available at: https://github.com/jacobeverist/opaque/doc/Everist_Dissertation_2015.pdf}
}
```

See `doc/*.pdf` for related papers.

## License

[Specify license here - e.g., MIT, GPL, Academic Use Only, etc.]

## Contact

For questions about this research or code:
- **Author**: Jacob Everist
- **Dissertation**: See `doc/Dissertation/`
- **Papers**: See `doc/*.pdf`

---

**Note**: This is research code developed during PhD studies. It demonstrates novel algorithms for proprioceptive mapping but was not designed for production use or as a reusable library. The unconventional project structure reflects the exploratory nature of dissertation research.
