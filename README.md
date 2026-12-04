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
- A C/C++ compiler (Xcode command line tools on macOS) for the remaining Cython modules

Physics runs on MuJoCo (`mujoco` from PyPI); the Bullet wrapper was removed (see the `legacy-py3` tag).

CGAL, OpenCV, Ogre3D, python-graph and pca_module are no longer needed:

- `alphamod` (alpha shapes, was CGAL) and `medialaxis` (skeletonization, was OpenCV) are pure-Python ports in `src/modules/alphashape/alphamod.py` and `src/modules/medialaxis/medialaxis.py`.
- python-graph 1.3.1 is vendored and ported in `src/modules/graph/`; `nipals_mat` from pca_module is ported in `src/modules/pca_module.py`.
- Ogre3D visualization was removed; `startSim.py` runs headless with `CmdDrawThings`.

### Setup

```bash
uv sync --python 3.13     # .venv with darkmapper, mujoco and the legacy build tools

cd src/modules && ../../.venv/bin/python setup.py build_ext --inplace
cd nelmin && ../../../.venv/bin/python setup.py build_ext --inplace
```

### Running

**Watch the robot** (replaces the Ogre animation): `--viewer` opens the MuJoCo viewer following the robot, segments shaded red by joint error; on macOS the viewer needs `mjpython`. `--record run.mp4` writes a video instead, for headless runs.
```bash
mkdir -p ~/opaque-run && cd ~/opaque-run
~/projects/opaque/.venv/bin/mjpython ~/projects/opaque/src/startSim.py --maxNumPoses 10 --viewer
~/projects/opaque/.venv/bin/python ~/projects/opaque/src/startSim.py --maxNumPoses 10 --record run.mp4
```

**Smoke test** (startup, MuJoCo snake movement, mapping data processing; a few seconds):
```bash
cd src
../.venv/bin/python tests/smoke_test.py
```

**Full simulation** (headless):
```bash
cd src
../.venv/bin/python startSim.py --maxNumPoses 10
```

### Command-Line Options

- `--mapFile <path>`: Load environment map from file
- `--maxNumPoses <int>`: Maximum number of poses to generate (default: 300)
- `--numPoseParticles <int>`: Number of pose particles for particle filter (default: 40)
- `--bloomFeature` / `--no-bloomFeature`: Enable/disable bloom spatial features
- `--bendFeature` / `--no-bendFeature`: Enable/disable bend spatial features
- `--startOffset <float>`: Probe start displacement offset

## Project Structure

```
opaque/
├── src/                    # All source code
│   ├── opaque/            # Core navigation & mapping system
│   │   ├── robot/         # Snake robot model (MuJoCoProbe)
│   │   ├── behaviors/     # Motion primitives and gaits
│   │   ├── maps/          # Bayesian mapping, particle filter, path graphs
│   │   ├── pose/          # Pose estimation from proprioception
│   │   └── tests/         # Integration tests
│   ├── modules/           # C++/Cython extension modules
│   │   ├── alphashape/    # Alpha shape computation (alphamod.py)
│   │   ├── medialaxis/    # Medial axis extraction (medialaxis.py)
│   │   ├── graph/         # python-graph 1.3.1, ported to Python 3
│   │   └── *.pyx          # Math utilities (transforms, ICP, stability)
│   ├── testData/          # Test datasets and results
│   ├── tests/             # Unit tests
│   ├── startSim.py        # Main entry point (with visualization)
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

### Mapping System

The mapping architecture uses a sophisticated probabilistic approach:

1. **Pose Estimation** (`opaque/pose/`): Extract robot configuration from joint angles and contact points
2. **Bayesian Mapping** (`opaque/maps/BayesMapper.py`): Incremental map building with uncertainty
3. **Particle Filter** (`opaque/maps/ParticleFilter.py`): Localization within the map
4. **Path Graphs** (`opaque/maps/MapState.py`): Represent environment as branching paths with junctions
5. **ICP Alignment** (`opaque/maps/gen_icp.py`): Iterative Closest Point for path matching
6. **Branch Detection**: Identify when robot departs from known paths

**Key Concept**: Poses are organized into **paths** that branch at **junctions**. The system detects new branches when the robot explores previously unmapped areas, using spline-fitted skeletons to represent paths and ICP to align overlapping segments.

### Navigation Behaviors

Hierarchical motion primitives (`opaque/behaviors/`):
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

**Smoke test** (use this to check an environment or a change):
```bash
cd src
../.venv/bin/python tests/smoke_test.py
```

**darkmapper tests** (repo root): `uv run pytest`

## Known Limitations

- **Visualization**: the legacy code runs headless; the new `darkmapper` package will use the MuJoCo viewer and rerun.io (see `doc/refactor-plan.md`).
- **Ported geometry**: `alphamod` and `medialaxis` are Python ports of the CGAL and OpenCV versions. `alphamod` returns the longest boundary loop when the alpha shape has several; the C++ version traced only the loop through its first vertex. Results may differ from the dissertation runs at the pixel level.
- **Runtime coverage**: The smoke test covers startup, movement and single-pose data processing. Full multi-pose runs have only been exercised for the first few poses; later stages may still hit Python 2/3 differences.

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
