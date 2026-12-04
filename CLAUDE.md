# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is **Opaque/DarkMapper**, a robotic navigation and mapping system for snake-like probe robots operating in unknown environments. The system uses a physics-based simulator (Bullet/Ogre) to test navigation algorithms that enable a flexible snake robot to explore, map, and navigate through complex environments using tactile sensing.

## Running the Simulator

Use the repo-root venv (`.venv`, Python 3.13); see "Development Workflow" for setup.

### Main Entry Points

**Smoke test** (startup, Bullet movement, mapping data processing; seconds). Prefer this over full runs to check a change:
```bash
cd src
../.venv/bin/python tests/smoke_test.py
```

**Full Simulation** (Ogre visualization if `ogreprobe` is built, otherwise headless via `CmdDrawThings`):
```bash
cd src
../.venv/bin/python startSim.py --maxNumPoses 10
```

**Quick Mode:** `startQuick.py` replays a recorded series from `../testDir4/` (`localStateSave_*.txt` etc.) that is not in the repository, so it does not run as is.

### Common Command-Line Arguments

Both `startSim.py` and `startQuick.py` accept:
- `--mapFile <path>`: Load environment map from file (e.g., `--mapFile=testData/curveEnv/mapFile0004.txt`); `startQuick.py` ignores it
- `--maxNumPoses <int>`: Maximum number of poses to generate (default: 300 for startSim, varies for startQuick)
- `--numPoseParticles <int>`: Number of pose particles for particle filter (default: 40)
- `--bloomFeature` / `--no-bloomFeature`: Enable/disable bloom spatial features (default: enabled)
- `--bendFeature` / `--no-bendFeature`: Enable/disable bend spatial features (default: disabled)
- `--startOffset <float>`: Probe start displacement offset (default: 0.0)
- `--restoreConfig <bool>`: Restore Ogre config from file (startSim with Ogre only)
- `--hideWindow <bool>`: Hide Ogre visualization window (startSim with Ogre only)

### Batch Testing

Run multiple test scenarios:
```bash
cd src/tests
python batchTests.py --maxNumPoses 100 --startOffset 0.0 [--bendFeature]
```

This runs tests across predefined map sets and stores results in separate directories.

## Architecture

### Core Components

**Robot Models** (`src/opaque/robot/`):
- `BulletProbe.py`: Full physics simulation using Bullet engine
- `QuickProbe.py`: Fast kinematic simulation without full physics
- `SnakeProbe.py`: Base snake robot interface
- Each probe has ~40 segments with configurable length, width, and torque limits

**Control & Navigation** (`src/opaque/`):
- `TestNavigation.py`: Main navigation controller with exploration and path-following
- `TestProcess.py`: Alternative process-based control system
- `SnakeControl.py`: Base control interface

**Behaviors** (`src/opaque/behaviors/`):
Hierarchical motion primitives:
- `AdaptiveStep.py`: Adaptive stepping behavior for navigation
- `PathStep.py`: Follow computed paths
- `PokeWalls.py`: Tactile wall exploration
- `FrontExtend.py`, `HoldPosition.py`: Basic motion primitives
- `AnchorTransition.py`, `HoldTransition.py`: Behavior transitions
- Concertina gaits and curve-fitting behaviors for complex locomotion

**Mapping System** (`src/opaque/maps/`):

The mapping architecture uses a sophisticated probabilistic approach:

- `MapUser.py`: High-level mapping interface connecting robot to map algorithms
- `BayesMapper.py`: Core Bayesian mapping algorithm
- `MapState.py`: Global map state management with path graphs and junction detection
- `LocalNode.py`: Individual pose nodes with sensor data
- `Splices.py`: Path splicing and overlap detection
- `ParticleFilter.py`: Particle filter for pose estimation and localization
- `shoots.py`: Skeleton-based path representation and branching
- `gen_icp.py`: ICP (Iterative Closest Point) for pose alignment

**Key Mapping Concepts:**
- Poses are organized into paths that branch at junctions
- New branches are detected when the robot departs from known paths
- Paths are represented as spline-fitted skeletons with control points
- Multiprocessing pools handle computationally intensive operations (ICP, particle filtering, branch computation)

**Pose Estimation** (`src/opaque/pose/`):
- `AverageContacts.py`: Estimates robot pose from tactile contact sensors

**Visualization** (`src/opaque/`):
- `DrawThings.py`: Ogre-based 3D visualization
- `CmdDrawThings.py`: Command-line visualization fallback

### C++/Cython Extensions

**Physics Integration** (`src/modules/bulletprobe/`):
- Bullet physics wrapper for snake robot simulation
- Build with: `python setup.py build_ext --inplace`

**Math Extensions** (`src/modules/`):
- `transform.pyx`: Joint transformation computations
- `stability.pyx`: Stability analysis
- `reference.pyx`: Reference frame computations
- `servo.pyx`, `func.pyx`, `icp.pyx`: Various math utilities
- Build with: `cd src/modules && python setup.py build_ext --inplace`

**Geometric Libraries**:
- `alphashape/`: Alpha shape computation; `alphamod.py` (scipy Delaunay) replaces the CGAL extension
- `medialaxis/`: Medial axis extraction; `medialaxis.py` (numpy port of skeletonizeCV.cpp) replaces the OpenCV extension
- `ogre/`: Ogre3D Python bindings (optional, not buildable on current macOS)

### Map File Format

Map files define wall geometries as lists of polylines:
```python
walls = [
    [[x1, y1], [x2, y2], ...],  # Wall 1
    [[x3, y3], [x4, y4], ...],  # Wall 2
]
```

Test maps are in `src/mapLibrary/` and `src/testData/curveEnv/`.

## Development Workflow

### Building Extensions

Tested on macOS (Apple Silicon) with Homebrew and Python 3.13:

```bash
uv venv --python 3.13 .venv
uv pip install --python .venv -r requirements.txt
brew install bullet                      # Bullet 3.x; Linux: libbullet-dev

cd src/modules && ../../.venv/bin/python setup.py build_ext --inplace      # func, icp, reference, servo, stability, transform
cd nelmin && ../../../.venv/bin/python setup.py build_ext --inplace        # nelminICP
cd ../bulletprobe && ../../../.venv/bin/python setup.py build_ext --inplace # bulletsnakeprobe
```

Modules that are not built:
- `alphashape` (CGAL) and `medialaxis` (OpenCV 1.x C API): replaced by pure-Python ports `alphashape/alphamod.py` and `medialaxis/medialaxis.py` with the same function signatures. The `.pyx`/C++ sources are kept for reference.
- `ogre` (Ogre3D 1.x + OIS): not buildable on current macOS. `startSim.py` falls back to `CmdDrawThings` and `DrawThings.py` imports `ogreprobe` only when constructed.
- `toro_module`: only used by `src/concepts/toro.py`.

Other dependency replacements:
- `import graph` resolves to `src/modules/graph/`, python-graph 1.3.1 from `ciba/docker/python-graph-1.3.1.zip` ported to Python 3 (`has_key`, `iterkeys`, `keys()` returning lists).
- `import pca_module` resolves to `src/modules/pca_module.py`, a numpy 2 port of `nipals_mat` that follows the original iteration so loading signs match.
- `guppy` heap profiling was removed from `BayesMapper.py`.

### Python Environment

Dependencies are in `requirements.txt` (numpy, scipy, matplotlib, pillow, scikit-image, cython, setuptools) plus Bullet 3.x for `bulletsnakeprobe`.

**Migration Status:**
- `2to3` conversion of `src/` (2025). `src/modules/**/*.py` test scripts converted with lib2to3 from Python 3.12 (2026).
- All 235 non-vendored `.py` files compile on Python 3.13.
- `tests/smoke_test.py` passes. `startSim.py` runs through the first few poses; later stages have not been exercised and may hit further Python 2/3 differences.

Python 2 behaviours that 2to3 does not handle, and how they were fixed (look for these when a new runtime error appears):
- Mixed tabs/spaces: expand leading whitespace at 8 columns (Python 2 tab width), not 4.
- `/` on ints used as an index, size or `range()` bound: use `//` (e.g. `numPixel//2`, `len(x)//2`, `ndata//nproc`).
- `scipy.arange`, `scipy.cov`, `scipy.polyfit`, `scipy.polyval` no longer exist: use `numpy.*`.
- `from numpy import *` in numpy 2 shadows `max`, `min`, `round`, `pow`, `divmod`, `abs`, `bool`; files using it re-import them from `builtins`.
- `exec(saveStr)` cannot create function locals in Python 3: exec into a dict and read the names from it. `exec` that only assigns `self.*` works unchanged.
- Comparisons with `None` (`None > x` was `False` in Python 2) raise `TypeError`: add an explicit `is not None` check.
- `hashlib` takes bytes: `m.update(repr(x).encode())`, `m.hexdigest()`.
- `time.clock()` removed: `time.perf_counter()`.
- `scipy.interpolate.UnivariateSpline` requires increasing x: `StableCurve` sorts its input.
- Bullet 3 renamed `btHingeConstraint::getMotorTargetVelosity` to `getMotorTargetVelocity`.

### System Path Setup

Both entry point scripts automatically configure Python paths:
```python
sys.path.insert(1, relPath + "/modules/")
sys.path.insert(1, relPath + "/modules/nelmin")
sys.path.insert(1, relPath + "/modules/bulletprobe")
sys.path.insert(1, relPath + "/modules/medialaxis")
sys.path.insert(1, relPath + "/modules/alphashape")
sys.path.insert(1, relPath + "/modules/ogre")
```

### Multiprocessing Cleanup

The system uses multiprocessing pools extensively. Both entry points register cleanup handlers:
- `gen_icp.overlapPool`: ICP computation workers
- `MapProcess.pool_*`: Various map processing pools
- `shoots.pool_branch`: Branch computation workers
- `ParticleFilter.pool_*`: Particle filter workers

Process pools are automatically terminated on exit via `atexit.register(cleanup)`.

## Key Algorithms

### Navigation Loop

1. **Pose Estimation**: Extract robot pose from joint angles and contact sensors
2. **Map Integration**: Add new pose to map, detect overlaps with existing paths
3. **Branch Detection**: Determine if robot departed from known paths (requires sufficient distance, unique angle, featured curve)
4. **Path Planning**: Compute navigation path through map graph
5. **Behavior Execution**: Execute motion primitives to follow path
6. **Repeat**: Continue until target reached or max poses exhausted

### Path Comparison & Merging

Sibling paths (sharing same parent) are compared via:
1. Stitch parent path with section between child junctions excised
2. ICP alignment between stitched and original parent
3. Merge if angular offset < 0.5 rad and junction angle difference < π/4

Parent-child path comparisons use splice-based ICP fitting.

### Recursion Limit

The code sets `sys.setrecursionlimit(10000)` due to deep recursion in mapping algorithms.

## Testing

Check changes with the smoke test first; do not run long simulations to verify a change:
```bash
cd src
../.venv/bin/python tests/smoke_test.py
```

Individual unit tests are in:
- `src/tests/`: Basic component tests (curves, maps, Dijkstra, etc.)
- `src/opaque/tests/`: Integration tests
- `src/opaque/behaviors/testAdaptiveCosine.py`: Behavior-specific tests

Run individual tests directly:
```bash
cd src
../.venv/bin/python tests/testMap.py
```

## Documentation

High-level algorithm description: `doc/algorithm.txt`
Research papers: `doc/*.pdf`
Dissertation materials: `doc/Dissertation/`

## Important Notes

- The camera follows segment 9 of the robot during visualization
- Default test environment uses junction maps from `testData/curveEnv/`
- MAX_NODES in TestNavigation is set to 60 (configurable: 60/100/300)
- Default recursion limit is 10000 for deep mapping computations
- Random seed is fixed to 0 for reproducibility in both main scripts
- All non-vendored Python code compiles on Python 3.13; runtime coverage is the smoke test plus the first few poses of `startSim.py` (see Migration Status)
- This project is the experimental code used in my PhD dissertation.   The goal of this project is to map confined environments when all sensors have failed.  Instead it uses proprioception and movement of the robot's body to explore, map, and navigate the environment.  This code was written before I understood how structure a python project and manage dependencies.  I put many of the libraries within the repo as zip files, tarballs, or auto-installers.  Most of the development was done in Windows so a lot of the build instructions expect that Visual Studio C++ is available.  The docs/ directory contains the dissertation, research papers, and presentations as part of my PhD studies.  The ciba/ directory contains some of the downloadable libraries that are dependencies.  The src/ directory contains all code with the `src/opaque` directory being the core software for running simulations and producing maps as results.