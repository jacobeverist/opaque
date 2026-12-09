# Opaque/DarkMapper

This repository contains the experimental code and simulation framework developed for my PhD dissertation research entitled, [Robot Mapping with Proprioceptive Spatial Awareness in Confined and Sensor-Challenged Environments](doc/Everist_Dissertation_2015.pdf).

The project investigates how robots can explore, map, and navigate through unknown confined environments when all external sensors have failed, relying on proprioception (joint angles and body contact) and physical interaction with the environment. The dissertation used a snake-like probe; the code now defaults to a holonomic base with two planar arms (see Robot Model), because the snake's locomotion did not reach the places the navigator sent it.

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
- **Analysis Studies**: `doc/analysis/README.md` - Studies of the mapping method (arm and snake), their results, and proposed experiments X1–X8; code in `tools/analysis/`
- **Research Guide**: `.claude/skills/proprioceptive-mapping-research/SKILL.md` - Project skill for research questions about the mapper
- **Refactor History**: `doc/refactor-plan.md` - Phases of the port to `darkmapper` and the work after it
- **Developer Guide**: `CLAUDE.md` - Detailed codebase documentation

## Quick Start

The code was developed on Windows with Visual Studio C++ and Python 2. It now runs on Python 3.13 and is tested on macOS (Apple Silicon) and Windows 10. Nothing is compiled: no C++ compiler or Visual Studio is needed. Physics runs on MuJoCo (`mujoco` from PyPI; the Bullet wrapper was removed, see the `legacy-py3` tag). CGAL, OpenCV, Ogre3D, python-graph, pca_module and the Cython modules were replaced by numpy and numba code in `src/darkmapper/geometry/`, and Ogre3D visualization by the MuJoCo viewer (`--viewer`, `--record`).

[uv](https://docs.astral.sh/uv/) installs Python 3.13 and the dependencies into `.venv` in the repository, and `uv run` runs a program from it, so most commands below are the same on both systems.

### 1. Install the tools

**macOS**

```bash
xcode-select --install                             # git, if not installed already
curl -LsSf https://astral.sh/uv/install.sh | sh    # uv (or: brew install uv)
```

For the live viewer, also install Python 3.13 from [python.org](https://www.python.org/downloads/macos/) (the framework build; see step 2).

**Windows** (PowerShell)

```powershell
winget install Git.Git          # git, and Git Bash for tools/*.sh
winget install astral-sh.uv     # uv
```

Open a new terminal afterwards, so that `git` and `uv` are on the PATH.

**Linux**: install git and uv (`curl -LsSf https://astral.sh/uv/install.sh | sh`) and follow the macOS steps without `mjpython`. Not tested.

### 2. Get the code and build the environment

Same on both systems (Terminal on macOS; PowerShell or Git Bash on Windows):

```bash
git clone https://github.com/jacobeverist/opaque.git
cd opaque
uv sync --python 3.13     # .venv with darkmapper, mujoco, numba and the dev tools
```

`uv sync` downloads Python 3.13 if it is missing. Run it again after pulling changes to `pyproject.toml`.

macOS viewer only: `mjpython` fails on uv's own Python builds (`Library not loaded: @executable_path/../lib/libpython3.13.dylib`), so build the venv on the python.org framework Python instead:

```bash
uv sync --python /Library/Frameworks/Python.framework/Versions/3.13/bin/python3.13
# to rebuild an existing venv: uv venv --clear --python <that path>, then uv sync
```

### 3. Run a simulation

A run is headless: the node and map state files, per-node PNG maps, `run.log` and the settings used go to `runs/<timestamp>/` (or `--out DIR`). These work on both systems:

```bash
uv run darkmapper run --max-poses 10                     # the arm robot in the default map
uv run darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 10
uv run darkmapper run --robot ideal --map src/darkmapper/data/short_junction.txt --max-poses 10
uv run darkmapper run --robot snake --max-poses 4
uv run darkmapper run --max-poses 10 --record run.mp4    # offscreen video
uv run darkmapper run --max-poses 10 --rerun spawn       # rerun.io viewer
uv run darkmapper run --max-poses 10 --rerun web --control   # rerun in the browser, with pause and step (below)
```

`short_junction.txt` is a T-junction; in 10 poses the arm robot maps its side branch as a second path. The default robot is a disk base with a front and a back arm, `--robot ideal` the same robot with an ideal sensing arm, `--robot snake` the dissertation's snake (see Robot Model). `--plots` adds the debug plots. Without `uv run`, the programs are in `.venv/bin/` on macOS and `.venv\Scripts\` on Windows (`.venv/bin/darkmapper`, `.venv\Scripts\darkmapper.exe`).

#### Watch a run

| Feature | Option | Shows |
|---|---|---|
| MuJoCo viewer | `--viewer` (`--realtime` at simulated speed) | the simulation in 3D, following the robot, segments shaded red by joint error |
| Video | `--record run.mp4` (`--record-every N`, default 4) | the same view, offscreen, as an MP4 file |
| rerun desktop viewer | `--rerun spawn` | the views below, in rerun's own window |
| rerun in the browser | `--rerun web` | the same views in a browser tab |
| rerun recording | `--rerun run.rrd` | the same views, saved; open later with `.venv/bin/rerun run.rrd` |
| Pause and step | `--control` | a browser page with Run/Pause, 1 frame, 100 frames, Next tree change and Quit |

The rerun views:
- **Robot (3D)**: the MuJoCo scene, following the robot, so rerun shows the robot without the MuJoCo viewer or `mjpython`.
- **Map (2D)**: the walls and the actual posture (ground truth), and the estimated posture, node poses, paths, particles, hulls and medial axes (what the robot knows, in the map frame).
- **Exploration tree**: the behaviour tree's nodes coloured by status: running yellow, success green, failure red, not yet ticked grey.
- **Inspector** (a tab next to **Tree status**): the running skills, each with its source file and line, its state (for a sweep: its targets, target index, frames and contacts; the shared `ExploreState`) and the functions it is paused in, down to the line that produced the current frame, with their local variables.

rerun logs the tree and the inspector at each frame where a node of the tree starts or ends, and, with `--control`, at each frame where the run is paused. Dragging rerun's timeline replays the logged frames; rerun's own pause button pauses only that replay, not the run.

`--control` starts the run paused, so press Run or a step button to begin. With `--rerun web` the page shows the rerun viewer under its buttons. Next tree change runs until a node of the tree starts or ends. When the run ends, the page and the viewer stay up until Quit or Ctrl-C.

Record, then inspect: this is how rerun is meant to be used. Run without a viewer and save a recording into the run directory; then open the recording, as often as needed, and drag the timeline to any frame of the 3D view, map, tree and inspector:

```bash
uv run darkmapper run --robot longarm --map src/darkmapper/data/short_junction.txt --max-poses 20 \
    --out runs/longarm-20 --rerun runs/longarm-20/run.rrd
.venv/bin/rerun runs/longarm-20/run.rrd
```

The run takes about 12 s on the Mac and writes a recording of about 2.4 MB next to the run's `run.log`, `config.toml`, maps and state files. Without `--control` the inspector is logged only at frames where a node of the tree starts or ends; between them it shows the last logged state. The 3D scene is logged every 4th frame and the map every 30th. Use `--control` when you want to stop the run itself, for example to read a skill's locals at a given frame.

Common combinations:

```bash
# step through a run and inspect the tree, all in one browser tab
uv run darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 20 --rerun web --control

# rerun's desktop viewer, with the pause page in the browser
uv run darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 20 --rerun spawn --control
```

The MuJoCo viewer needs `mjpython` on macOS (and the framework-Python venv of step 2); on Windows it runs with the plain interpreter:

```bash
.venv/bin/mjpython -m darkmapper.cli run --max-poses 10 --viewer          # macOS
uv run darkmapper run --max-poses 10 --viewer                              # Windows
.venv/bin/mjpython -m darkmapper.cli run --max-poses 10 --viewer --control # macOS, with pause and step
```

Rerun analytics: the desktop viewer and the SDK follow the machine's setting; turn it off once with `.venv/bin/rerun analytics disable`. The browser viewer is opened with analytics off.

#### Edit the exploration tree

The robot's exploration loop is a behaviour tree in `src/darkmapper/data/explore.xml`, BehaviorTree.CPP v4 XML. Edit it in Groot2 (Windows, Linux) or the [behaviortrees](https://github.com/behaviortrees/behaviortrees) browser editor (any system; CLAUDE.md says how to run it locally and where its import and export are). Save it to a new file, not over `explore.xml`, and run it with `--tree`:

```bash
uv run darkmapper run --map src/darkmapper/data/short_junction.txt --max-poses 20 --tree my_tree.xml --rerun web --control
```

A tree that names a node the code does not have stops the run at start with `ValueError`, listing the known nodes.

### 4. Check a change

```bash
tools/check.sh --fast     # ruff, format, pyright, tests not marked slow
tools/check.sh            # everything
git config core.hooksPath .githooks    # once per clone: the fast checks before each commit
```

On Windows run `tools/check.sh` in Git Bash (`sh tools/check.sh --fast`); the hook runs there too. Without uv on the PATH, `check.sh` runs the tools from the venv. Measured times: about 20 s and 70 s on the Mac, 50 s and 2 minutes on an 8-core Windows machine.

### Differences between macOS and Windows

- **Viewer**: `mjpython` on macOS, the plain interpreter on Windows (above).
- **Paths**: the venv's programs are in `.venv/bin/` on macOS and `.venv\Scripts\` on Windows; `uv run` hides the difference.
- **Results**: floats can differ in the last bit between the two, and the difference grows over a run. The committed fixtures were recorded on macOS; to see whether a change alters results, record fixtures before and after on the same machine (`tools/record_fixtures.py`, `tools/compare_fixtures.py`). On Windows `record_fixtures.py` has no 180 s time limit (no `SIGALRM`).
- **Memory**: each run starts a process pool with one worker per core. On a 24 GB Windows machine three runs at once ended with `BrokenProcessPool` (exit code 3); run long runs one at a time.
- **Speed**: a 300-pose arm run takes 12 to 21 minutes on the 8-core Windows machine; the Mac is faster.
- **Line endings**: git on Windows checks files out with CRLF and warns "LF will be replaced by CRLF"; the warnings are harmless.

`CLAUDE.md` (Development Workflow, macOS and Windows) has the details.

### Command-Line Options

- `--config <file.toml>`: run settings (`darkmapper.config.RunConfig`); the options below override it
- `--map <path>`: wall map file (default: the junction map in `src/darkmapper/data/`)
- `--tree <file.xml>`: exploration behaviour tree, BehaviorTree.CPP v4 XML (default: `src/darkmapper/data/explore.xml`)
- `--max-poses <int>`: stop once the map has more nodes than this (default: 300)
- `--num-particles <int>`: pose particles per map hypothesis (default: 40)
- `--bloom` / `--no-bloom`, `--bend` / `--no-bend`: bloom and bend spatial features
- `--start-offset <float>`: probe start displacement
- `--robot arm|ideal|longarm|snake`: robot (default: arm)
- `--out <dir>`: run directory
- `-v` / `--verbose`: log the mapping and control trace
- `--plots`: write the debug plots and mapper snapshots
- `--strict`: raise instead of recovering (see Testing)
- `--viewer`, `--realtime`, `--record <file.mp4>`, `--record-every N`: MuJoCo viewer and offscreen video
- `--rerun spawn|web|<file.rrd>`: rerun.io logging
- `--control`: browser page to pause and step the run

## Project Structure

```
opaque/
├── src/                    # All source code
│   └── darkmapper/        # sim, viz, geometry, perception, mapping (Bayesian mapping, path graphs), estimation (pose from proprioception, particle filter), robots (arm, ideal and snake: navigators and behaviors), explore (the exploration loop), errors and fallbacks, cli (`darkmapper run`), config, data (wall maps)
├── tests/                 # pytest suite, fixtures recorded from bounded runs
├── tools/                 # checks, fixture recording and comparison, soak runs, test maps, geometry benchmarks
│   └── analysis/          # code of the analysis studies
├── doc/                   # Dissertation, papers, presentations, refactor plan
│   └── analysis/          # analysis studies and proposed experiments
├── .claude/skills/        # research guide skill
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

![Snake robot in the T-junction map](doc/images/sim_snake.png)

The snake in `short_junction.txt` after 4 poses, top-down MuJoCo render. Segments are shaded from orange to red by joint error.

The arm robot (`--robot arm`) is a holonomic disk base (0.12 m radius) with two planar arms of 6 joints, links 0.15 m long and 0.0375 m wide, simulated by `darkmapper.sim.mujoco_arm`. The front arm is mounted on the front edge pointing forward and the back arm on the back edge pointing backward (1.02 m from the base centre to each straight tip), like the snake's front and back halves. At each stop the front arm sweeps ahead into one map node and the back arm sweeps behind into another. For each heading from -90 to 90 degrees off its straight direction, the arm folds into a coil curled toward that direction, turns, and straightens joint by joint; a joint error above 0.3 rad with the arm stopped marks a contact. Between stops the base drives about 0.3 m, and noisy wheel odometry is the motion prior. The mapper reads both robots through `darkmapper.robot.Body`.

The ideal arm robot (`--robot ideal`) is the arm robot with an ideal sensing arm: instead of sweeping, each arm records every free point it could reach (within 0.9 m of its mount by a path through free space, on its side of the base). It is the best case to compare proprioceptive probing against.

![Arm robot in the T-junction map](doc/images/sim_arm.png)

The arm robot in `short_junction.txt` after 10 poses, under the side branch, with the back arm sweeping the tube behind it.

### Mapping System

The mapping architecture uses a sophisticated probabilistic approach:

1. **Pose Estimation** (`darkmapper/estimation/contacts.py`): Extract robot configuration from joint angles and contact points
2. **Bayesian Mapping** (`darkmapper/mapping/bayes_mapper.py`): Incremental map building with uncertainty
3. **Particle Filter** (`darkmapper/estimation/pose_particles.py`): Localization within the map
4. **Path Graphs** (`darkmapper/mapping/map_state.py`, `paths.py`, `junctions.py`): Represent environment as branching paths with junctions
5. **ICP Alignment** (`darkmapper/mapping/gen_icp.py`): Iterative Closest Point for path matching
6. **Branch Detection** (`darkmapper/mapping/branch_points.py`, `branches.py`): Identify when robot departs from known paths

Each node has local raster maps in its own frame (0.05 m pixels). The occupancy map marks the area the body covered while the node was recorded (white) against unknown space (black); the obstacle map marks contacts on the boundary of that area. The snake's node covers its posture over the gait and has contacts only at its tip; the arm's node covers the base and one sweep, with contacts where the arm met the walls, and its lobe is the sweep reaching into the side branch.

![Local occupancy and obstacle maps of one node per robot](doc/images/local_maps.png)

The global map places each node's alpha hull (blue) at its mapped pose and fits paths through them. The walls (grey) are drawn in the map frame by the transform that takes node 0's simulator pose to its mapped pose. In these runs the snake maps one path along the main tube and does not reach the junction. The arm's side branch becomes a second path at its third stop and the mapper merges the two paths at its fifth, so the final map has one path that bends toward the branch; its hulls extend up the branch and past the walls.

![Global maps of the snake and arm runs](doc/images/global_maps.png)

The figures come from two bounded runs on `short_junction.txt` and `tools/doc_figures.py`, whose docstring has the commands.

**Key Concept**: Poses are organized into **paths** that branch at **junctions**. The system detects new branches when the robot explores previously unmapped areas, using spline-fitted skeletons to represent paths and ICP to align overlapping segments.

### Navigation Behaviors

The arm robot uses `Sweep` and `DriveTo` (`darkmapper/robots/arm/behaviors.py`), run by `ArmNavigator` (`darkmapper/robots/arm/navigator.py`): it sweeps a node pair per stop, drives 0.3 m per stop until blocked, then steps along map paths toward unvisited path ends.

The snake uses hierarchical motion primitives (`darkmapper/robots/snake/behaviors/`), run by `darkmapper/robots/snake/navigator.py`:
- **AdaptiveStep**: Adaptive stepping for general navigation
- **PathStep**: Follow computed paths through the map
- **PokeWalls**: Tactile wall exploration
- **Concertina gaits**: Snake-like locomotion patterns
- **FrontExtend**, **HoldPosition**: Basic movement primitives

### Parallelization

Branch computation and particle displacement and localization run as batches on one `ProcessPoolExecutor` (`darkmapper/mapping/pool.py`), created on first use and shut down at exit. Results come back in job order, and worker exceptions are raised in the caller. A particle or branch job that finds no answer is dropped from its batch and recorded, instead of failing the batch.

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

`tools/check.sh` runs ruff, the format check, pyright and pytest (about 70 s); `tools/check.sh --fast` skips the slow tests (about 20 s). Run `git config core.hooksPath .githooks` once per clone to run the fast checks before each commit. The tests are unit, property (Hypothesis) and fixture tests, the robots in the test maps (`tests/robots`), and bounded runs in-process (`tests/test_scenario.py`). `tools/soak.py` runs long runs per map and seed and records each failure with the command that reproduces it.

Failure handling (`darkmapper/errors.py`, `darkmapper/fallbacks.py`, `doc/failure-audit.md`): a bug ends the run; input the code cannot handle (`DegenerateInputError`) and an algorithm with no answer (`NoSolutionError`) are recovered from with a cruder value, and each recovery is logged and counted. A node whose hull or skeleton fails uses its posture; a particle job with no answer is dropped from its batch; a stop whose localization has no answer keeps its earlier poses. A disk, memory or process pool failure ends the run with exit code 3. Each run directory gets `fallbacks.json` (the recoveries) and `run_status.json` (`finished`, `error`, `os_error` or `interrupted`). `--strict` (and every test) turns each recovery back into an exception. In December 2026 a soak of 9 arm runs of 300 poses (3 maps, 3 seeds) finished all of them, with 5 recoveries.

## Known Limitations

- **Ported geometry**: the alpha shape and medial axis are Python ports of the CGAL and OpenCV versions. The alpha shape returns the longest boundary loop when the alpha shape has several; the C++ version traced only the loop through its first vertex. Results may differ from the dissertation runs at the pixel level.
- **Runtime coverage**: bounded runs cover 12 nodes on the junction map and path following on the dead-end map (`src/darkmapper/data/short_dead_end.txt`). With the arm robot, 10 poses on `short_junction.txt` reach branching: the side branch becomes a second path at the third stop, the branch node moves at the fourth and the paths merge at the fifth; whether the merged map keeps the T topology is open (experiment X2 in `doc/analysis/proposed_experiments.md`).
- **Snake locomotion**: the snake does not reach the places the navigator sends it, which is why the arm robot replaced it as the default.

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
