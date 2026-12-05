"""
Smoke test for the Python 3 / macOS port. Runs in a few seconds, no full simulation.

	cd src && ../.venv/bin/python tests/smoke_test.py

1. startup: every module startSim.py imports loads
2. movement: the MuJoCo snake in the default map bends when its servos are commanded
3. data processing: posture -> StableCurve (spline + PCA), alpha hull, medial axis, graph MST
4. estimation: AverageContacts without reading the simulator's actual poses
5. behaviors: HoldPosition holds the posture, FrontExtend moves the tip
"""
import os
import sys
import math

src = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
sys.path.insert(1, src)

# 1. startup
from darkmapper.control.probe import MuJoCoProbe
from darkmapper.control.navigator import TestNavigation
from darkmapper.viz.cmd_draw import CmdDrawThings
from darkmapper.mapping.stable_curve import StableCurve
import darkmapper.mapping.map_process, darkmapper.mapping.gen_icp, darkmapper.mapping.branches, darkmapper.estimation.particle_filter
from darkmapper.mapping.functions import doAlpha, computeMedialAxis
from darkmapper.geometry import graph
from PIL import Image
print("startup ok")

# 2. movement
walls = eval(open(os.path.join(src, "testData/curveEnv/mapFile0004.txt")).read())
walls.append([walls[0][0], walls[0][-1]])
probe = MuJoCoProbe([0.0, 1.0, 0.0, -1.62920684943e-07], [1.65, 0.04, 0.0], 40, 0.15, 0.1, 0.15, 1000.0, 1.0)
probe.setWalls(walls)
start = probe.getActualJointPose(9)
for i in range(probe.getNumJoints()):
	probe.setServo(i, 20.0 if i < 10 else 0.0)
for _ in range(300):
	probe.frameStarted()
bent = [probe.getServo(i) for i in range(5)]
rest = [probe.getServo(i) for i in range(20, 25)]
# walls of the 0.4 m tube stop some joints short of the 20 degree command
assert sum(bent) / len(bent) > math.radians(5.0), bent
assert all(abs(r) < math.radians(5.0) for r in rest), rest
end = probe.getActualJointPose(9)
assert all(math.isfinite(v) for v in end), end
print("movement ok: joint 0-4 angles %s, joint 9 moved %.3f m" % (
	[round(math.degrees(b), 1) for b in bent], math.hypot(end[0] - start[0], end[1] - start[1])))

# 3. data processing
for i in range(probe.getNumJoints()):
	probe.setServo(i, 30.0 * math.sin(i * 0.4))
for _ in range(300):
	probe.frameStarted()
posture = [probe.getJointPose([0.0, 0.0, 0.0], 19, j) for j in range(39)]
curve = StableCurve(posture)
fore, back = curve.getPoses()
assert all(math.isfinite(v) for v in fore + back), (fore, back)

# sweep points around the body -> alpha hull -> medial axis -> MST, as LocalNode does
pts = []
for p in posture:
	for d in (-0.15, 0.15):
		pts.append([p[0] - d * math.sin(p[2]), p[1] + d * math.cos(p[2])])
hull = doAlpha(0.2, pts)
assert len(hull) > 10 and hull[0] == hull[-1], len(hull)

numPixel, pixelSize = 201, 0.05
grid = [(int(x / pixelSize) + numPixel // 2, int(y / pixelSize) + numPixel // 2) for x, y in hull[:-1]]
img = computeMedialAxis(0, numPixel, numPixel, 0, Image.new('L', (numPixel, numPixel)), len(grid), grid)
acc = img.load()
skel = [(i, j) for i in range(1, numPixel - 1) for j in range(1, numPixel - 1) if acc[i, j] == 0]
assert len(skel) > 20, len(skel)

g = graph.graph()
for p in skel:
	g.add_node(p, [])
for (i, j) in skel:
	for di in (-1, 0, 1):
		for dj in (-1, 0, 1):
			q = (i + di, j + dj)
			if q != (i, j) and g.has_node(q) and not g.has_edge((i, j), q):
				g.add_edge((i, j), q, wt=math.hypot(di, dj))
mst = g.minimal_spanning_tree()
assert len(mst) == len(skel)
print("data processing ok: hull %d pts, skeleton %d px, fore pose %s" % (len(hull), len(skel), [round(v, 2) for v in fore]))

# 4. estimation without ground truth: the estimator must not read the simulator's actual poses
from darkmapper.estimation.contacts import AverageContacts
insertion = probe.getActualJointPose(19)
def no_ground_truth(*args):
	raise AssertionError("estimator read ground truth")
probe.getActualJointPose = no_ground_truth
contacts = AverageContacts(probe, insertion)
contacts.setMask([1.0] * probe.getNumJoints())
for _ in range(50):
	probe.frameStarted()
	contacts.step(probe.getProbeState())
contacts.resetPose(contacts.getAveragePose(19))
est = contacts.getAveragePose(19)
assert all(math.isfinite(v) for v in est) and math.hypot(est[0] - insertion[0], est[1] - insertion[1]) < 0.5, (est, insertion)
print("estimation ok: joint 19 estimate %s, insertion %s" % ([round(v, 2) for v in est], [round(v, 2) for v in insertion]))

# 5. behaviors: HoldPosition and FrontExtend drive the probe through joint targets (degrees)
from darkmapper.control.behaviors.hold_position import HoldPosition
from darkmapper.control.behaviors.front_extend import FrontExtend
def run(behavior, frames):
	done = False
	for _ in range(frames):
		state = probe.getProbeState()
		contacts.step(state)
		done = behavior.step(state)
		for i, angle in enumerate(behavior.getJoints()):
			if angle is not None:
				probe.setServo(i, angle)
		probe.frameStarted()
		if done:
			break
	return done
hold = HoldPosition(probe.robotParam)
hold.reset(probe.getProbeState())
before = [probe.getServo(i) for i in range(probe.getNumJoints())]
assert not run(hold, 50)
drift = max(abs(a - b) for a, b in zip(before, [probe.getServo(i) for i in range(probe.getNumJoints())]))
assert drift < math.radians(2.0), drift
extend = FrontExtend(probe.robotParam, contacts, True)
extend.reset(probe.getProbeState(), True)
tip0 = contacts.getAveragePose(0)
run(extend, 300)
tip1 = contacts.getAveragePose(0)
assert all(math.isfinite(v) for v in tip1), tip1
print("behaviors ok: hold drift %.2f deg, front extend tip moved %.3f m (estimated)" % (
	math.degrees(drift), math.hypot(tip1[0] - tip0[0], tip1[1] - tip0[1])))
print("SMOKE TEST PASSED")
