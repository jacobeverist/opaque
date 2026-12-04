"""
Pure-Python replacement for the CGAL-based alphamod extension (alpha2.cpp).

doAlpha(radius, points) returns the boundary of the 2D alpha shape of points as a closed
list of [x, y], first vertex repeated at the end. As in alpha2.cpp, radius is CGAL's alpha,
which is a squared radius, and the shape is in CGAL's default REGULARIZED mode: a Delaunay
triangle is kept when its squared circumradius is <= alpha, and the boundary is the set of
edges owned by exactly one kept triangle.
"""
import numpy as np
from scipy.spatial import Delaunay


def doAlpha(aRadius, points):
	pts = np.asarray(points, dtype=float)
	if len(pts) < 3:
		return []
	tri = Delaunay(pts)
	a, b, c = (pts[tri.simplices[:, k]] for k in range(3))
	la = np.sum((b - c) ** 2, axis=1)
	lb = np.sum((a - c) ** 2, axis=1)
	lc = np.sum((a - b) ** 2, axis=1)
	area2 = np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
	with np.errstate(divide='ignore', invalid='ignore'):
		r2 = la * lb * lc / (4.0 * area2 ** 2)  # R^2 = (abc)^2 / (4*Area)^2, area2 = 2*Area
	kept = tri.simplices[r2 <= aRadius]

	# directed boundary edges, oriented CCW around the kept region
	count = {}
	for t in kept:
		i, j, k = t
		u, v = pts[j] - pts[i], pts[k] - pts[i]
		if u[0] * v[1] - u[1] * v[0] < 0:
			j, k = k, j
		for e in ((i, j), (j, k), (k, i)):
			key = (min(e), max(e))
			count[key] = None if key in count else e
	nxt = {}
	for e in count.values():
		if e is not None:
			nxt.setdefault(e[0], []).append(e[1])

	# walk every boundary loop
	# ponytail: alpha2.cpp traces only the loop through its first vertex; with several loops
	# (holes, split components) we return the longest one.
	loops = []
	while nxt:
		start = next(iter(nxt))
		loop = [start]
		cur = start
		while True:
			outs = nxt.get(cur)
			if not outs:
				break
			n = outs.pop()
			if not outs:
				del nxt[cur]
			if n == start:
				break
			loop.append(n)
			cur = n
		loops.append(loop)
	if not loops:
		return []
	best = max(loops, key=len)
	return [[pts[i][0], pts[i][1]] for i in best + best[:1]]


if __name__ == '__main__':
	# filled unit square sampled on a grid: alpha boundary is the square outline
	g = [[x * 0.1, y * 0.1] for x in range(11) for y in range(11)]
	poly = doAlpha(0.01, g)
	assert poly[0] == poly[-1]
	assert len(poly) - 1 == 40, len(poly)
	xs = [p[0] for p in poly]
	assert min(xs) == 0.0 and abs(max(xs) - 1.0) < 1e-9
	# huge alpha gives convex hull
	assert len(doAlpha(1e9, [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]])) == 5
	print('ok')
