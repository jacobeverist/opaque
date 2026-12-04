"""
Pure-numpy port of the OpenCV-based medialaxis extension (skeletonizeCV.cpp).

computeMedialAxis(index, sizeX, sizeY, thickSize, resultImg, numPoints, points):
  1. scanline-fill the polygon `points` into a sizeX x sizeY image, indexed [x, y]
  2. grow the object thickSize times with a 3x3 neighbourhood (interior pixels only)
  3. thin it with the same two-subiteration thinning plus staircase removal as the C++
  4. write the result into PIL image resultImg: skeleton pixels 0, background 255
Each thinning pass marks pixels from the current image and deletes them after the pass,
as deleteCB() does, so the passes vectorize without changing the result.
"""
import math
import numpy as np


def _fill(sizeX, sizeY, px, py):
	img = np.zeros((sizeX, sizeY), dtype=bool)  # True = object
	n = len(px)
	for pixelY in range(sizeY):
		nodes = []
		j = n - 1
		for i in range(n):
			if (py[i] < pixelY and py[j] >= pixelY) or (py[j] < pixelY and py[i] >= pixelY):
				nodes.append(int(math.floor(px[i] + (pixelY - py[i]) / (py[j] - py[i]) * (px[j] - px[i]) + 0.5)))
			j = i
		nodes.sort()
		for i in range(0, len(nodes) - 1, 2):
			a, b = nodes[i], nodes[i + 1]
			if a >= sizeX:
				break
			if b > 0:
				a = max(a, 0)
				b = min(b, sizeX - 1)
				img[a:b + 1, pixelY] = True
	return img


def _nb(im):
	"""8 neighbours of every interior pixel, as arrays the shape of im[1:-1, 1:-1]."""
	return dict(
		N=im[:-2, 1:-1], S=im[2:, 1:-1], W=im[1:-1, :-2], E=im[1:-1, 2:],
		NW=im[:-2, :-2], NE=im[:-2, 2:], SW=im[2:, :-2], SE=im[2:, 2:],
	)


def _thin_pass(im, first):
	d = _nb(im)
	C = im[1:-1, 1:-1]
	k = sum(d[x] for x in ('N', 'S', 'W', 'E', 'NW', 'NE', 'SW', 'SE'))
	ring = [d['E'], d['NE'], d['N'], d['NW'], d['W'], d['SW'], d['S'], d['SE'], d['E']]
	conn = sum((ring[i] & ~ring[i + 1]).astype(int) for i in range(8))
	N, S, W, E = d['N'], d['S'], d['W'], d['E']
	if first:
		cond = ~(E & N & W) & ~(N & W & S)
	else:
		cond = ~(N & E & S) & ~(E & S & W)
	mark = C & (k >= 2) & (k <= 6) & (conn == 1) & cond
	im[1:-1, 1:-1] &= ~mark
	return mark.any()


def _stair(im, north):
	d = _nb(im)
	C = im[1:-1, 1:-1]
	N, S, E, W = d['N'], d['S'], d['E'], d['W']
	NE, NW, SE, SW = d['NE'], d['NW'], d['SE'], d['SW']
	if north:
		cond = N & ((E & ~NE & ~SW & (~W | ~S)) | (W & ~NW & ~SE & (~E | ~S)))
	else:
		cond = S & ((E & ~SE & ~NW & (~W | ~N)) | (W & ~SW & ~NE & (~E | ~N)))
	im[1:-1, 1:-1] = C & ~cond


def skeleton(sizeX, sizeY, thickSize, points):
	px = [float(p[0]) for p in points]
	py = [float(p[1]) for p in points]
	im = _fill(sizeX, sizeY, px, py)

	for _ in range(thickSize):
		d = _nb(im)
		grow = im[1:-1, 1:-1].copy()
		for v in d.values():
			grow |= v
		im[1:-1, 1:-1] = grow

	while True:
		again = _thin_pass(im, True)
		if not again:
			break
		_thin_pass(im, False)
	_stair(im, True)
	_stair(im, False)

	out = np.where(im, 1, 0).astype(np.uint8)  # border keeps the C++'s 0/1 values; callers skip it
	out[1:-1, 1:-1] = np.where(im[1:-1, 1:-1], 0, 255)
	return out


def computeMedialAxis(index, sizeX, sizeY, thickSize, resultImg, numPoints, points):
	out = skeleton(sizeX, sizeY, thickSize, points[:numPoints])
	acc = resultImg.load()
	for i in range(sizeX):
		for j in range(sizeY):
			acc[i, j] = int(out[i, j])
	return resultImg


if __name__ == '__main__':
	# long thin rectangle: skeleton is a horizontal line along its middle row
	out = skeleton(60, 60, 0, [[10, 25], [50, 25], [50, 35], [10, 35]])
	xs, ys = np.nonzero(out[1:-1, 1:-1] == 0)
	assert len(xs) > 20, len(xs)
	assert ys.max() - ys.min() <= 2, (ys.min(), ys.max())
	assert 28 <= ys.mean() + 1 <= 32
	# skeleton is one pixel thick: no 2x2 block of skeleton pixels
	s = out == 0
	assert not (s[:-1, :-1] & s[1:, :-1] & s[:-1, 1:] & s[1:, 1:])[1:-1, 1:-1].any()
	print('ok', len(xs), 'skeleton pixels')
