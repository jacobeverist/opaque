"""
NIPALS PCA, ported from pca_module 1.1.02 (numpy_version, ciba/docker/pca_module-1.1.02.tar.gz)
to numpy 2. Only nipals_mat is used by this project. The iteration, starting column and
deflation follow the original so loading signs match it.
"""
import numpy as np


def nipals_mat(X, PCs, threshold, E_matrices):
	X = np.asarray(X, dtype=float)
	rows, cols = X.shape
	PCs = min(PCs, rows, cols)

	Scores = np.zeros((rows, PCs))
	Loadings = np.zeros((PCs, cols))
	E = X.copy()  # expected to be mean centered already

	if E_matrices:
		Error_matrices = np.zeros((PCs, rows, cols))
	else:
		explained_var = np.zeros(PCs)
		tot_explained_var = 0.0
		e_tot0 = np.sum(E ** 2)

	# first non-zero column, chosen once, as in the original
	t = None
	for c in range(cols):
		if np.dot(E[:, c], E[:, c]) > 0:
			t = E[:, c].copy()
			break
	if t is None:
		raise ValueError('all column vectors in E are zero vectors')

	for i in range(PCs):
		ready_for_compare = False
		eigenval_old = 0.0
		while True:
			eigenval = np.dot(t, t)
			p = E.T.dot(t) / eigenval
			p = p / np.sqrt(np.dot(p, p))
			t = E.dot(p) / np.dot(p, p)
			eigenval_new = np.dot(t, t)
			if ready_for_compare and (eigenval_new - eigenval_old) < threshold * eigenval_new:
				break
			ready_for_compare = True
			eigenval_old = eigenval_new

		E = E - np.outer(t, p)
		Scores[:, i] = t
		Loadings[i, :] = p

		if E_matrices:
			Error_matrices[i] = E.copy()
		else:
			explained_var[i] = 1 - np.sum(E ** 2) / e_tot0 - tot_explained_var
			tot_explained_var += explained_var[i]

	if E_matrices:
		return Scores, Loadings, Error_matrices
	return Scores, Loadings, explained_var


if __name__ == '__main__':
	cov = np.cov([0, 1, 2, 3, 4.0], [0, 0.1, 0.2, 0.25, 0.4])
	s, l, e = nipals_mat(cov, 2, 1e-6, False)
	w, v = np.linalg.eigh(cov)
	assert abs(abs(np.dot(l[0], v[:, 1])) - 1) < 1e-6, (l, v)
	assert abs(np.dot(l[0], l[1])) < 1e-6
	print('ok', l)
