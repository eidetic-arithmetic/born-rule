"""Triple charge source and combinatorics in BFSS-First-Nonlinear-Force.md."""
from itertools import combinations, permutations
from math import comb

import numpy as np
from numpy.testing import assert_allclose

from check_bfss_bulk_index import spin9_gamma


def sources():
    for n in range(3, 21):
        edges = list(combinations(range(n), 2))
        connected = {(e, f) for e, f in permutations(edges, 2) if set(e) & set(f)}
        triangles = [(e, f) for tri in combinations(range(n), 3)
                     for e, f in permutations(combinations(tri, 2), 2)]
        assert len(triangles) == 6*comb(n, 3)
        assert set(triangles) == connected and len(connected) == len(triangles)


def triple():
    rng = np.random.default_rng(6819)
    g = spin9_gamma()
    J = g[7]@g[8]
    _, V = np.linalg.eigh(1j*J)
    W = V[:, :8]
    gamma = lambda x: W.conj().T@np.einsum("i,ijk->jk", x, g[:7])@W
    u = np.array([[1, 0], [.5, np.sqrt(.75)]])
    eye = np.eye(16)
    worst = 0.
    for j in range(48):
        x, y = np.linalg.qr(rng.normal(size=(7, 2)))[0].T
        r = np.array([x+1j*y, (x-1j*y)*np.exp(1j*j)])
        s = r[0]@r[1]/2
        p = np.linalg.solve(u, np.array([-r[1]/2, np.zeros(7)]))
        q = u.T@r
        assert_allclose([r[0]@r[0], r[1]@r[1], np.sum(q*(p+q/2))], 0, atol=1.e-14)
        assert_allclose(np.sum(q*q), 2*s, atol=1.e-14)
        def pair(i, k):
            a = u[i]@k
            b = a+r[i]
            z = (a+b)@(a+b)/4
            R = np.kron(u[i][:, None], z*gamma(b))
            P = z**2*eye+np.kron(np.outer(u[i], u[i]), z*gamma(b)@gamma(a)-z**2*np.eye(8))
            # Charge acting on the vacuum before and after the pair vertex.
            D = np.vstack([gamma(v) for v in k])
            d = np.vstack([gamma(v) for v in k+np.outer(u[i], r[i])])
            assert_allclose(d*z**2-P@D, (a@r[i])*R, atol=1.e-13)
            return z**2, P, R
        src = np.zeros((16, 8), complex)
        for i in [0, 1]:
            scalar, _, R = pair(i, p)
            _, P2, R2 = pair(1-i, p+np.outer(u[i], r[i]))
            src += R2*scalar-P2@R
        comp = np.linalg.solve(u.T, src.reshape(2, -1))[0].reshape(8, 8)
        target = s**3*gamma(r[0]-r[1]/2)
        err = np.linalg.norm(comp-target)/np.linalg.norm(target)
        assert err < 1.e-13 and np.linalg.matrix_rank(comp) == 8
        worst = max(err, worst)
    return worst


if __name__ == "__main__":
    sources()
    print("48 triple source tests, maximum relative error", triple())
