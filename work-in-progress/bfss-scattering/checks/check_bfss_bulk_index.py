"""Finite Clifford and sign tests for the BFSS signed heat argument."""
from fractions import Fraction
from functools import reduce

import numpy as np
from scipy.linalg import expm


def spin9_gamma():
    # Left multiplication by octonion units.
    forms = np.zeros((7, 8, 8))
    for a in range(1, 8):
        forms[a-1, a, 0], forms[a-1, 0, a] = 1., -1.
    for i, j, k in [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6),
                    (2, 5, 7), (3, 4, 7), (3, 6, 5)]:
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            forms[a-1, c, b], forms[a-1, b, c] = 1., -1.
    gamma = [np.kron([[0, 1], [-1, 0]], A) for A in forms]
    gamma += [np.kron(X, np.eye(8)) for X in ([[0, 1], [1, 0]], np.diag([1., -1.]))]
    return np.array(gamma)


def spinor_test():
    gamma = spin9_gamma()
    for i, A in enumerate(gamma):
        assert np.array_equal(A.T, A)
        for j, B in enumerate(gamma):
            assert np.array_equal(A@B+B@A, (2 if i == j else 0)*np.eye(16))
    for alpha in range(16):
        rows = np.array([G[alpha] for G in gamma])
        assert np.linalg.matrix_rank(rows) == 9
        _, _, Vh = np.linalg.svd(rows)
        assert np.max(np.abs(rows@Vh[-7:].T)) < 1.e-14


def generators(n):
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    g = [reduce(np.kron, [Z]*j+[A]+[np.eye(2)]*(n-j-1)) for j in range(n) for A in (X, Y)]
    return g, reduce(np.kron, [Z]*n)


def saturation(rng):
    g, P = generators(8)
    X = rng.normal(size=P.shape)+1j*rng.normal(size=P.shape)
    # Project to even parity. Reverse a random subset of the labels.
    X = (X+P@X@P)/2
    Y, C = X, np.eye(len(P))
    for j, i in enumerate(rng.permutation(len(g))):
        Y = (g[i]@Y-(-1)**j*Y@g[i])/2
        C = C@g[i]
        np.testing.assert_allclose(np.trace(P@C@Y), np.trace(P@X), atol=1.e-12)


def varied_colors(rng):
    g, _ = generators(4)
    L = rng.normal(size=(4, 4))
    W = np.block([[np.zeros_like(L), L], [-L.T, np.zeros_like(L)]])
    gp = np.einsum("ij,jkl->ikl", W, g)
    gpp = np.einsum("ij,jkl->ikl", W@W, g)
    for i in range(4):
        for j in range(4):
            ident = gp[i]@gp[j]+(g[j]@gpp[i]+gpp[i]@g[j])/2
            np.testing.assert_allclose(ident, (gp[i]@gp[j]-gp[j]@gp[i])/2, atol=1.e-13)
            for h in g[:4]:
                np.testing.assert_allclose(h@ident, ident@h, atol=1.e-13)


def ward(rng):
    g, P = generators(4)
    A = rng.normal(size=P.shape)
    Q = (A+A.T-P@(A+A.T)@P)/8
    H = Q@Q
    f = np.diag(rng.normal(size=len(P)))
    t = .62
    B = expm(-t*H)
    value = -t*np.trace(P@f@H@B)
    assert abs(value) > 1.e-5
    np.testing.assert_allclose(t/2*np.trace(P@(Q@f-f@Q)@Q@B), value, atol=1.e-13)
    for n, bulk in [(2, Fraction(5, 4)), (3, Fraction(10, 9)), (4, Fraction(21, 16))]:
        assert sum(Fraction(1, b*b) for b in range(1, n+1) if n % b == 0) == bulk


if __name__ == "__main__":
    rng = np.random.default_rng(711)
    spinor_test()
    saturation(rng)
    varied_colors(rng)
    ward(rng)
    print("Spin(9) annihilators, all 16 trace insertions, moving colors and Ward sign passed")
