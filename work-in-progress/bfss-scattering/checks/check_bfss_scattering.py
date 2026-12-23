"""Finite tube, weight, and resolvent checks. No infinite-volume inference."""
from fractions import Fraction
import numpy as np


def tube(rng):
    # u=e_1, n=e_1 in orthonormal color and spatial bases.
    r = 5.
    Y = rng.normal(size=(2, 8))
    Y *= .17*r/np.linalg.norm(Y)
    X = np.zeros((3, 9))
    X[0, 0], X[1:, 1:] = r, Y
    T = np.block([[r*np.eye(2), -Y], [-Y.T, r*np.eye(8)]])
    cols = []
    for v in np.eye(27):
        dr, h, k = v[0], v[1:3], v[3:11]
        du, dn = np.r_[0., h], np.r_[0., k]
        u, n = np.eye(3)[0], np.eye(9)[0]
        color = np.outer(du, u)-np.outer(u, du)
        space = np.outer(dn, n)-np.outer(n, dn)
        dX = color@X+X@space.T
        dX[0, 0] += dr
        dX[1:, 1:] += v[11:].reshape(2, 8)
        cols.append(dX.ravel())
    D = np.stack(cols, axis=1)
    target = np.eye(27)
    target[1:11, 1:11] = T.T@T
    np.testing.assert_allclose(D.T@D, target, atol=1.e-12)
    ratio = abs(np.linalg.det(D))/(r**10*np.linalg.det(np.eye(2)-Y@Y.T/r**2))
    assert abs(ratio-1) < 2.e-14

    def scalar(M):
        return (np.trace(M@M.T)**2-np.trace((M@M.T)**2))/2

    assert abs(scalar(X)-r**2*np.sum(Y**2)-scalar(Y)) < 1.e-11


def weights():
    s = Fraction(2, 3)
    b = 1-s
    closed = b+Fraction(1, 2)
    assert closed == Fraction(5, 6)
    assert b-Fraction(1, 2)-Fraction(1, 2) == -s
    radial = min(closed+Fraction(1, 2), 2-s)
    assert radial == Fraction(4, 3)
    assert radial > 1 and s > Fraction(1, 2)
    assert b-1 == -s


def intertwining(rng):
    X, Y = rng.normal(size=(11, 11)), rng.normal(size=(4, 4))
    h, H = Y.T@Y, X.T@X
    J = np.linalg.qr(rng.normal(size=(11, 4)))[0]
    c = 5.
    W0 = np.diag(np.arange(2, 6)**(-2/3))
    W = np.eye(11)+J@(W0-np.eye(4))@J.T
    h1, H1 = h+c*np.eye(4), H+c*np.eye(11)
    G, G0 = np.linalg.inv(H1), np.linalg.inv(h1)
    Gd = J@G0@J.T
    wi = np.linalg.inv(W)
    K = wi@(G-Gd)@wi
    np.testing.assert_allclose(H@J-J@h, -H1@W@K@J@W0@h1, atol=2.e-12)
    z = .05+.01j
    D = W@np.linalg.inv(Gd-z*np.eye(11))@W
    direct = W@np.linalg.inv(G-z*np.eye(11))@W
    np.testing.assert_allclose(direct, D@np.linalg.inv(np.eye(11)+K@D),
                               atol=2.e-11)


if __name__ == "__main__":
    rng = np.random.default_rng(19)
    for _ in range(20):
        tube(rng)
        intertwining(rng)
    weights()
    print("PASS tube metric, volume, potential, resolvent, weights, intertwining")
