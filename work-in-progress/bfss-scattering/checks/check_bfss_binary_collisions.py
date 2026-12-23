"""Ordered-label, quotient measure and kinematic tests for binary collisions."""
from fractions import Fraction as F

import numpy as np


def labels(N, rng):
    h = N-1
    # A toy spin parity and exchange of the arguments, both involutions.
    reflect = np.array([1, -1, 1, -1])
    r = np.kron(np.eye(h)[::-1], np.diag(reflect))
    proj = (np.eye(h*4)+r)/2
    X = rng.normal(size=(4*h, 4*h))+1j*rng.normal(size=(4*h, 4*h))
    X = X.reshape(h, 4, h, 4)
    a = rng.normal(size=(h, h))+1j*rng.normal(size=(h, h))
    b = a+a.T
    amplitude = rng.normal(size=h)
    norm = rotated = 0.
    num = 0
    for m in range(1, N):
        for n in range(1, N-m):
            l = N-m-n
            norm += .5*abs(b[n-1, l-1])**2*amplitude[m-1]**2
            masses = np.array([m, n, l])
            for i in range(3):
                j, t = (i+1) % 3, (i+2) % 3
                rotated += abs(b[masses[j]-1, masses[t]-1])**2*amplitude[masses[i]-1]**2/6
            axis = np.sqrt(masses/N)
            frames = np.eye(3)-np.outer(axis, axis)
            frames /= np.linalg.norm(frames, axis=1, keepdims=True)
            u = frames[0]@frames[1]
            assert abs(u+np.sqrt(m*n/((N-m)*(N-n)))) < 2.e-14
            assert abs(1-u*u-N*l/((N-m)*(N-n))) < 2.e-14
            num += 1
    assert abs(norm-rotated) < 1.e-11
    X = X.reshape(4*h, 4*h)
    folded = X+r@X+X@r+r@X@r
    f = proj@rng.normal(size=h*4)
    g = proj@rng.normal(size=h*4)
    np.testing.assert_allclose(np.vdot(f, folded@g)/4, np.vdot(f, X@g), atol=1.e-11)
    return num


if __name__ == "__main__":
    rng = np.random.default_rng(9144)
    assert F(15, 16)/15 == 1-F(15, 16) == F(1, 16)
    assert 18+2*(2-9)-2 > 0
    print("Ordered triples with repeated masses and folded kernels",
          sum(labels(n, rng) for n in range(3, 18)))
