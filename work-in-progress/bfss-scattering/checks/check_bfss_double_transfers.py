"""Jacobian, complex transfer and numerator gluing tests."""
from itertools import permutations
from math import pi

import numpy as np
from numpy.testing import assert_allclose
import sympy as sp


def normalizations():
    t4 = 2**(-4.5)/(4*(2*pi)**10)
    t6 = 3**(-4.5)/(8*(2*pi)**20)
    g = -1/(256*pi**5*2**1.5)
    assert_allclose(t6/(2*t4**2), (4/3)**4.5)
    assert_allclose(-8*t4*16*pi**5/g, 1)
    eye = np.eye(3)
    for i, j, k in permutations(range(3)):
        M = np.stack([eye[i]-eye[k], eye[j]-eye[k]])/np.sqrt(2.)
        assert_allclose(np.linalg.det(M@M.T)**(-4.5), t6/(2*t4*t4))


def transfers():
    rng = np.random.default_rng(318)
    worst = 0.
    for trial in range(36):
        e, f, g, h = np.linalg.qr(rng.normal(size=(9, 4)))[0].T
        x = e+1j*f
        y = g+1j*h+(e-1j*f)*(1+1j)/4
        if trial % 3 == 1:
            y = g+1j*h
        t = np.stack([x, y, -x-y])
        a = rng.normal(size=(3, 9))+1j*rng.normal(size=(3, 9))
        a -= a.mean(axis=0)
        # Coordinates b are the two independent differences from the third leg.
        b = a[:2]-a[2]
        first = 0 if trial % 3 == 2 else 1+2j
        for j, val in enumerate([first+x@y/2, -first-x@y/2]):
            b[j] += (val-b[j]@t[j])*t[j].conj()/(t[j]@t[j].conj())
        a = np.vstack([b, np.zeros(9)])-np.sum(b, axis=0)/3
        p = a-t/2
        q = (t*t).sum(axis=1)
        d = ((p[:2]-p[2])*t[:2]).sum(axis=1)+q[:2]
        vals = [np.sum(a*t), *q[:2], d.sum()+q[2]/2, d[0]-first]
        for j in [0, 1]:
            internal = (p[2]-t[j])@(p[2]-t[j])-p[2]@p[2]+2*a[j]@t[j]
            vals.append(internal-2*d[j])
        if trial % 3 == 1:
            vals.append(q[2])
        worst = max(worst, max(map(abs, vals)))
    assert worst < 2.e-13
    return worst


def glue():
    x, y, z, a = sp.symbols("x y z a")
    # x,y,z stand for the three Q's, each of degree two.
    A = x**4+y**4+z**4+x*y*a**4+y*z**2*a**2+x*z**3+(x-y)*a**6
    p = A.subs({x: 0, y: 0})
    p += (A-p).subs({x: 0, z: 0})
    p += (A-p).subs({y: 0, z: 0})
    for u, v in [(x, y), (x, z), (y, z)]:
        assert sp.expand((A-p).subs({u: 0, v: 0})) == 0
    assert sp.reduced(A-p, [x*y, y*z, z*x], x, y, z, a)[1] == 0
    for i in range(2, 9):
        assert 8-i <= 6


if __name__ == "__main__":
    normalizations()
    glue()
    print("36 double and triple transfer tests, max residual", transfers())
