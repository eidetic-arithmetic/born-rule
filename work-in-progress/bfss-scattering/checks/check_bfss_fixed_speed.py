"""Integral and scaling tests for BFSS-Fixed-Speed.md."""
from fractions import Fraction as F
from math import sqrt

import numpy as np
from scipy.integrate import quad


def incidence():
    rng = np.random.default_rng(20261219)
    omega = sqrt(2)
    for j in range(35):
        e = rng.normal(size=9)
        e /= np.linalg.norm(e)
        w = rng.normal(size=9)
        speed = np.linalg.norm(w)
        dist = sqrt(1 - (w @ e / speed)**2)
        expected = -speed**3/(omega**3*dist**6)

        def model(s):
            x = e+s*w
            r = np.linalg.norm(x)
            # A representative plus an arbitrary total derivative
            # d/ds [(x.w) |w|^2 |x|^-7], of the same two degrees.
            return (-15/16*speed**4/(omega**3*r**7)
                    + (j-17)*speed**2*(speed**2/r**7-7*(w @ x)**2/r**9))

        got = quad(model, -np.inf, np.inf, epsabs=1e-10, epsrel=1e-11)[0]
        assert abs(got-expected) < 1.e-8*abs(expected)


def exponents():
    beta = [F(k, 2) for k in (25, 23, 21, 19, 17, 18, 22)]
    # P = b^u, nu = b^v. Test the entire allowed scale triangle on a mesh.
    count = 0
    for i in range(-23, 49):
        for j in range(-23, i+1):
            u, v = F(i, 24), F(j, 24)
            xi = u-2
            extra = max(-1-v, xi)
            assert extra >= F(-3, 2)
            assert all((l-1)*u+1-z <= 3*xi+extra for l, z in enumerate(beta))
            assert all((l-1)*u+1-(11-l) <= 3*xi+extra for l in range(4))
            assert (4-1)*u+1-7 == 3*xi
            count += 1
    return count


if __name__ == "__main__":
    incidence()
    print("Line integrals with free commutators passed")
    print("Momentum / width exponent pairs", exponents())
