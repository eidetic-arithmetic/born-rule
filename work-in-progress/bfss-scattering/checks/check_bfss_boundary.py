"""Checks for the real-energy, two-space BFSS comparison."""
from fractions import Fraction as F
import numpy as np


def pair(rng, k, z):
    def matrices(n):
        unit = np.eye(n)
        b = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
        q = (b+b.conj().T)/(2*k)
        solve = lambda w: np.linalg.inv(q-w*unit)
        u, r = solve(1j), solve(z)
        right = (q + z*unit) @ np.linalg.inv(unit+q@q)
        np.testing.assert_allclose((unit+(1+z*z)*np.linalg.inv(q@q-z*z*unit))@right,
                                   r, atol=1.e-10)
        return unit, u, r

    a, u, r = matrices(14)
    b, v, s = matrices(9)
    j = rng.normal(size=(14, 9)) / 4
    d = z-1j
    diff = u-j@v@j.T
    cross = (u@j-j@v)@s
    np.testing.assert_allclose(cross, diff@j@s + j@v@(j.T@j-b)@v@(b+d*s), atol=1.e-10)
    np.testing.assert_allclose(r-j@s@j.T, (a+d*r)@(diff+d*cross@j.T), atol=1.e-10)


if __name__ == "__main__":
    rng = np.random.default_rng(611)
    for k in [1., .5, .1, .01]:
        for z in [.3+.02j, -.65-.04j, 1+.1j]:
            pair(rng, k, z)
    assert 1-3*F(2, 7) == F(1, 7)
    assert F(7, 15)/7 == 1-2*F(7, 15) == F(1, 15)
    assert F(1, 15)/4 == F(1, 60) < 1-2*F(1, 4)
    print("12 two-space resolvent tests and exponent balances passed")
