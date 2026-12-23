"""Check both charge chains and the singular free integral for the local spectral law."""
from cmath import sqrt
from math import pi

import numpy as np
from scipy.integrate import quad
import sympy as sp


def charge_chains():
    # Factor out eta/Omega and rho*a from the columns, respectively.
    z = sp.I*sp.sqrt(2)
    rows = [
        [0, -1],
        [z, z/9],
        [sp.Rational(2, 7), -sp.Rational(1, 9)],
        [z/7, z/63],
        [sp.Rational(2, 35), -sp.Rational(1, 126)],
    ]
    for j in range(1, 5):
        for col in range(2):
            angular = ([8, -1] if j % 2 else [0, 9])[col]
            out = (j-9+angular)/z*rows[j][col]
            assert sp.simplify(out-rows[j-1][col]) == 0
    # Independent Laplacian action, including both angular momenta.
    for j in (2, 4):
        for i, l in enumerate((0, 2)):
            a = j-9
            lam = sp.Rational(l*(l+7)-a*(a+7), 2)
            assert lam*rows[j][i] == rows[j-2][i]
    assert sp.Rational(7, 2)*rows[2][0] == 1  # delta at the origin
    assert -z/2*rows[1][0] == 1  # large-sphere flux
    # Fourier transform of r^-5 times degrees 0 and 2 in dimension nine.
    omega = 32*sp.pi**4/105
    for i, l in enumerate((0, 2)):
        mult = ((-sp.I)**l*2**4*sp.pi**sp.Rational(9, 2)
                *sp.gamma(sp.Rational(4+l, 2))/sp.gamma(sp.Rational(5+l, 2)))
        assert sp.simplify(mult*rows[4][i]-[4*omega, 4*omega/9][i]) == 0


def radial_boundary():
    for sign in (1, -1):
        for eps in (.5, .1, .02, .004):
            f = lambda t: 2/(t*t-1-2j*sign*eps)
            I = sum(quad(f, a, b, complex_func=True, epsabs=1.e-10)[0]
                    for a, b in [(0., 1.), (1., np.inf)])
            assert abs(I-sign*1j*pi/sqrt(1+2j*sign*eps)) < 1.e-9
        assert abs(I-sign*1j*pi) < .013
    for j in (4, 12, 20):
        k = 2.**(-j)
        L = 2.**np.arange(80)
        terms = np.minimum(1., k*L)/np.sqrt(L)
        assert terms.sum() < 6*np.sqrt(k)
        for m in (1, 6, 12):
            delta = 2.**(-m)
            assert terms[(k*L < delta) | (k*L > 1/delta)].sum() < 6*np.sqrt(k*delta)


if __name__ == "__main__":
    charge_chains()
    radial_boundary()
    print("Two radial charge chains, Fourier constants, boundary signs and shell sums passed")
