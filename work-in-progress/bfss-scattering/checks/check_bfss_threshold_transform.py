"""Tests of shell exponents, homogeneous Fourier recurrence and angular recovery."""
from fractions import Fraction as F

import numpy as np
import sympy as sp


def transform(d, l, beta):
    return ((-sp.I)**l * sp.S(2)**(-beta)
            * sp.gamma((l+sp.S(d)/2-beta)/2)/sp.gamma((l+sp.S(d)/2+beta)/2))


def fourier():
    pi = sp.pi
    omega, scale = 32*pi**4/105, (2*pi)**(-sp.Rational(9, 2))
    c0, c2 = (transform(9, l, sp.Rational(1, 2)) for l in (0, 2))
    assert sp.simplify(c0*2/(35*omega)/4-scale) == 0
    assert sp.simplify(-c2/126/4-scale*omega/9) == 0
    # h = -Delta/2 maps beta to beta+2, and p^2/2 restricts to 1/2.
    for d in range(9, 46, 9):
        for l in range(11):
            for beta in (sp.S(1), sp.Rational(3, 2)):
                s = -sp.S(d)/2-beta
                lap = l*(l+d-2)-s*(s+d-2)
                a, b = transform(d, l, beta), transform(d, l, beta+2)
                assert sp.simplify(lap*b/a) == 1


def shells():
    for dim in range(9, 200, 9):
        a = F(dim, 2)-1
        # radial exponents of the angular wave times d_min^(-3).
        assert a-2 > 0
        assert a-2-F(dim-1, 2) == -F(5, 2)
        assert a-2-F(dim-1, 2)+F(3, 2) == -1
        assert a-F(dim-1, 2)-1 == -F(3, 2)


def recovery():
    rng = np.random.default_rng(929)
    D = rng.normal(size=(32, 47))*np.arange(1, 33)[:, None]**(-1.5)
    for i in range(1, 14):
        Q, _ = np.linalg.qr(rng.normal(size=(32-i, 32-i)))
        C = D.copy()
        C[i:] = Q@D[i:]
        C += .001*rng.normal(size=D.shape)
        norm = lambda M: np.linalg.norm(M, ord=2)
        bound = norm(C.T@C-D.T@D) + norm(D[i:])**2
        bound += (norm(C)+norm(D))*norm(C[:i]-D[:i])
        assert norm(C[i:])**2 <= bound


if __name__ == "__main__":
    fourier()
    shells()
    recovery()
    print("Fourier multipliers, relative sign, scaled source and angular norm estimates passed")
