"""Charge cancellation, graded partial traces and the exchanged residue."""
from itertools import product

import numpy as np
import sympy as sp


def charge():
    rng = np.random.default_rng(193)
    gen = lambda: rng.normal(size=(13, 8))+1j*rng.normal(size=(13, 8))
    B = np.diag(np.arange(13)-6)
    R = np.linalg.inv(B@B-.5*np.eye(13))
    d = np.diag(np.tile([-1, 1], 4))/np.sqrt(2)
    W, g = gen(), gen()
    G = B@W-W@d
    A, C = G.conj().T@R@g, G.conj().T@B@R@g
    target = W.conj().T@g
    np.testing.assert_allclose(.5*A + d@A@d + d@C + C@d,
                               target@d+d@target, atol=1.e-11)


def trace():
    # Direct sum over external occupations for each internal degree.
    for m in range(9):
        v = (1,)*m+(0,)*(8-m)
        normal = graded = 0
        for e in product((0, 1), repeat=8):
            val = (-.5)**sum(a != b for a, b in zip(e, v))
            normal += val
            graded += (-1)**sum(e)*val
        assert normal/256 == .25**8
        assert graded/256 == (-1)**m*.75**8


def kinematics():
    x = sp.symbols('x')
    u, v = -sp.Rational(1, 2), sp.sqrt(3)/2
    gram = sp.Matrix([[1, x], [x, 1]])
    q = sp.Matrix([[1, -u], [u, -1]])/v
    Q, H = (5+4*x)/3, (-4-5*x)/3
    assert sp.simplify(q*gram*q.T-sp.Matrix([[Q, H], [H, Q]])) == sp.zeros(2)
    area = 32*sp.pi**4/105
    squared = 1890*sp.sqrt(2)
    factor = 4*sp.pi*squared*area**2/(162*(2*sp.pi)**9*v**9*4**8)
    y = sp.cancel(factor*(9*H**2/Q-Q)/(8*area))
    pole = sp.sqrt(6)/(589824*sp.pi**4)
    assert sp.Poly(sp.cancel(y-pole/(5+4*x)), x).degree() <= 1
    x0 = -sp.Rational(5, 4)
    assert ((1-x0)/(1+x0))**4 == 3**8


if __name__ == "__main__":
    charge()
    trace()
    kinematics()
    print("Charge cancellation, occupation traces, two Jacobi momenta and residue passed")
