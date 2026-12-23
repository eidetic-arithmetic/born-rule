"""Normalization checks for the Einstein four-graviton comparison."""
from itertools import product

import sympy as sp


def metric():
    x, y, dx, dy = sp.symbols("x y dx dy", real=True)
    r = x**2+y**2
    m = sp.Matrix([[1+r+2*x, 2*y], [2*y, 1+r-2*x]])/(1-r)
    assert sp.cancel(m.det()) == 1
    inv = m.adjugate()
    j = (inv*(dx*m.diff(x)+dy*m.diff(y))).applyfunc(sp.cancel)
    assert sp.cancel(j.trace()) == 0
    assert sp.cancel((j*j).trace()/4-2*(dx**2+dy**2)/(1-r)**2) == 0


def exchange():
    k = sp.symbols('k', positive=True)
    x = sp.symbols('x')
    s, t, u = 2*k**2, -k**2*(1-x), -k**2*(1+x)
    assert sp.expand(s+t+u) == 0
    assert sp.expand((s*s+u*u-t*t)/2+s*u) == 0
    assert sp.cancel(s*u/t+s*t/u+2*s-s**3/(t*u)) == 0
    # Two branches for spectator polarization, with the orthogonal plane
    # acting on the eight complex generators of each orientation.
    for j in (-1, 1):
        weights = [w[1] for w in product((-1, 1), repeat=4) if w[0] == j]
        assert len(weights) == 8 and sum(weights) == 0
        assert sp.prod(3+sp.I*i*4 for i in weights).expand() == 5**8
    pi = sp.pi
    J = abs(sp.Matrix([[sp.Rational(1, 2), 1/sp.sqrt(2)],
                       [sp.Rational(1, 2), -1/sp.sqrt(2)]]).det())**9
    ordered = (2*pi)**11/(2*(2*pi)**10)**2
    kappa2 = (2*pi)**8/(2*(2*pi)**3)
    kernel = ordered*J*k**7/2*kappa2*s**3/(t*u)
    assert sp.cancel(kernel*(1-x*x)-k**9/(256*pi**4*sp.sqrt(2)**3)) == 0


if __name__ == "__main__":
    metric()
    exchange()
    print("Metric, spin weights, exchange, contact and normalization passed")
