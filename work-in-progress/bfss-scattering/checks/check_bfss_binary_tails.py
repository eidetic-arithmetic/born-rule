"""Exact exponent and radial checks for BFSS-Binary-Tails.md."""
from fractions import Fraction as F
import sympy as sp


def estimates():
    binary = F(9, 2)
    assert (binary+1)**2 / 2 == F(121, 8)
    for k in range(3, 120):
        assert F((9*(k-1)-2)**2, 8) >= 32
    for j in range(110):
        a = F(j, 20)
        eps = (F(11, 2)-a)/2
        assert (a+1)**2/2 < 32
        assert 2*a-11+2*eps < 0
        assert a+1-F(15, 2) < 0
    r, L, M = sp.symbols("r L M", positive=True)
    b = sp.Function('b')
    g = r**-9*b(sp.log(r))
    assert sp.simplify(r**10*(g.diff(r)+9*g/r)-sp.diff(b(r), r).subs(r, sp.log(r))) == 0
    assert sp.integrate(r**8*r**-18, (r, L, sp.oo)) == L**-9/9
    a = sp.symbols('alpha', positive=True)
    weight = (r/(1+r/M))**(a+1)
    assert sp.simplify(r*weight.diff(r)/weight-(a+1)/(1+r/M)) == 0


if __name__ == "__main__":
    estimates()
    print("Binary / higher Hardy separation, weak radial derivative and weights passed")
