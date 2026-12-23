"""Finite bookkeeping and Clifford tests for BFSS-Exterior-Charges.md."""
from fractions import Fraction as F
from itertools import product
from math import comb

import sympy as sp


def interaction_order(i):
    if i == 1:
        return 0
    # At i=2 the scalar principal term cancels in the commutator.
    return 1 if i in (2, 3) else 2


def slow_count():
    orders = [0]
    for j in range(1, 81):
        c = max(interaction_order(i) + orders[j - i] for i in range(1, j + 1))
        c = max([c] + [orders[j-i]+orders[i] for i in range(4, j, 2)])
        assert c <= j//2
        orders.append(c)
    beta = [min(F(3*(i+j), 2) - 1 - l
                for j in range(9) for i in range(1, 18)
                if i+j >= 9 and interaction_order(i)+orders[j] >= l)
            for l in range(7)]
    assert beta == [F(k, 2) for k in [25, 23, 21, 19, 17, 18, 22]]
    for m, d in ((5, 2), (8, 3)):
        assert m-2-(d-1) > 0
        assert m+1 <= 9
    return beta


def planes():
    # The common eigenbasis has eigenvalues i*sign in the eight planes.
    s, z = sp.symbols('s z', real=True)
    identity = 0
    volume = 0
    for j in range(9):
        eigen = sp.Poly((s+sp.I*z)**j*(s-sp.I*z)**(8-j), s).as_expr()
        identity += comb(8, j)*eigen
        volume += (-1)**j*comb(8, j)*eigen
    assert sp.expand(identity) == 256*s**8
    assert sp.expand(volume) == 256*z**8
    for d in range(8):
        powers = list(range(d+1)) + list(range(8, 9+d))
        assert len(set(powers)) == len(powers)
    # Check the conjugation on sixteen Clifford generators by flipping a sign.
    for signs in product((-1, 1), repeat=8):
        factors = [3+2j*k for k in signs]
        z0 = sp.prod(factors)
        for j, k in enumerate(signs):
            flip = sp.prod(factors[:j]+[3-2j*k]+factors[j+1:])
            assert 13*z0 == (5+12j*k)*flip


def divide():
    x = sp.symbols('x:9')
    for q in ((2, 3, 1, 2, 0, 3, -1, -2, 1), (-3, 0, 0, 1, 0, 1, 1, 0, -2)):
        l = sum(a*b for a, b in zip(q, x))
        for z0 in [sp.S(13), x[0]+x[1], x[0]**2 - x[0]*x[2]+3*x[1]*x[4]]:
            z, rem = sp.div(sp.expand(l*z0), l, x[0])
            assert rem == 0 and sp.expand(z-z0) == 0


if __name__ == "__main__":
    print("Residual exponents", [str(k) for k in slow_count()])
    planes()
    divide()
    print("Eight-plane lift and polynomial quotients passed")
