"""Exact tests for the quantitative partial wave lower bound."""
from fractions import Fraction as F
from math import comb, factorial


def integral(a, b):
    """Integral of (1-x)^a (1+x)^b on [-1,1]."""
    return F(2**(a+b+1) * factorial(a) * factorial(b), factorial(a+b+1))


for ell in range(48):
    assert 1 + (-1)**ell * F(4, 5)**(ell+1) >= F(1, 5)
    value = integral(2, ell+3) / (2**ell * comb(ell+3, 3))
    assert value / integral(2, 3) == F(1, comb(ell+6, 6))

# Exact discrete signed average on seven radii with the same moment conditions.
radii = [F(i, 16) for i in range(9, 16)]
weights = []
for r in radii:
    w = 1
    for x in radii:
        if x != r:
            w *= x/(x-r)
    weights.append(w)
for j in range(7):
    assert sum(w*r**j for w, r in zip(weights, radii)) == int(j == 0)
cap = 8-2
assert 7 + 8 - 9 == cap == 6
assert 2 * (F(9, 2)+cap) == 21
print("48 Funk-Hecke ratios, signed band moments and probability power 21 OK")
