"""Exact short-image sums and analytic tails for the four wrapped links in II."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt

N, D, Q = 20, 2_000_000, 10**30
# Numerators of the lower spacing endpoints, with denominator D.
spacing = (185_306_605, 122_617_284, 196_491_771)
assert min(spacing) > 61 * D
lower, upper = [0] * 4, [0] * 4
b_upper = 0
for n in product(range(N + 1), repeat=3):
    if n == (0, 0, 0):
        continue
    multiplicity = 2**sum(k > 0 for k in n)
    d_lower = [0] + [(a * k)**2 for a, k in zip(spacing, n)]
    d_upper = [0] + [((a + 1) * k)**2 for a, k in zip(spacing, n)]
    s_lower, s_upper = sum(d_lower), sum(d_upper)
    w_lower = Fraction(multiplicity * D**5,
                       s_upper**3 * (isqrt(s_upper) + 1))
    w_upper = Fraction(multiplicity * D**5,
                       s_lower**3 * isqrt(s_lower))
    for j, (a, b) in enumerate(zip(d_lower, d_upper)):
        lower[j] += floor(Q * (3 * s_lower * w_lower - 15 * b * w_upper))
        upper[j] += ceil(Q * (3 * s_upper * w_upper - 15 * a * w_lower))
    b_upper += ceil(Q * D**2 * w_upper)


def tail(p):
    return (Fraction(24, (p - 3) * N**(p - 3))
            + Fraction(2, (p - 1) * N**(p - 1))) / 61**p


bounds = [max(abs(a), abs(b)) for a, b in zip(lower, upper)]
norm = Fraction(isqrt(bounds[0]**2 + sum(x*x for x in bounds)) + 1, Q)
hessian = Fraction(22, 7) * (norm + 14 * tail(5))
remainder = Fraction(22, 7) * 16**4 * (Fraction(b_upper, Q) + tail(7))
for value, bound in ((hessian, '1.07e-7'), (remainder, '1.51e-7')):
    assert value < Fraction(bound)
    print(ceil(value * 10**16), '* 10^-16 <', bound)
