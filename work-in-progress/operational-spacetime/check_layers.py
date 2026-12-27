"""Exact finite part of the layer inequalities and additional playback tests.

Python 3.10+, standard library only. Never disable assertions.
"""
from fractions import Fraction
from itertools import accumulate
from math import gcd, isqrt
from sys import argv


def norm(x, y):
    return x*x + x*y + y*y


def layer_certificate():
    # r[n] counts elements of norm n modulo the six units. The coordinate
    # bound follows from 4N(x+y*omega) = 3x^2 + (x+2y)^2 and its transpose.
    nmax = 1600
    radius = isqrt(4*nmax//3)
    counts = [0] * (nmax + 1)
    for x in range(-radius, radius+1):
        for y in range(-radius, radius+1):
            k = norm(x, y)
            if 0 < k <= nmax:
                counts[k] += 1
    assert all(t % 6 == 0 for t in counts)
    r = [t // 6 for t in counts]
    small = sum(Fraction(r[j], j*j) for j in range(2, 65))
    assert small < Fraction(28, 100)
    # Strip off the nonidentity terms of r = c * (r/id) in order.
    c = list(map(Fraction, r))
    for j in range(1, nmax+1):
        for d in range(2, nmax//j + 1):
            c[d*j] -= c[j] * Fraction(r[d], d)
    C = list(accumulate(c))
    P = list(accumulate(j*t for j, t in enumerate(c)))
    low = min((C[n]/n, n) for n in range(1, nmax+1))
    assert low == (Fraction(29, 72), 6)

    def weight(a, k):
        return a*C[k] - P[k]

    margin = min((weight(a, k-1) - weight(a, a-1) + weight(a, a-k-1), a, k)
                 for a in range(4, 400) for k in range(2, a-1))
    assert margin == (Fraction(3, 2), 6, 3)
    print(f"Small divisor sum < 7/25. Minimum C(n)/n = {low[0]} at n = {low[1]}.")
    print(f"Minimum strict Hall margin = {margin[0]} at (a,k) = {margin[1:]}.")
    return c


def independent_residues(c):
    for p in range(1, 70):
        good = [(x, y) for x in range(p) for y in range(p)
                if norm(x, y) % p == 0 and gcd(p, x, y, norm(x, y)//p) == 1]
        assert len(good) == p * c[p]
    print("Primitive residue counts agree through p = 69.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    coeff = layer_certificate()
    if "--certificate-only" not in argv:
        independent_residues(coeff)
