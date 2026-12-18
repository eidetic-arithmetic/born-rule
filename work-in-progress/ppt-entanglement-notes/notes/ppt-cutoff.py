"""Rational certificate for the final inequality of ppt-cutoff.md."""
from fractions import Fraction as Q
from math import isqrt

scale = 1 << 40


def root(x):
    """Lower bound to sqrt(x), with error < 1/scale."""
    return Q(isqrt(int(scale**2 * x)), scale)


def root_upper(x):
    return root(x) + Q(1, scale)


def verify_cell(d, lo, hi):
    parity = d % 2
    gamma = Q(d - 1, d + 1)
    floor = gamma * (d**2 + 2 * parity * Q(d - 2, d) * (1 - hi))
    g = (d - lo)**2
    if g < floor:
        return True
    k = 1 + g / d**2
    delta = (g / d - root(k * floor - g)) / k
    assert 0 <= delta < 2
    n = Q(d**2 + parity, 2)
    left = (2 - delta / d)**2 * 2 * n**2 / (n + d) - 4 * n

    t = root(2 * (1 - hi))
    j1 = 1 + 2 * hi / (t * (1 + t))
    # (1 + 2*t)/(1 + t)^2 is decreasing.
    j2 = 2 * j1 - 1 + 2 * hi**2 * (1 + 2 * t) / (t**3 * (1 + t)**2)
    e = Q(2719, 1000)
    e0 = Q(2718, 1000)
    b = root(1 - hi)
    inv = 1 - Q(5857, 10000) * lo
    t_upper = root_upper(2 * (1 - lo))
    j1lower = 1 + 2 * lo / (t_upper * (1 + t_upper))
    mixed = (4 * (e * j1 - 2 + inv / e0)
             + 3 * hi**2 / d * (e * j2 - 2 * j1lower + 1 / e0))
    variance = (hi * (d + root_upper(d) + 3)
                + hi**2 * (1 - lo / 2) / ((1 - hi) * b))
    return left > variance + 2 * d * delta * mixed + delta**2 * (e**2 * j2 - 2 + inv / e0**2)


def verify(d, lo, hi, depth=0):
    if verify_cell(d, lo, hi):
        return 1, depth
    assert depth < 24
    mid = (lo + hi) / 2
    l, a = verify(d, lo, mid, depth + 1)
    r, b = verify(d, mid, hi, depth + 1)
    return l + r, max(a, b)


if __name__ == "__main__":
    counts = [verify(d, Q(0), 1 - Q(1, 3 * d)) for d in range(9, 48)]
    print("Verified dimensions 9 to 47 in", sum(c for c, _ in counts),
          "cells, maximum bisection depth", max(k for _, k in counts))

