"""Rational certificates for dimensions seven and eight in ppt-angle.md."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

grid = 1 << 36


def down(x):
    return Q(int(grid * x), grid)


def up(x):
    return down(x) + Q(1, grid)


def root(x):
    return Q(isqrt(int(grid**2 * x)), grid)


def root_up(x):
    return root(x) + Q(1, grid)


def exp_up(x):
    term = Q(1)
    result = term
    for i in range(1, 20):
        term *= x / i
        result += term
    # x <= 2, successive ratios after term 19 are at most 1/10.
    return up(result + term / 9)


radii = [(Q(j, 10), exp_up(Q(j, 10))) for j in [6, 10, 13, 16, 20]]


@lru_cache(None)
def points(n):
    if n == 1:
        return [(Q(0), Q(0)), (Q(1), Q(1))]
    small = points(n // 2)
    left = [(max(Q(0), (1 - root_up(1 - a)) / 2),
             (1 - root(1 - b)) / 2) for a, b in small]
    return left + [(1 - b, 1 - a) for a, b in reversed(left[:-1])]


def exterior(s, charge):
    if s < Q(4, 5):
        return None
    t = min(Q(1, 2), root_up((1 - s) / s))
    h = t**2 / (1 - t**2)
    even = t * h + 2 * t * (1 + t**2) / (1 - t**2)**2
    odd = t**2 * h + t**2 * (1 + t**2) * (3 - t**2) / (1 - t**2)**2
    v = min(Q(1), (h * charge + t * even) / (charge - t**2))
    return up((1 + t**2) * ((t * v + even)**2 + odd**2 - charge * (v - h)**2))


@lru_cache(None)
def cells(n, charge):
    edges = points(n)
    result = []
    for (s, _), (_, t) in zip(edges, edges[1:]):
        a = up((1 - s) / (1 - s / 2))
        b = up((1 + root_up(2 * t * (1 - s)))**2)
        result.append((s, a, b, exterior(s, charge)))
    return result


def integral(n, d, delta, u, charge):
    total = 0
    for s, a, b, ext in cells(n, charge):
        c = up(1 / (1 - u * a))
        gradient = up(u**2 * a * b * c)
        mixed, tail = ext, None
        for radius, er in radii:
            y = er * c
            plus = y + 1 / y - 2
            m = plus * (4 / radius**2 + gradient / (d * radius))
            v = ((y - 1 / y) / radius)**2
            if mixed is None or m < mixed:
                mixed = m
            if tail is None or v < tail:
                tail = v
        total += up(2 * delta * (d - delta * s) * mixed + delta**2 * tail)
    return total / n


def verify_cell(n, d, gap, lo, hi):
    gamma = Q(d - 1, d + 1)
    g = (d - lo)**2
    k = 1 + g / d**2
    delta = Q(2)
    for _ in range(4):
        obs = (1 - delta / d) * max(Q(0), gap - 1 + root(1 - hi))**2
        floor = gamma * (d**2 + 2 * obs) + 2 * obs**2 / (d * (d + 1))
        if g < floor:
            return True
        delta = min(delta, up((g / d - root(k * floor - g)) / k))

    N = Q(d**2 + gap**2, 2)
    alpha = delta / d
    r = (1 - root(1 - hi)) / (1 + root(1 - hi))
    early = (2 - alpha)**2 * 2 * N**2 / (N + d) - 4 * N
    gain = 2 * alpha * (2 - alpha) * (N - (d + gap) * r)
    h = root(1 - hi / 2)
    v = max(r**2, (1 - h) / (1 + h))
    factor = min(Q(4), 2 * (2 - alpha)**2 * N / (N + d) - 2)
    variance = (hi * (d + gap + hi)
                + hi**2 * (1 - lo / 2) / ((1 - hi) * root(1 - hi)))
    variance *= 1 - factor * (1 - v)**3 / (4 * (1 + v))
    charge = 4 * N / (N + d) - 2
    return early + gain > variance + integral(n, d, delta, hi, charge)


def verify(n, d, gap, lo, hi, depth=0):
    if verify_cell(n, d, gap, lo, hi):
        return 1, depth
    assert depth < 18, (d, gap, lo, hi)
    mid = (lo + hi) / 2
    l, a = verify(n, d, gap, lo, mid, depth + 1)
    r, b = verify(n, d, gap, mid, hi, depth + 1)
    return l + r, max(a, b)


if __name__ == "__main__":
    for d in [7, 8]:
        counts = [verify(256, d, gap, Q(0), 1 - Q(1, 3 * d))
                  for gap in range(d % 2, d + 1, 2)]
        print(d, counts, flush=True)
