"""Checks for the two prices continued past a quarter turn."""

from math import acos, cos, pi, sin

import numpy as np
from scipy.optimize import brentq
from scipy.special import hyp2f1

from cap_check import Caps, T, W


def stop(c):
    # Reach first zero of pressure on matching signs. On opposite
    # signs go to a vertical wall instead, even past a pressure zero.
    if c.mu * c.x <= 0:
        return pi / 2
    return (pi if c.mu > 0 else 0) - c.t


def singular(c):
    # z = -1 if the decreasing arc hits the singularity of p.
    if c.mu > 0 and c.Z >= 1:
        return acos(-1 / c.Z) - c.t
    return None


def cost(c, b):
    end = stop(c)
    pole = singular(c)
    if pole is not None:
        # Never ask the quadrature to sample at the singularity.
        for k in range(1, 24):
            high = pole * (1 - 2.0**-k)
            if c.mass(high) > b:
                end = high
                break
        else:
            raise ValueError("failed to bracket root")
    if b >= c.mass(end):
        return c.cost(end) + c.n * c.pressure(end) * (b - c.mass(end))
    return c.cost(brentq(lambda a: c.mass(a) - b, 0, end, xtol=1e-14))


def slope(c, angle):
    # This identity does not divide by the mean curvature.
    n = c.n
    z = c.Z * np.cos(c.t + angle * T)
    derivative = (
        -2 * (n + 1) * hyp2f1(3, n + 2, (n + 6) / 2, (1 - z) / 2) / ((n + 2) * (n + 4))
    )
    first = sin(angle) * c.a(c.Z * cos(c.t + angle))
    correction = (
        angle * c.R * c.pressure(angle) * (W @ (derivative * np.sin(angle * T)))
    )
    return c.R ** (n + 1) * (first + correction)


def gap(a, b):
    return abs(a - b) / (1 + abs(a) + abs(b))


def test():
    pairs = through = continuations = 0
    eps = 1e-6
    et = es = ec = 0.0
    for n in (1.5, 2, 3, 8):
        for rho in (0.46, 1.14, 1.52):
            for q in (-1.6, -1.0, -0.7, -0.14, 0.14, 0.7, 1.0, 1.6):
                c = Caps(n, 1, q, rho)
                d = c.reverse()
                for b in np.geomspace(1e-4, 1.5, 11):
                    total = cost(c, b) + cost(d, b)
                    assert total >= c.F - 1e-8, (n, rho, q, b, total, c.F)
                    pairs += 1
                for p in (c, d):
                    if singular(p) is not None:
                        continue
                    last = stop(p)
                    vol = p.mass(last)
                    # Trace a nonincreasing angle after the turn.
                    b = vol + 0.11
                    rate = -0.7

                    def along(s, p=p, b=b, rate=rate):
                        return cost(
                            p.step(s, rate * s), b - s * p.r ** (p.n + 1) * p.cap
                        )

                    value = (along(eps) - along(-eps)) / (2 * eps)
                    prediction = p.w * (-sin(last) + cos(last) * rate)
                    if p.mu * p.x < 0:
                        prediction += (
                            p.n
                            * (b - vol)
                            * (-p.mu / np.tan(p.rho) - rate / (p.r * sin(p.rho) ** 2))
                        )
                    assert prediction >= -p.w * np.hypot(1, rate) - 1e-10
                    ec = max(ec, gap(value, prediction))
                    continuations += 1
                    if p.mu * p.x >= 0:
                        continue
                    zero = (pi if p.mu > 0 else 0) - p.t
                    for fraction in (0.25, 0.79, 0.97):
                        angle = zero + fraction * (pi / 2 - zero)
                        b = p.mass(angle)
                        j = slope(p, angle)
                        assert j > 0
                        # Do not difference across the end of the direct
                        # branch. In dimension eight this matters even for
                        # a change of slope as small as a millionth.
                        h = min(eps, b * 0.0002 / p.cap)
                        while p.step(slack=-h).mass(last) <= b + (vol - b) * 0.97:
                            h /= 4
                            assert h > 1e-13
                        s1 = (cost(p.step(slack=h), b) - cost(p.step(slack=-h), b)) / (
                            2 * h
                        )
                        es = max(es, gap(s1, j))
                        h = min(eps, b * 0.0002 / p.cap, (vol - b) * 0.1)
                        t1 = (along(h, b=b) - along(-h, b=b)) / (2 * h)
                        t2 = p.w * (-sin(angle) + cos(angle) * rate)
                        et = max(et, gap(t1, t2))
                        through += 1
    print("pairs", pairs, "across zero", through, "continuations", continuations)
    print("fixed mass, along, extension errors", float(es), float(et), float(ec))
    assert max(et, es, ec) < 1e-4


def signs():
    peak = []
    for x in (pi / 3, 2 * pi / 3):
        for b in (0.1, 0.5, 1.0, 2.0):
            eps = 1e-8
            p = Caps(2, 1, eps, x)
            q = Caps(2, 1, -eps, x)
            peak.append(cost(q, b) - cost(p, b))
    print("price changes as the radius passes its maximum", np.round(peak, 7))
    assert min(peak) > -1e-6


if __name__ == "__main__":
    test()
    signs()
