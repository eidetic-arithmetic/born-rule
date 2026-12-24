"""Numerical tests of a model wall ending in a cap, including slope variations."""

from dataclasses import dataclass
from math import acos, cosh, pi, sinh

import numpy as np
from scipy.optimize import brentq

from cap_check import Caps, T, W
from quarter_turn import gap, slope

H = pi / 2


@dataclass
class Data:
    cost: float
    mass: float
    pressure: float
    K: float
    N: float
    angle: float
    speed: float


def wall(c, length):
    # The model slope at zero is c.mu. The terminal cut is d.
    d = c.step(length)
    assert c.x > 0 and d.r > 0 and d.mu * d.R < 1
    t = length * T
    ht = np.cosh(t) / c.r - c.mu * np.sinh(t)
    r = 1 / ht
    n = c.n
    vt = length * W
    radial_area = vt @ r**n
    radial_vol = vt @ r ** (n + 1)
    cap_cost = d.cost(H)
    cap_mass = d.mass(H)
    price = cap_cost + c.w / c.r**n * radial_area
    mass = cap_mass + c.cap * radial_vol
    pressure = c.x / d.R
    N1 = slope(d, H)
    K1 = d.r * (n * (cap_cost - (n + 1) * pressure * cap_mass) + d.mu * N1)
    latitude = c.w / c.r**n
    G = n * r ** (n + 1) * (latitude - (n + 1) * pressure * r * c.cap)
    N = N1 * cosh(length) + K1 * sinh(length) + vt @ (G * np.sinh(t))
    K = K1 * cosh(length) + N1 * sinh(length) + vt @ (G * np.cosh(t))
    angle = latitude * c.x * c.r / c.R * ((n - 1) * radial_area - n * radial_vol / d.r)
    speed = d.w * d.R * c.x * d.a(-d.mu * d.R) / n
    return Data(price, mass, pressure, K, N, angle, speed)


def large(c, b):
    assert c.x < 0
    if c.mu < 0:
        end = -c.t
    elif c.q >= 1:
        pole = acos(-1 / max(c.Z, 1)) - c.t
        for k in range(1, 25):
            end = pole * (1 - 2.0 ** (-k))
            if c.mass(end) > b:
                break
        else:
            raise ValueError("singular bracket")
    else:
        end = pi
    if b >= c.mass(end):
        return c.cost(end)
    return c.cost(brentq(lambda a: c.mass(a) - b, 0, end, xtol=5.0e-15))


def pairs(c, price, b):
    # First check the model at its own slope, then charge an
    # independently varied, possibly negative, smaller actual slope.
    out = []
    for actual in (c.mu, c.mu - 0.39, c.mu - 1.84):
        d = Caps(c.n, c.r, -actual, pi - c.rho)
        ratio = (price + large(d, b)) / c.F
        assert ratio >= 1 - 1.0e-7, (c.n, c.x, c.q, actual, b, ratio)
        out.append(ratio)
    return out


def difference(c, length, d):
    eps = 7.5e-7

    # Centered differences, solving again for the length to keep
    # the displacement fixed when radius, slope or angle is varied.
    def same(delta_h=0, delta_mu=0, delta_rho=0):
        z = Caps(c.n, 1 / (1 / c.r + delta_h), c.mu + delta_mu, c.rho + delta_rho)
        v = brentq(
            lambda v: wall(z, v).mass - d.mass,
            length * 0.65,
            length * 1.35,
            xtol=1.0e-13,
        )
        return wall(z, v).cost

    results = []
    for i, target in enumerate((-d.K, d.N, d.angle)):
        shift = eps * np.eye(3)[i]
        approx = (same(*shift) - same(*(-shift))) / (2 * eps)
        results.append(gap(approx, target))
    lo, hi = wall(c, length - eps), wall(c, length + eps)
    results.append(gap((hi.mass - lo.mass) / (2 * eps), d.speed))
    results.append(gap((hi.cost - lo.cost) / (hi.mass - lo.mass), c.n * d.pressure))
    results.append(
        gap(c.mu * d.K - d.N / c.r - c.n * d.pressure * c.r ** (c.n + 1) * c.cap, -c.w)
    )
    return results


def test():
    errors = []
    rel = []
    kd = []
    for n in (1.3, 2, 3, 6):
        for x in (0.22, 0.55, 0.83):
            rho = acos(x)
            for q in (-2, -1, -0.4, 0, 0.46, 0.81, 1, 1.04):
                c = Caps(n, 1, q, rho)
                for alpha in (0.2, 0.6, 1.3):
                    if c.Z >= 1 and c.mu > 0 and c.t + alpha >= acos(-1 / max(c.Z, 1)):
                        continue
                    rel.extend(pairs(c, c.cost(alpha), c.mass(alpha)))
                if q >= 1 and (c.mu * c.R >= 0.95 or c.step(0.5).q * c.R > 0.95):
                    continue
                for length in (0.175, 0.35):
                    d = wall(c, length)
                    assert d.angle < 0
                    rel.extend(pairs(c, d.cost, d.mass))
                    errors.append(difference(c, length, d))
                if q >= 1:
                    continue
                # Vary length across a zero of the starting-slope derivative.
                top = 1.0
                while wall(c, top).N >= 0 and top < 8:
                    top += 0.5
                v = brentq(lambda u, c=c: wall(c, u).N, 0, top)
                z = wall(c, v)
                assert z.K < 0 and abs(z.N) < 1e-7
                kd.append(z.K)
                rel.extend(pairs(c, z.cost, z.mass))
                for frac in (0.2, 0.5, 0.9):
                    mid = wall(c.step(v * frac), v * (1 - frac))
                    assert mid.N > 0
    print("pairs", len(rel), "minimum ratio", float(min(rel)))
    print("N zeros", len(kd), "max K at zero", float(max(kd)))
    print("derivatives", len(errors), np.max(errors, axis=0))
    assert np.max(errors) < 1e-4


if __name__ == "__main__":
    test()
