"""Test the exact strip profile independently in area and angular coordinates."""

from math import (
    acos,
    acosh,
    asin,
    asinh,
    atan,
    atanh,
    cos,
    cosh,
    exp,
    hypot,
    log,
    pi,
    sin,
    sinh,
    sqrt,
    tan,
)

from scipy.integrate import quad
from scipy.optimize import brentq


def cap(z):
    if abs(z - 1) < 1e-6:
        return 1 - (z - 1) / 3 + 2 * (z - 1) ** 2 / 15
    return acos(z) / sqrt(1 - z * z) if z < 1 else acosh(z) / sqrt(z * z - 1)


def profile(d, b):
    eta = atanh(b)
    length = 4 * cap(tan(d) * sinh(eta)) / cos(d)
    area = sin(d) * cosh(eta) * length - 4 * eta
    return area, length


def lens(d, area):
    b = brentq(lambda b: profile(d, b)[0] - area, 0, 1 - 1e-12, xtol=1e-15)
    return b, profile(d, b)[1]


def check_boost(d, b, boost, angle):
    # Integrate in the old angle, including the Jacobian of the new one.
    a, c = sinh(boost), cosh(boost)
    low = sqrt(1 - b * b)

    def values(t):
        x = t - angle
        r = hypot(low, b * cos(t))
        s = d - asin(b * abs(sin(t)))
        v = -b * cos(t) / r
        if sin(t) < 0:
            v = -v
        X, Y, Z = (a * sin(s) + c * cos(x)), sin(x), c * sin(s) + a * cos(x)
        Xp, Zp = a * cos(s) * v - c * sin(x), c * cos(s) * v - a * sin(x)
        # Position on the hyperboloid is (Z,X,Y)/cos(s).
        jac = (X * cos(x) - Y * Xp) / (X * X + Y * Y)
        assert jac > 0
        w = Z / cos(s)
        wp = (Zp + Z * v * tan(s)) / cos(s)
        return w * jac, sqrt((1 + w * w) * jac * jac - wp * wp / (1 + w * w))

    y = []
    for i in (0, 1):
        y.append(
            quad(
                lambda t, i=i: values(t)[i],
                0,
                2 * pi,
                points=[pi / 2, pi, 3 * pi / 2],
                epsabs=1e-10,
                epsrel=1e-10,
            )[0]
        )
    # One of the two signed contacts forces an outward change.
    assert c * tan(d) + a * abs(cos(angle)) / cos(d) > tan(d)
    return y


def test():
    discrepancies = []
    variations = []
    prices = []
    for total in [0.0, 0.5, 2.0, 5.0, 10.0]:
        d0, d1 = atan(total / (2 * pi)), atan(exp(total / 4))
        assert abs(4 * log(tan(d1)) - total) < 1e-12
        t0 = asinh(total / (2 * pi))
        last = 0
        for f in (0.05, 0.2, 0.39, 0.62, 0.86, 0.95):
            d = (1 - f) * d0 + f * d1
            t = asinh(tan(d))
            b, length = lens(d, total)
            assert t > t0 and b > last and asin(b) < 2 * d
            last = b
            for chi, theta in [(0.11, 0), (0.63, 1.4), (1.15, 2.46)]:
                vol, per = check_boost(d, b, chi, theta)
                discrepancies.append((abs(vol - total), abs(per - length)))
            eps = 2e-6
            plus = lens(atan(sinh(t + eps)), total)[1]
            minus = lens(atan(sinh(t - eps)), total)[1]
            variations.append(
                abs((plus - minus) / (2 * eps) + 4 * sinh(atanh(b)))
                / (1 + sinh(atanh(b)))
            )
            lam = sin(d) / sqrt(1 - b * b)
            best = (length - lam * total) / 2
            for beta in [asin(b)] + [2 * d * v / 18 for v in range(1, 19)]:
                m = d - beta
                k = 1 / cos(m) - lam * tan(m)

                def moving(s, m=m, lam=lam):
                    # Compute K cos(s) + lambda sin(s) from its value 1 at m.
                    y = s - m
                    term = sin(y) * (lam - sin(m)) / cos(m) - 2 * sin(y / 2) ** 2
                    return sqrt(max(0, term * (term + 2))) / cos(s)

                value = pi * k - 2 * quad(moving, m, d, epsabs=1e-10, epsrel=1e-10)[0]
                gap = (best - value) / (1 + abs(best))
                prices.append(gap)
                if beta == asin(b):
                    assert abs(gap) < 1e-8
    errors = [max(col) for col in zip(*discrepancies, strict=True)]
    print("boosts", len(discrepancies), "max absolute area and length errors", errors)
    print("derivatives", len(variations), "max scaled error", max(variations))
    print("arc prices", len(prices), "min scaled gap", min(prices))
    assert max(errors) < 1e-8 and max(variations) < 1e-6 and min(prices) > -1e-8


if __name__ == "__main__":
    test()
