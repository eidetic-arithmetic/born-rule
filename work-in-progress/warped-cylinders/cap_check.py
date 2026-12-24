"""Numerical diagnostics for cap prices in the round-fiber comparison."""

from math import atan2, cos, cosh, pi, sin, sinh

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import beta, betainc, hyp2f1


def rule(order):
    x, w = leggauss(order)
    return (x + 1) / 2, w / 2


T, W = rule(56)


class Caps:
    # No sphere measure factor. An entire unit sphere costs beta(n/2,1/2).
    def __init__(self, n, r, mu, rho):
        self.n, self.r, self.mu, self.rho = n, r, mu, rho
        self.R = r * sin(rho)
        self.q = r * mu
        self.x = cos(rho)
        self.t = atan2(mu * self.R, self.x)
        self.Z = np.hypot(mu * self.R, self.x)
        self.full = beta(n / 2, 0.5)
        self.F = self.full * r**n
        self.cap = self.full * betainc(n / 2, n / 2, sin(rho / 2) ** 2)
        self.w = r * self.R ** (n - 1)

    def reverse(self):
        return Caps(self.n, self.r, -self.mu, pi - self.rho)

    def step(self, s=0, angle=0, slack=0):
        # h'' = h. Varying mu alone measures the extra term in the derivative.
        h = cosh(s) / self.r - self.mu * sinh(s)
        mu = self.mu * cosh(s) - sinh(s) / self.r + slack
        return Caps(self.n, 1 / h, mu, self.rho + angle)

    def p(self, z):
        return hyp2f1(1, self.n, (self.n + 2) / 2, (1 - z) / 2) / self.n

    def a(self, z):
        n = self.n
        return hyp2f1(2, n + 1, (n + 4) / 2, (1 - z) / 2) / (n + 2)

    def mass(self, a):
        z = self.Z * np.cos(self.t + a * T)
        return self.R ** (self.n + 1) / self.n * a * (W @ self.a(z))

    def cost(self, a):
        return self.R**self.n * self.p(self.Z * cos(self.t + a))

    def pressure(self, a):
        return self.Z * sin(self.t + a) / self.R

    def direct(self, b, end):
        a = brentq(lambda a: self.mass(a) - b, 0, end, xtol=1.0e-14)
        return self.cost(a), a

    def cut(self):
        # mu<0. Continue a decreasing price until it reaches its minimum.
        return -self.t

    def switch(self):
        assert self.mu > 0
        return max(0, pi - 2 * self.t)

    def price(self, b):
        if self.mu < 0:
            end = self.cut()
            if b >= self.mass(end):
                return self.cost(end)
            return self.direct(b, end)[0]
        assert self.mu > 0
        end = self.switch()
        if b < self.mass(end):
            return self.direct(b, end)[0]
        return self.F - self.reverse().price(b)

    def derivative(self, a):
        z = self.t + a * T
        lam = self.Z * np.sin(z) / self.R
        return (
            self.R ** (self.n + 1)
            * self.mu
            * self.pressure(a)
            * a
            * (W @ (self.a(self.Z * np.cos(z)) / (lam * lam)))
        )


def at_mass(c, a, b):
    # Values in the test stay in a regular portion of the cap.
    return c.direct(b, a + 0.002)[0]


def verify():
    count = [0, 0, 0, 0]
    errors = [0.0, 0.0, 0.0, 0.0]
    h = 1.0e-5

    def test(i, left, right, eps=2.0e-6):
        err = abs(left - right) / (1 + abs(left) + abs(right))
        count[i] += 1
        errors[i] = max(errors[i], err)
        assert err < eps, (i, left, right)

    for n in (2, 3, 4, 8):
        for q in (0.22, 0.9, 1.0, 1.7):
            for rho in (0.55, 1.1, 1.44, 1.7, 2.4):
                home = Caps(n, 1.12, q / 1.12, rho)
                rev = home.reverse()
                end = home.switch()
                B = home.mass(end)
                test(0, B, rev.mass(end), 1.0e-10)
                test(0, home.cost(end) + rev.cost(end), home.F, 1.0e-10)
                for c, stop in ((home, end), (rev, rev.cut())):
                    if stop == 0:
                        continue
                    for fr in (0.1, 0.37, 0.85):
                        a = fr * stop
                        b = c.mass(a)
                        test(
                            1,
                            (c.cost(a + h) - c.cost(a - h))
                            / (c.mass(a + h) - c.mass(a - h)),
                            n * c.pressure(a),
                        )
                        factor = c.R ** (n + 1) * c.a(c.Z * cos(c.t + a)) / n
                        eps = min(h, 5e-5 * factor / (1 + b + c.r ** (n + 1)))
                        d = (
                            at_mass(c.step(slack=eps), a, b)
                            - at_mass(c.step(slack=-eps), a, b)
                        ) / (2 * eps)
                        test(2, d, c.derivative(a))
                        assert d > -1.0e-8
                        ds, dr = 1.0, -0.35
                        dm = -(c.r ** (n + 1)) * c.cap
                        step = min(eps, 0.01 * b / abs(dm))

                        def vary(s, c=c, ds=ds, dr=dr, a=a, b=b, dm=dm):
                            return at_mass(c.step(s * ds, s * dr), a, b + s * dm)

                        test(
                            3,
                            (vary(step) - vary(-step)) / (2 * step),
                            c.w * (-sin(a) + cos(a) * dr),
                            0.0001,
                        )
                for b in np.linspace(0.0, max(B, rev.mass(rev.cut())) * 1.3, 19):
                    assert home.price(b) + rev.price(b) >= home.F - 1.0e-9 * (
                        1 + home.F
                    )
    print("identities", count, "max errors", [float(d) for d in errors])
    print("paired prices", 4 * 4 * 5 * 19)


def price_gap():
    # Discontinuity in the current lower bound at a local maximum of r.
    vals = []
    for t in (1.0e-3, 1.0e-6, 1.0e-9):
        left = Caps(2, 1, t, pi / 3).price(0.1)
        right = Caps(2, 1, -t, pi / 3).price(0.1)
        vals.append(left - right)
    print("decrease of bound at a peak", [float(d) for d in vals])
    assert vals[-1] > 0.01


def integral(fun, start, finish):
    return (finish - start) * (W @ fun(start + (finish - start) * T))


def area_ratio(n, r, heights, angles):
    def vol(s):
        return r(s) ** (n + 1)

    measure = beta(n / 2, 0.5)
    area, volume = 0.0, 0.0
    for a, b, u, v in zip(heights, heights[1:], angles, angles[1:]):
        slope = (v - u) / (b - a)
        heights_at_nodes = a + (b - a) * T
        angles_at_nodes = u + (v - u) * T
        cap = betainc(n / 2, n / 2, np.sin(0.5 * angles_at_nodes) ** 2)
        area += (
            (b - a)
            * (W @ (r(heights_at_nodes) ** n * np.sin(angles_at_nodes) ** (n - 1)))
            * np.hypot(1, slope)
            / measure
        )
        volume += (b - a) * (W @ (vol(heights_at_nodes) * cap))

    def residual(s):
        if s < 0:
            return integral(vol, -1.0, s) - volume
        return integral(vol, -1.0, 0.0) + integral(vol, 0.0, s) - volume

    m = brentq(residual, -1.0, 1.0)
    return area / r(m) ** n


def axis_test():
    # Integrate straight panels in (s, rho), including vertical graph walls.
    # The valley is a junction of two flat cone metrics. At the middle it
    # has a corner in h. The smooth increasing example has both signs of Q.
    warps = {
        "valley": lambda s: np.exp(np.abs(s)),
        "mixed": lambda s: np.exp(0.42 * s) / (1 + 0.036 * np.cos(4 * s)),
        "peak": lambda s: 1 / np.cosh(s),
    }
    heights = np.linspace(-1.0, 1.0, 9)
    rng = np.random.default_rng(194301)
    for name, r in warps.items():
        ratios = []
        for n in (2, 3, 4, 8):
            for run in range(16):
                angles = np.r_[
                    pi, np.sort(rng.uniform(0, pi, len(heights) - 2))[::-1], 0
                ]
                if run % 2 == 0:
                    angles[3:6] = angles[4]
                else:
                    angles[3:6] = angles[4] + np.array([1.0e-6, 0.0, -1.0e-6])
                assert np.all(np.diff(angles) <= 0.0)
                ratios.append(area_ratio(n, r, heights, angles))
        print(name, len(ratios), "min ratio", min(ratios))
        assert min(ratios) >= 1.0 - 1.0e-10


if __name__ == "__main__":
    verify()
    price_gap()
    axis_test()
