"""Search axial graphs against one-sided local stability."""

import numpy as np
import scipy.special as sp
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq, minimize


class Axial:
    def __init__(self, n, t, h, p=12):
        self.n = n
        self.t = t = np.array(t)
        self.h = np.array(h)
        self.dt = np.diff(t)
        self.wr = sp.gamma((n + 1) / 2) / sp.gamma(n / 2) / np.sqrt(np.pi)
        self.tau, self.w = leggauss(p)
        self.tau = (self.tau + 1) * 0.5
        self.w = self.w * 0.5
        self.s = t[:-1, None] + self.dt[:, None] * self.tau
        self.phi = 1 / self.at(self.s)
        self.weights = self.w * self.dt[:, None] * self.phi**n
        self.volume = self.weights * self.phi
        self.W = np.r_[0, np.cumsum(self.volume.sum(axis=1))]
        self.check()

    def check(self):
        m = (self.h[1:] - self.h[:-1] * np.cosh(self.dt)) / np.sinh(self.dt)
        q = (self.h[1:] * np.cosh(self.dt) - self.h[:-1]) / np.sinh(self.dt)
        self.curv = q[:-1] - m[1:]
        assert self.curv.min() >= -1e-8

    def at(self, s):
        i = np.searchsorted(self.t, s).clip(1, len(self.t) - 1)
        return (
            self.h[i - 1] * np.sinh(self.t[i] - s)
            + self.h[i] * np.sinh(s - self.t[i - 1])
        ) / np.sinh(self.dt[i - 1])

    def primitive(self, i, s):
        a = self.t[i]
        return (s - a) * (
            self.w / self.at(a + self.tau * (s - a)) ** (self.n + 1)
        ).sum()

    def price(self, m):
        i = np.searchsorted(self.W, m).clip(1, len(self.t) - 1) - 1
        if m <= self.W[0]:
            s = self.t[0]
        elif m >= self.W[-1]:
            s = self.t[-1]
        else:
            maxatend = self.primitive(i, self.t[i + 1])
            s = brentq(
                lambda x: self.primitive(i, x) - min(m - self.W[i], maxatend),
                self.t[i],
                self.t[i + 1],
                xtol=1e-14,
            )
        a, b = self.t[i : i + 2]
        dh = (self.h[i] * (-np.cosh(b - s)) + self.h[i + 1] * np.cosh(s - a)) / np.sinh(
            b - a
        )
        return self.at(s) ** (-self.n), -self.n * dh, s

    def cap(self, r):
        if self.n == 2:
            return np.sin(0.5 * r) ** 2
        if self.n == 3:
            return (r - np.sin(r) * np.cos(r)) / np.pi
        if self.n == 4:
            x = np.cos(r)
            return (2 + x) * (1 - x) ** 2 / 4
        return sp.betainc(self.n / 2, self.n / 2, np.sin(0.5 * r) ** 2)

    def I(self, r):
        return self.wr * np.sin(r) ** (self.n - 1)

    def energy(self, r, values=False):
        z = r[:-1, None] * (1 - self.tau) + r[1:, None] * self.tau
        p = np.diff(r)[:, None] / self.dt[:, None]
        v = np.hypot(1, p)
        P0 = self.h[0] ** (-self.n)
        P1 = self.h[-1] ** (-self.n)
        I = self.I(z)
        area = (
            (self.weights * I * v).sum()
            + (1 - self.cap(r[0])) * P0
            + self.cap(r[-1]) * P1
        )
        volume = (self.volume * self.cap(z)).sum()
        A, D, s = self.price(volume)
        if values:
            return area, A, volume, s
        # Gradient of log(area / price)
        dm = (
            self.weights
            * I
            * (
                (self.n - 1) * v / np.tan(z.clip(1e-30, np.pi - 1e-15)) / area
                - self.phi * D / A
            )
        )
        dr = (self.weights * I * p / v).sum(axis=1) / self.dt / area
        g = np.r_[(dm * (1 - self.tau)).sum(axis=1) - dr, P1 * self.I(r[-1]) / area]
        g += np.r_[-P0 * self.I(r[0]) / area, (dm * self.tau).sum(axis=1) + dr]
        return np.log(area / A), g


def warp(k, n, d, bump=0.5, heights=(1.0, 1.0), position=0.5, panels=12):
    t = np.r_[
        np.linspace(0, d * position, k + 1), np.linspace(d * position, d, k + 1)[1:]
    ]
    h = heights[0] * np.sinh(d - t) / np.sinh(d) + heights[1] * np.sinh(t) / np.sinh(d)
    h += bump * np.where(
        t <= t[k], np.sinh(t) / np.sinh(t[k]), np.sinh(d - t) / np.sinh(d - t[k])
    )
    return Axial(n, t, h, panels)


def params(z):
    # softmax on the widths
    a = sp.softmax(z)
    return np.pi * (1 - np.cumsum(a[:-1]))


def optimize(g, start=1, limit=180):
    def ev(z):
        a = sp.softmax(z)
        r = np.pi * (1 - np.cumsum(a[:-1]))
        v, dg = g.energy(r)
        df = np.r_[-np.pi * np.cumsum(dg[::-1])[::-1], 0.0]
        return v, a * (df - a @ df)

    z = np.zeros(len(g.h) + 1)
    if start < 1:
        z[0] = z[-1] = np.log((1 - start) * (len(g.h) - 1) / (2 * start))
    ans = minimize(
        ev,
        z,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": limit, "ftol": 1e-14, "gtol": 1e-10},
    )
    return params(ans.x), ans


def run():
    cases = stops = escaped = 0
    low, merit, gerr, quad = 1.0, 1.0, 0.0, 0.0
    for n in (2, 3, 4, 8):
        for d in (1.0, 2.5, 6.0):
            for heights, bump, pos in [
                ((1.0, 1.0), 0, 0.5),
                ((1.0, 1.0), 0.1, 0.5),
                ((1.0, 3.0), 0.3, 0.25),
                ((0.5, 3.0), 1, 0.67),
                ((5.0, 0.6), 2, 0.75),
            ]:
                g = warp(12, n, d, bump, heights, pos)
                # A direction with nonzero height-mean variation, away from a knot.
                x = np.linspace(2.5, 0.47, len(g.t))
                delta = np.sin(x + 0.47)
                eps = 1.0e-6
                _, dg = g.energy(x)
                if abs(g.energy(x, values=True)[-1] - g.t[12]) > 0.0001:
                    centered = (
                        g.energy(x + eps * delta)[0] - g.energy(x - eps * delta)[0]
                    ) / (2 * eps)
                    gerr = max(gerr, abs(centered - dg @ delta) / (1 + abs(centered)))
                r, res = optimize(g, 0.3)
                cases += 1
                stops += int(not res.success)
                # Trial directions are parameterized by positive angular widths.
                # Evaluate a second time using a denser quadrature and angles
                # clamped against roundoff at the endpoints.
                g2 = warp(12, n, d, bump, heights, pos, 40)
                angle = r.clip(0.0, np.pi)
                value = g2.energy(angle)[0]
                quad = max(quad, abs(res.fun - value))
                low = min(low, value)
                if bump and min(angle[12], np.pi - angle[12]) < 0.01:
                    escaped += 1
                elif bump:
                    merit = min(merit, value)
                if value < -1.0e-6:
                    print(
                        "inspect", n, d, heights, bump, pos, value, res.message, angle
                    )
    print(
        "runs", cases, "non-success status", stops, "avoided corner", escaped, "of 48"
    )
    print("min log ratio", low, "retaining the corner", merit)
    print("max change after recheck", quad, "gradient discrepancy", gerr)
    assert gerr < 1.0e-5
    assert low >= -1.0e-6


if __name__ == "__main__":
    run()
