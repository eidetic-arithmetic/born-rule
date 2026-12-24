"""Numerical checks for model graphs and the curvature measure at a corner."""

from math import asin, cos, hypot, pi, sin, sqrt

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta


def integral(f, start, end, points=None):
    return quad(f, start, end, epsabs=2e-10, epsrel=2e-10, limit=160, points=points)[0]


def compare(n, a, b, bend):
    # On the graph v = a + asin(b cos(theta)), put a corner at v=a.
    # The value and the derivative of h in graph coordinates are elementary.
    D = beta(n / 2, 0.5)
    c = sqrt(1 - b * b)

    def h(s):
        return cos(s) + bend * max(0, s - a)

    def W(s):
        return integral(lambda t: h(t) ** (-n - 1), a, s)

    def data(t):
        w = hypot(c, b * sin(t))
        v = a + asin(b * cos(t))
        k = sin(v) - (bend if t < pi / 2 else 0)
        slope = -b * sin(t) / w
        component = c / w
        r = 1 / h(v)
        # Compute the common curvature without a cotangent singularity.
        lam = (k - b * h(v) * cos(t) / w) / component
        return v, r, slope, component, lam

    def density(t, i):
        v, r, slope, component, _ = data(t)
        j = sin(t) ** (n - 1)
        if i == 0:
            return j * W(v)
        if i == 1:
            return j * r**n * component
        return -bend * j * r**n * sin(t) * max(0, v - a) * slope / component

    volume, area, drift = [
        integral(lambda t, i=i: density(t, i), 0, pi, [pi / 2]) / D for i in range(3)
    ]
    m = brentq(lambda u: W(u) - volume, a - asin(b), a + asin(b), xtol=1e-14)
    deficit = 1 - area * h(m) ** n
    if bend == 0:
        assert abs(deficit) < 2e-8
        # The constant shift is not the equal-volume slice except at a=0.
        assert abs(sin(m) - sin(a) / c) < 1e-9
        return abs(deficit), abs(sin(m) - sin(a) / c)
    assert deficit > 0
    # For kappa=-h'(v) the atom as theta increases is +bend.
    # Integrate lambda' times the nth power of r sin(theta) by parts.
    jump = bend / (c * D * h(a) ** n)

    def by_parts(t):
        # Subtract the constant curvature of the original model on
        # both halves. The second half now contributes identically zero.
        if t >= pi / 2:
            return 0
        v, r, p, _, lam = data(t)
        lam -= sin(a) / c
        mu = sin(v) - bend
        return -n * lam * (r * sin(t)) ** (n - 1) * r * (cos(t) + mu * r * p * sin(t))

    check = integral(by_parts, 0, pi, [pi / 2]) / D
    assert abs(check - drift - jump) / (1 + jump + drift) < 1e-7
    return deficit, abs(check - drift - jump) / (1 + jump + drift)


def test():
    clean = []
    corners = []
    for n in (1, 1.25, 2, 3, 5.5):
        for a in (-0.4, 0, 0.23):
            for speed in (0.2, 0.65, 0.95, 0.998):
                b = speed * cos(a)
                clean.append(compare(n, a, b, 0))
                for change in (0.2, 2.0):
                    corners.append(compare(n, a, b, change))
    print("model", len(clean), "errors", [max(c) for c in zip(*clean, strict=True)])
    print("corner", len(corners), "min deficit", min(z[0] for z in corners))
    print("max flux discrepancy", max(z[1] for z in corners))


if __name__ == "__main__":
    test()
