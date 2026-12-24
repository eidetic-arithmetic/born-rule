"""Check the logarithmic correction with a truncated Legendre field on S²."""

from math import asinh, cosh, log, pi, sinh

import numpy as np

from peak_check import mass_and_potential, proper, unit


def data(a, scale, order):
    top = asinh(pi / (2 * scale))
    u, wt = unit(order)
    tau = top * u
    r = scale * np.sinh(tau)
    area = top * wt * scale * np.cosh(tau) * np.sin(r)
    assert abs(area.sum() - 1) < 1e-10

    def field(theta):
        return 1 / np.tan(theta) - np.sin(theta) * np.log(np.tan(theta / 2))

    def primitive(lower):
        # Integrate the truncated field from the given angles to the
        # equator. The new variable resolves the small peak and the tail.
        x = np.asarray(lower)[:, None]
        v = x + (top - x) * u
        grad = scale * field(scale * np.sinh(v))
        return scale * (top - x[:, 0]) * ((np.cosh(v) * grad / np.hypot(grad, 1)) @ wt)

    bump = primitive(tau)
    raw = field(r)
    H = -np.cos(r) * np.log(np.tan(r / 2)) - 0.5
    dd = np.hypot(1, scale * raw)
    dual = area @ (raw**2 / (1 + dd) - H**2)
    cost = (scale * raw) ** 2 / (dd * (dd + 1))
    shift = 0
    for _ in range(5):
        s = bump + shift
        vol = mass_and_potential(2, a, s)[0]
        shift -= (area @ vol) / (area @ (np.cos(s) - sinh(a) * np.sin(s)) ** -3)
    s = bump + shift
    vol, quadratic = mass_and_potential(2, a, s)
    assert abs(area @ vol) < scale * 1e-10
    loss = cosh(a) ** 2 * (
        area @ (cost / (np.cos(s) - sinh(a) * np.sin(s)) ** 2 - quadratic)
    )
    d = proper(a, primitive([0])[0] + shift)
    assert d > -proper(a, shift)
    L = log(1 / d)
    # Invert only the measured distance, without using the input scale.
    U = L + log(L) + log(4 * cosh(a))
    for _ in range(16):
        U = L + log(4 * cosh(a)) + log(U - 0.5)
    assert abs(U - (L + log(4 * cosh(a)) + log(U - 0.5))) < 1e-12
    return np.array(
        [
            2 * dual - log(1 / scale),
            d / (scale * cosh(a)) - log(1 / scale),
            d**2 / (2 * loss) - L - log(L),
            d**2 / (2 * loss) - log(1 / scale),
            d**2 / (2 * loss) - U - 0.25 / (U - 1),
        ]
    )


def check():
    errors = []
    for a in (0, 0.5, 1):
        for i in (4, 8, 16, 32, 64, 100):
            low = data(a, 10.0**-i, 180)
            high = data(a, 10.0**-i, 360)
            errors.append(abs(high - low))
            print(a, i, np.round(high, 8))
            if i >= 16:
                assert abs(high[-1]) < 1e-9
        expected = np.array([log(4), log(4) - 0.5, log(4 * cosh(a)), log(4), 0])
        assert np.max(abs(high - expected) / [1e-8, 1e-8, 0.04, 0.002, 1e-9]) < 1
        print("limits", np.round(expected, 8))
    print("maximum changes on doubling order", np.max(errors, axis=0))


if __name__ == "__main__":
    check()
