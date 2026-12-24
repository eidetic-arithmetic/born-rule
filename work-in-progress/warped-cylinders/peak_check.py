"""Small peaks at fixed volume in de Sitter space, including a colliding pair."""

from math import asinh, atanh, cos, cosh, log, sin, sinh, sqrt

import numpy as np
from scipy.special import beta, betainc, roots_legendre


def unit(n):
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


T, W = unit(14)


def mass_and_potential(n, a, s):
    # Along the optical offset s the radius ratio is 1/G. Return the
    # normalized volume increment and the remainder of the slice area
    # after subtraction of its tangent in volume. No subtraction of two
    # nearly equal total areas is needed.
    z = s[:, None] * T
    G = np.cos(z) - sinh(a) * np.sin(z)
    powers = G ** (-n - 1)
    change = np.sin(z) - 2 * sinh(a) * np.sin(z / 2) ** 2
    return s * (powers @ W), n * s * ((powers * change) @ W)


def proper(a, s):
    return cosh(a) * s * (W @ (1 / (np.cos(s * T) - sinh(a) * np.sin(s * T))))


def test(n, a, scale, order, mixed=False):
    # The distance between opposite signs is four times the cutoff radius.
    # For n=2 the cutoff must shrink slowly compared with every power.
    R = (1 / log(1 / scale) if n == 2 else sqrt(scale)) if mixed else 0.55
    Y = beta(n / 2, 0.5)
    edge = asinh(R / scale)
    t, w = unit(order)
    u = edge * t
    x = np.sinh(u)
    theta = scale * x
    density = (edge * w * scale / Y) * np.cosh(u) * np.sin(theta) ** (n - 1)
    actual = betainc(n / 2, 0.5, sin(R) ** 2) / 2
    assert abs(density.sum() / actual - 1) < 2e-9
    q = n - 1
    # The absolute radial derivative is (1+x^(2q))^(-1/2).
    power = x ** (2 * q)
    speed2 = 1 / (1 + power)
    psi = speed2 / (1 + np.sqrt(power * speed2))
    if n == 2:
        height = scale * edge
        bump = scale * (edge - u)
        constant = 1 / Y
    else:
        A, B = (q - 1) / (2 * q), 1 / (2 * q)
        I = beta(A, B) / (2 * q)
        tail = betainc(A, B, 1 / (1 + (R / scale) ** (2 * q)))
        height = scale * I * (1 - tail)
        rem = betainc(A, B, speed2)
        # Near the peak, 1 minus the squared speed can round to zero.
        close = x < 1
        rem[close] = 1 - betainc(B, A, (power * speed2)[close])
        bump = scale * I * (rem - tail)
        constant = 2 / (Y * n * I**q)
    if mixed:
        assert a == 0
        first = bump
        second = -bump
        # Optimal boost along the difference of the two axes. It ties
        # the corrected maxima with the values outside both peaks.
        p = sin(height) / (cos(height) + sin(2 * R))
        assert p < sin(2 * R) / sin(height)
        assert np.max(
            (np.sin(first) - p * np.sin(2 * R - theta)) / np.cos(first)
        ) <= p * (1 + 1e-10)
        dist = atanh(p)
    else:
        first = second = bump
    weights = np.r_[density, density, 1 - 2 * actual]
    offset = np.r_[first, second, 0]
    penalty = np.r_[psi, psi, 0]
    shift = 0
    if not mixed:
        for _ in range(5):
            s = offset + shift
            v, _ = mass_and_potential(n, a, s)
            shift -= (weights @ v) / (
                weights @ (np.cos(s) - sinh(a) * np.sin(s)) ** (-n - 1)
            )
        dist = proper(a, height + shift)
        assert -proper(a, shift) < dist
    s = offset + shift
    volume, remainder = mass_and_potential(n, a, s)
    assert abs(weights @ volume) < 1e-10 * height
    loss = cosh(a) ** n * (
        weights @ (penalty / (np.cos(s) - sinh(a) * np.sin(s)) ** n - remainder)
    )
    rate = dist**n if n > 2 else dist**2 / log(1 / dist)
    return dist, loss / (constant * rate)


def check():
    differences = []
    for n in (2, 3, 4, 6):
        for a, mixed in ((0, False), (1, False), (0, True)):
            out = []
            for power in (4, 10, 25, 60) if n == 2 else (4, 6, 9, 15):
                row = test(n, a, 10.0**-power, 320, mixed)
                high = test(n, a, 10.0**-power, 640, mixed)
                differences.append(abs(row[1] - high[1]))
                out.append(round(float(high[1]), 7))
            print(n, a, "mixed" if mixed else "antipodal", out)
    assert max(differences) < 2e-9
    print("maximum change on doubling order", max(differences))


if __name__ == "__main__":
    check()
