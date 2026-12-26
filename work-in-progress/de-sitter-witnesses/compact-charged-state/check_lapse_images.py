"""Exact rational bounds for the reflected lapse kernels at the printed shape."""

from fractions import Fraction as Q
from math import ceil, comb, prod

from winding_pressure import U, V, F, W, Z, SHEAR


def horizontal_moment(radius=600):
    """Bound sum (Z/(2r))^10 for nonzero parallel vectors in both cosets."""
    scale = Z / 2
    limit = ceil(2 * radius * (1 + abs(SHEAR)) / F + Q(5, 6) * 2 * radius / W)
    count = 0
    subtotal = Q(0)
    least_squared = radius**2
    for parity in (0, 1):
        def indices(length):
            cap = ceil(2 * radius / length)
            return [n for n in range(-cap, cap + 1) if n % 2 == parity]

        uv = [(u * U / 2)**2 + (v * V / 2)**2
              for u in indices(U) for v in indices(V)]
        for s in indices(W):
            for t in range(-limit, limit + 1):
                if t % 2 != parity:
                    continue
                parallel = F * (t - Q(5, 6) * s) / 2 + SHEAR * W * s / 2
                ts = (s * W / 2)**2 + parallel**2
                if ts >= radius**2:
                    continue
                for xy in uv:
                    r2 = xy + ts
                    if not 0 < r2 < radius**2:
                        continue
                    least_squared = min(least_squared, r2)
                    # Round each positive summand upwards independently.
                    a = (scale**2 / r2)**5
                    subtotal += Q(ceil(10**15 * a), 10**15)
                    count += 1
    tail = (2 * Q(10, 6) * (scale / radius)**10
            * prod(1 + 2 * radius / length for length in (U, V, F, W)))
    assert least_squared == V**2 > scale**2
    assert subtotal + tail < Q(291, 1000)
    return count, subtotal, tail


def angular_kernel(coeff):
    """Polynomial in (x_z/|x|)^2 in units Gamma(11/2)/pi^(11/2)."""
    rows = ((1, -11, 0, 0), (3, -66, 143, 0), (5, -165, 715, -715))
    return tuple(Q(8, 9) * sum(c * r[i] for c, r in zip(coeff, rows))
                 for i in range(4))


def bernstein_values(poly, steps=16):
    """Convex hull of cubic Bernstein control points on each subinterval."""
    for n in range(steps):
        local = [sum(poly[k] * comb(k, j) * n**(k-j) / steps**k
                     for k in range(j, 4)) for j in range(4)]
        for i in range(4):
            yield sum(Q(comb(i, j), comb(3, j)) * local[j]
                      for j in range(i + 1))


def main():
    count, subtotal, tail = horizontal_moment()
    print("Horizontal count and upper bounds", count, float(subtotal), float(tail))
    exp = (7, -5, -2)
    change = (70, 25, 4)
    trace = (567, 252, 72)
    add = tuple(x + y for x, y in zip(exp, change))
    ambient = (Q(-49, 2), 2, 0)
    assert [8*a - 28*b + 35*c for a, b, c in (exp, change, trace)] == [126, 0, 0]
    for coeff, axis, bounds in (
        (exp, Q(-400, 3), (-174, 25)), (add, Q(1360, 3), (-235, 455)),
        (ambient, 360, (-17, 361)), (trace, 2640, None),
    ):
        poly = angular_kernel(coeff)
        assert sum(poly) == axis
        print(coeff, "axis", axis)
        if bounds:
            assert all(bounds[0] < b < bounds[1] for b in bernstein_values(poly))
    # Two nearest normal images versus all remaining reflected and shifted ones.
    rest = Q(3, 2) * (subtotal + tail)
    assert -2 * Q(400, 3) + 25 * rest < -255
    assert 2 * Q(1360, 3) - (235 + 128) * rest > 745
    assert 2 * 360 - (17 + 128) * rest > 655


if __name__ == "__main__":
    main()
