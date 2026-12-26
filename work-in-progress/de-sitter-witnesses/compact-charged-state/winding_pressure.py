"""Winding energy and pressure for the last printed fit in II, Section 62.

Use the exact decimal data. Only the displayed summaries use floats.
The tail bound in the proof applies to both parities separately.
"""

from fractions import Fraction as Q
from math import ceil, isqrt, prod

X, Y, U, V, F, W, Z, SHEAR = map(Q, (
    "1682355.2487704379", "8276.3738133027036", "185.30660578764062",
    "122.61728456483728", "1243.5217469873219", "93.236834625685717",
    "196.49177125100454", "-0.00060395279449943786",
))
VOLUME = X * Y * U * V * F * W * Z / 16
PI = Q("3.141592653589793238462643383279")
RADIUS = 3600
SCALE = 10**10
CUTOFF = SCALE * RADIUS**2
UNIT = 10**52
ORDER = 5


def floor(x):
    return x.numerator // x.denominator


def axis(length, parity):
    # Sign multiplicity, with the two vertical coordinates handled together.
    return [(floor(SCALE * (length * n / 2)**2), 2 if n else 1)
            for n in range(parity, 2 * ceil((RADIUS + 1) / length) + 2, 2)]


def moments(parity, dim):
    """Powers 0 to 5 of the vertical squared fraction, then u, v, z fractions."""
    z_axis = axis(Z, parity) if dim == 5 else [(0, 1)]
    v_axis, u_axis = axis(V, parity), axis(U, parity)
    sums = [0] * (ORDER + 4)
    ninth = [0, 0]
    count = 0
    # n = 2 j_s, m = 12 j_t - 10 j_s. Negative n is counted by negating both.
    assert (RADIUS + 1) * (1 + abs(SHEAR)) * 12 / F < 80
    for n in range(parity, 2 * ceil((RADIUS + 1) / W) + 2, 2):
        for m in range(-80, 81):
            if (m - n) % 12:
                continue
            ts = floor(SCALE * ((F*m/12 + SHEAR*W*n/2)**2 + (W*n/2)**2))
            if ts >= CUTOFF:
                continue
            for u, mu in u_axis:
                if ts + u >= CUTOFF:
                    break
                for v, mv in v_axis:
                    t = ts + u + v
                    if t >= CUTOFF:
                        break
                    copies = mu * mv * (2 if n else 1)
                    for z, mz in z_axis:
                        p = t + z
                        if p >= CUTOFF:
                            break
                        if p == 0:
                            continue
                        weight = copies * mz
                        count += weight
                        if dim == 5:
                            root = isqrt(SCALE * p)
                            w = UNIT * SCALE**6 // (p**5 * root)
                            w9 = UNIT * SCALE**5 // (p**4 * root)
                            ninth[0] += weight * w9
                            ninth[1] += weight * (w9 * ts // p)
                        else:
                            w = UNIT * SCALE**5 // p**5
                        sums[0] += weight * w
                        for index, part in enumerate((u, v, z), ORDER + 1):
                            sums[index] += weight * (w * part // p)
                        for index in range(1, ORDER + 1):
                            w = w * ts // p
                            sums[index] += weight * w

    factor = 483840 * PI**3 * VOLUME
    if dim == 4:
        factor *= Q(768, 945) / Z
    # Each squared distance loses < 4/SCALE. Each nonzero coordinate block
    # has length >45. The square root rounding loses <1/SCALE in length.
    # Even with 5 powers of a fraction the relative error is below 1e-10.
    # Floors on the summands lose at most ORDER + 1 integer units per term.
    tol = Q(1, 10**10)

    def bounds(s, exponent):
        tail = (Q(exponent, (exponent - dim) * RADIUS**(exponent - dim))
                * prod(Q(1, RADIUS) + 2 / length
                       for length in (U, V, F, W, Z)[:dim]))
        return (factor * Q(s, UNIT) * (1 - tol),
                factor * (Q(s + (ORDER + 1) * count, UNIT) + tail) * (1 + tol))

    if dim == 5 and parity:
        for index, s in enumerate(ninth):
            show(f"Curvature moment {index}", [x / 216 for x in bounds(s, 9)])
    return [bounds(s, dim + 6) for s in sums]


def linear(intervals, coefficients):
    return tuple(sum(c * interval[i if c >= 0 else 1-i]
                     for interval, c in zip(intervals, coefficients)) for i in (0, 1))


def show(name, bounds):
    print(f"{name:25}", *(f"{float(x):.8f}" for x in bounds))


def main():
    half, integer = moments(1, 5), moments(0, 5)
    reflected = [tuple(map(sum, zip(even, odd)))
                 for even, odd in zip(moments(0, 4), moments(1, 4))]
    for name, value in zip(("vertical", "u", "v", "z"), [half[1], *half[6:]]):
        show(name, value)
    for name, values, power in (("D", half, 11), ("T", integer, 11), ("R", reflected, 10)):
        show(f"{name} derivative", linear(values, [6, -power]))
        for a in map(Q, ("0", ".27", ".296", ".369")):
            show(f"{name}({float(a)})", linear(values, [1 + 6*a, -power*a]))
    # J^(i)(1) from the recurrence in the text.
    poly = [Q(1)]
    for i in range(ORDER + 1):
        show(f"J derivative {i}", linear(half, poly))
        new = [Q(0)] * (i + 2)
        for j, c in enumerate(poly):
            new[j] -= (3 + i + j)*c
            new[j + 1] += (Q(11, 2) + j)*c
        poly = new
    assert Q("11627.8042") < half[0][0] <= half[0][1] < Q("11627.8047")
    lo, hi = linear(half, [6, -11])
    assert Q("23325.965") < lo <= hi < Q("23325.973")


if __name__ == "__main__":
    main()
