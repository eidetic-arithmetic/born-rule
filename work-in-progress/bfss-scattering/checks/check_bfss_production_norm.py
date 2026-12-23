"""Finite checks on the proof in BFSS-Production-Norm.md."""
from fractions import Fraction as F

half = F(1, 2)
loss = F(1, 100)
for step in range(9):
    theta = step * half
    alpha = 7 * half - loss - theta
    for shift in [-loss / 3, loss / 3]:
        assert -9 * half < alpha + shift < 7 * half
    assert -alpha == 1 - 9 * half + loss + theta
    assert theta + half <= 9 * half
for i in (j * half for j in range(3, 13)):
    for order in range(min(2, int(i)) + 1):
        assert i - order >= 0
        if i == 6:
            assert i - order > 0  # absorb log(R/M)
        # Maximize (10) over R>=M, then test W=1 and W=M in (8).
        for step in range(9):
            theta = step * half
            for u in (0, 1):  # W=M^u
                assert -theta-i+u*(i-6) <= u*(-9*half+loss)+(u-1)*(theta+3*half)
assert 9 - 1 + 11 * half == 27 * half


def exponents(small_s, small_t, kernel):
    """Powers of s,t after removing the constants from (13)."""
    s = (8 if small_s else 1) - 11 * half + (0 if small_s else 3)
    t = -5 * half if small_t else -3 * half
    return s + kernel[0], t + kernel[1]


# It suffices to test each cone on its two extreme rays.
cases = [
    (True, True, (-7 * half, 9 * half), ((-1, -1), (0, -1))),
    (True, True, (9 * half, -7 * half), ((-1, -1), (-1, 0))),
    (False, True, (half, 9 * half), ((1, 0), (0, -1))),
    (True, False, (9 * half, half), ((-1, 0), (0, 1))),
    (False, False, (1, 1), ((1, 0), (0, 1))),
]
for small_s, small_t, kernel, rays in cases:
    u, v = exponents(small_s, small_t, kernel)
    for x, y in rays:
        assert u * x + v * y + F(1, 4) < 0
assert 8 - 5 * half - 9 * half == 1
assert 1 - 3 * half == -half
print("Production norm: nine inverse steps, all dyadic cones and normalization OK")
