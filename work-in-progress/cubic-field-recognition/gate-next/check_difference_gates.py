"""Exact checks for 2026-12-26-difference-gates.md. Requires SymPy."""

from itertools import product
from math import gcd

import sympy as sp


def check_family():
    t, A = sp.symbols("t A")
    f = t**3 - A * t**2 - 2 * t - 1
    assert sp.discriminant(f, t) == -4 * A**3 + 4 * A**2 - 36 * A + 5
    assert sp.rem(t * (t**2 - A * t - 2) - 1, f, t) == 0
    # The two other roots have sum A-t and product t^2-A*t-2.
    product_other = t**2 - A * t - 2
    norm_v = 1 + 2 * (A - t) + 4 * product_other
    assert sp.rem(norm_v + 2 * product_other**2 - 1, f, t) == 0


def adjugate(z):
    """Coordinates of the product of the two other conjugates in Q(cuberoot(2))."""
    a, b, c = z
    return a * a - 2 * b * c, 2 * c * c - a * b, b * b - a * c


def norm(z):
    a, b, c = z
    return a**3 + 2 * b**3 + 4 * c**3 - 6 * a * b * c


def reduction(z, prime, root):
    assert (root**3 - 2) % prime == 0
    return sum(v * root**i for i, v in enumerate(z)) % prime


def check_joint_obstruction():
    e = (2846, 2259, 1793)
    d = (6659, 5285, 4195)
    g = (10399, 8254, 6551)
    v = (1 + 2 * e[0], 2 * e[1], 2 * e[2])
    assert tuple(x + 2 * y + 2 * z for x, y, z in
                 zip(adjugate(v), adjugate(d), adjugate(g))) == (1, 0, 0)
    assert (norm(d), norm(g)) == (3379, 4055)
    assert gcd(norm(d), norm(g)) == 1
    assert reduction(e, 31, 7) == reduction(d, 31, 7) == 0
    assert reduction(e, 5, 3) == reduction(g, 5, 3) == 0
    # In R = F_31 x F_5, a=1+e maps to 1 and b=-e maps to 0.
    # Every possible difference input loses its all-nonzero indicator on
    # both additional rows. The first two rows leave each input unchanged.
    for x, y in product(range(31), range(5)):
        for z in (d, g):
            assert (x * reduction(z, 31, 7) % 31 == 0
                    or y * reduction(z, 5, 3) % 5 == 0)


def check_tree():
    a, b, d, e = sp.symbols("a b d e")
    u, v, x, y, w, z = sp.symbols("u v x y w z")

    def L(r, s):
        return a * r + b * s

    selected = L(L(d * (u - v), x), L(y, e * (w - z)))
    expected = a**2 * d * (u - v) + a * b * (x + y) + b**2 * e * (w - z)
    assert sp.expand(selected - expected) == 0


if __name__ == "__main__":
    check_family()
    check_joint_obstruction()
    check_tree()
    print("Passed the symbolic family, the joint obstruction at 31 and 5, and the six-input tree.")
