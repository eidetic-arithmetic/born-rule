"""Exact checks for the gate with a compulsory nonsingular input."""

from itertools import product
from check_hyperbolic_noncentral import (
    ALPHA, ONE, ZERO, add, gram_entry, multiply, norm, power, scale,
)


def matrix(k, *rows):
    return tuple(tuple(scale(x, power(ALPHA, k)) for x in row)
                 for row in rows)


def determinant(t):
    return add(*(scale(s, multiply(t[0][a], multiply(t[1][b], t[2][c])))
                 for s, a, b, c in ((1, 0, 1, 2), (1, 1, 2, 0), (1, 2, 0, 1),
                                    (-1, 0, 2, 1), (-1, 1, 0, 2), (-1, 2, 1, 0))))


def unit(k, i, j, coefficient=1):
    return matrix(k, *[[coefficient * (r == i and c == j) for c in range(3)]
                       for r in range(3)])


u = matrix(6, (1, 0, 0), (0, 3, 0), (0, 0, 3))
d = matrix(4, (1, 0, 0), (0, 0, 3), (1, -1, 0))
f = unit(4, 1, 0)
singular = [matrix(4, (0, 0, 0), (1, 1, 0), (0, 0, 0))]
for j, count in enumerate([7, 8, 1]):
    singular += [unit(4, 1, j)] * count
singular += [unit(5, i, j) for i in (1, 2) for j in range(3)]
singular += [unit(6, 2, 0, 2)]
assert f in singular
assert norm(determinant(u)) == 3**6
assert norm(determinant(d)) == 3**3
assert all(determinant(m) == ZERO for m in singular)
for i, j in product(range(3), repeat=2):
    grams = (gram_entry(m, i, j) for m in [u] + 2 * ([d] + singular))
    assert tuple(add(*c) for c in zip(*grams)) == (ONE if i == j else ZERO, ZERO)

assert all((x**3 - 2*x**2 - 1) % 3 for x in range(3))

assert (power(ALPHA, 6)[1] % 3, power(ALPHA, 6)[2] % 3) != (0, 0)


def apply(m, v):
    return tuple(add(*(multiply(x, y) for x, y in zip(row, v))) for row in m)


a = ONE, ZERO, ZERO
assert apply(d, (ONE, ONE, ZERO)) == (power(ALPHA, 4), ZERO, ZERO)
basis = [apply(d, a), apply(d, apply(f, a)), apply(f, a)]
assert norm(determinant(basis)) % 3
assert all(not x % 3 for m in (u, d) for t in m[1] for x in t)
for m in singular:
    assert all(x == ZERO for x in m[0])
    assert all(x == ZERO for x in m[1]) or all(x == ZERO for x in m[2])
print("Gram matrix, determinants, residue field and two-subtree basis passed.")
