#!/usr/bin/env python3
"""Check the projected 11D four-spinor polynomial in The Compact Charged State.

Integer matrix entries throughout. The metric is mostly plus. Time is slot
zero, the measured external pair are slots 9 and 10. Grassmann coefficients
use increasing monomials. Run with Python 3 and NumPy.
"""

from collections import Counter
from itertools import combinations, product
from math import prod

import numpy as np


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def real_matrices():
    """Cl(0,7) from left octonion multiplication, then double twice."""
    x = np.array([[0, 1], [1, 0]], dtype=np.int64)
    z = np.diag([1, -1]).astype(np.int64)
    j = z @ x
    left = np.zeros((8, 8, 8), dtype=np.int64)
    for i in range(1, 8):
        left[i, i, 0] = 1
        left[i, 0, i] = -1
    for i, k, l in ((1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6),
                    (2, 5, 7), (3, 4, 7), (3, 6, 5)):
        for a, b, c in ((i, k, l), (k, l, i), (l, i, k)):
            left[a, c, b] = 1
            left[a, b, c] = -1
    minus = [np.kron(t, z) for t in left[1:]] + [np.kron(np.eye(8, dtype=int), j)]
    w = np.eye(16, dtype=np.int64)
    for t in minus:
        w = w @ t
    positive = [t @ w for t in minus] + [w]
    unit = np.eye(16, dtype=np.int64)
    # Lower time gamma. C is the raised time gamma.
    g = [-np.kron(unit, j)] + [np.kron(t, z) for t in positive] + [np.kron(unit, x)]
    for i, k in product(range(11), repeat=2):
        expected = np.eye(32, dtype=int) * (2 * int(i == k) * (-1 if i == 0 else 1))
        require(np.array_equal(g[i] @ g[k] + g[k] @ g[i], expected), (i, k))
    return g


def squared_bilinear(r):
    """Each disjoint pair of upper triangular entries contributes eight times."""
    require(np.array_equal(r.T, -r), "skew bilinear")
    require(np.array_equal(r.T @ r, np.eye(32, dtype=int)), "unit bilinear")
    pairs = [(int(i), int(j), int(r[i, j])) for i, j in zip(*np.nonzero(np.triu(r)))]
    coeff = Counter()
    for (i, j, x), (k, l, y) in combinations(pairs, 2):
        if len({i, j, k, l}) == 4:
            sign = (-1) ** ((i > k) + (i > l) + (j > k) + (j > l))
            coeff[tuple(sorted((i, j, k, l)))] += 8 * sign * x * y
    return coeff


def gram(g):
    yz = (9, 10)
    polys = []
    for prefix, degree in ((yz, 1), (yz, 2), ((), 4)):
        poly = Counter()
        for tail in combinations(range(9), degree):
            r = -g[0]
            for i in prefix + tail:
                r = r @ g[i]
            sign = prod(-1 if i == 0 else 1 for i in tail)
            for key, value in squared_bilinear(r).items():
                poly[key] += sign * value
        polys.append(poly)
    return [[sum(x * b[key] for key, x in a.items()) for b in polys] for a in polys]


def main():
    g = real_matrices()
    mat = gram(g)
    target = [[207, 180, 126], [180, 288, 504], [126, 504, 1260]]
    require(mat == [[512 * t for t in row] for row in target], mat)
    require(all(2*a - 3*b + d == 0 for a, b, d in mat), "Fierz relation")
    require(mat[0][0] * mat[1][1] > mat[0][1] ** 2, "independence")
    print("Ordered Grassmann Gram matrix", mat)
    print("Rank two with 2A - 3B + D = 0")


if __name__ == "__main__":
    main()
