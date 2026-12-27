"""Numerical checks of signs, an exact square-root obstruction, and a shortcut."""
from fractions import Fraction as Q
from math import floor, prod
from itertools import product

import numpy as np


def cycle(n):
    return (np.roll(np.eye(n), 1, axis=0)+np.roll(np.eye(n), -1, axis=0))/2


def signs(p, distances):
    vals, vecs = np.linalg.eigh(p)
    assert min(vals) > 0
    count = 0
    for k in range(1, max(distances)+2):
        for r in (1, 2):
            t = k-1+r/3
            v = (vecs[0] * vals**t) @ vecs.T
            for a, d in zip(v, distances):
                assert a*np.sign(prod(t-j for j in range(d))) > 1e-13, (t, d, a)
                count += 1
    return count


def dial(n):
    # R^2 = 5/9 I + 2/9 (T + T^-1), even at size two.
    r = [[Q(2*(j == -i % n) + (j == (1-i) % n), 3) for j in range(n)]
         for i in range(n)]
    for i, j in product(range(n), repeat=2):
        assert r[i][j] == r[j][i]
        assert sum(r[i][k]*r[k][j] for k in range(n)) == Q(
            5*(i == j)+2*(j == (i-1) % n)+2*(j == (i+1) % n), 9)
    return signs((5*np.eye(n)+4*cycle(n))/9, [min(j, n-j) for j in range(n)])


def product_dial(n, m):
    p = (.57*np.eye(n*m)+.19*np.kron(cycle(n), np.eye(m))
         +.24*np.kron(np.eye(n), cycle(m)))
    distances = [min(i, n-i)+min(j, m-j) for i, j in product(range(n), range(m))]
    return signs(p, distances)


def shortcut():
    p = np.eye(4)
    for i, j, c in [(0, 1, .2), (1, 2, .2), (2, 3, .2), (3, 0, .0001)]:
        p[i, j] = p[j, i] = c
        p[i, i] -= c
        p[j, j] -= c
    vals, vecs = np.linalg.eigh(p)
    assert min(vals) > 0
    value = float(np.dot(vecs[0]*vals**(4/3), vecs[3]))
    assert value < 0
    return value


if __name__ == "__main__":
    count = sum(dial(n) for n in range(2, 18))
    count += sum(product_dial(n, m) for n, m in product(range(2, 7), repeat=2))
    print(f"{count} nonintegral power signs, 16 exact reflection squares, "
          f"shortcut entry {shortcut():.8g}")
