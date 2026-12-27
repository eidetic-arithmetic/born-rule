#!/usr/bin/env python3
"""One extra basis on only one of the three insertions. Exact rank in F_13."""
from flint import nmod_mat
from itertools import product
import numpy as np
from check_one_signal import act, generators, PRIME, pivots


def independent_rows(a):
    rows = a.reshape(len(a), -1)
    _, selected, _ = pivots(([int(x) for x in row] for row in rows))
    return a[selected]


def products(a, b):
    return ((a[:, None] @ b[None, :]) % PRIME).reshape(-1, 45, 45)


def setup():
    # Family, then lexicographic pairs, then the dual five.
    def rep(x):
        one = np.array([act(x, list(row)) for row in np.eye(15, dtype=np.int64)]).T
        return np.kron(np.eye(3, dtype=np.int64), one)
    g = np.array([rep(x) for x in generators(5)])
    m = np.array([[pow(45*j+k+11, 7, 10009) % PRIME for k in range(45)]
                  for j in range(45)], dtype=np.int64)
    a = nmod_mat(m.tolist(), PRIME)
    assert a.det()
    mi = np.array(a.inv().tolist(), dtype=np.int64)
    assert np.array_equal(mi @ m % PRIME, np.eye(45))
    b = (mi @ g @ m) % PRIME
    return g, b


def run():
    g, b = setup()
    g2 = independent_rows(products(g, g))
    assert len(g2) == 57
    # One rotated position at the reading or earlier on one of the arms.
    rows = np.concatenate([products(products(g, b), g), products(g2, b)])
    m = nmod_mat(rows.reshape(-1, 45*45).tolist(), PRIME)
    rank = m.rank()
    print(f"{len(rows)} by {45**2}, rank {rank} over F_{PRIME}.")
    assert rank == 45**2


if __name__ == "__main__":
    run()
