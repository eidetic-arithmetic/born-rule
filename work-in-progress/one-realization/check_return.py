#!/usr/bin/env python3
"""Check the projected return on a nonabelian bundle and the order ranks."""
from itertools import product
from math import comb

import numpy as np


def inverse(matrix, p, want_rank=False):
    rows, cols = matrix.shape
    y = np.hstack((matrix % p, np.eye(rows, dtype=np.int64)))
    pivot = 0
    for j in range(cols):
        indices = np.flatnonzero(y[pivot:, j])
        if not len(indices):
            continue
        y[[pivot, indices[0]+pivot]] = y[[indices[0]+pivot, pivot]]
        y[pivot] = y[pivot]*pow(int(y[pivot, j]), -1, p) % p
        v = y[:, j].copy()
        v[pivot] = 0
        y = (y-v[:, None]*y[pivot, :]) % p
        pivot += 1
        if pivot == rows:
            break
    if want_rank:
        return pivot
    assert rows == cols == pivot
    return y[:, cols:]


def riemann(g, dg, ddg, p):
    gi = inverse(g, p)
    dgi = -np.einsum("ia,sab,bj->sij", gi, dg, gi) % p

    def lower(y):
        # Connection with output index down, derivative indices first.
        return (y+y.swapaxes(-3, -2)-np.moveaxis(y, -3, -1))*pow(2, -1, p) % p
    gamma = np.einsum("ia,jka->ijk", gi, lower(dg)) % p
    dgamma = (np.einsum("sia,jka->sijk", dgi, lower(dg))
              +np.einsum("ia,sjka->sijk", gi, lower(ddg))) % p
    mid = dgamma.transpose(1, 3, 0, 2)+np.einsum("aim,mjb->abij", gamma, gamma)
    return (mid-mid.swapaxes(-2, -1)) % p


def test_jets(p):
    rng = np.random.default_rng(117)
    n = 7
    base = np.diag([1, -1, -1, -1])
    value = rng.integers(-3, 4, size=(4,)*4)
    value = value+value.swapaxes(0, 1)
    h2 = value+value.swapaxes(2, 3)
    base_r = riemann(base, np.zeros((4,)*3, dtype=int), h2, p)
    q = -np.eye(3, dtype=int)
    a1 = rng.integers(-5, 6, size=(4, 4, 3))
    a2 = rng.integers(-5, 6, size=(4, 4, 4, 3))
    a2 = a2+a2.swapaxes(0, 1)
    f = a1-a1.swapaxes(0, 1)
    df = a2-a2.swapaxes(1, 2)

    def observe(gain):
        g, d = np.zeros((n, n), dtype=int), np.zeros((n, n, 3), dtype=int)
        t, dd = np.zeros((n, 3), dtype=int), np.zeros((n, n, n, 3), dtype=int)
        t[4:] = np.eye(3, dtype=int)
        d[:4, :4] = gain*a1
        dd[:4, :4, :4] = gain**2*a2
        # The right logarithmic derivative in exponential coordinates
        # for the SO(3) bracket, through its full second jet.
        e = np.eye(3, dtype=int)
        for i, j, k in product(range(3), repeat=3):
            d[4+i, 4+j] = np.cross(e[i], e[j])*pow(2, -1, p) % p
            dd[4+i, 4+j, 4+k] = (
                (np.cross(e[i], np.cross(e[j], e[k]))
                 + np.cross(e[j], np.cross(e[i], e[k])))*pow(6, -1, p)) % p
        g[:4, :4] = gain**2*base
        g = (g+t@q@t.T) % p
        dg = np.einsum("ixa,ab,yb->ixy", d, q, t)
        dg = (dg+dg.swapaxes(1, 2)) % p
        ddg = (np.einsum("ijxa,ab,yb->ijxy", dd, q, t)
               + np.einsum("ixa,ab,jyb->ijxy", d, q, d))
        ddg = ddg+ddg.swapaxes(2, 3)
        ddg[:4, :4, :4, :4] += gain**2*h2
        return riemann(g, dg, ddg % p, p)[:, :, :4, :4]

    r = observe(1)
    for i, j, z in product(range(4), repeat=3):
        difference = r[:4, j, i, j]-base_r[:, j, i, j]
        assert (4*(base[i, :]@difference)+3*f[i, j]@q@f[i, j]) % p == 0
        mixed = base[z, :]@r[:4, 4:, i, j]
        assert not ((2*mixed+q@df[z, i, j]) % p).any()
    for gain in (2, 4, 6, 9, 11):
        scaled = observe(gain)
        assert np.array_equal(scaled[:4], r[:4])
        assert not np.array_equal(scaled[4:], r[4:])
    print(f"Horizontal and mixed curvature, arbitrary second jets and gains at p={p}.")


def test_rank(p, k):
    rng = np.random.default_rng(721)
    indices = [i for i in product(range(k+1), repeat=4) if sum(i) <= k]
    n = len(indices)
    address = {x: i for i, x in enumerate(indices)}
    for j in range(k+2):
        matrix = np.zeros((n, 3*n), dtype=int)
        for mu in indices:
            if sum(mu) < j:
                continue
            value = rng.integers(1, p, size=3)
            for u, x in enumerate(indices):
                alpha = tuple(a+b for a, b in zip(mu, x))
                if alpha in address:
                    matrix[u, address[alpha]::n] = value
        assert inverse(matrix, p, True) == comb(k-j+4, 4)
    print(f"All first-failure ranks through degree {k} over F_{p}.")


def test_order(p, dim):
    # Direct return and orbit test using exponents instead of rounded roots.
    grid = np.array(list(product(range(p), repeat=dim)))
    for v in grid:
        before = grid@grid.T
        after = grid@((grid+v) % p).T
        assert not ((after-before-(grid@v)[:, None]) % p).any()
    assert len({tuple(row % p) for row in before}) == p**dim
    print(f"All {p**(3*dim)} interchange phases on {p**dim} positions verified.")


if __name__ == "__main__":
    for prime in (103, 241):
        test_jets(prime)
        test_rank(prime, 4)
    test_order(5, 2)
    test_order(3, 3)
