#!/usr/bin/env python3
"""Solve the first-form and curvature equations by homogeneous blocks."""
from itertools import product

import numpy as np

from check_return import inverse


def jet_test(p, degree, m):
    rng = np.random.default_rng(p+degree)
    rows = 5*m
    indices = [x for x in product(range(degree+2), repeat=4) if sum(x) <= degree+1]
    level = [[x for x in indices if sum(x) == d] for d in range(degree+2)]
    z = level[0][0]
    unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    # Value and conjugate are independent in split components.
    gram_price = (np.arange(1, m+1, dtype=int)*np.eye(m, dtype=int))
    price_inv = inverse(gram_price, p)

    def pair(u, v):
        return (price_inv @ u[::-1].transpose(0, 2, 1) @ v) % p

    def plus(i, j):
        return tuple(a+b for a, b in zip(i, j))

    def pairs(idx):
        for a in product(*(range(t+1) for t in idx)):
            yield a, tuple(t-b for t, b in zip(idx, a))

    def partial(poly, i, axis):
        return ((i[axis]+1)*poly.get(plus(i, unit[axis]), zero)) % p

    zero = np.zeros((2, rows, m), dtype=int)

    def target(poly, j):
        # First form Q* dQ at degree j, derivative by dQ* wedge dQ.
        values, forms, curls = {}, {}, {}
        for c in level[j]:
            values[c] = np.zeros((2, m, m), dtype=int)
            forms[c] = np.zeros((4, 2, m, m), dtype=int)
            curls[c] = np.zeros((4, 4, 2, m, m), dtype=int)
            for a, b in pairs(c):
                values[c] += pair(poly.get(a, zero), poly.get(b, zero))
                deriv_a = np.stack([partial(poly, a, i) for i in range(4)])
                deriv_b = np.stack([partial(poly, b, i) for i in range(4)])
                forms[c] += pair(poly.get(a, zero), deriv_b)
                products = (price_inv @ deriv_a[:, None, ::-1].swapaxes(-1, -2)
                            @ deriv_b[None, :])
                curls[c] += products-products.swapaxes(0, 1)
            for item in (values, forms, curls):
                item[c] %= p
        return values, forms, curls

    actual = {a: rng.integers(0, p, size=zero.shape) for a in indices}
    frames = np.concatenate([actual[a] for a in [z]+unit], axis=2)
    grams = np.kron(np.eye(5, dtype=int), price_inv)
    dual = np.stack([inverse(grams@v.T, p) for v in frames[::-1]])
    built = {a: actual[a].copy() for a in [z]+unit}
    for r in range(2, degree+2):
        j = r-1
        da, ba, ca = target(actual, j)
        db, bb, cb = target(built, j)
        for k in level[j]:
            assert np.array_equal(da[k], db[k])
        for a in level[r]:
            v = np.zeros((2, m, m), dtype=int)
            c = np.zeros((4, 2, m, m), dtype=int)
            for i in range(4):
                if a[i] == 0:
                    continue
                b = tuple(s-t for s, t in zip(a, unit[i]))
                v += ba[b][i]-bb[b][i]
                c += ca[b][i]-cb[b][i]
            # Q_c*U = primitive of first-form error, Q_i*U = -C_i/2.
            rhs = np.concatenate([v[None, :]*pow(r, -1, p),
                                  -c*pow(2*(r+1), -1, p)], axis=0) % p
            built[a] = dual @ rhs.transpose(1, 0, 2, 3).reshape(2, rows, m) % p
        dc, bc, cc = target(built, j)
        for k in level[j]:
            assert np.array_equal(ba[k], bc[k])
            assert np.array_equal(ca[k], cc[k])
        assert any(not np.array_equal(built[a], actual[a]) for a in level[r])
    print(f"{rows} rows, {m} inputs, all 4 directions, both halves at p={p}, "
          f"homogeneous corrections through degree {degree+1}.")


if __name__ == "__main__":
    jet_test(241, 5, 2)
    jet_test(103, 4, 3)
    jet_test(907, 1, 90)
