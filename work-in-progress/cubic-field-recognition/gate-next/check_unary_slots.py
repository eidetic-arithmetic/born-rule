"""Exact opposite-slot comparisons in unary-slots.md.

The two formal coordinates are coefficients on U,V. A coefficient is
an integer triple in the basis 1, theta, theta^2, theta^3=theta^2+1.
All row operations below are over Q(theta), keeping integral entries.
"""

from itertools import combinations_with_replacement, product
from math import gcd

from check_vector_extreme import add, neg, rotated_gate, scale

ZERO = (0, 0, 0)
ONE = (1, 0, 0)
D = add(scale(ONE, 3), scale(ONE, 2))


def mul(x, y):
    a, b, c = x
    d, e, f = y
    k, l = b*f + c*e, c*f
    return a*d+k+l, a*e+b*d+l, a*f+b*e+c*d+k+l


def rationalize(x):
    # Cross the two lower rows of multiplication by x. The product of x
    # with the returned vector is its nonzero rational norm.
    a, b, c = x
    i, j, k = b, a, c
    l, m, n = c, b+c, a+b+c
    return j*n-k*m, k*l-i*n, i*m-j*l


def symbols():
    return [ONE + ZERO, ZERO + ONE] + [
        scale(a, i) + scale(b, 0, sign)
        for a, b in ((ONE, D), (ONE, ONE), (D, ONE))
        for i, sign in product(range(-3, 4), (1, -1))
    ]


def comparisons(labels):
    # Global negation has character +1. A shift h has weight theta^(-h).
    lookup = {}
    for i, label in enumerate(labels):
        for h, sign in product(range(-15, 16), (1, -1)):
            v = scale(label, h, sign)
            assert v not in lookup
            lookup[v] = (i, scale(ONE, -h))
    lookup[ZERO + ZERO] = (0, ZERO)
    seen = set()
    for i, j in combinations_with_replacement(range(len(labels)), 2):
        for h, sign in product(range(-8, 9), (1, -1)):
            outputs = rotated_gate(labels[i], scale(labels[j], h, sign))
            if any(v not in lookup for v in outputs):
                continue
            row = {}
            for a, ca in ((i, neg(ONE)), (j, scale(ONE, -h))):
                for v in outputs:
                    b, cb = lookup[v]
                    if a == b:
                        continue
                    pair = (min(a, b), max(a, b))
                    term = mul(ca, cb if a < b else neg(cb))
                    row[pair] = add(row.get(pair, ZERO), term)
            row = {ij: x for ij, x in row.items() if x != ZERO}
            key = tuple(sorted(row.items()))
            if key and key not in seen:
                seen.add(key)
                yield row


def primitive(row):
    g = gcd(*(x for v in row.values() for x in v))
    if g <= 1:
        return row
    return {ij: tuple(x//g for x in v) for ij, v in row.items()}


def reduce_row(row, pivots):
    while row and max(row) in pivots:
        i = max(row)
        pivot = pivots[i]
        new = {}
        for j in row.keys() | pivot.keys():
            u = mul(row.get(j, ZERO), pivot[i])
            v = mul(pivot.get(j, ZERO), row[i])
            entry = add(u, neg(v))
            if entry != ZERO:
                new[j] = entry
        assert i not in new
        row = primitive(new)
    return row


def check():
    assert rotated_gate(scale(ONE, 2), scale(ONE, 3)) == (ZERO, D, scale(ONE, 4, -1))
    assert rotated_gate(D, scale(ONE, 3)) == (scale(ONE, 6), scale(ONE, 1, -1), scale(ONE, 6))
    labels = symbols()
    assert len(labels) == 44
    rows = list(comparisons(labels))
    columns = {ij for row in rows for ij in row}
    pivots = {}
    for row in rows:
        row = reduce_row(row, pivots)
        if row:
            i = max(row)
            adj = rationalize(row[i])
            row = primitive({ij: mul(adj, x) for ij, x in row.items()})
            assert row[i][0] and row[i][1:] == (0, 0)
            pivots[i] = row

    targets = [(0, 1)] + list(product((0, 1), range(16, 30)))
    for ij in targets:
        assert not reduce_row({ij: ONE}, pivots), ij
    counts = len(rows), len(columns), len(pivots), len(targets)
    assert counts == (194, 183, 179, 29)
    return counts


if __name__ == "__main__":
    print("Distinct nonzero rows, used columns, rank, forced pairings:", check())
