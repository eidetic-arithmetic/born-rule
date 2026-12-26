"""Replay the one-identity gate, and certify the final Hermitian span at a split prime."""
from collections import Counter
from itertools import product
from math import comb

from check_three_vector import P, ROOTS, effect, full_rank, matrix_sum, verify_field


def check_twins():
    # A pair of second-slot splits removes the sign change.
    column = Counter(i + j for i, j in product((2, 3, 4), repeat=2))
    assert list(sorted(column.items())) == list(zip(range(4, 9), (1, 2, 3, 2, 1)))
    final = Counter()
    for first in column.elements():
        depth = {5: 2, 7: 4}.get(first, 3)
        for tail in product(tuple(column.elements()), repeat=depth - 1):
            final[first + sum(tail)] += 1
    assert min(final.values()) >= 2


def gate(left, right):
    out = []
    for t, x, y in zip(ROOTS[:2], left, right):
        u = x[-1:] + x[:-1]
        v = (tuple(-a for a in y[0]),) + y[1:]
        out.append((matrix_sum(1 + t, u, -t, v),
                    matrix_sum(-t, u, 1 + t, v),
                    matrix_sum(t*t, u, -t*t, v)))
    return tuple(zip(*out))


def replay(d):
    identity = tuple(tuple(int(i == j) for j in range(d)) for i in range(d))
    root = (identity, identity)
    zero = (((0,) * d,) * d,) * 2
    if d == 1:
        return [root], 0
    if d == 2:
        x, y, z = gate(root, zero)
        active, u, v = gate(x, y)
        return [u, v, *gate(active, z)], 3

    rounds = (d // 2 + 4) // 2
    bank = [[] for _ in range(d)]
    pivot = root
    for j in range(d * rounds):
        pivot, spare, extra = gate(pivot, zero)
        bank[(j + 1) % d].extend([spare, extra])
    bank[0].append(pivot)
    final = []
    mixes = 0
    for i in range(d):
        x = bank[i].pop()
        count = (d - 1) // 2 + int(d % 2 == 0 and i < d // 2)
        for _ in range(count):
            x, u, v = gate(x, bank[i].pop())
            final.extend([u, v])
            mixes += 1
        final.append(x)
    assert mixes == comb(d, 2)
    for i in range(d - 1):
        final.extend(gate(bank[i - 1].pop(), bank[i].pop()))
        mixes += 1
    for remaining in bank:
        final.extend(remaining)
    assert len(final) == 1 + 2 * d * rounds + mixes
    return final, d * rounds + mixes


if __name__ == "__main__":
    verify_field()
    check_twins()
    for n in range(1, 13):
        labels, steps = replay(n)
        rows = [effect(pair) for pair in labels]
        total = [sum(c) % P for c in zip(*rows)]
        assert total == [int(i == j) for i in range(n) for j in range(n)]
        assert full_rank(rows), n
        assert steps >= (3*(n*n - 1) + 3) // 4
    print("Scalar twins and final-list tomography passed in dimensions 1 to 12.")
    print(f"Dimension {n} used {steps} applications for rank {n*n}.")
