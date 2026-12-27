"""Finite tests for exchange.md. Uses SymPy and the gate arithmetic helpers."""
from collections import deque
from itertools import product, combinations
from random import Random
from math import comb, perm
from fractions import Fraction

from sympy import Matrix
from check_vector_extreme import add, neg, scale, rotated_gate


def groups(d):
    """Apply cycle and reflection to signed permutation vectors."""
    basis = tuple(range(1, d+1))
    moves = [lambda x: x[1:]+x[:1], lambda x: (-x[0],)+x[1:]]
    q = deque([basis])
    points = {basis: 0}
    rows = []
    while q:
        p = q.popleft()
        row = []
        for op in moves:
            pp = op(p)
            if pp not in points:
                points[pp] = len(points)
                q.append(pp)
            row.append(points[pp])
        rows.append(row)
    return rows


def check_spectrum(d):
    rows = groups(d)
    n = len(rows)
    assert n == d * 2**d
    H = Matrix.zeros(n)
    for i, row in enumerate(rows):
        for j in row:
            H[i, j] += 1
    # Twice the averaging matrix, so the known eigenvalue is 2.
    poly = H.charpoly()
    assert poly.eval(2) == 0
    coeff = poly.all_coeffs()
    # Evaluate by the row action on each basis vector.
    out = Matrix.zeros(n)
    for c in coeff:
        out = H*out+c*Matrix.eye(n)
    assert out.is_zero_matrix
    while not coeff[-1]:
        coeff.pop()
    return n, len(coeff)-1


def check_gate():
    """Kill three output rows by the actual four increments of the proof."""
    zero = (0, 0, 0)
    tested = 0
    for v in product(range(-3, 4), repeat=3):
        inc = [scale(v, 1), scale(v, -1), v, zero]
        # -a/b=theta, -b/a=theta^-1, -c/(-c)=1.
        for i in range(3):
            assert rotated_gate(v, inc[i])[i] == zero
        x = add(v, (17, 0, 0))
        y = (0, 33, 71)
        sums = [0]*4
        for t in product((0, 1), repeat=4):
            z = x
            w = y
            for bit, u in zip(t, inc):
                if bit:
                    z = add(z, v)
                    w = add(w, u)
            assert z != zero and w != zero
            for j, a in enumerate((*rotated_gate(z, w), w)):
                p, q, r = a
                sums[j] += (-1)**sum(t) * (p*q*r + q**6 - r**5)
        assert sums == [0]*4
        assert rotated_gate(x, x) == (x, x, zero)
        tested += 1
    return tested


def check_slices():
    rng = Random(7012026)
    tested = 0
    for r in range(1, 6):
        for _ in range(8):
            types = [rng.randrange(3) for i in range(r)]
            types = [v for v in types for _ in range(2)] + [rng.randrange(3)]*2
            counts = {}
            for t in product((0, 1), repeat=r):
                A = [2*i+b for i, b in enumerate(t)]+[2*r]
                key = tuple(sum(types[i] == h for i in A) for h in range(3))
                counts[tuple(A)] = (key, (-1)**sum(t))
            assert len({k for k, s in counts.values()}) == 1
            for j in range(r):
                for I in combinations(range(2*r+2), j):
                    value = sum(s for A, (k, s) in counts.items() if set(I).issubset(A))
                    assert value == 0
                    tested += 1
            # An interaction using one member of every pair need not cancel.
            assert sum(s for A, (k, s) in counts.items()
                       if set(range(0, 2*r, 2)).issubset(A)) == 1
    return tested


def check_average():
    # Count injections with no equal bits and compare with inclusion-exclusion.
    tested = 0
    for n in range(1, 30):
        for k in range(n//2+1):
            for a in range(k+1):
                values = []
                for s in range(a+1):
                    exact = Fraction((-1)**(a-s) * perm(n-a-k+s, s) *
                                     perm(k-s, a-s), perm(n-a, a))
                    expanded = sum(Fraction((-1)**j * comb(s, a-j) *
                                            perm(k-s, j), perm(n-a, j))
                                   for j in range(a+1))
                    assert exact == expanded
                    values.append(exact)
                    tested += 1
                assert sum((-1)**(a-j) * comb(a, j) * v
                           for j, v in enumerate(values)) > 0
    return tested


if __name__ == "__main__":
    print("orbit size and stripped degree", [check_spectrum(d) for d in range(1, 5)])
    print("gate differences", check_gate())
    print("exchange cancellations", check_slices())
    print("injection averages", check_average())
