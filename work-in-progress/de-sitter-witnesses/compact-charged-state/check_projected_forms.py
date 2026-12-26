#!/usr/bin/env python3
"""Exact checks for The Compact Charged State, §§91–92.

The two groups X,Y have five slots each. We use zero-based labels.
For the faces, slots 7,8,9 are the three omitted transverse axes.
Each computed rank is a lower bound over Q. The integer kernel vectors
and column counts give matching upper bounds.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from check_three_form import rank, demand, triples


def columns(transverse_x):
    def is_x(i):
        return (i >= 5) == transverse_x

    def kind(J):
        return sum(not is_x(i) for i in J)

    def u(i, J):
        if kind(J) == 0:
            return (-4 if i in J else 8) if is_x(i) else -1
        return -2 if is_x(i) else 1

    def residual(i):
        return 2 if is_x(i) else -1

    def gram(i, j, a, tau, extra=0):
        # 36 times the matrix with parameters a, tau and extra r r^t.
        value = -4*a + (-48 if is_x(i) == is_x(j) else 60)*tau
        return 36*a*(i == j) + value + 9*extra*residual(i)*residual(j)

    return is_x, kind, u, gram


def check_table(transverse_x, faces=False):
    is_x, kind, u, gram = columns(transverse_x)
    omitted = {7, 8, 9}
    labels = [J for J in triples(10) if kind(J) % 2 == 0 and
              (not faces or not omitted.issubset(J))]

    def jacobi_rows():
        for I, J in combinations(labels, 2):
            sign = (-1)**(9 - len(set(I) & set(J)))
            row = ([((i, J), 1) for i in I] + [((j, I), -sign) for j in J])
            demand(not sum(coeff*u(i, K) for (i, K), coeff in row), (I, J))
            yield row

    expected = 10*len(labels) - 1
    jac = rank(jacobi_rows(), 17)
    demand(jac == expected, jac)
    missing = faces and transverse_x
    basis = [(1, 0, 0), (0, 1, 0)] + ([(0, 0, 1)] if missing else [])

    def trace_rows(only_mixed=False):
        for I, J in combinations(labels, 2):
            if len(set(I) & set(J)) != 1 or (faces and omitted.issubset(I+J)):
                continue
            if only_mixed and (kind(I) != 2 or kind(J) != 2):
                continue
            coeff = sum(u(i, J) for i in I)
            row = [((min(i, j), max(i, j)), 1) for i in I for j in J]
            for a, tau, extra in basis:
                value = sum(gram(i, j, a, tau, extra) for (i, j), _ in row)
                demand(value + 36*coeff*tau == 0, (I, J, a, tau, extra))
            yield row + [((10, 10), coeff)]

    trace = rank(trace_rows(), 17)
    mixed = rank(trace_rows(True), 17)
    demand(mixed == 44, mixed)
    demand(trace == 56 - len(basis), trace)
    print(f"X transverse={transverse_x}, faces={faces}, {len(labels)} labels, "
          f"Jacobi rank {jac}, trace rank {trace}, mixed rank {mixed} over F17")
    for I in labels:
        c = sum(u(i, I) for i in I)
        demand(c == (-12 if kind(I) == 0 else 0), I)
        # a=15, tau=1, extra=0
        val = sum(gram(i, j, 15, 1) for i in I for j in I)
        demand(val + 36*c == 36*(6 if kind(I) == 0 else 30), I)
        # At the chosen pure triple the 1,2 weighted column sees -6 chi.
        w = sum((1 if is_x(i) else 2)*u(i, I) for i in range(10))
        demand(w == (-6 if kind(I) == 0 else 0), I)
    return labels


def check_duals(labels):
    is_x, kind, u, _ = columns(False)
    weights = [(1, 2, 1, 4), (5, 26, 5, 36)]
    totals = [Counter(), Counter()]
    counts = Counter()
    for I, J in product(labels, repeat=2):
        common = set(I) & set(J)
        if len(common) != 1:
            continue
        if kind(I) == kind(J) == 0:
            g = 0
        elif kind(I) != kind(J):
            g = 1
        else:
            g = 2 if is_x(next(iter(common))) else 3
        counts[g] += 1
        for table, weights0 in zip(totals, weights):
            coeff = F(weights0[g], sum(weights0)*(30, 600, 150, 1200)[g])
            for i, j in product(I, J):
                table[i, j] += coeff
            table['tau'] += coeff*sum(u(i, J) for i in I)
    demand([counts[g] for g in range(4)] == [30, 600, 150, 1200], counts)
    D, E = totals
    demand(D['tau'] == 0 and E['tau'] == F(-4, 3), 'Jacobi contribution')
    for i, j in product(range(10), repeat=2):
        demand(D[i, j] == F(9 + (1 if is_x(i) == is_x(j) else -1), 100), (i, j))
        demand(E[i, j] == F(8 + (i == j), 90), (i, j))
    print("Both interrupted identities verified in rational arithmetic.")


if __name__ == "__main__":
    check_duals(check_table(False))
    check_table(False, True)
    check_table(True, True)
