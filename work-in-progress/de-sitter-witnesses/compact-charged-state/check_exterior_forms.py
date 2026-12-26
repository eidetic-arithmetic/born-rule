#!/usr/bin/env python3
"""Reproduce the restricted three-form rank calculation of II §94.

Use the first three indices for the large spatial directions. Only form
smears with an external leg are available. Ranks are exact lower bounds
over the reals. See check_three_form.py for the elimination convention.
"""
from itertools import combinations, combinations_with_replacement

from check_three_form import demand, rank, transpose_sign, triples


def allowed(n):
    return tuple(left for left in triples(n) if left[0] < 3)


def jacobi(labels):
    for left, right in combinations(labels, 2):
        swap = (-1) ** (9 - len(set(left) & set(right)))
        yield ([((i, right), 1) for i in left] +
               [((j, left), -swap) for j in right])


def nonscalar(labels, monomial, symmetry):
    sign = symmetry * transpose_sign(len(monomial))
    for left, right in combinations_with_replacement(labels, 2):
        length = len(monomial ^ set(left) ^ set(right))
        if length == 0 or transpose_sign(length) != symmetry:
            continue
        row = [((min(i, j), max(i, j)), 1 if i <= j else sign)
               for i in left for j in right if i != j or sign == 1]
        if not monomial and symmetry == 1:
            residual = sum((9 * (i == j) - 1) * c for (i, j), c in row)
            demand(residual == 0, (left, right, residual))
        yield row


def main():
    small = allowed(7)
    r = rank(jacobi(small), 17)
    demand(r == 7 * len(small) == 217, r)
    print(f"Jacobi rank for 3+4 slots and {len(small)} triples is {r}")
    labels = allowed(10)
    demand(len(labels) == 85, len(labels))
    demand(rank(([(i, 1) for i in I] for I in labels), 17) == 10,
           "incomplete incidence span")
    for symmetry in (1, -1):
        for a in range(4):
            ranks = []
            for b in range(8):
                monomial = set(range(a)) | set(range(3, 3 + b))
                sign = symmetry * transpose_sign(a + b)
                expected = 5 * (10 + sign) - int(a + b == 0 and symmetry == 1)
                r = rank(nonscalar(labels, monomial, symmetry), 17)
                demand(r == expected, (symmetry, a, b, r, expected))
                ranks.append(r)
            print(f"Sign {symmetry:+d}, external degree {a}, ranks {ranks}")
    print("The integer line 9 I - 11^t is the full remaining space.")


if __name__ == "__main__":
    main()
