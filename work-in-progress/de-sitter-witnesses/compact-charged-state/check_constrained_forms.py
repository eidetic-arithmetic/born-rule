#!/usr/bin/env python3
"""Exact symbol ranks for the constrained response in II §96.

Run beside check_three_form.py and check_exterior_forms.py. Indices
0, 1, 2 are external. The smaller system uses the four derivative
directions jointly. The other one imposes all overlapping restrictions.
"""
from itertools import combinations

from check_three_form import demand, rank
from check_exterior_forms import allowed


def local_rows(monomial):
    for k in range(3, 7):
        for a, b in combinations(allowed(7), 2):
            parity = 9 - len(set(a) & set(b)) + len(monomial & (set(a) ^ set(b)))
            swap = (-1) ** parity
            row = [((k, b, i), 1) for i in a] + [((k, a, j), -swap) for j in b]
            if k in b:
                row.append(((7, a), 1))
            if k in a:
                row.append(((7, b), -swap))
            yield row


def overlap_rows(monomial):
    for patch in combinations(range(3, 10), 4):
        slots = (0, 1, 2) + patch
        small = set(slots) & monomial
        for a in allowed(7):
            triple = tuple(slots[i] for i in a)
            if set(triple) in (small, set(slots) - small):
                continue
            yield [((0, triple), 1)] + [((1, patch, i), -1) for i in triple]


def expected(n, monomial):
    other = set(range(n)) - monomial
    return n + int(any(tuple(sorted(v)) in allowed(n) for v in (monomial, other)))


def check(n, count, rows):
    for i in range(4):
        nullities = []
        for j in range(n - 2):
            monomial = set(range(i)) | set(range(3, 3 + j))
            nullity = count - rank(rows(monomial), 17)
            demand(nullity == expected(n, monomial), (n, i, j, nullity))
            nullities.append(nullity)
        print(f"{n} slots, external degree {i}, nullities {nullities}")


if __name__ == "__main__":
    check(7, 31 * (7 * 4 + 1), local_rows)
    check(10, 85 + 35 * 7, overlap_rows)
