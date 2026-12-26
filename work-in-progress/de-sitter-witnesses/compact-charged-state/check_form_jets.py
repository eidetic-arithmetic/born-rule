#!/usr/bin/env python3
"""One-frequency ranks and jet tests in The Compact Charged State, §97.

Work in three external slots plus four or seven internal slots.
k is the fixed internal frequency, kept last in either calculation.
"""
from itertools import combinations

from check_three_form import demand, rank
from check_exterior_forms import allowed


def exceptional(monomial, slots, k):
    slots = set(slots)
    v = slots & monomial
    choices = (v, slots - v, v ^ {k}, (slots - v) ^ {k})
    return {tuple(sorted(a)) for a in choices if len(a) == 3 and min(a) < 3}


def local_rows(monomial):
    k = 6
    for a, b in combinations(allowed(7), 2):
        parity = 9 - len(set(a) & set(b)) + len(monomial & (set(a) ^ set(b)))
        swap = (-1) ** parity
        row = [((b, i), 1) for i in a] + [((a, j), -swap) for j in b]
        if k in b:
            row.append(((a, 7), 1))
        if k in a:
            row.append(((b, 7), -swap))
        yield row


def overlap_rows(monomial):
    for other in combinations(range(3, 9), 3):
        slots = (0, 1, 2) + other + (9,)
        omitted = exceptional(monomial, slots, 9)
        for a in allowed(7):
            triple = tuple(slots[i] for i in a)
            if triple not in omitted:
                yield [((0, triple), 1)] + [((1, other, i), -1) for i in triple]


def check(n, columns, rows):
    for i in range(4):
        result = []
        for j in range(n - 3):
            for inside in (False, True):
                monomial = set(range(i)) | set(range(3, 3 + j))
                if inside:
                    monomial.add(n - 1)
                nullity = columns - rank(rows(monomial), 17)
                expected = n + len(exceptional(monomial, range(n), n - 1))
                demand(nullity == expected, (n, i, j, inside, nullity, expected))
                if not inside:
                    result.append(nullity)
                else:
                    demand(nullity == result[-1], (i, j))
        print(f"{n} slots, external degree {i}, nullities for either bit {result}")


def check_jet_supports():
    active = [a for a in allowed(10) if 9 in a]
    inactive = [a for a in allowed(10) if 9 not in a]
    demand((len(active), len(inactive)) == (21, 64), "triple counts")
    blocks = (set(), {9}, set(range(10)), set(range(9)))
    for family in (active, inactive):
        for a, b in combinations(family, 2):
            demand(set(a) ^ set(b) not in blocks, (a, b))
    for mask in range(1 << 9):
        signs = [(-1) ** sum((mask >> i) & 1 for i in a if i != 9)
                 for a in active]
        demand(min(signs.count(1), signs.count(-1)) != 1, mask)
    for omitted in inactive:
        rows = ([(i, 1) for i in a] for a in inactive if a != omitted)
        demand(rank(rows, 17) == 9, omitted)
    print("Checked all active edge characters and single inactive deletions.")


if __name__ == "__main__":
    check(7, 31 * 8, local_rows)
    check(10, 85 + 20 * 7, overlap_rows)
    check_jet_supports()
