"""Finite identities for unary-exchanges.md.  Standard library only."""

from itertools import combinations_with_replacement, product

from check_unary_slots import ZERO, symbols
from check_vector_extreme import rotated_gate, scale


# Zero-based indices in the 44-symbol list of unary-slots.md.
OMIT = {
    (6, 16), (6, 19), (6, 22), (7, 17), (7, 18), (7, 23),
    (22, 38), (23, 39), (26, 39), (27, 38), (28, 38), (29, 39),
}


def generic_rows():
    labels = symbols()
    lookup = {}
    for i, v in enumerate(labels):
        for h, sign in product(range(-15, 16), (1, -1)):
            x = scale(v, h, sign)
            assert x not in lookup
            lookup[x] = i, h
    for i, j in combinations_with_replacement(range(len(labels)), 2):
        for h, sign in product(range(-8, 9), (1, -1)):
            outputs = rotated_gate(labels[i], scale(labels[j], h, sign))
            nz = [x for x in outputs if x != ZERO+ZERO]
            if any(x not in lookup for x in nz):
                continue
            # Keep each Laurent monomial separately, before specialization.
            terms = []
            for a, k, first in ((i, 0, True), (j, h, False)):
                for x in nz:
                    b, l = lookup[x]
                    if a == b:
                        continue
                    pair = min(a, b), max(a, b)
                    terms.append((pair, k+l, first, 1 if a < b else -1))
            if all(pair not in OMIT for pair, *_ in terms):
                yield terms


def rank_at_two(rows, ratio):
    # Specialize the exponent weight to 2 and reduce modulo 5.
    pivots = {}
    for terms in rows:
        row = {}
        for pair, exponent, first, sign in terms:
            entry = sign * (ratio if first else 1) * pow(2, exponent, 5)
            row[pair] = (row.get(pair, 0) + entry) % 5
        row = {ij: x for ij, x in row.items() if x}
        while row:
            ij = max(row)
            if ij not in pivots:
                inv = pow(row[ij], -1, 5)
                pivots[ij] = {key: x*inv % 5 for key, x in row.items()}
                break
            coefficient = row[ij]
            for key, x in pivots[ij].items():
                row[key] = (row.get(key, 0) - coefficient*x) % 5
                if not row[key]:
                    del row[key]
    return len(pivots)


def check_matrix():
    rows = list(generic_rows())
    columns = {pair for row in rows for pair, *_ in row}
    assert {(0, 1)} | set(product((0, 1), range(16, 30))) <= columns
    ranks = [rank_at_two(rows, ratio) for ratio in (1, -1)]
    assert (len(rows), len(columns), ranks) == (230, 171, [171, 171])
    return len(rows), len(columns), ranks


def rotate(x, slot, j):
    if slot == 0:
        y = x[-1:] + x[:-1]
    else:
        y = (-x[0],) + x[1:]
    return tuple(-z for z in y) if j == 2 or (slot and j == 4) else y


def check_words():
    # The two fourth-degree equations and the two lengths giving the
    # same exponent and rotation.  Adjacent swaps use commutators instead.
    count = 0
    for d in range(1, 10):
        def evaluate(word):
            x = tuple(range(1, d+1))
            for slot, j in word:
                x = rotate(x, slot, j)
            return x, sum(j for slot, j in word)

        for slot in (0, 1):
            assert evaluate([(slot, 3)]*4) == evaluate(
                [(slot, 2)]*2 + [(slot, 4)]*2)
            length = 2*d
            assert evaluate([(slot, 4)]*length) == evaluate(
                [(slot, 2)]*(2*length))
            count += 2
        for i, j in product((2, 3, 4), repeat=2):
            assert evaluate([(0, i)]*2 + [(1, j)]*2) == evaluate(
                [(0, j)]*2 + [(1, i)]*2)
            count += 1
    return count


if __name__ == "__main__":
    print("Paths with matching endpoints:", check_words())
    print("Retained rows, columns, specialized ranks:", check_matrix())
