#!/usr/bin/env python3
"""Exact row checks for the three-form test in The Compact Charged State, §86.

A full set of pivots modulo a prime proves the same lower bound on the
rank over characteristic zero. The single missing dimension is exhibited
over the integers. No gamma matrix representation or numeric tolerance.
"""
from itertools import combinations, combinations_with_replacement


def demand(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def triples(n):
    return tuple(combinations(range(n), 3))


def rank(rows, prime):
    """Sparse elimination, pivoting on the least nonzero column."""
    pivots = {}
    for entries in rows:
        row = {}
        for column, value in entries:
            row[column] = row.get(column, 0) + value
        row = {k: v % prime for k, v in row.items() if v % prime}
        while row:
            k = min(row)
            scale = row[k]
            if k not in pivots:
                inv = pow(scale, -1, prime)
                pivots[k] = {u: v * inv % prime for u, v in row.items()}
                break
            for u, value in pivots[k].items():
                new = (row.get(u, 0) - scale * value) % prime
                if new:
                    row[u] = new
                else:
                    row.pop(u, None)
    return len(pivots)


def transpose_sign(size):
    return (-1) ** (size * (size - 1) // 2)


def jacobi_rows(n):
    for left, right in combinations(triples(n), 2):
        swap = (-1) ** (9 - len(set(left) & set(right)))
        yield ([((a, right), 1) for a in left] +
               [((b, left), -swap) for b in right])


def kinetic_rows(n, degree, symmetry):
    """Keep exactly the non-scalar Clifford coefficients.

    Transposing the full slot and spinor matrix costs symmetry. Thus
    transposing the slot matrix costs symmetry times the monomial sign.
    """
    slot_sign = symmetry * transpose_sign(degree)
    monomial = set(range(degree))
    for left, right in combinations_with_replacement(triples(n), 2):
        length = len(set(left) ^ set(right) ^ monomial)
        if length == 0 or transpose_sign(length) != symmetry:
            continue
        entries = []
        for a in left:
            for b in right:
                if a < b or (a == b and slot_sign == 1):
                    entries.append(((a, b), 1))
                elif a > b:
                    entries.append(((b, a), slot_sign))
        if degree == 0 and symmetry == 1:
            # Integer representative 9 I - 11^t of the surviving line.
            residual = sum(v * (9 * (a == b) - 1) for (a, b), v in entries)
            demand(residual == 0, (left, right, residual))
        yield entries


def main():
    r = rank(jacobi_rows(7), 5)
    demand(r == 7 * len(triples(7)), r)
    print(f"Seven labels, Jacobi system rank {r} over F5")
    n = 10
    for symmetry in (1, -1):
        ranks = []
        for degree in range(n + 1):
            sign = symmetry * transpose_sign(degree)
            columns = n * (n + sign) // 2
            expected = columns - int(degree == 0 and symmetry == 1)
            r = rank(kinetic_rows(n, degree, symmetry), 17)
            demand(r == expected, (symmetry, degree, r, expected))
            ranks.append(r)
        print(f"Full transpose sign {symmetry:+d}, ranks over F17 by grade {ranks}")
    print("Only 9 I - 11^t remains, verified over the integers.")


if __name__ == "__main__":
    main()
