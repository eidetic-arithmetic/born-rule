"""Replay exact three-dimensional trace obstructions, with unit-cost letters."""
from collections import Counter
from itertools import product
from fractions import Fraction as Q


def matrix(*rows):
    return tuple(tuple(Q(x) for x in row) for row in rows)


I = matrix((1, 0, 0), (0, 1, 0), (0, 0, 1))
A = matrix((0, 0, 1), (1, 0, 0), (0, 1, 0))
B = matrix((1, 0, 0), (0, -1, 0), (0, 0, -1))
C = matrix((-1, 0, 0), (0, 1, 0), (0, 0, -1))


def transpose(m):
    return tuple(zip(*m))


def multiply(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(r, c))
                       for c in transpose(y)) for r in x)


def tr(m):
    return sum(m[i][i] for i in range(3))


def first_changed(left, right, signed, target):
    assert len(left) == len(right)
    if signed:
        left += tuple(map(transpose, left))
        right += tuple(map(transpose, right))
    differences = Counter()
    states = [(I, I)]
    for length in range(1, target+1):
        states = [(multiply(x, a), multiply(y, b)) for x, y in states
                  for a, b in zip(left, right)]
        differences[length] = sum(tr(x) != tr(y) for x, y in states)
    assert differences[target] and not any(differences[i] for i in range(1, target))
    return differences[target]


def proper_diagonal():
    for s in product((-1, 1), repeat=3):
        if s[0]*s[1]*s[2] == 1:
            yield matrix(*([x*t for x in row] for row, t in zip(I, s)))


def main():
    for m in (A, B, C):
        assert multiply(m, transpose(m)) == I
    assert all(multiply(multiply(d, A), d) != transpose(A)
               for d in proper_diagonal())
    x, y = (A, B, C), (transpose(A), B, C)
    signed = first_changed(x, y, True, 4)
    forward = first_changed(x, y, False, 5)
    neg = matrix(*([-z for z in row] for row in A))
    assert first_changed((A,), (neg,), True, 3)
    # Quaternion half-angle scalar for two 120-degree rotations.
    p = lambda g: Q(1, 4)*(1-3*g)**2-1
    assert p(Q(0)) == p(Q(2, 3)) != p(-Q(2, 3))
    print(f"First changes at length 4 ({signed} signed words)"
          f" and 5 ({forward} forward words).")


if __name__ == "__main__":
    main()
