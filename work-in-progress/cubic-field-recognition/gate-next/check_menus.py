"""Exact arithmetic for the gate obstructions and all their restrictions."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt


ZERO = (0, 0, 0)
ONE = (1, 0, 0)
U = (1, 1, 1)
W = (13, 10, 8)
D = (30, 24, 19)


def negate(value):
    return tuple(-coefficient for coefficient in value)


def multiply(left, right):
    a, b, c = left
    d, e, f = right
    return (a * d + 2 * (b * f + c * e),
            a * e + b * d + 2 * c * f,
            a * f + b * e + c * d)


def norm(value):
    a, b, c = value
    return a**3 + 2 * b**3 + 4 * c**3 - 6 * a * b * c


def reduction(value, prime, root):
    assert (root**3 - 2) % prime == 0
    return sum(coefficient * root**degree
               for degree, coefficient in enumerate(value)) % prime


def check_isometry(matrix):
    columns = tuple(zip(*matrix))
    for i, left in enumerate(columns):
        for j, right in enumerate(columns):
            constant = [0, 0, 0]
            omega = [0, 0, 0]
            for s, t in zip(left, right):
                for a, b in product(range(3), repeat=2):
                    # Multiply the terms in s(omega^2 theta) and t(omega theta).
                    cubes, degree = divmod(a + b, 3)
                    coefficient = 2**cubes * s[a] * t[b]
                    power = (2 * a + b) % 3
                    if power == 0:
                        constant[degree] += coefficient
                    elif power == 1:
                        omega[degree] += coefficient
                    else:
                        constant[degree] -= coefficient
                        omega[degree] -= coefficient
            assert tuple(constant) == (ONE if i == j else ZERO)
            assert tuple(omega) == ZERO


def support(row):
    return sum(entry != ZERO for entry in row)


def valuation(value, prime):
    assert value > 0
    result = 0
    while value % prime == 0:
        value //= prime
        result += 1
    return result


def check_pure_pair(matrix, a):
    assert all(support(row) <= 1 for row in matrix)
    marks = []
    for column in zip(*matrix):
        marked = []
        for entry in column:
            if entry == ZERO:
                continue
            n = abs(norm(entry))
            v = (valuation(n, 2) + valuation(n, 31) + valuation(n, 5)
                 - 2 * valuation(n, 227))
            assert v >= 0
            if v == 0:
                marked.append(entry)
        marks.append(tuple(marked))
    assert marks == [(a,), (U, U)]


def check_selection(matrix, selected, prime, root, vanish):
    reduced = tuple(tuple(reduction(entry, prime, root) for entry in row)
                    for row in matrix)
    assert len(set(selected)) == len(selected)
    for column, row_index in enumerate(selected):
        assert reduced[row_index][column]
        assert sum(entry != 0 for entry in reduced[row_index]) == 1
    assert not any(reduced[vanish])


def check_a_only():
    e = (2846, 2259, 1793)
    d = (6659, 5285, 4195)
    g = (10399, 8254, 6551)
    a = (e[0] + 1, e[1], e[2])
    b = negate(e)
    matrix = ((a, b), (b, a), (d, negate(d)), (g, negate(g)))
    check_isometry(matrix)
    check_selection(matrix, (0, 1), 31, 7, 2)
    check_selection(matrix, (0, 1), 5, 3, 3)
    assert all(support(row) == 2 for row in matrix)
    assert gcd(norm(d), norm(g)) == 1
    return matrix


def check_b_only():
    first = ((U, ZERO),) * 2 + ((W, ZERO),) * 3
    second = tuple(tuple(reversed(row)) for row in first)
    matrix = first + second + ((D, D), (D, negate(D)))
    check_isometry(matrix)
    assert (norm(U), norm(W), norm(D)) == (1, 5, 4)
    assert reduction(D, 2, 0) == 0 and reduction(U, 2, 0) == 1
    for column in zip(*matrix):
        assert sum(Fraction(1, 2) for entry in column if entry == U) == 1

    for i, j in product(range(len(matrix)), repeat=2):
        if i == j or matrix[i][0] == ZERO or matrix[j][1] == ZERO:
            continue
        if support(matrix[i]) == 2 or support(matrix[j]) == 2:
            for index in (i, j):
                s, t = matrix[index]
                if support(matrix[index]) == 2:
                    assert s == t or s == negate(t)
            continue
        # A prime killing an unselected unit row cannot exist.
        assert any(index not in (i, j) and any(abs(norm(entry)) == 1 for entry in row)
                   for index, row in enumerate(matrix))
    return matrix


def check_direct_sum(a_only, b_only):
    matrix = (tuple(row + (ZERO, ZERO) for row in a_only)
              + tuple((ZERO, ZERO) + row for row in b_only))
    check_isometry(matrix)
    for i, j in combinations(range(4), 2):
        restricted = tuple((row[i], row[j]) for row in matrix)
        restricted = tuple(row for row in restricted if support(row))
        if (i, j) == (0, 1):
            assert restricted == a_only
        elif (i, j) == (2, 3):
            assert restricted == b_only
        else:
            check_pure_pair(restricted, a_only[0][0])


def check_three_inputs(a_only, b_only):
    a, b = a_only[0]
    d, g = (row[0] for row in a_only[2:])
    matrix = (tuple((s, ZERO, multiply(t, a)) for s, t in a_only)
              + tuple((ZERO, s, multiply(t, b)) for s, t in b_only)
              + ((ZERO, ZERO, d), (ZERO, ZERO, g)))
    check_isometry(matrix)
    assert sum(row == (ZERO, U, ZERO) for row in matrix) == 2
    assert not any(row[0] != ZERO and support(row) == 1 for row in matrix)

    xy = tuple((x, y) for x, y, _ in matrix)
    check_pure_pair(xy, a)

    xz = tuple((x, z) for x, _, z in matrix)
    for index in range(2, len(xz)):
        prime, root = (5, 3) if index in (3, len(xz) - 1) else (31, 7)
        check_selection(xz, (0, 1), prime, root, index)

    yz = tuple((y, z) for _, y, z in matrix)
    marked_columns = tuple(tuple(row[column] for row in yz
                                 if support(row) == 1 and norm(row[column]) % 2)
                           for column in range(2))
    assert all(reduction(entry, 2, 0) == 0
               for row in yz if support(row) == 2 for entry in row)
    assert marked_columns[0] == (U, U, W, W, W)
    assert marked_columns[1] == (multiply(a, a), negate(multiply(a, d)), negate(multiply(a, g)), d, g)
    assert (norm(U), norm(W), norm(a), norm(b), norm(d), norm(g)) == (
        1, 5, 25 * 227, -310, 31 * 109, 5 * 811)
    for p, source in ((227, a), (109, d), (811, g)):
        assert all(p % divisor for divisor in range(2, isqrt(p) + 1))
        assert all((norm(entry) % p == 0) == (entry == source) for entry in (U, W, a, d, g))
    assert sum((Fraction(1, 4),) * 2 + (Fraction(1, 6),) * 3) == 1
    assert sum((Fraction(1, 9),) * 3 + (Fraction(1, 3),) * 2) == 1


if __name__ == "__main__":
    a_only = check_a_only()
    b_only = check_b_only()
    check_direct_sum(a_only, b_only)
    check_three_inputs(a_only, b_only)
    print("Verified the marked isometries, both obstructions, and every two-column restriction.")
