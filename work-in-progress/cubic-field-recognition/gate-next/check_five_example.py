"""Exact checks for the primitive five-output gate of discriminant -431."""

from itertools import product

from check_split_two import adjugate, determinant, multiply, norm, trace


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_gate():
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    one = basis[0]
    b = ((-3, 1, -2), (-9, 3, -5), (13, -4, 7), (-66, 21, -36), (67, -21, 36))
    a = tuple((1 - 2 * x, -2 * y, -2 * z) for x, y, z in b)
    assert all(any(row) for row in a + b)
    assert tuple(map(sum, zip(*b))) == (2, 0, 0)
    adjugates = tuple(map(adjugate, b))
    assert adjugates == ((-4, -2, 0), (-8, 1, 3), (6, -2, -3), (-81, -9, 18), (88, 12, -18))
    assert tuple(map(sum, zip(*adjugates))) == one

    columns = tuple(zip(*b))
    h = tuple(tuple(dot(u, v) - one[i] * one[j] for j, v in enumerate(columns))
              for i, u in enumerate(columns))
    assert h == ((9103, -2875, 4930), (-2875, 908, -1557), (4930, -1557, 2670))
    assert determinant(h) == -17
    squares = zip(*(multiply(row, row) for row in b))
    s = tuple(sum(column) - coordinate for column, coordinate in zip(squares, one))
    assert s == (32239, -10182, 17460)
    assert tuple(x % 2 for x in s) == one
    s_adjugate = adjugate(s)
    assert s_adjugate == (-18863, 5142, 8748)
    assert norm(s) == 17 * 431
    c_numerator = ((-111, -240, 65), (-240, -110, 379), (65, 379, 101))
    for i, j in product(range(3), repeat=2):
        assert dot(h[i], c_numerator[j]) == 17 * (i == j)
        trace_numerator = trace(multiply(s_adjugate, multiply(basis[i], basis[j])))
        assert trace_numerator == 431 * c_numerator[i][j]

    primes = ((1, 0, 0), (1, 1, 0), (1, 1, 1))
    reduced_b = tuple(tuple(dot(p, row) % 2 for row in b) for p in primes)
    assert reduced_b == ((1, 1, 1, 0, 1), (0, 0, 1, 1, 0), (0, 1, 0, 1, 0))
    for p, column in zip(primes, reduced_b):
        assert tuple(dot(p, row) % 2 for row in a) == (1, 1, 1, 1, 1)
        assert sum(column) % 2 == 0
    for i, j in product(range(3), repeat=2):
        assert dot(reduced_b[i], reduced_b[j]) % 2 == (i != j)


if __name__ == "__main__":
    check_gate()
    print("Verified the five-output gate, trace denominator, and three split-two reductions.")
