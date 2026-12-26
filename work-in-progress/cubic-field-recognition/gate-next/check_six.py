"""Exact finite checks for the two six-output papers. Python standard library."""

from itertools import combinations, product


def transpose(matrix):
    return tuple(zip(*matrix))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def check_example():
    # t = 1 + 2x with x^3=2x^2+3x+1. Hence t^3=7t^2+t+1.
    # Columns use the basis 1,t,t^2. Multiplication by t and 1/t.
    t = ((0, 0, 1), (1, 0, 1), (0, 1, 7))
    inverse = ((-1, 1, 0), (-7, 0, 1), (1, 0, 0))
    assert multiply(t, inverse) == identity(3)
    powers = [identity(3)]
    for _ in range(6):
        powers.append(multiply(powers[-1], inverse))
    c = tuple(tuple(powers[6 - i - j][2][0] for j in range(3)) for i in range(3))
    h = ((50, 57, 358), (57, 65, 408), (358, 408, 2563))
    assert multiply(c, h) == identity(3)
    assert -c[0][0] == 131
    assert 131 - 5 * 9 == 9**2 + 2**2 + 1
    # Each row is (w_i, constant coefficient of b_i, t coefficient, t^2 coefficient).
    frame = (
        (1, 3, 3, 21),
        (1, 6, 6, 39),
        (1, -2, -3, -18),
        (1, 8, 9, 54),
        (1, -13, -15, -96),
        (0, -13, -15, -93),
    )
    gram = multiply(transpose(frame), frame)
    assert gram[0] == (5, 2, 0, 0)
    assert all(gram[i + 1][j + 1] == 9 * h[i][j] + (i == j == 0)
               for i, j in product(range(3), repeat=2))
    assert all(row[2] % 3 == row[3] % 3 == 0 for row in frame)
    a = [(w - 2 * x, -2 * y, -2 * z) for w, x, y, z in frame]
    b = [row[1:] for row in frame]
    assert all(any(row) for row in a + b)
    assert all(sum(sum(row) % 2 for row in col) == 5 for col in (a, b))
    # Verify all ordered embedding pairs in the splitting algebra with r,s distinct.
    # For f(X)=X^3-7X^2-X-1 the reductions are
    # r^3=7r^2+r+1 and s^2=(7-r)s + 1+7r-r^2.
    t2 = multiply(t, t)
    e = (1, 0, 0)
    zero = (0, 0, 0)
    for left, right in product((a, b), repeat=2):
        block = multiply(transpose(left), right)
        p0, p1, p2 = transpose(block)
        low = tuple(x + y + 7 * z - u for x, y, z, u in
                    zip(p0, p2, (dot(r, p2) for r in t), (dot(r, p2) for r in t2)))
        high = tuple(x + 7 * y - z for x, y, z in
                     zip(p1, p2, (dot(r, p2) for r in t)))
        assert low == (e if left == right else zero)
        assert high == zero


def check_reflections():
    nonzero_tails = [tail for tail in product(range(3), repeat=4) if any(tail)]
    directions = [v for v in product((-1, 0, 1), repeat=4) if dot(v, v) == 3]
    for tail in nonzero_tails:
        c = next(v for v in directions if dot(v, tail) % 3)
        rotated = tuple(3 * x - 2 * dot(c, tail) * z for x, z in zip(tail, c))
        assert dot(rotated, rotated) == 9 * dot(tail, tail)
        assert any(x % 3 for x in rotated)
    count = 0
    w = (1, 2, 0, 0, 0, 0)
    for x, y in product(range(3), repeat=2):
        for tail in nonzero_tails:
            u = (x, y, *tail)
            if dot(w, u) % 3 != 2 or dot(u, u) % 3 != 1:
                continue
            count += 1
            signs = next(s for s in product((-1, 1), repeat=4)
                         if (x + y + dot(s, tail)) % 3 == 0)
            c = (1, 1, *signs)
            assert dot(c, w) == 3 and dot(c, c) == 6
            out = tuple(v - z for v, z in zip(w, c))
            assert tuple(abs(v) for v in out) == (0, 1, 1, 1, 1, 1)
    return count


def check_lower():
    for size in range(2, 6):
        columns = [col for col in product(range(2), repeat=size) if sum(col) % 4 == 1]
        for left, right in combinations(columns, 2):
            if dot(left, right) % 2 == 0:
                assert sum(left) == sum(right) == 1
    for sums in product(range(4), repeat=3):
        for weight in range(7):
            if all((weight + 2 * (s + t) - 1) % 4 == 0
                   for s, t in combinations(sums, 2)):
                assert weight % 4 == 1


if __name__ == "__main__":
    check_example()
    check_lower()
    count = check_reflections()
    print(f"Passed the explicit frame, lower-bound checks, 80 tail directions and {count} switch cases.")
