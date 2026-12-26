"""Exact integer witnesses for the two line incidences on nine counters."""
from fractions import Fraction


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def power(a, n):
    out = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n % 2:
            out = product(out, a)
        a = product(a, a)
        n //= 2
    return out


def scale_blocks(a, b):
    return [[x*y for x in row for y in subrow] for row in a for subrow in b]


def squared(a):
    return sum(x*x for row in a for x in row)


def orbit(k):
    return [[1, k, k*(k-1)//2], [0, 1, k], [0, 0, 1]]


def generated_rank(letters):
    # A lower bound in characteristic zero from an exact rank modulo 101.
    n = len(letters[0])
    basis = {}
    pending = [power(letters[0], 0)]
    while pending:
        w = pending.pop()
        a = [x % 101 for row in w for x in row]
        for j in sorted(basis):
            if a[j]:
                a = [(x-a[j]*y) % 101 for x, y in zip(a, basis[j])]
        if any(a):
            j = next(i for i, x in enumerate(a) if x)
            c = pow(a[j], -1, 101)
            basis[j] = [(c*x) % 101 for x in a]
            h = [basis[j][i:i+n] for i in range(0, n*n, n)]
            pending.extend(product(g, h) for g in letters)
    return len(basis)


def examples(h):
    # alpha^3 = 2 alpha^2 - alpha + 1, in the basis 1,alpha,alpha^2.
    alpha = [[0, 0, 1], [1, 0, -1], [0, 1, 2]]
    beta = Fraction(3, 5)  # strict upper bound on 1 / alpha
    d = [[0, 0, 0], [-2, 2, -1], [1, -1, 2]]
    # For the second row use 2(x2-x1)-x3, for the third -(x2-x1)+2x3.
    v = [[0, 0, 1], [1, 1, 1], [1, -1, 0]]
    assert product(d, v) == [[0, 0, 0], [1, 3, 0], [1, -3, 0]]
    assert squared(orbit(-1))*beta**16 < 1
    for delta in (0, 1):
        u = [h*h+delta, 2*h+1, 2]
        e = [[x, 0, 0] for x in u]
        m = 1
        while squared(orbit(1))*beta**8+2*(squared(d)+squared(e))*beta**m >= 1:
            m += 1
        letters = [scale_blocks(orbit(1), power(alpha, 8)),
                   scale_blocks(d, power(alpha, m)),
                   scale_blocks(e, power(alpha, m))]
        assert generated_rank(letters[:2]) == 27
        for k in (-h-1, -h, -h+1, 0, 1, h, 2*h):
            assert product(orbit(k), orbit(-k)) == orbit(0)
            assert sum(x*y for x, y in zip(orbit(k)[0], u)) == (k+h)**2+delta
        print(f"h={h}, delta={delta}, m={m}, algebra dimension 27, "
              f"integer hits {[-h] if delta == 0 else []}")


if __name__ == "__main__":
    for h in (1, 1000, 10**6):
        examples(h)
