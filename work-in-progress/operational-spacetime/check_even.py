"""Exact five-state asymmetric square factor, using denominator 10,000."""
from itertools import permutations
from fractions import Fraction


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    return [[sum(u*v for u, v in zip(r, c)) for c in transpose(b)] for r in a]


def symmetric_menu(a):
    # Subtract a permutation at a time, then symmetrize the mixture.
    residual = [r.copy() for r in a]
    n = len(a)
    pairs = []
    while any(residual[0]):
        seq = next(order for order in permutations(range(n))
                   if all(residual[i][j] > 0 for i, j in enumerate(order)))
        delta = min(residual[i][j] for i, j in enumerate(seq))
        pairs.append((delta, seq))
        for i, j in enumerate(seq):
            residual[i][j] -= delta
    recovered = [[0]*n for i in range(n)]
    for w, order in pairs:
        for i, j in enumerate(order):
            recovered[i][j] += w
            recovered[j][i] += w
    assert recovered == [[2*v for v in r] for r in a]
    return len(pairs)


def example():
    d = 10_000
    r, u, v = (5, -5, 1, 2, -3), (1, -1, 0, -2, 2), (0, 0, 5, -4, -1)
    points = range(5)
    s = [[25*(1-5*(i == j))+r[i]*r[j] for j in points] for i in points]
    k = [[u[i]*v[j]-u[j]*v[i] for j in points] for i in points]
    assert multiply(s, k) == multiply(k, s)
    kk = multiply(k, k)
    assert multiply(kk, kk) == [[-384*x for x in row] for row in kk]
    assert Fraction(-kk[0][1], 384) == Fraction(-42, 384)
    z = [[d*(i == j)+s[i][j]+k[i][j] for j in points] for i in points]
    assert all(min(row) >= 0 and sum(row) == d for row in z+transpose(z))
    p = multiply(z, transpose(z))
    assert p == multiply(transpose(z), z)
    assert min(map(min, p)) > 0
    assert all(100*p[i][i] > 98*d*d for i in points)
    assert multiply(p, [[x] for x in r]) == [[x*(d-61)**2] for x in r]
    b = [[4*p[i][j]-3*d*d*(i == j) for j in points] for i in points]
    assert min(map(min, b)) >= 0 and all(sum(row) == d*d for row in b)
    print("Five-state normal factor, negative principal root projection,"
          f" {symmetric_menu(b)} permutation pairs after holding")


if __name__ == "__main__":
    example()
