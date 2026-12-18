"""Finite checks for ppt-moving-cones.md, with exact arithmetic and no dependencies."""
from fractions import Fraction as F
from math import isqrt
from itertools import product


def transpose(a):
    return list(map(list, zip(*a)))


def matmul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def outer(v, w):
    return [[x*y for y in w] for x in v]


def plus(a, b):
    return [[x+y for x, y in zip(u, v)] for u, v in zip(a, b)]


def check_controls(p, r, n):
    # Explicit realization of the paired quotient bases in Lemma 10.
    # U=[U0 | ones], V=[V0 | -ones] with the last term split.
    slack = n-r*r
    u = [[F(h == i) for i, j in product(range(r), repeat=2)] + [F(1)]*slack
         for h in range(r)]
    v = [[F(h == j) for i, j in product(range(r), repeat=2)] + [F(-1, slack)]*slack
         for h in range(r)]
    assert matmul(u, transpose(v)) == [[0]*r for _ in range(r)]
    # Gaussian elimination with reciprocal row updates
    def orth(rows):
        a = [row[:] for row in rows]
        piv = []
        for j in range(n):
            hit = next((i for i in range(len(piv), len(a)) if a[i][j]), None)
            if hit is None:
                continue
            k = len(piv)
            a[hit], a[k] = a[k], a[hit]
            a[k] = [x/a[k][j] for x in a[k]]
            for i in range(len(a)):
                if i != k:
                    a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[k])]
            piv.append(j)
        return [[-a[piv.index(j)][l] if j in piv else F(j == l) for j in range(n)]
                for l in range(n) if l not in piv]

    x, y = [], []
    for _ in range(p-r):
        left = orth(v+y)
        right = orth(u+x)
        a, b, c = next((a, b, c) for a in left for b in right
                        if (c := sum(i*j for i, j in zip(a, b))))
        x.append(a)
        y.append([z/c for z in b])
    assert matmul(x+u, transpose(y+v)) == [
        [int(i == j and i < p-r) for j in range(p)] for i in range(p)]
    for i in range(r):
        for j in range(r):
            z = i*r+j
            assert u[i][z] == v[j][z] == 1


def check_cross():
    # In real coordinates choose L spanned by two rational orthonormal vectors.
    n = 4
    basis = [[F(3, 5), F(4, 5), 0, 0], [0, 0, F(5, 13), F(12, 13)]]
    P = matmul(transpose(basis), basis)
    I = [[F(i == j) for j in range(n)] for i in range(n)]
    Q = [[a-b for a, b in zip(x, y)] for x, y in zip(I, P)]
    for scale in (F(2), F(1, 5), F(1, 100)):
        Y = [[0]*n for _ in range(n)]
        coeff = [[F(2*j+3*i-1, 7) for i in range(2)] for j in range(n)]
        for i, row in enumerate(basis):
            for j in range(n):
                vec = [scale*e+coeff[j][i]*a/scale for e, a in zip(I[j], row)]
                Y = plus(Y, outer(vec, vec))
        assert matmul(matmul(Q, Y), P) == matmul(matmul(Q, coeff), basis)
        assert matmul(matmul(Q, Y), Q) == [[2*scale**2*x for x in row] for row in Q]


def composition():
    # Classical measure/prepare maps, exact endpoint margin and equality examples.
    for d in range(2, 8):
        A = [[F(1+(i+3*j) % 7, 17) for j in range(d)] for i in range(d)]
        B = [[F(2+(5*i+j) % 9, 13) for j in range(d)] for i in range(d)]
        target = min(map(min, A))*min(map(min, B))
        mins = []
        for i, j in product(range(d), repeat=2):
            T = [[F(x == i and y == j) for y in range(d)] for x in range(d)]
            mins.append(min(map(min, matmul(matmul(B, T), A))))
        assert min(mins) == target


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in range(4, 10001):
        r0, r1, r2 = [isqrt(2*d-i) for i in (1, 3, 4)]
        assert d-r0 >= 2 and r2 <= r1 <= r0 <= r2+1
        assert (r0+1)**2 > 2*d-1
        for l in range(1, r0+1):
            assert 2*d-l*(2*r0-l) >= 1
        if isqrt(2*d-2)**2 == 2*d-2:
            t = isqrt(2*d-2)
            assert (t+1)**2-(2*d-1) == 2*t
            assert d*d-(2*d-1) == (d-1)**2
    for p, r, n in [(2, 1, 3), (3, 2, 5), (5, 3, 10), (7, 3, 13),
                    (9, 4, 17), (11, 4, 20), (12, 5, 26)]:
        check_controls(p, r, n)
    check_cross()
    composition()
    print("Passed: dimensions 4..10000, seven transverse controls, three cross terms,"
          " six composition minima. Finite checks only.")


if __name__ == "__main__":
    main()
