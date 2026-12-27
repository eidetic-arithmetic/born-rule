#!/usr/bin/env python3
"""Exact checks for the integral register in One Arithmetic Experiment.

The symbolic identities use integer pairs for a + b omega.  The independent
rank test works after reduction to one split residue field.  No floats.
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod as integer_product

O = (0, 0)
I = (1, 0)
W = (0, 1)
W2 = (-1, -1)
roots = (I, W, W2)


def plus(z, w):
    return (z[0] + w[0], z[1] + w[1])


def scale(n, z):
    return (n * z[0], n * z[1])


def mul(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c - b * d)


def conj(z):
    return (z[0] - z[1], -z[1])


def total(items):
    z = O
    for w in items:
        z = plus(z, w)
    return z


def prod(items):
    z = I
    for w in items:
        z = mul(z, w)
    return z


# Coefficients of X^i Y^j, in lexicographic order.
indices = tuple(product(range(3), repeat=2))


def vector(terms):
    return tuple(terms.get(ij, O) for ij in indices)


def add(*args):
    return tuple(total(t) for t in zip(*args, strict=True))


def times(n, u):
    return tuple(scale(n, z) for z in u)


def compose(u, v):
    out = [O] * 9
    for (i, j), z in zip(indices, u, strict=True):
        if z == O:
            continue
        for (k, l), w in zip(indices, v, strict=True):
            if w == O:
                continue
            a, r = divmod(i + k, 3)
            b, t = divmod(j + l, 3)
            val = scale(2**a * 7**b, prod([z, w, roots[j * k % 3]]))
            out[3 * r + t] = plus(out[3 * r + t], val)
    return tuple(out)


def sharp(u):
    return tuple(mul(conj(z), roots[i * j % 3])
                 for (i, j), z in zip(indices, u, strict=True))


basis = tuple(vector({ij: I}) for ij in indices)
one, Y, X = basis[0], basis[1], basis[3]
s = vector({(1, 0): I, (2, 0): I, (1, 1): scale(2, W2),
            (0, 2): I, (1, 2): W, (2, 2): W2})
s_inv = add(times(90, one), times(-1, compose(s, s)))


def adj(u):
    return compose(compose(s_inv, sharp(u)), s)


def gram(u, v):
    return scale(3, compose(adj(u), v)[0])


def positive(mat):
    # Rational leading-pivot test without taking square roots.
    a = [list(map(Fraction, row)) for row in mat]
    assert a == [list(col) for col in zip(*a, strict=True)]
    pivots = []
    while a:
        pivot = a[0][0]
        assert pivot > 0
        pivots.append(pivot)
        a = [[a[i][j] - a[i][0] * a[0][j] / pivot
              for j in range(1, len(a))] for i in range(1, len(a))]
    return pivots


def check_order():
    assert compose(compose(X, X), X) == times(2, one)
    assert compose(compose(Y, Y), Y) == times(7, one)
    assert compose(Y, X) == tuple(mul(W, z) for z in compose(X, Y))
    assert sharp(s) == s
    assert compose(s, s_inv) == compose(s_inv, s) == one
    for u in basis:
        assert adj(adj(u)) == u
        for v in basis:
            assert adj(compose(u, v)) == compose(adj(v), adj(u))
            assert gram(u, v) == conj(gram(v, u))
            assert gram(compose(X, u), v) == gram(u, compose(adj(X), v))
    real_basis = list(basis) + [tuple(mul(W, z) for z in u) for u in basis]
    # Twice the real part of a+b omega is 2a-b.
    real = [[2*a-b for v in real_basis for a, b in [gram(u, v)]]
            for u in real_basis]
    pivots = positive(real)
    print("Integral involution and trace price verified. Positive rational pivots:",
          len(pivots))


def columns_times(a, b, p):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b))) % p
             for j in range(len(b[0]))] for i in range(len(a))]


def matrix_word_span(generators, p):
    n = len(generators[0])
    queue = [[[int(i == j) for j in range(n)] for i in range(n)]]
    pivots = {}
    while queue:
        u = queue.pop()
        v = sum(u, [])
        for j, a in enumerate(v):
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [x * pow(a, -1, p) % p for x in v]
                queue.extend(columns_times(u, g, p) for g in generators)
                break
            v[:] = [(x - a*y) % p for x, y in zip(v, pivots[j], strict=True)]
    return len(pivots)


def check_generation():
    p = 31
    w = 5
    assert (1 + w + w*w) % p == 0

    def reduce(z):
        return (z[0] + w*z[1]) % p

    def block(u, c):
        cols = [[reduce(z) for z in compose(u, v)] for v in basis]
        return ([list(row) + [0]*3 for row in zip(*cols, strict=True)]
                + [[0]*9 + list(row) for row in c])

    c = [[0, 0, 2], [1, 0, 0], [0, 1, 0]]
    t = block(X, c)
    td = block(adj(X), zip(*c, strict=True))
    # The second split copy changes only multiplicities.
    assert matrix_word_span([t, td], p) == 18
    assert {a**3 % 7 for a in range(7)} == {0, 1, 6}
    print("Dimension of simultaneous word algebra at 31: 18. No cube 2 at 7.")


def check_gate():
    # Polynomials in a, a^3=2, with coefficients in the Eisenstein integers.
    def product_at_pair(f, g, i, j):
        h = [O] * 3
        for r, b in enumerate(f):
            for t, c in enumerate(g):
                q, k = divmod(r+t, 3)
                h[k] = plus(h[k], scale(b*c*2**q, roots[(i*r+j*t) % 3]))
        return tuple(h)

    factors = [(1, 1, 1), (30, 24, 19), (13, 10, 8)]
    for i in range(3):
        for j in range(i):
            assert add(*(product_at_pair(f, f, i, j)
                         for f in factors*2 + [factors[-1]])) == (I, O, O)
    assert product_at_pair(factors[0], (-1, 1, 0), 0, 0) == (I, O, O)
    print("All three cross-embedding gate identities and the generator verified.")


def check_exchange():
    # v_i v_i^* in coordinates (a,d,b_0,b_1), b=b_0+b_1 omega.
    def ray(x, y):
        return (mul(x, conj(x))[0], mul(y, conj(y))[0], *mul(x, conj(y)))

    def det(v):
        a, d, x, y = v
        return a*d - x*x + x*y - y*y

    def check(frame, depth):
        for v in frame:
            assert det(v) == 0 and v[0] + v[1] > 0
        for i in range(4):
            for j in range(i):
                assert det(tuple(x+y for x, y in zip(frame[i], frame[j]))) == 1
        if depth:
            for i in range(4):
                changed = [*frame]
                changed[i] = tuple(sum(col)-2*col[i] for col in zip(*frame))
                check(changed, depth - 1)

    check([ray(I, O), ray(O, I), ray(I, I), ray((1, 1), I)], 4)
    print("All 341 ordered exchange frames through depth four have unit pair determinants.")


def check_weights():
    weights = {}
    for k in (2, 4):
        for c in range(4):
            l = k - c
            if 0 <= l <= 2:
                weights[k, c] = (comb(3, c)*comb(2, l), -2*c+3*l)
    assert sorted(weights.values()) == [(1, 6), (2, -3), (3, -4), (3, 2), (6, 1)]
    assert all(sum(d*q**k for d, q in weights.values()) == 0 for k in (1, 3))
    assert 3*sum(d*q**5 for d, q in weights.values()) == 12960
    print("One family's five dimensions and primitive charges:", sorted(weights.values()))


def check_sense():
    # Exact subset sums for all two-block tests of sizes 4 through 12.
    for n in range(4, 13):
        for i in range(1, n):
            x = [i-n]*i + [i]*(n-i)
            assert sum(x) == 0
            w = [sum(c) for k in range(2, n+1, 2) for c in combinations(x, k)]
            for s in range(1, n if n % 2 else n+4, 2):
                assert sum(v**s for v in w) == 0
            if n % 2:
                assert 2*sum(v**n for v in w) == -factorial(n)*integer_product(x)
    print("Directional moments verified on all two-block sizes 4 through 12.")


if __name__ == "__main__":
    check_gate()
    check_order()
    check_generation()
    check_weights()
    check_sense()
    check_exchange()
