"""Exact finite checks for the one-entry hyperplane construction.

The checks are on algebra and finite incidence ingredients. The proofs
of separation for all words and contacts are in the two notes.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product

from sympy import Matrix, Poly, QQ, eye, symbols, zeros


# s^2 = -1 - sqrt(2). Use rational polynomials in s reduced modulo
# s^4 + 2 s^2 - 1. Coordinates below are in the Hamilton basis.
x = symbols("s")
modulus = Poly(x**4 + 2*x*x - 1, x, domain=QQ)


def reduce_field(a):
    return Poly(a, x, domain=QQ).rem(modulus).as_expr()


def matrix(a):
    return a.applyfunc(reduce_field)


def left(a, b, c, d):
    return Matrix([[a, -b, -c, -d], [b, a, -d, c],
                   [c, d, a, -b], [d, -c, b, a]])


def right(a, b, c, d):
    return Matrix([[a, -b, -c, -d], [b, a, d, -c],
                   [c, -d, a, b], [d, c, -b, a]])


def field_and_group():
    assert modulus.is_irreducible
    r, alpha = -1-x*x, -x*x
    assert reduce_field(r**2) == 2
    assert reduce_field(alpha**2-2*alpha) == 1
    gamma = -1 + r*x
    assert reduce_field(gamma*gamma.subs(x, -x) - alpha**2) == 0
    # Coefficients of gamma'^2 in the biquadratic basis over Q(sqrt(2)).
    for c, d in product([1-2*alpha, -2*r],
                        [alpha**2+2*alpha, 2*r*alpha]):
        assert reduce_field(c*d) != 0

    ident = eye(4)
    rot = right(r/2, r/2, 0, 0)
    inv = right(0, 0, 1, 0)
    assert matrix(rot**4) == inv**2 == -ident
    assert matrix(inv*rot*inv.T - rot.T) == zeros(4)
    lifts = [matrix(rot**i * inv**j) for i, j in product(range(8), range(2))]
    assert len({tuple(h) for h in lifts}) == 16
    assert all(matrix(h.T*h) == ident for h in lifts)
    for u in [left(alpha, r*x, 0, 0), left(alpha, 0, r*x, 0)]:
        assert matrix(u.T*u) == ident
        assert all(matrix(h*u - u*h) == zeros(4) for h in lifts)
    row = Matrix([[1, 2, 3, 4]])
    even_rows = Matrix.vstack(*(matrix(row*lifts[i]) for i in (0, 1, 4, 5)))
    assert reduce_field(even_rows.det()) != 0
    print("quartic order, 16 finite lifts, commutation and four even rows")


def blocks():
    group = list(product(range(4), range(2)))

    def multiply(g, h):
        a, b = g
        c, d = h
        return (a + (-1)**b*c) % 4, (b+d) % 2

    def chi(g):
        return (-1)**g[0]

    def translate(h):
        return Matrix([[int(multiply(a, h) == b) for b in group] for a in group])

    reg = [translate(h) for h in group]
    one = eye(8)
    p = sum(reg, zeros(8))/8
    e = sum((chi(g)*v for g, v in zip(group, reg)), zeros(8))/8
    d = one-p-e
    for a, b in product((p, e, d), repeat=2):
        assert a*b == (a if a == b else zeros(8))
    assert [a.rank() for a in (p, e, d)] == [1, 1, 6]
    count = 0
    for h, k in product(group, repeat=2):
        v = 4*int(h == (0, 0)) - int(chi(h) == 1)
        assert 1+chi(h)*chi(k) in (0, 2)
        assert 2*v*chi(k)+8 in (2, 6, 8, 10, 14)
        count += 1
    # The fixed terms may involve arbitrary permutations, with no
    # commutation assumption on them.
    g = one[[1, 3, 5, 7, 0, 2, 4, 6], :]
    a = one[[2, 6, 3, 0, 7, 5, 1, 4], :]
    op = e*g*e+p*g*p+d*a*e+8*p*a*p
    assert op == p*op*p + e*op*e + d*op*e
    assert all(v >= 0 and (64*v).is_integer for v in op)
    print("three projections and", count, "ordered coefficient pairs")


def interpolation():
    values = [2**i for i in range(1, 65)]
    diffs = [i-j for i, j in permutations(values, 2)]
    assert 0 not in diffs and len(set(diffs)) == len(diffs)
    patterns = 0
    avg = Matrix.ones(4, 4)/4
    for size in range(4):
        for subset in combinations(range(4), size):
            sub = (eye(4)-avg).extract(subset, subset)
            w = sub.inv()*Matrix.ones(size, 1)
            assert all(v == F(4, 4-size) for v in w)
            assert all(1 <= v <= 4 for v in w)
            patterns += 1

    # Example admissible parameter choices for a uniform norm bound B.
    for bnd in (1, 3, 17):
        for length in (1, 6, 53):
            j = 10000*bnd**2
            b = 64*100*bnd**2
            d = 1 + b*length
            c = 64*j*bnd*d
            assert (F(24*bnd**2, j) + F(4*bnd**2, d-1)
                    + F(2*bnd*d, c)) <= F(1, 100)
            assert c % (64*j) == b % 64 == 0
    print(len(diffs), "ordered differences,", patterns, "contact patterns")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    field_and_group()
    blocks()
    interpolation()
