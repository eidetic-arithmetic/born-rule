"""Unit words, the missing interchange and reduction in O. Run with python3 -B."""

from fractions import Fraction
from itertools import product
from random import Random

from check_active_pairings import (
    C, D, IDENT, J, ONE, ZERO, add, mm, mul, neg, scale, shears, weight,
)
from check_disjoint_pair_trials import boxes, norm


def U(t):
    return [[ONE, t], [ZERO, ONE]]


def L(t):
    return [[ONE, ZERO], [t, ONE]]


def diag(u, v):
    return [[u, ZERO], [ZERO, v]]


def prod(*ms):
    a = IDENT
    for m in ms:
        a = mm(a, m)
    return a


def rem(x):
    return (x[0] - x[1] + x[2] + 1) % 3 - 1


def det(a):
    return add(mul(a[0][0], a[1][1]), neg(mul(a[0][1], a[1][0])))


def coefficient(t):
    return t, 0, 0


def unit_shear(x):
    assert rem(x) == 0
    return U(x)


def interchange():
    shears()
    a = D[0]
    assert det(a) == C == det(D[1])
    h = add(neg(ONE), neg(scale(ONE, -1)))
    r, s = diag(neg(ONE), ONE), diag(ONE, neg(ONE))
    ci = scale(ONE, -4)
    b = prod(r, unit_shear(h), a, diag(ci, ci))
    assert b == [[ONE, add(ONE, ci)], [ONE, ONE]]
    for t in product(range(-4, 5), repeat=3):
        if rem(t) == 0:
            assert mm(b, U(t)) == prod(L(ONE), U(neg(mul(C, t))), L(neg(ONE)), b)
    u, v = scale(ONE, 2), scale(ONE, -2)
    assert prod(L(neg(ONE)), unit_shear(add(u, neg(ONE))), L(ONE)) == prod(
        L(add(v, neg(ONE))), diag(u, v), unit_shear(add(ONE, neg(v))))
    assert diag(C, ONE) == prod(diag(u, v), diag(u, u))
    plus = prod(unit_shear(add(ONE, neg(C))), diag(C, ONE), b)
    assert plus == prod(U(ONE), J, U(ONE))
    minus = prod(r, plus, s)
    assert minus == prod(U(neg(ONE)), J, U(neg(ONE)))
    return {-1: minus, 0: J, 1: plus}


def act(g, a, b):
    return tuple(add(mul(i, a), mul(j, b)) for i, j in g)


def respects_partition(g):
    lines = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE), (ONE, neg(ONE))]
    image = [tuple(map(rem, act(g, *v))) for v in lines]
    assert (0, 0) not in image
    bits = [0 in v for v in image]
    return bits[0] == bits[1] != bits[2] == bits[3]


def descents():
    rng = Random(2718)
    table = interchange()
    for g in D + list(table.values()):
        assert respects_partition(g)
    for r in (-1, 1):
        assert not respects_partition(U(coefficient(r)))
    best = boxes()
    counts = [0, 0, 0]
    length = 0
    for _ in range(600):
        a, b = original = tuple(tuple(rng.randrange(-1000, 1001) for _ in range(3))
                                for _ in range(2))
        g, M, r = IDENT, IDENT, 0
        while b != ZERO:
            x = [Fraction(t, norm(b)) for t in mul(a, weight(b))]
            lo = [v//1 for v in x]
            box = tuple((3*(v-i))//1 for v, i in zip(x, lo))
            t = add(lo, best[box][1])
            a, b = b, add(a, neg(mul(t, b)))
            assert 27*abs(norm(b)) <= 17*abs(norm(a))
            M = prod(M, U(t), J)
            z = add(coefficient(r), t)
            s = rem(z)
            g = prod(g, unit_shear(add(z, coefficient(-s))), table[s])
            r = -s
            assert M == mm(g, U(coefficient(r)))
            length += 1
        assert abs(norm(det(g))) == 1
        assert respects_partition(g)
        assert act(g, a, ZERO) == original
        counts[r+1] += 1
    assert all(counts)
    print('600 reductions,', length, 'quotients, final residues -1,0,1:', counts)


if __name__ == '__main__':
    descents()
