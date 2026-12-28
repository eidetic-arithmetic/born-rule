"""Finite audits of Reading the Spin from Electric Forces. Standard library.

The shell and Clifford checks use small representations of the identities.
The argument for arbitrary radius and spin dimension is in the manuscript.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt

from check_hidden_ground_pair import add, check_hodge, generator, mul, scale


def bracket(x, y):
    return add(mul(x, y), scale(mul(y, x), -1))


def exposed():
    upper = 1024
    sums = {}
    for i in range(isqrt(upper) + 1):
        for j in range(isqrt(upper - i*i) + 1):
            sums[i*i + j*j] = (i, j)
    for t in range(2, upper+1):
        a = next(s for s in sums if t-s in sums)
        m = sums[a] + sums[t-a]
        assert sum(x*x for x in m) == t
        # Slots m+u and m-u. Test every unit or nearest diagonal perturbation.
        for u in product((-1, 0, 1), repeat=4):
            squares = [sum((x+d*y)**2 for x, y in zip(m, u)) for d in (-1, 1)]
            assert sum(squares) == 2*(t+sum(y*y for y in u))
            assert (max(squares) <= t) == (not any(u))
    print("Four-square placements and exposed pairs through N^2 = 1024 pass.")


def harmonic():
    all9 = frozenset(range(9))
    triples = list(map(frozenset, combinations(all9, 3)))
    for s, x in product(triples, repeat=2):
        if s == x:
            continue
        v = next(t for t in triples if not t & s and t & x)
        y = all9 - s - v
        assert y != x and len(y) == 3 and all9 - v - y == s
        assert not y & v and x & v
    all10 = frozenset(range(10))
    axes = list(map(frozenset, combinations(all10, 3)))
    assert min(len(all10 - a - b) for a, b in combinations(axes, 2)) == 4
    for c in range(4):
        assert min(abs((-1)**j * comb(3+c-j, c-j)) for j in range(c+1)) == 1
    print("All 6,972 skew row choices and 7,140 harmonic placements pass.")


def spin():
    c = [generator(j) for j in range(1, 9)]
    def rot(x, y):
        return scale(bracket(x, y), F(1, 4))
    for i, j in combinations(range(8), 2):
        u = rot(c[i], c[j])
        for k in range(8):
            want = add(scale(c[i], int(j == k)), scale(c[j], -int(i == k)))
            assert bracket(u, c[k]) == want
            assert bracket(rot(c[k], c[i]), rot(c[k], c[j])) == (
                {} if k in (i, j) else scale(u, -1))
    # Four paired directions with unequal frequencies, two unpaired.
    v0 = add(*(scale(mul(c[i], c[i+4]), -F(i+1, 2), 1) for i in range(4)))
    for i in range(4):
        assert scale(bracket(v0, c[i]), imag=1) == scale(c[i+4], -i-1)
    forms = c[:4] + [generator(9), generator(10)]
    diag = {next(iter(mul(c[i], c[i+4])))[0] for i in range(4)}
    for a, b in combinations(forms, 2):
        seed = scale(mul(a, b), imag=1)
        for matrix in (seed, bracket(v0, seed)):
            assert all(mask not in diag for mask, phase in matrix)
    print("Skew action, common-slot sign, V0 sign and first-order blindness pass.")


def costs():
    x = 2
    closed = 2*x
    force = x + closed
    edge = 2
    harmonic_slot = 2*(edge+1)
    transverse = harmonic_slot + 1
    split = transverse + 1
    form = 2*split + harmonic_slot
    rotate = lambda d: force + d-1
    eta = rotate(transverse) + 1+x
    mixed = eta + split
    pressure = max(2*closed, force+x, eta+transverse)
    charge = max(rotate(form)+x, mixed, 2*closed)
    assert (rotate(form), mixed, 2*eta, pressure, charge) == (27, 23, 30, 22, 29)
    coef = 1+2
    magnetic = coef+x
    assert max(2*closed, 2*coef+x, coef+magnetic) == 8
    assert 2*max(coef+closed, magnetic+x) == 14
    assert coef+form+magnetic == 30
    assert 84*16*10*2 < 200**2 and 19*84 <= 6*300
    print("Word lengths 27, 23, 30, 22, 29 and separate-cut 8, 14, 30 pass.")


if __name__ == "__main__":
    exposed()
    harmonic()
    check_hodge()
    spin()
    costs()
