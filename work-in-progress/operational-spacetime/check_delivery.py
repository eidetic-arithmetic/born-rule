"""Exact finite checks on invariant forms and near-invariant price constructions."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(a, b):
    return tuple(tuple(dot(v, w) for w in zip(*b)) for v in a)


def apply(a, x):
    return tuple(dot(v, x) for v in a)


def basis(d):
    return tuple(tuple(int(j == i) for j in range(d)) for i in range(d))


def turn(d):
    e = basis(d)
    return ((Q(3, 5), Q(-4, 5)) + e[0][2:],
            (Q(4, 5), Q(3, 5)) + e[0][2:]) + e[2:]


def rank(rows):
    """Rational row rank."""
    pivots = {}
    for row in rows:
        v = tuple(Q(x) for x in row)
        for j, p in sorted(pivots.items()):
            if v[j]:
                v = tuple(x-v[j]*t for x, t in zip(v, p))
        if any(v):
            j = next(i for i, x in enumerate(v) if x)
            pivots[j] = tuple(x/v[j] for x in v)
    return len(pivots)


def invariant_forms(matrices, known):
    d = len(known)
    pairs = list(combinations_with_replacement(range(d), 2))
    rows = []
    for r in matrices:
        assert mul(tuple(zip(*r)), mul(known, r)) == known
        for i, j in pairs:
            rows.append([r[k][i]*r[l][j]+(k != l)*r[l][i]*r[k][j]
                         - int((i, j) == (k, l)) for k, l in pairs])
    return len(pairs)-rank(rows)


def forms():
    for d in range(2, 9):
        e = basis(d)
        s = e[1:]+e[:1]
        assert invariant_forms([s], e) > 1
        assert invariant_forms([turn(d)], e) == (1 if d == 2 else 1+(d-2)*(d-1)//2)
        assert invariant_forms([s, turn(d)], e) == 1
        # One extra task erased by the first instruction.
        def pad(r, last):
            return tuple(x+(0,) for x in r) + ((0,)*d+(last,),)
        assert invariant_forms([pad(s, 1), pad(turn(d), 0)], pad(e, 0)) == 1

    # The traceless Hermitian mesh has weight 3 on the third coordinate.
    b = ((Q(1, 7), 0, Q(-12, 7)), (0, 1, 0), (Q(4, 7), 0, Q(1, 7)))
    q = ((1, 0, 0), (0, 1, 0), (0, 0, 3))
    assert invariant_forms([turn(3), b], q) == 1


def orbit_modulus():
    e, a = basis(3), turn(3)
    s = e[1:]+e[:1]
    generators = [s, a, tuple(zip(*s)), tuple(zip(*a))]
    u = e[0]
    for denominator in range(2, 9):
        epsilon = Q(1, denominator)
        distance = {u: 0}
        front = {u}
        for t in range(1, denominator):
            front = {apply(r, v) for r in generators for v in front} - distance.keys()
            distance.update({v: t for v in front})

        def price(x):
            return max([0]+[(1-epsilon*t)*dot(v, x) for v, t in distance.items()])

        assert price(u) == 1
        for y in e + tuple(tuple(-a for a in x) for x in e):
            gamma = min([1]+[epsilon*t+1-dot(v, y) for v, t in distance.items()])
            assert gamma - gamma**2/4 <= 1-price(y) <= gamma
            for r in generators:
                assert abs(price(y)-price(apply(r, y))) <= epsilon


def mesh():
    for x in product(range(-6, 7), repeat=3):
        a, b, c = x
        cost2 = a*a+b*b+3*c*c
        h = isqrt(cost2)
        h += h*h < cost2
        # Off-diagonal b+i sqrt(3)c = b-c+2c omega.
        def deliver(t):
            u, v = b-c, 2*c
            return t >= abs(a) and (t+a)*(t-a) >= u*u+u*v+v*v
        assert deliver(h) and not deliver(h-1)


if __name__ == "__main__":
    forms()
    orbit_modulus()
    mesh()
    print("forms through dimension eight, erased requests, seven error sizes and 2,197 deadlines passed")
