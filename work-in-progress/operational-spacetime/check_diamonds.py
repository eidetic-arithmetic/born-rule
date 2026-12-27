"""Exact rank and sign tests for the volume-clock curvature inverse."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from check_delivery import rank, basis
from check_detours import add, dot, mul, sub

FRAME = basis(4)
G = (-1, 1, 1, 1)
BLADES = list(combinations(range(4), 2))
COLUMNS = list(combinations_with_replacement(range(6), 2))


def g(x, y):
    return sum(k*a*b for k, a, b in zip(G, x, y))


def bivector(x, y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i, j in BLADES)


def curvature(x, y, v, w):
    r, s = bivector(x, y), bivector(v, w)
    return tuple(r[i]*s[j]+(i != j)*r[j]*s[i] for i, j in COLUMNS)


def sectional(x, y):
    return curvature(x, y, x, y)

BIANCHI = tuple(int(k == (0, 5))-int(k == (1, 4))+int(k == (2, 3)) for k in COLUMNS)


def ric(x, y):
    return tuple(sum(row) for row in zip(*(mul(k, curvature(e, x, e, y))
                                           for k, e in zip(G, FRAME))))

SCALAR = tuple(sum(row) for row in zip(*(mul(k, ric(e, e)) for k, e in zip(G, FRAME))))
RIC = [ric(x, y) for x, y in combinations_with_replacement(FRAME, 2)]


def correction(x, y):
    return add(mul(Q(1, 120), ric(x, y)), mul(g(x, y)*Q(1, 720), SCALAR))


def secant(x, y):
    z = sub(y, x)
    return add(mul(Q(1, 3), sectional(x, y)),
               mul(2, sub(mul(g(z, y), correction(y, y)),
                          add(mul(g(z, x), correction(x, x)), mul(g(z, z), correction(z, z))))))


def unit(a, b, c, d=10):
    v = (a, b, c)
    r = dot(v, v)
    assert r < d*d
    return (Q(d*d+r, d*d-r),)+mul(Q(2*d, d*d-r), v)


def test_velocity(velocities):
    rows = [BIANCHI]+RIC
    sec = [sectional(x, y) for x, y in combinations(velocities, 2)]
    return rank(rows+sec)-len(rows)


OFFSETS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1),
           (2, -1, 3), (1, -1, 2), (-1, 2, 1), (2, 2, 0)]
RAYS = [unit(*v, 16) for v in OFFSETS]
# Time levels, string of ray indices at each level, retained rows and certificate.
ALL = list(range(1, 21))
DESIGNS = [
    ([1, 2, 4, 8, 16, 32], "0 1 2 3 4 51", ALL, 681),
    ([1, 2, 5, 13], "023 1 24 34", ALL[:19]+[21], 831),
    ([1, 2, 5], "012 345 45", ALL, 695),
    ([1, 2, 5], "024 134 234", ALL[:15]+[17, 19, 20, 21, 22], 791),
    ([1, 2], "0123 34567", ALL, 116),
    ([1, 2], "01234 23456", ALL[:16]+[18, 19, 20, 21], 962),
    ([1, 2], "01234 012345", ALL[:7]+[9, 10, 11, 12, 13, 16, 17, 18, 19, 23, 24, 25, 30], 563),
]


def det_mod(matrix, prime=1009):
    """Eliminate modulo a prime without column reordering."""
    def reduce(v):
        q = Q(v)
        return q.numerator*pow(q.denominator, -1, prime) % prime
    a = [list(map(reduce, row)) for row in matrix]
    assert all(len(row) == len(a) for row in a)
    out = 1
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[pivot], a[i] = a[i], a[pivot]
            out = -out
        out = out*a[i][i] % prime
        for j in range(i+1, len(a)):
            scale = a[j][i]*pow(a[i][i], -1, prime)
            a[j] = [(x-k*scale) % prime for x, k in zip(a[j], a[i])]
    return out


def design(ticks, labels):
    points = [(t, int(sym)) for t, group in zip(ticks, labels.split(), strict=True)
              for sym in group]
    return [(i, a, j, b) for (a, i), (b, j) in combinations(points, 2) if a < b]


def constant_curvature():
    return tuple(G[i]*G[j] if k == h else 0
                 for k, h in COLUMNS for i, j in [BLADES[k]])


def check():
    const = constant_curvature()
    assert dot(BIANCHI, const) == 0 and dot(SCALAR, const) == 12
    assert rank([BIANCHI]+RIC) == 11
    assert test_velocity(RAYS[:4]) == 6 and test_velocity(RAYS[:5]) == 10
    for u in RAYS:
        assert g(u, u) == -1 and dot(correction(u, u), const) == -Q(1, 24)
        assert secant(u, mul(2, u)) == mul(-12, correction(u, u))
    for i, (ticks, labels, chosen, determinant) in enumerate(DESIGNS):
        tests = design(ticks, labels)
        rows = [BIANCHI]
        for index in chosen:
            h, a, k, b = tests[index-1]
            x, y = mul(a, RAYS[h]), mul(b, RAYS[k])
            z = sub(y, x)
            assert z[0] > 0 and g(z, z) < 0
            rows.append(secant(x, y))
        actual = det_mod(rows)
        assert len(rows) == 21 and actual == determinant != 0
        print("ABCDEFG"[i], labels, "mod 1009 determinant", actual)
    # Choosing three orthogonal axis directions and a diagonal as the
    # four motions from rest fails the Weyl rank requirement.
    orthogonal = [(0, 0, 0)]+list(basis(3))+[(1, 1, 1)]
    assert test_velocity([unit(*x, 16) for x in orthogonal]) == 7


if __name__ == "__main__":
    check()
