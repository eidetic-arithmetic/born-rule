"""One shrinking chain, arbitrary probe motion. Exact rational residuals."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from check_diamonds import (BIANCHI, FRAME, add, correction, det_mod, dot, g, mul,
                            rank, secant, sectional, sub)

SPATIAL = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, -1),
           (1, -1, -1), (1, -1, 1), (-1, -1, -1), (-1, 1, -1), (0, 0, -1)]
X = [(5*i,)+v for i, v in enumerate(SPATIAL, 1)]
ZERO = (0,)*4


def raw(x, y):
    z = sub(y, x)
    return sub(mul(Q(1, 3), sectional(x, y)), mul(2*g(z, z), correction(z, z)))


def pair_gram(x, y):
    return mul(Q(1, 2), sub(add(raw(ZERO, x), raw(ZERO, y)), raw(x, y)))


def column(l):
    _, x, y, z = X[l]
    return (-(l+1)+2*x+3*y+4*z, -x, -y, -z)+tuple(int(i == l) for i in range(4, 10))


def matrix():
    cols = [column(i) for i in range(4, 10)]
    for c in cols:
        assert tuple(dot(c, v) for v in zip(*X)) == ZERO
    gram = {(i, j): pair_gram(X[i], X[j])
            for i, j in combinations_with_replacement(range(10), 2)}
    timed = {(i, j): mul(-Q(1, 2), secant(X[i], X[j])) for i, j in gram}
    rows = []
    for k, l in combinations_with_replacement(range(6), 2):
        if (k, l) == (4, 5):
            continue
        c, d = cols[k], cols[l]
        assert not (c[8]*d[9] or c[9]*d[8])

        def restrict(table):
            row = (0,)*21
            for (i, j), entry in table.items():
                w = c[i]*d[j]+(i != j)*c[j]*d[i]
                row = add(row, mul(w, entry))
            return row
        assert restrict(gram) == restrict(timed)
        rows.append(restrict(gram))
    return rows


def augmented():
    """Independently include four unknown changes of coordinates per event."""
    x = [ZERO]+X
    shifted, full = [], []
    for i, j in combinations(range(len(x)), 2):
        z = sub(x[j], x[i])
        assert z[0] > 0 and g(z, z) < 0
        if (i, j) == (9, 10):
            continue
        differential = tuple(2*g(z, e)*((i == k)-(j == k))
                             for k in range(1, len(x)) for e in FRAME)
        shifted.append(differential)
        full.append(differential+raw(x[i], x[j]))
    assert rank(shifted) == 34 and rank(full+[(0,)*40+BIANCHI]) == 55


def bound(e):
    k = 1
    while e >= k:
        e -= k
        k += 1
    p = max(k-4, 0)
    return p*(p-1)//2+max(e-4, 0)


def check():
    rows = matrix()
    result = det_mod([BIANCHI]+rows)
    assert len(rows) == 20 and result == 425
    augmented()
    for e in range(1, 401):
        for a in range(1, e+1):
            if a*(a+1) <= 2*e:
                assert bound(e-a)+max(a-4, 0) <= bound(e)
    assert [bound(e) for e in (45, 53, 54)] == [15, 19, 20]
    print("54 intervals, 34 directions of motion, 20 remaining rows, mod 1009", result)


if __name__ == "__main__":
    check()
