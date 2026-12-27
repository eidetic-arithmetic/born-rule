"""Rational tests of the interval/detour comparison under changes of clock."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import log

from check_detours import add, cross, dot, inv, mv, polytope, sub


def chart(p, u):
    t, a, b = u
    widths = [t-dot(x, (a, b)) for x in p]
    assert min(widths) > 0
    q = [tuple(Q(k, r) for k in x) for x, r in zip(p, widths)]
    pairs = defaultdict(int)
    for x, y in polytope(q):
        order = sorted(range(len(p)), key=lambda i: dot(q[i], add(x, y)))
        pairs[order[-1], order[0]] += cross(x, y)
    volume = sum(pairs.values())
    prob = tuple(sum(w for (i, j), w in pairs.items() if i == k)/volume
                 for k in range(len(p)))
    assert sum(prob) == 1 and all(pairs[i, j] == pairs[j, i] for i, j in list(pairs))
    mu = tuple(sum(w*r[k] for r, w in zip(q, prob)) for k in (0, 1))
    r = [sub(x, mu) for x in q]

    def moment(i, j, flip):
        return sum(w*r[h][i]*r[k if flip else h][j] for (h, k), w in pairs.items())/volume
    v = tuple(tuple(moment(i, j, False) for i in (0, 1)) for j in (0, 1))
    h = tuple(tuple(-2*moment(i, j, True) for i in (0, 1)) for j in (0, 1))
    for x in r:
        assert dot(x, mv(inv(v), x)) <= 9
    for factor, sign in [(1, 1), (2, -1)]:
        gap = tuple(tuple(sign*(a-factor*b) for a, b in zip(row, ray))
                    for row, ray in zip(h, v))
        assert gap[0][0] >= 0 and gap[1][1] >= 0 and cross(*gap) >= 0
    return t*volume, prob, v, h


def test():
    simplex = [(1, 0), (0, 1), (-1, -1)]
    diamond = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    systems = [simplex, diamond, simplex+[(2, 1), (-2, 3)],
               [(0, 0), (2, 1), (-1, -3), (1, -2), (2, 0)]]
    for p in systems:
        rest, masses, v, h = chart(p, (1, 0, 0))
        if p == diamond:
            assert all(2*v[i][j] == h[i][j] for i, j in product(range(2), repeat=2))
        for x, y in product(range(-1, 2), repeat=2):
            t = 7
            ratio, m, v, h = chart(p, (t, x, y))
            slopes = [t-dot(u, (x, y)) for u in p]
            upper = sum(w*log(a) for a, w in zip(slopes, masses))
            assert log(ratio/rest)/3 <= upper+1e-13
            assert upper <= log(sum(a*w for a, w in zip(slopes, masses)))+1e-13
            if p == simplex:
                assert m == masses == (Q(1, 3),)*3 and h == v
                assert ratio/rest == slopes[0]*slopes[1]*slopes[2]
    # Expose one ray of a square base. The true volume dies at first order
    # while the geometric mean cubed dies at order t^(3/4).
    rest = chart(diamond, (1, 0, 0))[0]
    for j in range(1, 12):
        t = Q(1, 2**j)
        volume, m, v, h = chart(diamond, (1+t, 1, 0))
        assert t <= volume/rest <= 10*t
        assert m != (Q(1, 4),)*4 and h != v


if __name__ == "__main__":
    test()
    print("two variance inequalities, geometric means, simplex identities and exposed faces passed")
