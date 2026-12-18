"""Finite arithmetic checks only. Run without -O using Python 3.10 or later."""
from collections import Counter
from itertools import permutations
from math import comb, isqrt, prod


def minor_degree(d, t):
    def term(p):
        inv = sum(u > v for i, u in enumerate(p) for v in p[i+1:])
        return (-1)**inv * prod(comb(d, t+p[i]-i) for i in range(t))
    return sum(term(p) for p in permutations(range(t)))


def incidence(d):
    m = 2*d-1
    # Four times the real codimension bound
    def cost(s):
        return 4*m*s-s*s if s <= 2*m else 4*m*m
    for j, bound, params, low in [(1, 2, 5*d+1, d-2), (2, 4, 13*d+1, d),
                                  (3, 7, 23*d+1, 2*d)]:
        for p in range(j):
            pair = 2*(j*d-1-p*d)//(d-2*p-2)
            assert pair <= bound
            assert 4*p*d-4*p*p+d+2*d*pair+1 <= params
        assert cost(low) > 4*(params+2)
    assert cost(3*d) > 4*(3*d*d+3)
    if d <= 180:
        for s in range(d-2, 4*d):
            for l in range(min(m, s//2)+1):
                assert 4*(2*(m-l)*(s-l)+l*l) >= cost(s)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert minor_degree(9, 4) == 1646568
    print("Degree at d=9:", minor_degree(9, 4))
    for d in range(2, 10001):
        old = d-isqrt(2*d-2)
        new = d-isqrt(2*d-3)
        s = new-1
        assert (d-s)**2 >= 2*d-2 > (d-s-1)**2
        assert new-old == (isqrt(2*d-2)**2 == 2*d-2)
        if d >= 9:
            incidence(d)
            assert old*(old+1)//2 >= d
            if new > old:
                assert comb(d, d-old) >= (2*d-1)**2+2*d-2 or d == 9
    print("Square thresholds and incidence budgets passed through 10000")
    for u in range(2, 101):
        for v in range(u, 3*u+1):
            m = u+v-1
            s = max(i for i in range(u) if (u-i)*(v-i) >= m-1)
            previous = max(i for i in range(u) if (u-i)*(v-i) > m)
            assert (s-previous) == ((u-s)*(v-s) in (m-1, m))
            if v == 3*u-6:
                assert s+1 == u-1
    print("Rectangular thresholds passed")
    for R in (1, 2, 5, 8, 31, 200):
        missed = Counter()
        for d in range(9, 50001):
            t = isqrt(2*d-2)
            if t*t+1 >= 2*d-1 or 2*d-1+R > (t+1)**2:
                missed[t] += 1
        assert max(missed.values(), default=0) <= R+1
    print("Exclusions for fixed spaces passed through 50000")


if __name__ == "__main__":
    main()
