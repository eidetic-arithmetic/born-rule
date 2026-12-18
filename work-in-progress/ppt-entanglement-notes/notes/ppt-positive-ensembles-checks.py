"""Exact finite checks for ppt-positive-ensembles.md. Run with Python 3.10+.
These do not check the monodromy, genericity, or analytic arguments.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt, prod


def parameters(d):
    t = isqrt(2*d-2)
    a = isqrt(2*d-3)+1
    p = t+1
    b = d-p
    m0 = 2*d-1
    m = max(m0, t*t+2)
    assert p <= b and b*(b+1)//2 >= m0
    assert t*t+2 <= m <= p*p and m-m0 == int(t*t == 2*d-2)
    for h in {a, t}:
        q = d-h
        r = max(m0, h*h+1)
        assert q*2 >= d and q*(q+1)//2 >= m0
        assert h*h+1 <= r <= (h+1)**2
        if r == h*h+1:
            assert comb(d, h) >= r*r+r-1
    return t, a


def psd_rank(matrix):
    # Eliminate positive pivots. Every zero pivot needs a zero column.
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(n))
    rank = 0
    for i in range(n):
        pivot = a[i][i]
        assert pivot >= 0
        if not pivot:
            assert not any(a[j][i] for j in range(i, n))
            continue
        rank += 1
        for j in range(i+1, n):
            c = a[j][i]/pivot
            for k in range(i+1, n):
                a[j][k] -= c*a[i][k]
    return rank


def lagrange_integral(nodes, x):
    # Integral of the cardinal polynomial for x over the unit interval.
    poly = [1]
    for y in nodes:
        if x != y:
            poly = [u-y*v for u, v in zip([0]+poly, poly+[0])]
    return sum(F(c, j+1) for j, c in enumerate(poly))/prod(x-y for y in nodes if y != x)


def seed(d, b):
    r = [n for n in range(2, 100) if all(n % i for i in range(2, isqrt(n)+1))][:b]
    assert len(r) == b
    mass = Counter(x*y for x in r for y in r)
    m0 = 2*d-1
    assert len(mass) == b*(b+1)//2 >= m0
    f = [sum(x**l for x in r) for l in range(m0)]
    # Fourier orthogonality only tests equality of total degrees mod m0.
    assert len({(i+j) % m0 for i in range(d) for j in range(d)}) == m0
    assert psd_rank([[f[i+j] for i in range(d)] for j in range(d)]) == b
    for offset in range(d):
        n = d-offset
        assert psd_rank([[f[i+j+offset]**2 for i in range(n)] for j in range(n)]) == n
    nodes = sorted(mass)[:m0]
    weights = {x: lagrange_integral(nodes, x) for x in nodes}
    eps = 1/(2+2*max(map(abs, weights.values())))
    for x in nodes:
        mass[x] -= eps*weights[x]
    assert min(mass.values()) > 0
    for l in range(m0):
        assert sum(w*x**l for x, w in mass.items()) + eps/(l+1) == f[l]**2
    print(f"d={d}, columns of rank {b}, strict partial transpose and disk moments OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in range(12, 10001):
        parameters(d)
    print("Integer parameters OK from 12 through 10000")
    for d in (12, 13, 14, 19, 25):
        t, a = parameters(d)
        for b in sorted({d-t-1, d-t, d-a}):
            seed(d, b)
    assert divmod(37**2, 1+4*6-2) == (59, 12)

    # Check the column budgets in Theorem 5 and Corollary 6.
    for R in (1, 4, 16, 25, 100):
        missed = Counter()
        for d in range(max(14, R*R), 30001):
            t, _ = parameters(d)
            a = isqrt(2*d-3+R)+1
            m = a*a+1
            assert 2*d-1+R <= m and a <= t+2
            assert comb(d, a) >= m*m+m-1
            m = 2*d-1+R
            if m > (t+1)**2:
                missed[t] += 1
            else:
                assert t*t+1 < m and 2*(m-t*t)-1 <= 4*t+1
        assert max(missed.values(), default=0) <= R
    print("Transfer and density budgets OK")
