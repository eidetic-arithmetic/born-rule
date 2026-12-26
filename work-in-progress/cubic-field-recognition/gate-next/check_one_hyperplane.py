"""Rational upper bounds for the rank-three mixed map on twelve counters."""
from fractions import Fraction as Q


def check():
    # beta=1/alpha, z+conjugate(z)=s=2-1/beta.
    def polynomial(b):
        return 1-2*b+b*b-b**3

    lo, hi = Q(56984, 100000), Q(56985, 100000)
    assert polynomial(lo) > 0 > polynomial(hi)
    assert 2*lo**6*Q(9, 2)**2 > 1
    sl, sh = 2-1/lo, 2-1/hi
    assert 0 < sl < sh
    # Upper bounds for z^l + conjugate(z)^l, l=0,...,3.
    trace = (2, sh, sh**2-2*lo, sh**3-3*lo*sl)
    bound = ((91, 39, 30, 35), (39, 58, 40, 34),
             (30, 40, 48, 40), (35, 34, 40, 44))
    for p in range(1, 5):
        for q in range(1, 5):
            t = trace[abs(p-q)]
            b = hi if t >= 0 else lo
            lower = 1-b**min(p, q)*t+lo**(p+q)
            assert (2000*hi**7)**2 < bound[p-1][q-1]**2*lower

    rows = ((1, 1, 1, 1), (1, 2, 1, 1), (1, 1, 2, 2))
    groups = ((0, 1), (2,), (3,))
    weight = ((40, 15, 14), (15, 11, 10), (14, 10, 11))

    def cost(a, b):
        return sum(bound[p][q]*rows[k][p]*weight[k][l]*rows[l][q]
                   for p in groups[a] for q in groups[b]
                   for k in range(3) for l in range(3))

    gaps = [[1000*weight[a][b]-cost(a, b) for b in range(3)]
            for a in range(3)]
    assert gaps == [[598, 910, 361], [910, 392, 1160], [361, 1160, 1276]]
    assert min(map(min, gaps)) > 0
    print("m <= 6 fails the eigenvalue bound. m >= 7 contracts.")
    print("Entrywise gaps at the rational upper bound:", gaps)


if __name__ == "__main__":
    check()
