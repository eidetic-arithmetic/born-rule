"""Finite character, index and shell tests for the weighted BFSS charge."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, prod

import sympy as sp


def parts(n, lo=1):
    if not n:
        yield ()
    for i in range(lo, n+1):
        for rest in parts(n-i, i):
            yield (i,)+rest


def mul(v, w):
    return [sum(v[j]*w[i-j] for j in range(i+1)) for i in range(len(v))]


def cycle_calc(pi, degree):
    # Cycle indices per mass, keeping only odd cycles.
    ret = [F(0)]*(degree+1)
    for pack in product(*(list(parts(k)) for k in Counter(pi).values())):
        if any(j % 2 == 0 for c in pack for j in c):
            continue
        p = Counter(j for c in pack for j in c)
        den = prod(prod(j**m*factorial(m) for j, m in Counter(c).items()) for c in pack)
        z = [(-1)**i*comb(10, i) for i in range(degree+1)]
        for j, m in p.items():
            z = mul(z, [comb(9*m-1+i//j, i//j) if i % j == 0 else 0
                        for i in range(degree+1)])
        for i in range(degree+1):
            ret[i] += F(z[i]*256**(sum(p.values())-1), den)
    assert all(v >= 0 and v.denominator == 1 for v in ret)
    return list(map(int, ret))


def directly(pi, degree):
    # Matrices on the quotient by the invariant total direction.
    k = len(pi)
    avg = [0]*(degree+1)
    count = 0
    for perm in permutations(range(k)):
        if any(pi[i] != pi[j] for i, j in enumerate(perm)):
            continue
        count += 1
        G = sp.Matrix(k-1, k-1, lambda i, j:
                      int(perm[j] == i)-int(perm[j] == k-1))
        tr = int((sp.eye(k-1)+G).det())**8
        if not tr:
            continue
        traces = [int(9*(G**j).trace()) for j in range(1, degree+1)]
        H = [1]
        for d in range(1, degree+1):
            v = sum(H[d-j-1]*traces[j] for j in range(d))
            assert v % d == 0
            H.append(v//d)
        for i in range(degree+1):
            avg[i] += tr*(H[i]-(H[i-1] if i else 0))
    return [F(z, count) for z in avg]


def roots(N):
    R = Counter()
    for pi in parts(N):
        if len(pi) == 1:
            continue
        m = cycle_calc(pi, 8)
        if len(pi) <= 4 and N <= 7:
            assert m == directly(pi, 8)
        D = F(9*(len(pi)-1), 2)
        for j, v in enumerate(m):
            R[-D-j] += v
            R[D-1+j] += v
    for d in R:
        assert R[-1-d] == R[d]
    assert R[F(7, 2)] == 128*(N-1)
    assert R[F(-11, 2)] == 1024*(N-1)
    assert R[F(8)] > 0 if N >= 3 else not R[F(8)]

    def index(a):
        return sum(v*((a < d < -.5)-(-.5 < d < a)) for d, v in R.items())
    for t in range(48):
        a = F(2*t+1, 4)-12
        assert index(a) == -index(-1-a)
    for d in R:
        assert index(d-F(1, 4))-index(d+F(1, 4)) == R[d]
    # The sole missing linear datum pairs with the square-integrable state.
    assert index(-6)-index(-5)-1 == 1024*(N-1)-1


if __name__ == "__main__":
    for n in range(2, 12):
        roots(n)
    eps = F(1, 20)
    assert (F(1, 2)-eps)**2/2 > F(1, 16) > (2*eps)**2/2
    assert 2*eps < F(1, 4) < 1
    print("Permutation characters, weighted indices through size 11 and shell bounds passed")
