"""Finite tests of the two endpoint obstruction and all-size massless coefficients."""
from fractions import Fraction as F
from itertools import product
from math import isclose, sqrt

import numpy as np
import sympy as sp


def angular_test():
    # Real symmetric Cl(9) from octonion multiplication on both chiral blocks.
    mult = np.zeros((8, 8, 8), dtype=int)
    for a in range(8):
        mult[a, 0, a] = mult[0, a, a] = 1
        if a:
            mult[a, a, 0] = -1
    for i, j, k in [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6),
                    (2, 5, 7), (3, 4, 7), (3, 6, 5)]:
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            mult[a, b, c], mult[b, a, c] = 1, -1
    zero = np.zeros((8, 8), dtype=int)
    G = [np.block([[zero, g], [g.T, zero]]) for g in mult]
    G.append(np.diag([1]*8+[-1]*8))
    for i, j in product(range(9), repeat=2):
        assert np.array_equal(G[i]@G[j]+G[j]@G[i], 2*(i == j)*np.eye(16))
    # On a complex null vector, a nonzero 6-by-6 skew minor witnesses
    # a nonvanishing divided third exterior power.
    A, B = G[0]@G[8], G[1]@G[8]
    Z = A+1j*B
    assert np.array_equal(Z, -Z.T)
    assert np.linalg.matrix_rank(Z) == 8
    ids = [0, 2, 4, 8, 10, 12]
    assert abs(np.linalg.det(Z[np.ix_(ids, ids)])) == 1
    # For a real unit vector the complementary minors have equal magnitude.
    for j, k in [(1, 0), (3, 4), (-5, 12), (20, 21)]:
        M = (j*A+k*B)/sqrt(j*j+k*k)
        J = [a for a in range(16) if a not in ids]
        assert isclose(np.linalg.det(M[np.ix_(ids, ids)]),
                       np.linalg.det(M[np.ix_(J, J)]), rel_tol=1.e-12)
    w, z = sp.symbols('w z', positive=True)
    x = (1-z*z)/(1+z*z)
    for j in [1, 2]:
        lift = z**(2*j+1)/(1+z*z)**4/(1-x)**j
        assert sp.limit(lift/z, z, 0) == sp.Rational(1, 2**j)
    pole = -(1+w*w)/(2*w)
    assert sp.cancel(((1-w)/2)**8/((1+pole)/2)**4-w**4) == 0
    assert sp.cancel((-2*w-(1+w*w)*pole)/(1-w*w)-(1-w*w)/(2*w)) == 0


def verify(N):
    # Work in Q after dropping i*pi*Omega/(2*pi)^9 and taking fourth
    # powers of positive quantities. Compare both formulas to the tree.
    count = 0
    def b4(a, b):
        return 3780**2*(a+b)*(a*b)**3
    for m, n in product(range(1, N), repeat=2):
        M, B = N-m, N-n
        p2 = m*M*n*B
        alpha2 = F(4*p2, N*N)
        t = F(m*B+M*n, N)
        u = F(m*n+M*B, N)
        assert t+u == N
        assert (t*t == alpha2) == (m == n)
        assert (u*u == alpha2) == (m == B)
        # Quadratic trace coefficient from the total state.
        z = 4*F(1, 18**2)*F(9, 8*256)
        C4 = (z*16*alpha2)**4*b4(m, M)*b4(n, B)
        tree4 = F(16*105, 32*4)**4*F(p2**7, N**6)
        assert C4 == tree4
        l = N-m-n
        if l > 0:
            w2, v2 = F(m*n, M*B), F(N*l, M*B)
            assert w2+v2 == 1
            assert u == l*(1+w2)/v2 and alpha2 == 4*l*l*w2/v2**2
            X = F(2, 162)*w2**2*F(9*l, 32*w2)*N
            assert X**4*b4(m, l)*b4(n, l)/v2**10 == C4
            count += 1
        if (N, m, n) == (4, 1, 2):
            assert t == u == 2 and alpha2 == 3
    # Full-sphere unordered amplitudes and ordered half measure.
    physical = sum(sqrt(b4(m, N-m))/(1+(2*m == N))
                   for m in range(1, 1+N//2))
    law = 210*sqrt(N)*sum((m*(N-m))**1.5 for m in range(1, N))
    assert isclose(physical/9, law, rel_tol=1.e-14)
    return count


if __name__ == "__main__":
    angular_test()
    print("Clifford angular test and two residues through size 30 passed",
          sum(verify(N) for N in range(2, 31)), "positive transfers")
