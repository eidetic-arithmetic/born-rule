#!/usr/bin/env python3
"""Integer/rational certificate at the centre of the drifting-offset model.

Only uses Python's standard library. The accompanying proof handles the
remaining winding shells and passage to the full rescaled model.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def check():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    # Coordinates in this order are Y, U, V, F, W, Z.
    v = [(2, -2, -4, -4, -2, -4), (-2, -2, 0, 0, -2, -2),
         (0, -2, -2, -6, 0, -4), (2, -4, -2, -4, 0, -3)]
    sigma = (0, 2, 2, 3, 1, 2)
    coeff = [Q(k, 1000) for k in (129, 379, 243, 250)]
    delta, h = Q(1, 1000), Q(2977, 3994)
    # Four unsigned odd winding indices. Sign factors cancel in ratios.
    B = 10**22
    sq = [k*k for k in (78803006859, 58904608826, 86476633568, 10**11)]
    a = [[k*j*j for j in range(1, 48, 2)] for k in sq]
    S = [[0]*4 for _ in range(4)]
    scale = (1 << 240)*B**15
    for m in product(*a):
        t = sum(m)
        weight = isqrt(scale//(t**15))
        for i in range(4):
            for j in range(i+1):
                S[i][j] += weight*m[i]*m[j]
    total = sum(S[max(i,j)][min(i,j)] for i in range(4) for j in range(4))
    # Fractions of squared winding length and products thereof.
    inds = (0, 0, 1, 3, 3, 2)
    factors = (0, 1, 1, h, 1-h, 1)
    def second(i, j):
        r, s = sorted((inds[i], inds[j]))
        return factors[i]*factors[j]*Q(S[s][r], total)
    R = range(6)
    first = [sum(second(i, j) for j in R) for i in R]
    grad = [sum(c*w[i] for c, w in zip(coeff, v))-delta*sigma[i]
            +11*first[i] for i in R]
    assert sum(x*x for x in grad) < Q(1, 10**16)
    A = [[sum(c*w[i]*w[j] for c, w in zip(coeff, v))
          -delta*sigma[i]*sigma[j]-143*second(i, j)
          +(22*first[i]-Q(6, 25) if i == j else 0)
          for j in R] for i in R]
    for k in R:
        assert A[k][k] > 0
        for i in range(k+1, 6):
            for j in range(k+1, 6):
                A[i][j] -= A[i][k]*A[k][j]/A[k][k]
    print("PASS: truncated gradient norm < 1e-8, Hessian > (6/25)I")


if __name__ == "__main__":
    check()
