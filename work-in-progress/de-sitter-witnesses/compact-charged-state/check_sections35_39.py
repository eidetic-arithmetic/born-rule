#!/usr/bin/env python3
"""Finite spot checks for Compact Charged State §§35, 38–39 (Dec. 25 edition).

Not verification of the analytic estimates or nonlinear supersymmetry.
Run with Python 3 and NumPy; assertions must be enabled.
"""
from fractions import Fraction as F
from itertools import combinations
import numpy as np

# §39: Clifford monomial products. A bit represents one of the eleven
# Lorentzian generators, with Gamma_0^2=-1 and all others +1.
def mul(a, b):
    sign = (-1)**sum((a >> i & 1) and (b >> j & 1)
                     for i in range(11) for j in range(i))
    if a & b & 1:
        sign = -sign
    return a ^ b, sign

perp = sum(1 << j for j in range(6, 11))
assert perp.bit_count() == 5
for M in range(11):
    for P in range(11):
        mask, sign = mul(1 << M, 1 << P)
        if P == 0:
            sign = -sign
        assert (sign if mask == 0 else 0) == int(M == P)
        assert mul(perp, mask)[0] not in (0, 2047)
for A, B in combinations(range(11), 2):
    for P in range(11):
        mask, _ = mul((1 << A) | (1 << B), 1 << P)
        assert mask not in (0, 2047)
        assert mul(perp, mask)[0] not in (0, 2047)

# Trace reversal for pure tension and electric/internal flux.
for p in range(8):
    assert -1 + F(4+p, 9) == F(p-5, 9)
assert F(-6, 12) + F(24, 144) == -F(1, 3)
assert -F(24, 144) == -F(1, 6)

# §38: exact annihilation by the interpolation weights at selected nodes.
for m in range(13):
    xs = [F(j+1, m+3) for j in range(m+2)]
    ws = []
    for x in xs:
        z = F(1)
        for y in xs:
            if x != y:
                z /= x-y
        ws.append(z)
    for k in range(m+1):
        assert sum(w*x**k for w, x in zip(ws, xs)) == 0
    assert sum(w*x**(m+1) for w, x in zip(ws, xs)) == 1
    assert all(ws[j]*ws[j+1] < 0 for j in range(len(ws)-1))

# §35: first-difference spectrum (numerical, not a certified enclosure).
for n in range(2, 51):
    D = np.diff(np.eye(n), axis=0)
    v = np.linalg.eigvalsh(D @ D.T)
    target = 2-2*np.cos(np.pi*np.arange(1,n)/n)
    assert np.max(np.abs(v-target)) < 1e-12

print("121 vector and 605 bivector trace checks, 8 exact tension signs, exact flux coefficients, 13 interpolation orders, 49 numerical spectra passed")
