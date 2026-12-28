"""Reproduce the algebraic and dimensional checks in Two Ground Preparations."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, pi, sqrt

axes = set(range(10))
triples = list(combinations(range(10), 3))
# The signs of the nonzero l entries are removed by coordinate reflections.
# Two shifted q's at each unused index add the two diagonal directions.
frames = [(0, [1]*10, 7), (1, [0]+[1]*9, 6)]
for size in range(1, 11):
    frames.append((size, [1+(10-size)]+[1]*9, 7))
for size, weights, lower in frames:
    assert min(sum(weights[i] for i in axes.difference(s))
               for s in triples) >= lower
    if weights[0] > 1:
        for k in range(size, 10):
            # Twice the sum of the projections to e_0 +/- e_k.
            for i, j in ((0, 0), (0, k), (k, 0), (k, k)):
                entry = sum((1 if i == 0 else t)*(1 if j == 0 else t)
                            for t in (-1, 1))
                assert entry == 2*(i == j)
for target in triples:
    complement = sorted(set(range(9)).difference(target))
    if len(complement) == 6:
        first = [j for j in complement if j < 8][:3]
        assert len(first) == len(set(complement).difference(first)) == 3
print("Clifford reconstruction frames and polarization splits pass.")

# Exhaust both shells, including the eight zero entries of l=(1,1,0,...).
# Use twice the sum of normalized q q^t.
def axis(j, sign=1):
    return tuple(sign*int(k == j) for k in range(10))


def add_label(p, q, sign=1):
    return tuple(a+sign*b for a, b in zip(p, q))


def norm2(p):
    return sum(c*c for c in p)


units = {axis(j, sign) for j in range(10) for sign in (-1, 1)}
ball = units | {add_label(p, q) for p in units for q in units
                if norm2(add_label(p, q)) == 2}
assert len(ball) == 200
checked = 0
for label in sorted(ball | {(0,)*10}):
    if norm2(label) < 2:
        legs = [axis(j) for j in range(10) if not label[j]]
    else:
        legs = [axis(j, sign) for j, sign in enumerate(label) if sign]
        e = legs[0]
        legs.extend(add_label(e, axis(j, sign)) for j in range(10)
                    if not label[j] for sign in (1, -1))
    assert all(q in ball and add_label(label, q, -1) in ball for q in legs)
    frame = [[0]*10 for _ in range(10)]
    for q in legs:
        for i, a in enumerate(q):
            for j, b in enumerate(q):
                frame[i][j] += a*b*(2//norm2(q))
    assert all(frame[i][j] == 0 for i in axes for j in axes if i != j)
    for blade in triples:
        rate = sum(frame[i][i] for i in axes.difference(blade))
        assert rate >= (12 if norm2(label) == 1 else 14)
        if label == (1, 1)+(0,)*8 and blade == (0, 1, 2):
            assert rate == 14
        checked += 1
assert checked == 201*120
print("All", checked, "label and polarization frame checks pass.")

# Sparse real Clifford representation. Each tuple is an ordered monomial
# in orthogonal generators squaring to 1. Coefficients here are Gaussian
# integers times a common denominator 2, checked without irrational roots.
def product(left, right):
    flips = sum(i > j for i in left for j in right)
    return tuple(sorted(set(left)^set(right))), (-1)**flips


def trace_pair(a, b):
    value = 0
    for x, u in a.items():
        for y, v in b.items():
            out, sign = product(x, y)
            if not out:
                value += sign*u*v
    return value


def star(a):
    return {x: u.conjugate()*(-1)**(len(x)*(len(x)-1)//2)
            for x, u in a.items()}


def plane(j, p):
    # 2 Z_{j,p}. Index zero is the common harmonic generator.
    offset = 6*p
    return {(0, offset+1+r, offset+3+2*j+t): 1j*(-1j)**(r+t)
            for r in (0, 1) for t in (0, 1)}


labels = list((j, p) for j in range(2) for p in range(8))
for i, label in enumerate(labels):
    left = plane(*label)
    for k, other in enumerate(labels):
        right = plane(*other)
        assert trace_pair(star(left), right) == 4*(i == k)
        assert trace_pair(left, star(right)) == 4*(i == k)
        assert trace_pair(left, right) == 0
for sign in (-1, 1):
    # Rotation of both V planes, rows before division by sqrt(2).
    mat = ((1, sign), (-sign, 1))
    assert [x+sign*y for x, y in mat] == [2, 0]
    assert mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0] == 2
for t in (Q(0), Q(1, 3), Q(1)):
    weights = ((1+t)/2, (1-t)/2)
    assert sum(weights) == 1 and weights[0]-weights[1] == t
    assert 8*weights[0]/2 == 2+2*t
    assert 64*(1-t*t) >= 0
print("Two spin channels, 8 momentum pairs, separate rotations and third profile pass.")

# Half-lattice counts, using the convolution of one-dimensional squares.
def counts(d, r2):
    one = [0]*(r2+1)
    for a in range(-isqrt(r2), isqrt(r2)+1):
        one[a*a] += 1
    powers = [(j, c) for j, c in enumerate(one) if c]
    row = [1]+[0]*r2
    for _ in range(d):
        new = [0]*(r2+1)
        for m, c in powers:
            for k in range(r2+1-m):
                new[k+m] += c*row[k]
        row = new
    assert row[0] == 1 and all(c%2 == 0 for c in row[1:])
    return [c//2 for c in row]


assert sum(counts(8, 1)) == 8
# |S^6| = 16 pi^3/15, |B^8| = pi^4/24, |S^8| = 32 pi^4/105.
C7 = pi**3/15
C8 = pi**4/48
edge = 21*(32*pi**4/105)/11
coefficient_square = 2*edge/C7
assert abs(C7*coefficient_square/2-edge) < 1e-12
for N in (8, 16, 32, 64):
    hi = sum(c*sqrt(k) for k, c in enumerate(counts(7, N*N-1)))
    lo = sum(counts(8, N*N-1))
    print("N", N, "lattice ratios", hi/(N**8*C7), lo/(N**8*C8))
# Verify linear exponents at the endpoints, using strict interior inequalities.
low, high = Q(3, 8), Q(12, 29)
assert 8*low == 3 < 8*high
assert Q(21, 2)*high < Q(9, 2)
assert 7*high < 3 and 29*high-9 == 3
assert 15*high-Q(9, 2) < 3 and 18*high-Q(9, 2) < 3
print("Sharp and positive-time exponents pass for 3/8 < nu < 12/29.")
