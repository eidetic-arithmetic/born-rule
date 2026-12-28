"""Exact counts, interval bounds and radial integral for Electric Fluctuations
at Every Coupling. Standard library only. No oscillator-space truncation.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt


def families():
    """Count after summing the standing phases. Polarity ±m is one plane."""
    axes = set(range(10))
    first, second, rows1, rows2 = [Counter() for _ in range(4)]
    # cos*cos, sin*sin, sin*cos, cos*sin in the sum and difference waves.
    phases = ((1, 1, 0, 0), (-1, 1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1))
    gram = [[sum(v[i]*v[j] for v in phases) for j in range(4)] for i in range(4)]
    assert gram == [[2*int(i == j) for i in range(4)] for j in range(4)]
    for i, j in permutations(range(10), 2):
        free = axes - {i, j}
        for a in combinations(sorted(free), 3):
            for b in combinations(sorted(free-set(a)), 3):
                r = tuple(sorted(free-set(a)-set(b)))
                first[i, a] += 1
                first[j, b] += 1
                for rel in (-1, 1):
                    rows1[min(i, j), max(i, j), rel, r] += 1
    # The signs at i,j relative to that at k choose independent polarities.
    for i, j, k in permutations(range(10), 3):
        free = axes - {i, j, k}
        for a in combinations(sorted(free), 3):
            for b in combinations(sorted(free-set(a)), 3):
                r = tuple(sorted((free-set(a)-set(b)) | {k}))
                for u, v in product((-1, 1), repeat=2):
                    second[min(i, k), max(i, k), u, a] += 1
                    second[min(j, k), max(j, k), -v, b] += 1
                    rows2[min(i, j), max(i, j), u*v, r] += 1
    for c, d in zip((first, second, rows1, rows2), (1680, 10080, 5040, 5040)):
        assert len(c)*2 == d and len(set(c.values())) == 1
    assert rows1.keys() == rows2.keys()
    print("Both tight-frame counts pass, including standing-phase cancellations.")


def constants():
    # Machin's formula with adjacent alternating sums.
    def atan_bounds(n):
        tail = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(14))
        return tail, tail+F(1, 29*n**29)
    def root2_bounds():
        d = 10**15
        s = isqrt(2*d*d)
        return F(s, d), F(s+1, d)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    x, y = root2_bounds()
    # Cube of C_2 and square of the sufficient threshold.
    def cube(r, pi):
        return F(27, 64)*5040*(5040+840*r)**2/(2*pi)**10
    lower, upper = cube(x, hi), cube(y, lo)
    assert F(9509, 1000)**3 < lower < upper < F(9510, 1000)**3
    assert 42225**2 < (840+7560*x)**3/upper
    assert (840+7560*y)**3/lower < 42226**2
    # Exact ER transverse and closed sums in Q(sqrt(2)), check the ratio.
    assert 5*(2856000+201600*x) > 8*(1814400+100800*y)
    print("9.509 < C2 < 9.510, threshold strictly between 42225 and 42226.")


def continuum(n=768, p=4, q=3):
    """Lower sum for the integral of b c K^7 (S - (p/q) T).

    K^2 is the squared parallelogram area. b,c range over the unit square.
    The integrand is zero below b+c=1. Symmetry halves the integer loop.
    """
    def area(i, j):
        return max(0, (i+j)**2-n*n)*(n*n-(i-j)**2)
    lower = 0
    for i in range(n):
        for j in range(n-i-1, i+1):
            small, big = area(i, j), area(i+1, j+1)
            ij = (i+1)*(j+1)
            den = n+i+j+2
            sig = n*(i+j)+i*j
            tau = n*n*(i+j)+i*i*(n+j)+j*j*(n+i)
            positive = small**4*isqrt(small)*(q*sig*den+p*tau)//(ij*den)
            negative = 12*p*n*n*ij*big**3*(isqrt(big)+1)
            lower += (1+(i != j))*(positive-negative)
    bound = F(lower, 12*q*n**6*(2*n*n)**7)
    assert bound > F(1, 14000)
    print("Continuum integral exceeds", bound, "> 1/14000.")


if __name__ == "__main__":
    families()
    constants()
    continuum()
