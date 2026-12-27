#!/usr/bin/env python3
"""Check the gravitating product, both heat coefficients and the sign test."""
from itertools import combinations, product

import numpy as np
import sympy as s


def product_solution():
    x = s.symbols("t r u v", real=True)
    t, r, u, v = x
    b, k = s.symbols("b k", positive=True)
    indices = range(4)
    g = s.diag(s.cosh(k*r)**2, -1, -1, -s.cos(k*u)**2)
    gi = g.inv()
    f = s.zeros(4)
    f[2, 3], f[3, 2] = b*s.cos(k*u), -b*s.cos(k*u)
    gamma = {}
    for a, i, j in product(indices, repeat=3):
        gamma[a, i, j] = s.simplify(gi[a, a]*(
            g[a, j].diff(x[i])+g[a, i].diff(x[j])-g[i, j].diff(x[a]))/2)
    for i, j, m in product(indices, repeat=3):
        cov = f[i, j].diff(x[m])-sum(
            gamma[h, m, i]*f[h, j]+gamma[h, m, j]*f[i, h] for h in indices)
        assert s.trigsimp(s.simplify(cov)) == 0
    ric = s.zeros(4)
    for i, j in product(indices, repeat=2):
        ric[i, j] = sum(gamma[a, i, j].diff(x[a])-gamma[a, a, j].diff(x[i])
                        +sum(gamma[a, a, h]*gamma[h, i, j]
                             -gamma[a, i, h]*gamma[h, a, j] for h in indices)
                        for a in indices)
    norm = -s.trace(f*gi*f*gi)
    half_stress = 2*k**2/b**2*(-f*gi*f.T+g*norm/4)
    assert s.simplify(s.expand_trig(s.trace(ric*gi))) == 0
    for term in ric-half_stress:
        assert s.simplify(s.expand_trig(term)) == 0
    print("Magnetic form parallel, R=0 and all 16 Einstein components verified.")


def heat():
    x = s.Symbol("x")
    for spin, target, dim, ghost in ((2, 11, 4, 2), (1, 2, 2, 0)):
        series = (2*s.cosh(spin*x)*x/s.sinh(x)).series(x, 0, 4)
        assert series.coeff(x, 2) == s.Rational(target, 3)
        end = s.diag(spin, -spin, *[0]*(dim-2))
        omega2 = -2*s.eye(dim)
        assert s.trace(end**2/2+omega2/12)+s.Rational(ghost, 6) == target/s.Integer(3)

    # Direct oscillator and torus sums, including the lowest vector band.
    a, length = 1/7, 1/18
    s0 = 1.6e-5
    pi = np.pi
    n = np.arange(-500, 501)
    free = np.exp(-s0*(2*pi*n)**2).sum()**2
    for q in range(1, 7):
        b = 2*pi*q
        j = np.arange(int(25/(s0*b))+1)
        for spin, expected, shift in ((2, 11/3, 0), (1, 2/3, 0.5)):
            k2 = (2*pi*(n+q*a+shift)/length)**2
            assert k2.min() > b
            z = np.exp(-s0*k2).sum()/length
            landau = q*sum(np.exp(-s0*b*(2*j+1+t*spin)).sum() for t in (-1, 1))
            measured = z*(landau-2*free)*(4*pi*s0)**1.5/(b*s0)**2
            assert abs(measured-expected) < 3e-6, (q, spin, measured)
    print("Exact a4 contractions and 12 direct magnetic spectral sums verified.")


def weights():
    # Compute the forms from all subsets and adjoint roots, with no indices
    # for the irreducible representations supplied to the calculation.
    h = s.Matrix([[1, -1, 0, 0, 0], [0, 1, -1, 0, 0], [0, 0, 0, 1, -1],
                  [-2, -2, -2, 3, 3]])
    letter = [h[:, i] for i in range(5)]
    word = [sum(w, s.zeros(4, 1)) for r in (2, 4)
            for w in combinations(letter, r)]*3
    roots = [letter[i]-letter[j] for block in (range(3), range(3, 5))
             for i in block for j in block if i != j]
    assert len(word) == 45 and len(roots) == 8
    for ijk in product(range(4), repeat=3):
        assert sum(s.prod(w[i] for i in ijk) for w in word) == 0
    gram = lambda seq: sum((w*w.T for w in seq), s.zeros(4))
    price = gram(word)
    rate = price.inv()*(11*gram(roots)-2*price)/3
    c, w, y = s.Rational(7, 6), s.Rational(5, 9), -s.Rational(2, 3)
    assert rate == s.diag(c, c, w, y)
    assert w+y < 0 and 8*(c+y)+3*(w+y) == s.Rational(11, 3)
    print("Cubic charge returns vanish. Magnetic rates on the three factors:", c, w, y)


if __name__ == "__main__":
    product_solution()
    heat()
    weights()
