#!/usr/bin/env python3
"""Independent finite checks for Electric Energy with Restored Modes."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

import numpy as np
import sympy as sp


def constants():
    # log(3)/2 < .55 by a positive partial exponential series.
    assert sum(F(11, 10)**n/factorial(n) for n in range(8)) > 3
    b = F(1, 125)
    alpha = F(1, 32)
    l = F(11, 20)
    f4 = (b+25*l*alpha**2)/(1-l*alpha**2/2)
    assert f4 < F(22, 1000)
    d = F(269, 1000)
    assert d**2 > b*b+9*b
    z = d+3*f4
    assert z < F(34, 100)
    assert (alpha*z/b)**2 < 2*F(94, 100)**2
    assert 1-b*b > F(99, 100)**2 and 1-9*b/F(99, 100) > F(92, 100)
    assert F(46, 100)-F(1066, 1000)**2/8-F(34, 100)*F(9, 2)*F(22, 1000) > F(1, 4)
    print("Rational bounds on the bootstrap and centered sign verified.")


def labels():
    for r in (1, 2):
        for support in combinations(range(10), r):
            for signs in product((-1, 1), repeat=r):
                v = [0]*10
                for i, value in zip(support, signs):
                    v[i] = value
                yield tuple(v)


def shells():
    def norm2(v):
        return sum(i*i for i in v)
    counts = Counter()
    waves = list(labels())
    for p, m in product(waves, repeat=2):
        q = tuple(-x-y for x, y in zip(p, m))
        if norm2(q) <= 2:
            counts[norm2(p), norm2(q), norm2(m)] += 1
    assert counts == {(1, 1, 2): 360, (1, 2, 1): 360, (2, 1, 1): 360,
                      (2, 2, 2): 5760, (1, 0, 1): 20, (2, 0, 2): 180}
    transverse = exact = harmonic = 0
    for (a, b, c), number in counts.items():
        if b == 0:
            harmonic += 1680*number
            continue
        cm = sp.Rational((b-a-c)**2, 4*a*c)
        dm = sp.Rational((a-b-c)**2, 4*b*c)
        transverse += 560*number*sp.sqrt(c)*(1+cm+dm)/(sp.sqrt(a)+sp.sqrt(b)+sp.sqrt(c))
        exact += 560*number*sp.sqrt(sp.Rational(c, a))*(1-dm)
    transverse = sp.simplify(transverse)
    print("Transverse, exact, harmonic:", transverse, exact, harmonic)
    assert transverse+exact+harmonic == 4670400+302400*sp.sqrt(2)
    assert (4670400+302400*F(1415, 1000))/(8*(2*F(3141, 1000))**10*9) < F(1, 1024)
    assert 35*84**2*(20+180/F(141421, 100000))*(20+180*F(141422, 100000))/(16*(2*F(314159, 100000))**10) < F(651, 100)


def restored():
    # Integrate wedge triples by exact finite Fourier arithmetic.
    # Axes are numbered from 1 to 10. Mode uses the last two coordinates.
    def mode(axes, m, sine=False):
        if m == (0, 0):
            return axes, {m: sp.Integer(1)}
        a = -sp.I/2 if sine else sp.Rational(1, 2)
        return axes, {m: a, (-m[0], -m[1]): sp.conjugate(a)}

    def triple(a, b, c):
        out = 0
        for p, q, m in product(a[1], b[1], c[1]):
            if any(sum(v) for v in zip(p, q, m)):
                continue
            for axis, value in enumerate(m, start=9):
                indices = a[0]+b[0]+(axis,)+c[0]
                if len(set(indices)) == 10:
                    sign = (-1)**sum(i > j for i, j in combinations(indices, 2))
                    out += a[1][p]*b[1][q]*c[1][m]*sp.I*value*sign
        return out

    u = mode((7, 8, 9), (0, 1), True)
    v = mode((1, 2, 3), (1, 0))
    w = mode((4, 5, 6), (1, 1))
    curvature = (triple(v, w, u)+triple(u, w, v)-triple(w, v, u)-triple(u, v, w))/3
    assert abs(curvature) == sp.Rational(1, 4)
    for u, v, w, den in [
        (mode((3, 4, 5), (0, 1), True), mode((1, 2, 9), (1, 0)), mode((6, 7, 8), (1, 1)), 4),
        (mode((4, 5, 6), (0, 1), True), mode((1, 2, 3), (0, 0)), mode((7, 8, 9), (0, 1)), 2)]:
        assert abs((triple(w, v, u)+triple(u, v, w))/2) == sp.Rational(1, den)
    print("Vertex magnitudes 1/4, 1/4, 1/2 verified from the two connection coefficients.")


def oscillator(n, strength):
    # Two transverse coordinates of unit frequency. Under the free
    # Gaussian, B_T=(0,x^2), B_S=x^2+y. F_12=2x, so the projected
    # transverse square is 1/3. The closed square is 3/4 + 1/2.
    # Use four guard levels so that the polynomial is formed before projection.
    size = n+4
    a = np.diag(np.sqrt(np.arange(1, size)), 1)
    eye = np.eye(size)
    x0 = (a+a.T)/np.sqrt(2)
    p0 = (a-a.T)/(1j*np.sqrt(2))
    x, y = np.kron(x0, eye), np.kron(eye, x0)
    px, py = np.kron(p0, eye), np.kron(eye, p0)
    x2 = x@x
    p = [px, py-strength*x2, -strength*(x2+y)]
    electric = sum(entry@entry for entry in p)
    h = (electric+x2+y@y)/2
    index = [size*i+j for i, j in product(range(n), repeat=2)]
    eigen, vec = np.linalg.eigh(h[np.ix_(index, index)])
    psi = np.zeros(size**2, dtype=complex)
    psi[index] = vec[:, 0]
    def mean(M):
        return np.vdot(psi, M@psi).real
    centered = mean(electric)-sum(mean(m)**2 for m in p)-1
    u2 = strength**2*(1/3+.75+.5)
    assert u2 <= 1/1024 and centered > u2/4
    assert abs(eigen[0]-1-u2/2) < 5*strength**4
    # 3/2 times the linear part, twice the quadratic, minus the mean square.
    expected = 1.5*.5+2*(1/3+.75)-.25
    assert abs(centered/strength**2-expected) < 10*strength**2
    return centered


if __name__ == "__main__":
    constants()
    shells()
    restored()
    for coupling in [.02, .01]:
        outputs = [oscillator(n, coupling) for n in (8, 12)]
        assert abs(outputs[0]-outputs[1]) < 1e-11
        print("Illustrative oscillator, centered coefficient", coupling, outputs[-1]/coupling**2)
