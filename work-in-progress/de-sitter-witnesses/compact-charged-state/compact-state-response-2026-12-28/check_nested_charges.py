#!/usr/bin/env python3
"""Independent finite checks for Nested Charges at a Spatial Cutoff."""
import numpy as np
from math import gamma, pi
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys


def counts(n):
    base = np.zeros(n*n+1, dtype=np.float64)
    base[np.arange(n+1)**2] = 2
    base[0] = 1
    # Repeated addition, rather than FFT, keeps the small multiplicities exact.
    a = base.copy()
    for _ in range(8):
        b = a.copy()
        for j in range(1, n+1):
            b[j*j:] += 2*a[:-j*j]
        a = b
    return a


def axis(n, ell, mult, delta=0., power=18):
    # modes grouped by the component along ell and transverse squared norm
    arr = np.arange(n*n+1, dtype=float)
    paired = closed = other = 0.
    for j in range(-n, n+1-ell):
        shift = j+ell
        end = n*n-max(j*j, shift*shift)+1
        r = arr[1:end]
        p = np.sqrt(j*j+r)
        k = np.sqrt(shift*shift+r)
        c = (j*shift+r)/(p*k)
        s2 = ell**2*r/((j*j+r)*(shift*shift+r))
        m = mult[1:end]*p/4
        y = m*84*(s2/(1+c))**2
        z = m*28*s2
        if delta:
            y *= np.sinc(delta*(p+k)/(power*pi))**(2*power)
            z *= np.sinc(delta*p/(power*pi))**(2*power)
        paired += y.sum()
        closed += z.sum()
        other += 2*z.sum()
        if j and shift == 0:
            w = np.sinc(delta*abs(j)/(power*pi))**(2*power)
            # k=0. All receiving modes are unpaired.
            other += 84*abs(j)/4*w
            closed += 84*abs(j)/4*w
        if j*shift < 0:
            w = np.sinc(delta*ell/(power*pi))**(2*power)
            paired += 84*abs(j)*w
    return np.array([paired, closed, other])


def wedge_matrices():
    # Direct real exterior products and projectors, in all 120 and 210 axes.
    rows3 = list(combinations(range(10), 3))
    rows4 = list(combinations(range(10), 4))

    def wedge(x, y):
        mat = np.zeros((210, 120))
        for j, axes in enumerate(rows3):
            for i, value in enumerate([x, y]):
                if i in axes:
                    continue
                row = rows4.index(tuple(sorted(axes+(i,))))
                mat[row, j] = (-1)**sum(a < i for a in axes)*value
        return mat

    p = wedge(1., 0.)
    for c in [-.8, 0., .6, 1.]:
        k = wedge(c, np.sqrt(1-c*c))
        input_projector = p.T@p
        paired = (k.T@k-k.T@p)@input_projector
        closed = (np.eye(120)-k.T@k)@input_projector
        extra = (np.eye(210)-k@k.T)@p
        squares = [np.vdot(a, a) for a in [paired, closed, extra]]
        assert np.allclose(squares, [84*(1-c)**2, 28*(1-c*c), 56*(1-c*c)])
    assert 84*6*7+126*4*4 == 5544
    print("Exterior products, closed components and the off-diagonal trace agree.")


def gram(n, delta, theta, inner=.65, outer=2.6, width=.4, order=6, power=18):
    ell = np.arange(1, 2*n+1)
    a, b = [np.sin(ell*radius)/(ell*pi)*np.sinc(ell*width/(order*pi))**order
            for radius in (inner, outer)]
    # Constant Fourier terms give no vacuum vector.
    u, c, h = theta.T
    weights = u+c+h
    block = np.zeros((7, 7), dtype=complex)
    block[0, 0] = 1
    def read(x, y, z):
        # Keep the oscillatory sum separate from very large norm squares.
        from math import fsum
        return 2*fsum(x*y*z)
    f = (a+b)/2
    for i, x in enumerate([a, b], 1):
        for j, y in enumerate([a, b], 1):
            block[i, j] = read(x, y, weights)
        block[i, 3] = block[3, i] = read(x, f, u)
    block[3, 3] = read(f, f, u)
    # Electric pulses have unit axis frequency and fixed duration .55.
    pulse = np.sinc(.55/(power*pi))**(2*power)/2
    block[4:6, 4:6] = pulse*np.array([[1, 1j], [-1j, 1]])
    r = counts(n)
    tr = 0.
    for j in range(-n, n+1):
        end = n*n-j*j+1
        tr += 84*np.dot(r[:end], j*j+np.arange(end))
    block[6, 6] = 4.5*tr
    scale = np.sqrt(block.diagonal().real)
    assert np.min(np.linalg.eigvalsh(block/np.outer(scale, scale))) > -1e-11
    return block, read(a, b, u+c)


def check_tables():
    import csv
    output = []
    for n in [16, 32, 48, 64, 80, 96]:
        r = counts(n)
        for delta in [0., .55]:
            theta = np.array([axis(n, j, r, delta) for j in range(1, 2*n+1)])
            mat, projected = gram(n, delta, theta)
            full = mat[1, 2].real
            print(f"N={n:3d} duration={delta:.2f} projected={projected:.8g} full={full:.8g}", flush=True)
            if delta == 0:
                assert projected > 0 and full > 0
            elif n == 64:
                assert 75 < projected < 78
            elif n >= 80:
                assert -44 < projected < -43.9 and abs(full) < .03
            if n == 96:
                for i, a in enumerate(["I", "a", "b", "v", "early", "late", "strain"]):
                    for j, b in enumerate(["I", "a", "b", "v", "early", "late", "strain"]):
                        output.append((n, delta, a, b, mat[i, j].real, mat[i, j].imag))
    path = Path(__file__).with_name("nested-charge-gram.csv")
    if "--write" in sys.argv:
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["radius", "charge_half_width", "row", "column", "real", "imaginary"])
            writer.writerows(output)
    with path.open() as handle:
        rows = list(csv.reader(handle))[1:]
    assert len(rows) == len(output)
    for row, values in zip(rows, output):
        assert row[:4] == list(map(str, values[:4]))
        assert np.allclose(list(map(float, row[4:])), values[4:], rtol=1e-10, atol=.003)


def growing_lists():
    # Exponents of R in the scaled readings. Test both limiting powers
    # and an interior sequence using exact arithmetic, including pressure.
    left, right = F(3, 8), F(12, 29)
    assert left < F(2, 5) < right < F(3, 7)
    for nu in (left, F(2, 5), right):
        exponent = 10*nu-F(9, 2)
        assert exponent+nu/2 < 0
        sharp, pulse = -9+8*nu, -9+9*nu+2*exponent
        assert sharp >= -6 and (sharp == -6) == (nu == left)
        assert pulse <= -6 and (pulse == -6) == (nu == right)
        assert -9+5*nu+exponent < sharp
        assert -1+14*exponent < -6
    # The masked charge bound uses two independent Clifford identities.
    # With unpaired spin, check both a real and a complex coefficient.
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    n = 5
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    for b in [x+2*y, x+2j*y]:
        t = np.kron(a.T, b)
        anticom = t@t.conj().T+t.conj().T@t
        pred = np.kron(a.T@a, b@b.conj().T+b.conj().T@b)+np.kron(np.eye(n), b.conj().T@b)
        assert np.allclose(anticom[:-2, :-2], pred[:-2, :-2])
    print("Growth window, pressure exponent and unpaired Clifford estimates checked.")


if __name__ == "__main__":
    wedge_matrices()
    growing_lists()
    edge = 7*2*pi**4.5/(11*gamma(4.5))
    for n in (8, 16, 32, 64, 128):
        r = counts(n)
        one, two = (sum(axis(n, j, r)[:2]) for j in [1, 2])
        ratio = (4*one-two)/(4*edge*n**8)
        assert 0 < 1-ratio < 1/n
        print(f"At N={n} the boundary ratio is {ratio:.9f}.")
    check_tables()
