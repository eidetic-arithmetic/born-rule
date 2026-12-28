"""Finite replay of the pressure constants, transfer envelope and shifted trace."""
from fractions import Fraction as Q
from itertools import product
import numpy as np


def pressure():
    delta = Q(1, 69)
    y = delta
    for j in range(4):
        x = y * 2**j
        assert x < Q(1, 7)
        a = x + x*x/(2*(1-x/3))
        y += a*a/(2-a*a)/2**(1+j)
        y = Q(-(-y*10**12 // 1), 10**12)
    c = 16*(y-delta)/delta**2
    assert c < Q(6812, 100) < Q(137, 2) < 69
    z = Q(31, 50)
    assert z/(1+z+z*z) > Q(309, 1000)
    assert 30*z**16 < delta
    count = 0
    for w in product(range(8), repeat=4):
        mass = sum(w)
        second = sum(a*a for a in w)
        if not mass or 2*second < mass**2:
            continue
        fourth = sum(a**4 for a in w)
        diff = 2*fourth - 2*second**2 + (mass**2-second)**2
        assert diff >= 0
        if sum(a > 0 for a in w) <= 2:
            assert diff == 0
        count += 1
    print("Rounded ratio", float(c), "spectra checked", count)


def shear():
    rng = np.random.default_rng(7291)
    tests = 0
    for m in (17, 18, 25, 32):
        p = np.arange(m)
        t = np.cos(2*np.pi*p/m)
        lam = np.exp(t-1)
        weights = lam**m
        a = rng.normal(size=(m, m)) + 1j*rng.normal(size=(m, m))
        z = weights.sum()
        for r in (2, 3, 5, 7):
            b, c = [np.dot(lam**(m-2*r), np.linalg.matrix_power(x@x.conj().T, r)
                            .diagonal().real)/z for x in (a, a.conj().T)]
            for k in range(1, m//2+1):
                phase = np.exp(2j*np.pi*p*k/m)
                defect = 1-(weights @ phase).real/z
                assert abs(defect - weights @ abs(1-phase)**2/(2*z)) < 1e-12
                alpha = 1-1/r
                for u in (.01, .1, .3):
                    left = np.sum((lam[:, None]**(m-2))*abs(a)**2 *
                                  abs(phase[:, None]-phase)**2 *
                                  (t[:, None]-t <= u))/z
                    right = 8*(defect/2)**alpha*(b**(1/r)+np.exp(m*u)*c**(1/r))
                    assert left <= right+1.e-9
                    tests += 1
    print("Shifted spectral tests on both parities", tests)


if __name__ == "__main__":
    pressure()
    shear()
