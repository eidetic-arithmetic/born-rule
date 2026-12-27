#!/usr/bin/env python3
"""Check the price stencil, a 90-column local chart and the two phase sizes."""
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, comb

import numpy as np
import sympy as sp


def stencil():
    offsets = sorted((a for a in product(range(4), repeat=4) if sum(a) <= 3),
                     key=lambda a: (sum(a), a))
    assert len(offsets) == 35
    values = sp.Matrix([[int(np.prod([comb(u, v) for u, v in zip(a, b)]))
                         for b in offsets] for a in offsets])
    assert values.is_lower and values.det() == 1
    print("Exact 35-position evaluation determinant is one in the binomial basis.")
    return np.array(offsets)


def measured_chart(offsets):
    delta = -1j*np.sqrt(3)
    u = (1-delta)/2
    columns = np.array([[1, 0], [0, 1], [1, 1], [u, 1]])
    prices = np.array([np.outer(v, v.conj()) for v in columns])
    charge = [sum(c) for l in (2, 4) for c in combinations([-2]*3+[3]*2, l)]*3
    assert sum(charge) == 0 and len(charge) == 45
    gain = 4/5
    eye = np.eye(2)

    def table(x):
        # The fixed mark is (3/5)I, the reset zero. Store each 90-column
        # block by its 45 diagonal 2 by 2 entries, with the same clock U.
        sq = x@x
        f = np.r_[1-sq, 2*x]/(1+sq)
        f[:2] = np.array([[3, 4], [-4, 3]])@f[:2]/5
        z = (x@prices.reshape(4, 4)).reshape(2, 2)/(delta*gain**2)
        spin = (eye+z/2)@np.linalg.inv(eye-z/2)
        vertical = (1+delta*x[1]/2)/(1-delta*x[1]/2)
        blocks = np.stack([gain*t*spin for t in f])[:, None]*np.ones((1, 45, 1, 1))
        blocks[0] *= (vertical**np.array(charge))[:, None, None]
        return blocks

    def product_star(x, y):
        return np.einsum("tbij,tbik->bjk", x.conj(), y)

    origin = table(np.zeros(4))
    basis = np.linalg.inv(prices.reshape(4, 4))

    def address(station):
        z = product_star(origin, station-origin).mean(0)
        x = (delta*(z-z.T.conj())/2).reshape(4)@basis
        assert max(abs(x.imag)) < 1e-10
        return x.real

    def derivatives(ell):
        nearby = np.stack([table(ell*o) for o in offsets])
        for v in nearby:
            assert np.max(abs(product_star(v, v)+(3/5)**2*eye-eye)) < 1e-13
        xs = np.stack([address(v) for v in nearby])
        # Fit in measured clock coordinates, discarding the original x.
        nodes = xs/ell
        vandermonde = (nodes[:, None, :]**offsets[None, :, :]).prod(axis=2)
        coeff = np.linalg.solve(vandermonde, (nearby-origin).reshape(35, -1))
        test = table(np.array([.7, .2, .61, .4])*ell)
        weights = ((address(test)/ell)**offsets).prod(axis=1)
        fit_error = np.linalg.norm(weights@coeff-(test-origin).ravel())
        rate = []
        for unit in np.eye(4, dtype=int):
            j = np.nonzero((offsets == unit).all(axis=1))[0][0]
            rate.append(coeff[j].reshape(origin.shape)/ell)
        # Recover all four marked price directions and the gauge curvature
        # from first derivatives of the entire list.
        for i, r in enumerate(rate):
            y = product_star(origin, r)
            clock = delta*(y-y.conj().transpose(0, 2, 1)).mean(0)/2
            assert np.max(abs(clock-prices[i])) < 1e-10
        dw = product_star(rate[0], rate[1])-product_star(rate[1], rate[0])
        # The internal Lie algebra here is along the diagonal charge.
        # The commutator in that component is zero.
        gauge = np.trace(dw, axis1=1, axis2=2)/2
        target = gain**2*2*(3/5)*(8/5)*delta*np.array(charge)
        return fit_error, np.linalg.norm(gauge-target)

    trials = np.array([derivatives(2.**-i) for i in range(8, 12)])
    assert (trials[-1] < trials[0]/[2000, 260]).all(), trials
    print("Measured 90-column chart, nonzero gauge curvature, price and rate errors:")
    print(trials)


def phase_sizes():
    # Pick a common calibrated prime for each finite menu and check
    # the exact reduction and two-size obstruction for a half-integer.
    for n in (10, 100, 1000):
        q = Fraction(isqrt(3*n*n), n)
        menu = (Fraction(1, 2), q/2)
        d = int(sp.ilcm(3, *(r.denominator for r in menu)))
        p = next(p for p in range(1+d, 10000*d, d) if p > 90 and sp.isprime(p))
        for r in menu:
            x = (r.numerator*pow(r.denominator, -1, p)) % p
            assert (Fraction(x, p)+r-r/p).denominator == 1
        assert (menu[0]*2).denominator == 1
        assert (menu[1]*2).denominator != 1
    print("Two calibrated phase comparisons and exact residues verified.")


if __name__ == "__main__":
    measured_chart(stencil())
    phase_sizes()
