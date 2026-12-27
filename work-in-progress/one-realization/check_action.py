#!/usr/bin/env python3
"""Algebraic checks for the action, plus numerical checks of the vacuum."""
from collections import Counter
from itertools import product

import numpy as np


def check_jacobi():
    # Expand the differentiated propagator terms of the three cyclic
    # brackets with a symmetric third variation and opposite adjoint.
    w = Counter()
    for f, h, j in ("fhj", "hjf", "jfh"):
        for end, sign in (("+", 1), ("-", -1)):
            w[tuple(sorted((j+end, f+"-", h+"+")))] -= sign
            w[tuple(sorted((j+end, f+"+", h+"-")))] += sign
    assert len(w) == 6 and not any(w.values())
    print("All polarized third-variation terms cancel.")


def displacement(p):
    # A two-dimensional subspace suffices to check every bilinear phase
    # contribution. Compute equalities of permutations on all labels.
    points = list(product(range(p), repeat=2))
    addresses = np.array(points)
    answer_labels = np.arange(p)
    answer_labels = np.tile(answer_labels, (p*p, 1))
    half = pow(2, -1, p)

    def omega(a, b):
        return (a[0]*b[1]-a[1]*b[0]) % p

    maps = {}
    for x in points:
        y = (addresses+np.array(x)) % p
        z = np.array([omega(x, a)*half % p for a in points])
        name = p*y[:, 0]+y[:, 1]
        maps[x] = (p*name[:, None]+(answer_labels+z[:, None]) % p).reshape(-1)
    diffs = np.arange(p**3)
    for x, y in product(points, repeat=2):
        z = tuple((a+b) % p for a, b in zip(x, y))
        composed = maps[x][maps[y]]
        expected = maps[z]
        assert np.array_equal(composed//p, expected//p)
        assert np.all((composed-expected-half*omega(x, y)) % p == 0)
        assert np.all((composed-maps[y][maps[x]]-omega(x, y)) % p == 0)
        if z == (0, 0):
            assert np.array_equal(composed, diffs)
    print(f"Both orders and inverses tested on {p**7} inputs at p={p}.")


def variance_test():
    # An independent contraction of the repeated-transition Gram matrix.
    # Pulse size and the two gains in the code are unrelated inputs.
    for nu, weight in ((1.73, 0.5), (0.31, 0.8), (3.9, 2/3)):
        def response(x, y):
            dq, dv = x-y
            phase = x[0]*y[1]-y[0]*x[1]
            return np.exp(np.pi*weight*(1j*phase-(nu*dq*dq+dv*dv/nu)/2))
        for sign in (1, -1):
            prices = []
            for step in (0.1, 0.03, 0.01, 0.003):
                points = step*np.array([(1, 0), (0, 1), (0, 0)])
                coeff = np.array([1, 1j*nu*sign, -1-1j*nu*sign])
                gram = np.array([[response(x, y) for y in points] for x in points])
                value = (coeff.conj()@gram@coeff)/step**2
                assert abs(value.imag) < 1e-8
                prices.append(value.real/(np.pi*weight*nu))
            target = 2*(1-sign)
            errors = np.abs(np.array(prices)-target)
            assert all(np.diff(errors) < 0) and errors[-1] < 0.001

        # Test the decoded grid displacement against the Fourier transform.
        # Grid speed and range are fixed well past the Gaussian tails.
        grid = np.arange(-200, 201)/20
        q, v = np.meshgrid(grid, grid)
        profile = lambda x, y: np.exp(-np.pi*weight*(nu*x*x+y*y/nu)/2)
        phi = profile(q, v)
        for a, b in ((0.4, 0.1), (0.25, -0.6), (-0.15, 0.25)):
            val = np.sum(profile(q+a, v+b)*phi*np.exp(
                -1j*np.pi*weight*(a*v-b*q)))/np.sum(phi**2)
            assert abs(val-profile(a, b)) < 1e-12
    print("Gaussian displacement and both orientations of the clock test checked numerically.")


if __name__ == "__main__":
    check_jacobi()
    for p_ in (5, 7, 13):
        displacement(p_)
    variance_test()
