"""Finite checks for the low-energy resolution proof.

Tests exact cluster-distance formulas on commuting tuples, the gradient
localization cost and the exponents used in the operator-norm comparison.
"""
from fractions import Fraction as F
from itertools import combinations

import numpy as np


def partitions(n):
    if n == 1:
        yield ((0,),)
    else:
        for old in partitions(n-1):
            yield old + ((n-1,),)
            for i in range(len(old)):
                yield old[:i] + (old[i] + (n-1,),) + old[i+1:]


def distance_tests(rng):
    # On simultaneous diagonal tuples, optimal approximation at fixed k
    # groups joint eigenvalues. Doubly stochastic color overlaps cannot
    # improve the minimum for fixed candidate centers.
    count = 0
    for sizes in ((2, 2), (1, 2, 3), (2, 1, 2, 2)):
        n, k = sum(sizes), len(sizes)
        centers = rng.normal(size=(k, 9))
        centers -= np.average(centers, weights=sizes, axis=0)
        data = np.repeat(centers, sizes, axis=0)
        delta = np.empty(k + 1)
        delta.fill(np.inf)
        for part in partitions(n):
            if len(part) <= k:
                val = sum(np.linalg.norm(data[list(b)] - data[list(b)].mean(0))**2
                          for b in part)
                delta[len(part)] = min(delta[len(part)], val)
        expected = min(sizes[a] * sizes[b] / (sizes[a] + sizes[b])
                       * np.linalg.norm(centers[a] - centers[b])**2
                       for a, b in combinations(range(k), 2))
        np.testing.assert_allclose(delta[k], 0., atol=1.e-24)
        np.testing.assert_allclose(delta[k-1], expected)
        np.testing.assert_allclose(delta[1], np.linalg.norm(data)**2)
        count += 1
    return count


def gradient_tests(rng):
    # Untruncated interior of the partition chi_i = u_i^2 / |u^2|.
    worst = 0.
    for m in (1, 2, 3, 4, 11, 40):
        for _ in range(50):
            y = np.exp(rng.normal(size=m))
            g = y**2
            chi = g / np.linalg.norm(g)
            jac = (np.eye(m) - np.outer(chi, chi)) @ np.diag(2*y) / np.linalg.norm(g)
            ratio = np.linalg.norm(jac)**2 / np.sum((chi/y)**2)
            worst = max(worst, ratio)
            assert ratio <= 4 + 1.e-12
            assert np.sum((chi/y)**2) >= (1 - 1.e-12) / np.sum(y**2)
    return worst


def powers():
    # rho^l, rho^u, rho^-b. All error exponents must be positive
    # independently of the unspecified small positive beta.
    l, u, b = F(1, 2), F(3, 4), F(2, 5)
    for beta in (F(1, 10000), F(1, 3), F(9, 10)):
        estimates = [2*l, l*beta, (1-u)*beta, 1-l, u-l, l-b,
                     b/2, b, 3*b - 1, 1-b]
        assert min(estimates) >= min(beta/4, F(1, 10)) > 0


if __name__ == "__main__":
    rng = np.random.default_rng(9358)
    powers()
    print("Commuting distance examples", distance_tests(rng))
    print("Maximum squared gradient ratio", round(gradient_tests(rng), 8))
    print("Cutoff and resolvent power inequalities OK")
