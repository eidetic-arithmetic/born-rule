"""Finite tests of convex three-time propagation on labeled centers."""
from itertools import product
from math import log2

import numpy as np


def partitions(n):
    if n == 1:
        yield ((0,),)
        return
    for old in partitions(n-1):
        yield old+((n-1,),)
        for j in range(len(old)):
            yield old[:j]+(old[j]+(n-1,),)+old[j+1:]


def projection(n, groups):
    p = np.zeros((n, n))
    for g in groups:
        p[np.ix_(g, g)] = 1./len(g)
    return p


def convexity(rng):
    smallest = float("inf")
    for n in range(3, 7):
        groups = list(partitions(n))
        ps = np.stack([projection(n, g) for g in groups])
        np.testing.assert_allclose(ps @ ps, ps, atol=1.e-15)
        scales = np.array([.01 * (.01**(len(g)-1)) for g in groups])
        weights = np.exp(scales * rng.uniform(1., 2., len(groups)))

        def terms(x):
            return weights*np.sqrt(1.+np.sum((ps@x)**2, axis=(1, 2)))

        for _ in range(25):
            x, v = rng.normal(size=(2, n, 9))
            x[1] = x[0]
            x -= x.mean(axis=0)
            v -= v.mean(axis=0)
            a = terms(x)
            for j in np.where(a >= max(a) - 1.e-14)[0]:
                assert any(0 in g and 1 in g for g in groups[j])
            for sign, q in product((-1., 1.), (2., 2**(1./7))):
                y = (x + sign*(q-1)*v)/q
                z = (x + sign*(1/q-1)*v)*q
                np.testing.assert_allclose(q*y+z, (q+1)*x, atol=2.e-14)
                second = q*max(terms(y)) + max(terms(z)) - (q+1)*max(a)
                assert second >= -1.e-13
                smallest = min(smallest, second)
    return smallest


def slopes():
    for k in (1, 7, 13):
        q = 2**(1./k)
        t = q**np.arange(200)
        np.testing.assert_allclose(log2(t[k]), 1.)
        b = np.sqrt(1 + (2 + 1/t)**2)
        differences = (q*b[2:] - (q+1)*b[1:-1] + b[:-2])/(q-1)
        slopes = (q*b[1:] - b[:-1])/(q-1)
        np.testing.assert_allclose(np.diff(slopes), differences, atol=3.e-14)
        np.testing.assert_allclose(slopes[-1]-slopes[0], sum(differences),
                                   atol=3.e-12)


if __name__ == "__main__":
    rng = np.random.default_rng(91064)
    slopes()
    print("Smallest sampled three-time convex difference", convexity(rng))
    print("Collision grouping, telescoping and common dyadic times OK")
