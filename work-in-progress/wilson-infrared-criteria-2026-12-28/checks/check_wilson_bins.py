"""Finite identities for Wilson-bins, with exact rational exponent checks."""
from fractions import Fraction as Q
from itertools import product
from math import prod

import numpy as np


def secants(r):
    # Exact for all even polynomials of degree <= 2r.
    A = 2
    while True:
        x = Q(1, A*A)
        w = [prod(Q(x-k*k, j*j-k*k) for k in range(1, r+1) if k != j) / (A*j)
             for j in range(1, r+1)]
        if sum(map(abs, w)) <= Q(1, 2):
            break
        A *= 2
    for degree in range(1, r+1):
        assert sum(c*(A*j)**(2*degree-1) for j, c in enumerate(w, 1)) == 1
    # Extrapolation at zero through j equally spaced points.
    c = [prod(Q(-k, j-k) for k in range(1, r+1) if k != j)
         for j in range(1, r+1)]
    for d in range(r):
        assert sum(a*j**d for j, a in enumerate(c, 1)) == int(d == 0)


def powers(n, gamma):
    d = (3-gamma)/8
    h = 1+(3*n)//(4*d)
    assert 4*h*d > 3*n
    kappa = Q(1)
    for m in range(1, n+1):
        A = 10**m*h + 35
        old = kappa
        kappa = min(old/6, (3-gamma-d)/(A+2))
        assert 5*kappa < old
        r = 1+(d+3*n)//(2*kappa)
        assert (2*r+1)*kappa > d+3*n
        for k in range(1, m+1):
            assert 3*k+gamma*(m-k)-d-(A+1)*kappa > gamma*m


def replay(rng):
    # Use fractional powers of a positive transfer in its eigenbasis.
    L, b, u, v = 10., 2., .1, .93
    E = np.sort(rng.uniform(0., 1.3, size=8))
    E[0] = 0
    Z = np.exp(-L*E).sum()
    grid = list(product(range(3), range(2)))
    A = rng.normal(size=(len(grid), 8, 8))+1j*rng.normal(size=(len(grid), 8, 8))
    A = A/len(grid)**.5
    cols = np.exp(-(L-4*b)*E/4)
    X = np.vstack([cols[:, None]*a for a in A])
    XX = X@X.conj().T
    g = np.linalg.norm(XX)**2/Z
    pair = np.sum(abs(XX.reshape((6, 8, 6, 8)))**2, axis=(1, 3))/Z
    total = 0.
    for i, a in enumerate(A):
        for j, c in enumerate(A):
            block = a@c.conj().T
            z = np.sum(cols[:, None]**2 * cols[None, :]**2 * abs(block)**2)/Z
            np.testing.assert_allclose(pair[i, j], z, rtol=2.e-13)
            total += z
    np.testing.assert_allclose(g, total, rtol=2.e-13)
    same = np.array(grid)[:, None, :] == np.array(grid)[None, :, :]
    col = pair[same.any(axis=2)].sum()
    upper = 0.
    for j, count in enumerate((3, 2)):
        for p in range(count):
            idx = np.flatnonzero(np.array(grid)[:, j] == p)
            Y = np.vstack([count**.5*cols[:, None]*A[i] for i in idx])
            upper += np.linalg.norm(Y@Y.conj().T)**2/(count**2*Z)
    assert col <= upper+1.e-10

    # Retain arbitrary rows in bins. Count each destination once in each bin.
    R = W = 0.
    mask = rng.random(len(E)) < .62
    for k in range(6):
        lo, hi = .25*k, .25*(k+1)
        idx = (lo <= E) & (E < hi) & mask
        if not idx.any():
            continue
        dest = (lo+u <= E) & (E < hi+v)
        R += np.exp(-L*lo)*dest.sum()/Z
        W += np.sum(np.exp(-(L-2*b)*E[idx])[:, None] *
                    (abs(A[:, idx][:, :, dest])**2).sum(axis=0))/Z
    assert W**2 <= R*g+1.e-12


if __name__ == "__main__":
    for r in range(1, 19):
        secants(r)
        for gamma in (Q(1, 6), Q(2), Q(2999, 1000)):
            powers(r, gamma)
    gen = np.random.default_rng(38603)
    for _ in range(200):
        replay(gen)
    print("200 stack, collision and bin tests plus 18 exact interpolation orders passed")
