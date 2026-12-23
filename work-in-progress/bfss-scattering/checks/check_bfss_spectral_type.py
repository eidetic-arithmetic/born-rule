"""Finite algebra checks for the dilation and spectral-type arguments."""
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.linalg import expm


def matrices(rng):
    n = 9
    eye = np.eye(n)

    def hermitian():
        raw = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return (raw + raw.conj().T) / (2*n**.5)

    q, a = hermitian(), hermitian()
    gen = 1j * a

    def derivative(x):
        return x @ gen - gen @ x

    bq = derivative(q)
    m = (q - bq) / 3
    h = q @ q
    bh = 2*h - 3*(q @ m + m @ q)
    np.testing.assert_allclose(derivative(h), bh, atol=2.e-14)
    k = np.linalg.inv(h + eye)
    np.testing.assert_allclose(derivative(k), -k @ bh @ k, atol=2.e-14)
    zp, zm = [np.linalg.inv(q-z*eye) for z in (1j, -1j)]
    np.testing.assert_allclose((-zp@bq@zp+zm@bq@zm)/(2j),
                               -k@bh@k, atol=2.e-14)
    u = rng.normal(size=n) + 1j * rng.normal(size=n)
    lam = .8
    v, w = [(u+s*q@u/lam)/2 for s in (1, -1)]
    form = lambda x: np.vdot(x, bq@x)
    np.testing.assert_allclose(np.vdot(u, bh@u), 2*lam*(form(v)-form(w)))
    t = 1.e-5
    moved = lambda t: expm(-t*gen) @ k @ expm(t*gen)
    assert np.linalg.norm((moved(t)-moved(-t))/(2*t) + k @ bh @ k) < 2.e-8
    # Regularized resolvent commutator for the bounded operator.
    f = derivative(k)
    smoothing = f + .01*hermitian()
    eps = .02
    r = np.linalg.inv(k - (.4+.15j)*eye - 1j*eps*smoothing)
    np.testing.assert_allclose(derivative(r),
                               -r@(f - 1j*eps*derivative(smoothing))@r,
                               atol=5.e-13)


def thresholds():
    levels = [(0, 1, 4, 8), (0, 2, 7), (0, 5, 8)]
    total = {sum(pair) for pair in product(*levels)}

    def dist(x, s):
        return x - max(v for v in s if v <= x)

    count = 0
    for energies in product(range(19), repeat=3):
        for center in (0, 1, 3):
            assert center + sum(dist(e, s) for e, s in zip(energies, levels)) >= \
                dist(center + sum(energies), total)
            count += 1
    assert 1-2*Fraction(2, 5) == Fraction(2, 5)/2
    return count


if __name__ == "__main__":
    rng = np.random.default_rng(39110)
    for _ in range(16):
        matrices(rng)
    print("16 charge splits, inverse derivatives and regularized commutators OK")
    print("Product threshold inequalities", thresholds())
