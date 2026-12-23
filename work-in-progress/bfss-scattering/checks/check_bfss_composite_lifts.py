"""Product Hardy localization and block gap estimates."""
import numpy as np
import sympy as sp


def hardy():
    x, y, c = sp.symbols('x y c', positive=True)
    r2 = x**2+y**2
    z = (x**4+y**4)/r2**2
    costs = 0
    gains = 0
    for v in [x, y]:
        h = v**2/(x**4+y**4)**sp.Rational(1, 2)
        costs += (h.diff(x)**2+h.diff(y)**2)/2
        gains += c*h**2/v**2
    assert sp.cancel(costs*r2 - (1-z)/z**2) == 0
    assert sp.cancel((gains-costs)*r2 - c - (1-z)*(c*z-1)/z**2) == 0


def gap(rng):
    for n in range(2, 15):
        for k in range(1, n):
            left = -rng.uniform(.3, 1., k)
            right = rng.uniform(.2, 1., n-k)
            h = np.diag(np.r_[left, right])
            gap = right.min()-left.max()
            y = rng.normal(size=(4, n, n))+1j*rng.normal(size=(4, n, n))
            y = (y+y.conj().transpose(0, 2, 1))/2
            truncated = y.copy()
            truncated[:, :k, k:] = 0
            truncated[:, k:, :k] = 0
            assert gap*np.linalg.norm(y-truncated) <= np.linalg.norm(h@y-y@h)*(1+1e-13)


if __name__ == "__main__":
    hardy()
    gap(np.random.default_rng(375))
    assert sp.Rational(1, 2)-sp.Rational(13, 20) == -sp.Rational(3, 20)
    print("Product localization and 91 block gap tests passed")
