"""Null spinor and multipole checks."""
import numpy as np
from numpy.testing import assert_allclose as close
from check_bfss_bulk_index import spin9_gamma


def labels():
    rng = np.random.default_rng(312)
    matrices = spin9_gamma()
    gamma = lambda z: np.einsum('i,ijk->jk', z, matrices)
    for _ in range(72):
        e, f, a = np.linalg.qr(rng.normal(size=(9, 3)))[0].T
        z = e+1j*f
        g = gamma(z)
        L = np.linalg.svd(g)[0][:, :8]
        close(L.T@L, 0, atol=1.e-13)
        close(g@L, 0, atol=1.e-13)
        xi = e+rng.normal()*f+rng.normal()*a
        K = L.T@gamma(a)@gamma(xi)@L
        close(K.T+K, 0, atol=1.e-13)
        assert np.linalg.matrix_rank(K) == 8


def exponents():
    for l in range(50):
        for t in [l, -7-l]:
            assert t*(t+7) == l*(l+7)
            assert 2*t+7 != 0
    for b in range(5):
        for n in range(1, 10):
            l = 2+b-n
            if l < 2:
                continue
            assert n <= 4 and n+1 <= 9 and n+1 < 9
            assert -9+n-b == -7-l
            assert -9+(n+1)-b == -7-(l-1)
            assert -7-2*(l-1)-2 == -7-2*l


if __name__ == "__main__":
    labels()
    exponents()
    print("72 nondegenerate eight-label skew forms and all four correction levels passed")
