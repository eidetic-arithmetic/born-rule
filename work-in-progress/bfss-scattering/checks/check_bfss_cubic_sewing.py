"""Normalization, spin and sewing checks for BFSS-Cubic-Sewing.md."""
import numpy as np
from numpy.testing import assert_allclose
from check_bfss_bulk_index import spin9_gamma

G = spin9_gamma()
I = np.eye(16)
J = G[7]@G[8]


def gamma(k):
    return np.einsum('i,ijk->jk', k, G)


def form(p):
    a, b, k = p
    return np.block([[2*a*I, np.sqrt(2)*gamma(k)],
                     [np.sqrt(2)*gamma(k), 2*b*I]])


def momenta():
    e = np.eye(9)
    z = e[0]+1j*e[1]
    p1 = (2, 0, z)
    p2 = (1, 0, -z)
    p3 = (3, 0, np.zeros(9))
    b = [form(p) for p in (p1, p2, p3)]
    assert_allclose(b[0]+b[1], b[2])
    assert all(np.linalg.matrix_rank(t) == 16 for t in b)
    assert np.linalg.matrix_rank(np.vstack(b)) == 24
    # Three assigned noncollinear null momenta with zero transfer length.
    p1, p2 = (1, .5, e[2]), (1, .5, -e[2])
    p3, p4 = (1, .5, e[2]+z), (1, .5, -e[2]-z)
    b = [form(p) for p in (p1, p2, p3, p4)]
    assert_allclose(b[0]+b[1], b[2]+b[3])
    assert np.linalg.matrix_rank(np.vstack(b)) == 32
    q = (0, 0, -z)
    assert np.linalg.matrix_rank(form(q)) == 16
    assert_allclose(b[0]-b[2], form(q))
    dot = lambda u, v: u[2]@v[2]-u[0]*v[1]-u[1]*v[0]
    assert dot(q, q) == dot(q, p1) == dot(q, p2) == 0
    assert 4*dot(p1, p2)**2 == 4**2


def checks():
    w = 32*np.pi**4/105
    kappa = 4*np.pi**2.5
    W = np.linalg.eigh(1j*J)[1][:, :8]
    rng = np.random.default_rng(77)
    worst = 0.
    for m in range(2, 22):
        for a in range(1, m):
            b = m-a
            mu = a*b/m
            coeff = np.sqrt(3780)*m**.25*(a*b)**.75
            left = coeff*np.sqrt(w)/(12*np.sqrt(2)*(2*np.pi)**4.5)
            right = mu**2.25*2*kappa*m**3/((2*np.pi)**5*np.sqrt(8*a*b*m)*a*b)
            assert_allclose(left, right, rtol=1.e-14)
            assert_allclose(m**3/(a*b)*(a/m)**2*mu/a**2, 1)
            c = rng.integers(1, m)
            d = m-c
            n, v = rng.normal(size=(2, 9))
            n[7:] = v[7:] = 0
            n, v = n/np.linalg.norm(n), v/np.linalg.norm(v)
            A, B = np.sqrt(b*d)/m, np.sqrt(a*c)/m
            U = W.conj().T@gamma(v)@gamma(n)@W
            assert_allclose(np.linalg.det(U), 1, atol=1.e-14)
            expected = ((a*c+b*d+2*np.sqrt(a*b*c*d)*(n@v))/m**2)**4
            val = np.linalg.det(A*np.eye(8)+B*U)
            worst = max(worst, abs(val-expected))
    assert worst < 2.e-14
    return worst


if __name__ == '__main__':
    momenta()
    print("Cubic normalization and 210 crossing tests, max determinant error", checks())
