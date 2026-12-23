"""Complex transfer geometry, spin characters and numerator degrees."""
from itertools import product

import numpy as np
from numpy.testing import assert_allclose

from check_bfss_bulk_index import spin9_gamma


def transfer_geometry():
    G = spin9_gamma()
    gamma = lambda x: np.einsum("i,ijk->jk", x, G)
    eye = np.eye(16)
    for t in [-.94, -.8, -.5, -.1, 0., .3, .7, .99]:
        n = np.eye(9)[0]
        m = t*n+np.sqrt(1-t*t)*np.eye(9)[1]
        z = (m+n)/(1+t)+1j*np.sqrt((1-t)/(1+t))*np.eye(9)[2]
        assert_allclose([z@z, (z-m)@(z-m), (z-n)@(z-n)], [1., 0., 0.], atol=1.e-13)
        left, right = gamma(m)@gamma(z), gamma(z)@gamma(n)
        # Null transfer on each edge makes its generator product unipotent.
        for A in (left, right):
            assert_allclose((A-eye)@(A-eye), np.zeros_like(A), atol=1.e-13)
        assert_allclose(left@right, gamma(m)@gamma(n), atol=1.e-13)
        # Character of eight simultaneous plane rotations on the spin lift.
        half = np.arccos(t)/2
        chars = np.array([np.exp(1j*half*sum(s)) for s in product((-1, 1), repeat=8)])
        parity = np.array([np.prod(s) for s in product((-1, 1), repeat=8)])
        assert_allclose([chars.mean(), (parity*chars).mean()],
                        [((1+t)/2)**4, ((1-t)/2)**4], atol=1.e-14)


def division():
    import sympy as s
    t, A, B, D = s.symbols("t A B D")
    a, b, d = (2+D-A)/2, (2+D-B)/2, 1+D
    count = 0
    for i, j, k, l in product(range(5), repeat=4):
        if i+j+k+l > 4:
            continue
        F = t**i*a**j*b**k*d**l
        rest = F
        for y in (A, B, D):
            next_term = rest.subs(y, 0)
            Q = s.Poly(s.expand(rest-next_term), t, A, B, D).exquo(s.Poly(y, t, A, B, D))
            assert Q.total_degree() <= 3
            rest = next_term
        assert rest == t**i
        count += 1
    assert count == 70
    print("Scalar monomials divided", count)


if __name__ == "__main__":
    transfer_geometry()
    division()
    print("Complex unit quadric, spin transport and both spin characters passed")
