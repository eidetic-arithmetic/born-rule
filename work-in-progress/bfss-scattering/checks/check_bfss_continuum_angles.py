"""Checks for the continuum coefficient, phase space, spin frames and spectrum."""
from math import factorial, gamma, isclose, pi, sqrt

import numpy as np
from scipy.special import eval_jacobi, roots_jacobi

c = 1/(16384*pi**4)
kappa2 = 16*pi**5


def kinematics(rng):
    def point(z, e):
        return np.r_[2*z-1, 2*sqrt(z*(1-z))*e]

    def w(z):
        return 256*(z*(1-z))**3.5

    for N in (2, 3, 4, 6, 17, 50):
        for m in range(1, N):
            for n in range(1, N):
                M, B = N-m, N-n
                z, y = m/N, n/N
                e, f = rng.normal(size=(2, 9))
                e /= np.linalg.norm(e)
                f /= np.linalg.norm(f)
                t = point(z, e)@point(y, f)
                p = sqrt(m*M*n*B)
                T = (m*B+n*M-2*p*(e@f))/N
                U = (m*n+M*B+2*p*(e@f))/N
                assert isclose(T*U, N*N*(1-t*t)/4, rel_tol=1.e-12)
                grid = kappa2/(4*(2*pi)**9)*p**3.5/(N**1.5*T*U)
                assert isclose(grid*N**(-4.5)*N/2,
                               c*sqrt(w(z)*w(y))/(1-t*t), rel_tol=1.e-12)
    for s in (1.e-5, .5, 4., 199.):
        density = (sqrt(s)/2)**7/(8*(2*pi)**9)
        assert isclose(density*4*kappa2*s/2, c*s**4.5, rel_tol=1.e-14)


def frames():
    # Restrict e to a two-plane, representing the two gammas with 8 copies.
    X, Z = (np.kron(A, np.eye(8)) for A in
            (np.array([[0, 1], [1, 0]]), np.diag([1, -1])))
    I = np.eye(16)
    for j in range(1, 32):
        z = j/32
        u, v = sqrt(z), sqrt(1-z)
        G = np.cos(j)*X+np.sin(j)*Z
        J = np.block([[u*I, v*G], [v*I, -u*G]])
        np.testing.assert_allclose(J.T@J, np.eye(32), atol=1.e-14)
        R = np.block([[(2*z-1)*I, 2*u*v*G], [2*u*v*G, (1-2*z)*I]])
        np.testing.assert_allclose(2*J[:16].T@J[:16], np.eye(32)+R, atol=1.e-14)
        assert isclose(np.linalg.det(J), 1, abs_tol=1.e-14)


def spectrum():
    # Integrate against the exact weight after absorbing the endpoint factor.
    for d in (8, 9):
        omega = 2*pi**(d/2)/gamma(d/2)
        b = (d-2)/2
        t, wt = roots_jacobi(36, b-1, b-1)
        for l in range(0, 44, 2):
            Y = eval_jacobi(l, b, b, t)/eval_jacobi(l, b, b, 1.)
            I = omega*(Y@wt)
            theory = omega*2**(2*b)*gamma(b)*gamma(b+1)*factorial(l)/factorial(l+d-2)
            assert isclose(I, theory, rel_tol=4.e-9)
            if d == 9:
                D = l+4
                inv = D*(D*D-1)*(D*D-4)*(D*D-9)
                assert isclose(c*theory*inv, 15*pi/512, rel_tol=1.e-14)
                if not l:
                    assert isclose(c*theory, pi/172032, rel_tol=1.e-14)


if __name__ == "__main__":
    kinematics(np.random.default_rng(35))
    frames()
    spectrum()
    print("Latitude normalization, covariant spin frames and 44 even harmonic tests passed")
