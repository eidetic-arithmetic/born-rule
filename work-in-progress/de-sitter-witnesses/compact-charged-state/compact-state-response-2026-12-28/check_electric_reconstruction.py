"""Exact algebra checks for Electric Measurements on the Projected Gauss Space.

Run python3 -B check_electric_reconstruction.py with SymPy, NumPy and SciPy installed.
These examples exercise the identities. Operator domains and limits use the proofs.
"""
from sympy import I, Matrix, Rational as rat, diff, expand, symbols, zeros


def check_reconstruction():
    # The x direction occurs in both curvature and quartic potential. The y,z
    # directions have constant mutual curvature and a removable linear shift.
    x, y, z, r = symbols("x y z r", real=True)
    X = Matrix([x, y, z])
    conn = Matrix([0, x*x/2 + 3*x, 2*y])
    L = Matrix([[1, 2, -1], [2, 3, 1]])
    Q = Matrix([x*x, -2*x*x])
    q = Matrix([4, 0])
    A = Matrix([[3, 1, 0], [1, 4, 1], [0, 1, 3]])
    B = A*A + L.T*L
    assert B.is_positive_definite
    P_S = q-L*X-Q
    W = ((A*X).dot(A*X)+P_S.dot(P_S))/2
    W4, W3 = Q.dot(Q)/2, (L*X).dot(Q)
    F = conn.jacobian(X).T-conn.jacobian(X)
    assert F[0, 1] == x+3 and F[1, 2] == 2

    def at(expr, u):
        return expr.xreplace(dict(zip(X, u)))

    def grad(expr):
        return Matrix([diff(expr, a) for a in X])

    for u in map(Matrix, ([1, 2, 3], [-2, 0, 1], [0, 3, -2])):
        f = F*u
        g = f.jacobian(X)*u
        shift = r*f+r*r*g/2
        kinetic = shift.dot(shift)/2
        h_r = expand(at(W, X+r*u)+kinetic)
        slope = at(grad(W4), u).dot(X)+g.dot(f-at(f, zeros(3, 1)))/2
        scalar = at(W3, u)+g.dot(at(f, zeros(3, 1)))/2
        assert expand(h_r.coeff(r, 3)-slope-scalar) == 0
        assert expand(h_r.coeff(r, 4)-at(W4, u)-g.dot(g)/8) == 0
        Y = grad(W).dot(u)
        assert expand(at(Y, X+u)+at(Y, X-u)-2*Y
                      -6*(at(W3, u)+at(grad(W4), u).dot(X))) == 0
        if u[0] == 0:
            h = u[1]*(x*x/2+3*x)
            c = f-grad(h)
            assert c == Matrix([0, 2*u[2], -2*u[1]])
            assert expand(Y-(B*u).dot(X)-(L*u).dot(Q-q)) == 0
            assert expand(at(W, X+r*u)-W-r*Y-r*r*u.dot(B*u)/2) == 0

    def p(j, w):
        return (-I*diff(w, X[j])-conn[j]*w) if j < 3 else P_S[j-3]*w

    def ham(w):
        return expand((sum(p(j, p(j, w)) for j in range(5))+(A*X).dot(A*X)*w)/2)

    # Noncommuting differential operators tested on a variable polynomial.
    u = 1+x*y+I*y*z
    for i in range(3):
        force = -I*(ham(p(i, u))-p(i, ham(u)))
        for j in range(5):
            fij = F[i, j] if j < 3 else -diff(P_S[j-3], X[i])
            assert expand(p(i, p(j, u))-p(j, p(i, u))-I*fij*u) == 0
            force += (p(j, fij*u)+fij*p(j, u))/2
        assert expand(force-(A*A*X)[i]*u) == 0
    print("Affine curvature, translated Hamiltonian, closed directions and force identities.")


def check_two_points():
    first = lambda k: Matrix([k+1, k])/2
    fourth = lambda k: rat(3, 4)*(2*k*k+2*k+1)
    assert first(1) == (first(0)+first(2))/2
    assert fourth(1) != (fourth(0)+fourth(2))/2
    print("Distinct normal states with the same two-point kernel and different fourth moments.")


def check_window():
    from math import pi
    from fractions import Fraction as F
    import numpy as np
    from scipy.special import sici

    # Closed expression using the sine integral. Sample both signs over
    # eight decades. This is a numerical check of the analytic inequalities.
    x = np.geomspace(1.e-5, 1.e3, 5001)
    for a in (.001, .01, .1, .55, .99):
        g = 2/pi*(sici(x)[0]-sici(a*x)[0]-(np.cos(a*x)-np.cos(x))/x)
        assert np.max(np.abs(g)) <= 1+1.e-10
        assert np.min(4/(pi*x)+2*a*x/pi-(1-g)) >= -1.e-10
    # Weights at unit frequencies, exact arithmetic. At all odd multiples
    # of pi/2 the phases cancel separately in each pair.
    spectra = [{1: F(3, 8), 3: F(3, 8)},
               {2: F(2, 3), 4: F(2, 3)},
               {3: F(15, 16), 5: F(15, 16)}]
    for mu in spectra:
        assert sum(v/k for k, v in mu.items()) == F(1, 2)
        k, l = sorted(mu)
        assert l-k == 2 and mu[k] == mu[l]
    mix = {k: F(7, 12)*spectra[0].get(k, 0)+F(5, 12)*spectra[2].get(k, 0)
           for k in (1, 3, 5)}
    for mu in (mix, spectra[1]):
        assert sum(k*v for k, v in mu.items()) == 4
    assert sum(spectra[1].values())-sum(mix.values()) == F(11, 96)
    print("Separated sine multiplier sampled at 25,005 points and exact five-frequency pair.")


def check_packet():
    import numpy as np
    from scipy.fft import dst
    # phi = psi'' for a C-infinity bump in (1,2), odd continuation to R.
    # Evaluate on a half period longer than both test windows.
    n = 2**15
    t = 8.*np.arange(1, n)/n
    mask = (t > 1) & (t < 2)
    phi = np.zeros_like(t)
    x = t[mask]-1
    u = x*(1-x)
    phi[mask] = np.exp(-1/u)*((1-2*x)**2*(1/u**4-2/u**3)-2/u**2)
    a = dst(phi, type=1)/n
    w = np.pi*np.arange(1, n)/8.
    assert abs(sum(a/w)) < 5e-13
    assert abs(sum(a*w)) < 2e-8
    mass = sum(a)
    assert mass > .001
    for tau in (.15, .8, .997, 2.1, 4., 7.85):
        assert abs(a @ np.sin(w*tau)) < 1e-10
    positive = np.clip(a, 0, None)
    negative = np.clip(-a, 0, None)
    assert np.max(abs(dst(positive, type=1)/2 - dst(negative, type=1)/2 - phi)) < 1e-12
    print(f"Smooth hidden signal on 32,767 frequencies with sampled mass difference {mass:.7f}.")


if __name__ == "__main__":
    check_reconstruction()
    check_two_points()
    check_window()
    check_packet()
