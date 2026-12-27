"""Exact algebra for The Compact Charged State, §§621–632 and 638–644."""
from math import comb

from sympy import Rational as Q, diff, exp, integrate, simplify, symbols


def check_directions():
    t, z, q, C, G, xi = symbols("t z q C G xi")
    v = exp(3*t)
    def direction(expr):
        return (diff(expr, t) + xi*diff(expr, z)).expand()
    def test(expr):
        return simplify((direction(direction(expr)) - 3*diff(expr, t)).subs(t, 0))
    for component in (1/v, z/v):
        assert simplify(test(component) + 6*direction(component).subs(t, 0)) == 0
    assert simplify(test(-G*v**3 + C*v - v*z**2 + q*z) -
                    (-54*G + 18*z**2 - 2*(xi+3*z)**2)) == 0
    print("Scale direction, electric displacement and affine source acceleration verified.")


def check_cutoff():
    x, r, b, y = symbols("x r b y", positive=True)
    # f'(x)=exp(-x)/x. x includes both the source and the explicit metric scale.
    # The operator (d_t+xi d_z)^2-3 d_t applied to the bare source gives -6 r.
    velocity = x*(r-2)
    acceleration = x*(-6*r - 4*r + 4 + 6)
    fp = exp(-x)/x
    response = simplify(exp(x)*(diff(fp, x)*velocity**2 + fp*acceleration))
    square = (15-10*x)/(1+x) - (1+x)*(r-(2*x-3)/(1+x))**2
    assert simplify(response - square) == 0
    assert simplify(response.subs(r, b/x) -
                    (6-4*x+(4-6/x)*b-(1/x+1/x**2)*b**2)) == 0
    assert integrate(y*(3-2*y)**2, (y, 0, Q(3, 2))) == Q(27, 16)
    assert 6-4*2+Q(27, 16) == -Q(5, 16)
    print("Physical time endpoint, tower square and uniform negative margin verified.")


def check_ghosts():
    c0, c1 = symbols("C0 C1")
    coexact = [c0, c1, c1, c0]
    positive = [v+(coexact[i-1] if i else 0) for i, v in enumerate(coexact)]
    full = positive.copy()
    full[0] += 1
    def complex_trace(level, traces):
        return sum((-1)**(level-i)*(level+1-i)*traces[i] for i in range(level+1))
    for j in range(4):
        level = 3-j
        harmonic = complex_trace(level, positive)
        assert harmonic == [c0, c1-c0, c0, 0][level]
        paired = complex_trace(level, full) + complex_trace(level-1, full)
        assert paired == coexact[level]+(-1)**level
    assert [sum((-1)**(i-k)*comb(4, k) for k in range(i+1)) for i in range(4)] == [1, 3, 3, 1]
    print("Ghost pairing and joint harmonic priming in all four degrees verified.")


def check_reflection():
    from itertools import combinations
    # Three-forms of an orthonormal seven-frame. A_j=* (e^j wedge).
    triples = tuple(combinations(range(7), 3))
    for k in range(7):
        signs = {I: 1 - 2*(k in I) for I in triples}
        for j in range(7):
            for I in triples:
                if j in I:
                    continue
                J = tuple(i for i in range(7) if i not in I and i != j)
                assert signs[I]*signs[J] == -1 + 2*(j == k)
    # Check the weighted Duhamel identity per spectral pair, before the
    # zero trace relation for the commutator of a scalar multiplier.
    a, d, s, t = symbols("a d s t", positive=True)
    integrand = exp(-t*a - (s-t)*(a+d))
    kernel = integrate((1-t/s)*integrand, (t, 0, s))
    left = -d*exp(-s*(a+d))
    comm = (exp(-s*(a+d)) - exp(-s*a))/s
    assert simplify(left - comm - d**2*kernel) == 0
    print("Internal reflection signs and weighted heat commutator verified.")


def check_electric_square():
    from sympy import I, Matrix, eye, zeros
    a, E, G, d, p, Ft, y, theta = symbols("a E G d p Ft y theta")
    # a=(xi-3z)/z, d=z n', p=z^2 n'' - d.
    full = -54*G + 18*E - 2*E*(a+6)**2 + (d+p)*a**2 - 6*d*a
    core = -54*(G+E) + 18*(G-E)*a - 3*(G+E)*a**2
    assert simplify(full.subs(d, -3*G-E+Ft/3) - core -
                    p*a**2 - Ft*(a**2-6*a)/3) == 0
    assert simplify(core.subs(a, 3*(G-E)/(G+E)) +
                    54*(G+E) - 27*(G-E)**2/(G+E)) == 0
    assert 53*2 > 9**2
    # Real electric gauge block and imaginary symmetric off-diagonal entries.
    L = Matrix([[2, -1], [1, 3], [-3, 1]])
    D = Matrix([[2, 1], [1, -2], [3, 0]])
    P = D.T*D
    Pi = D*P.inv()*D.T
    assert Pi**2 == Pi and Pi.T == Pi
    H = Matrix([[3, -1], [-1, -2]])
    B = I*y*L.T*D/Q(2)**Q(1, 2)
    S = H + y**2*L.T*(Pi/2-eye(3)/4)*L
    assert (H-y**2*L.T*L/4 - B*P.inv()*B.T - S).applyfunc(simplify) == zeros(2)
    f = S.det()
    g = f.expand().subs(y**2, theta)
    assert simplify(y**2*diff(diff(f, y)/f, y) - y*diff(f, y)/f -
                    4*y**4*diff(diff(g, theta)/g, theta).subs(theta, y**2)) == 0
    split = sum(y/(1+y**2)**j for j in range(1, 4))
    assert simplify(split + 1/(y*(1+y**2)**3) - 1/y) == 0
    assert simplify(sum(y/(1+y)**j for j in range(1, 7)) + (1+y)**-6 - 1) == 0
    print("Electric square, omitted action, indefinite Schur sign and resolvent splits verified.")


if __name__ == "__main__":
    check_directions()
    check_cutoff()
    check_ghosts()
    check_reflection()
    check_electric_square()
