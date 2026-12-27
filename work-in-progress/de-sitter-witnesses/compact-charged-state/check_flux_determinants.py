"""Exact algebra for The Compact Charged State, §§621–632."""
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


if __name__ == "__main__":
    check_directions()
    check_cutoff()
    check_ghosts()
    check_reflection()
