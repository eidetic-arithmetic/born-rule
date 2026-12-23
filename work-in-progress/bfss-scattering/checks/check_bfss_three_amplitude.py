"""Exact tests of the two-trace reconstruction and mixed-mass Einstein coefficient."""
import sympy as sp
from scipy.integrate import quad

x = sp.symbols('x')


def equations(degree):
    a = sp.symbols(f"a:{degree+1}")
    b = sp.symbols(f"b:{degree+1}")
    poly = lambda coeff: sum(z*x**j for j, z in enumerate(coeff))
    eq = sp.Poly((1-x)**4*poly(a)-(1+x)**4*poly(b), x)
    matrix = sp.linear_eq_to_matrix(eq.all_coeffs(), (*a, *b))[0]
    ker = matrix.nullspace()
    if degree < 4:
        assert not ker
    else:
        assert len(ker) == 1
        assert sp.expand(poly(ker[0][:5])-(1+x)**4) == 0
        assert sp.expand(poly(ker[0][5:])-(1-x)**4) == 0


def normalization():
    # Independent matching through the trace and the 1+2 longitudinal rule.
    a = -sp.Rational(5, 4)
    residue = sp.sqrt(6)/(589824*sp.pi**4)
    trace_to_scalar = sp.simplify((1-a)*residue/((1+a)/2)**4)
    mu = sp.Rational(2, 3)
    kappa_squared = 16*sp.pi**5
    s, t, u = 3, -2*mu*(1-x), -(5+4*x)/3
    assert sp.expand(s+t+u) == 0
    tree = mu**sp.Rational(9, 2)*kappa_squared*s**3/(8*(2*sp.pi)**9*t*u)
    assert sp.cancel(tree*(1-x)*(5+4*x)-trace_to_scalar) == 0
    assert trace_to_scalar == sp.sqrt(6)/(64*sp.pi**4)


def ratios():
    for l in range(32):
        # Scale out 2^l from the two integrals.
        den = lambda t: (1-t)**2*(1+t)**3*((1+t)/2)**l
        num = lambda t: den(t)*((1-t)/(1.25-t))**(l+1)
        integrate = lambda f: quad(f, -1., 1., epsabs=1e-24, epsrel=1e-10)[0]
        r = integrate(num)/integrate(den)
        assert 0 < r <= (8/9)**(l+1)
        assert 1+(-1)**l*r > 0


if __name__ == "__main__":
    for m in range(5):
        equations(m)
    normalization()
    ratios()
    print("Ward nullities through degree 4, mixed-mass tree and 32 partial waves passed")
