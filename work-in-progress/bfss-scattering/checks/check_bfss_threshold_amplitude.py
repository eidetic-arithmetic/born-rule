"""Exact trace reconstruction and area normalization in the SU(2) amplitude."""
import sympy as sp

t = sp.symbols("t")


def trace_test():
    # Unit direct-pole coefficient, with arbitrary missing harmonics.
    p = sp.symbols("p:3")
    T = 1/(1-t) + sum(a*t**j for j, a in enumerate(p))
    D = lambda h: sp.cancel((1-t)**4*h-(1+t)**4*h.subs(t, -t))
    eq = sp.Poly(D(T), t).all_coeffs()
    sol = sp.solve(eq, p, dict=True)
    assert len(sol) == 1
    ans = T.subs(sol[0])
    assert sp.cancel(ans-(1+t)**3/(8*(1-t))) == 0
    assert sp.cancel(16*ans/(1+t)**4-2/(1-t*t)) == 0
    a, b, c, d = z = sp.symbols("a b c d")
    logpart = (1-t)**4*(a+b*t)-(1+t)**4*(c-d*t)
    assert sp.linsolve(sp.Poly(logpart, t).all_coeffs(), z) == {(0, 0, 0, 0)}


def constants():
    area = lambda n: 2*sp.pi**(sp.Rational(n+1, 2))/sp.gamma(sp.Rational(n+1, 2))
    omega = sp.sqrt(2)
    flux = 6*area(7)
    assert flux == sp.Rational(15, 16)*7*area(8)
    pole = -2*sp.pi*sp.I*sp.Rational(-1, 4)*flux/((2*sp.pi)**9*omega**3)
    assert sp.simplify(2*pole - sp.I/(256*sp.pi**4*omega**3)) == 0
    for l in range(17):
        poly = sp.Poly(sp.jacobi(l, 3, 3, t)*(1-t)**2*(1+t)**3, t)
        integral = sum(2*poly.nth(j)/(j+1) for j in range(0, poly.degree()+1, 2))
        exact = area(7)*integral/sp.binomial(l+3, 3)
        assert sp.simplify(exact-256*sp.pi**4*sp.factorial(l)/sp.factorial(l+6)) == 0
        if l % 2 == 0:
            both = sp.Poly(sp.jacobi(l, 3, 3, t)*(1-t*t)**2, t)
            assert integral == sum(2*both.nth(j)/(j+1)
                                   for j in range(0, both.degree()+1, 2))
    print("Unit trace pole, flux in dimensions 8 and 9, degrees 0 through 16 passed")


if __name__ == "__main__":
    trace_test()
    constants()
