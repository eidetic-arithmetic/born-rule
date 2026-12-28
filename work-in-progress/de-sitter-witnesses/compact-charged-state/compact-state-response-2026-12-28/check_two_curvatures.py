"""Exact checks for Two Curvatures Behind the Same Transverse Response."""
import sympy as p

Q = p.Rational
l, y, o, x, a, z, s, P, h, u = p.symbols("l y o x a z s P h u", positive=True)
mu = 2*a/3
m = l+mu
T = 3*l+2*x-12
Bx = 7*x/3-6
d = p.Matrix([p.sqrt(x-y), p.sqrt(y)])
q = p.Matrix([-2*d[0], -2*d[1], 9])
K0 = p.diag(l, l, Q(63, 2))
K = K0-l/(2*T)*q*q.T
M = p.Matrix([[l, 0, 12*d[0]], [0, l, 12*d[1]],
              [2*l*d[0]/3, 2*l*d[1]/3, l+2*Bx]])
S0 = p.Matrix([[l**2, 0, 21*l*d[0]], [0, l**2, 21*l*d[1]],
               [21*l*d[0], 21*l*d[1], 63*Bx-9*l]])
S = S0+l*l/T*q*q.T


def zero(f):
    assert p.cancel(f) == 0, f


def zero_matrix(f):
    for v in f:
        zero(v)


def expansion():
    # Four independent diagonal eigenvalues suffice for the two invariant traces.
    v = p.symbols("v:4")
    measure = p.prod(1+s*r/2-s*s*r*r/8 for r in v)
    root = [1-s*r/2+3*s*s*r*r/8 for r in v]
    e2 = sum(u*r for i, u in enumerate(root) for r in root[:i])
    f = p.expand(measure*(1-e2/3))
    zero(f.coeff(s, 1))
    zero(f.coeff(s, 2)+(sum(r*r for r in v)-sum(v)**2)/12)
    V = (27-3*x/2)*p.exp(-7*s)-21*p.exp(-9*s)+x*p.exp(-21*s)/2
    for i, value in enumerate([6-x, 0, 63*Bx]):
        zero(V.diff(s, i).subs(s, 0)-value)
    # Derivative terms in internal curvature of block diagonal metric.
    raw = -69*P**2+3*h*P+((h-28*P)**2-(u-14*P*h+196*P**2))/8
    zero(raw-((h*h-u)/8-9*h*P/4+9*P**2/2))
    print("Map expansion, volume potential and internal derivatives pass.")


def completion():
    zero((3*m-6*z-T).subs(z, (6-x+a)/3))
    # Tensor/Proca separation in the bilinear Fierz-Pauli expression.
    zero(l*(u+mu/m*P)**2+mu*(u+(mu/m-1)*P)**2-m*u*u-l*mu/m*P**2)
    zero((l*mu/(8*m)*12*z-a*l/2+l*mu*T/(4*m)).subs(z, (6-x+a)/3))
    zero(l*mu/(4*m*T)+l*l/(4*m*T)-l/(4*T))
    zero_matrix(K*M-S)
    zero_matrix(q.T*M+2*l*q.T-p.Matrix([[0, 0, 9*T]]))
    basis = p.Matrix([[d[0]/p.sqrt(x), 0], [d[1]/p.sqrt(x), 0], [0, 1]])
    reduced = (basis.T*K*basis).applyfunc(p.simplify)
    zero(reduced[0, 0]-l*(3*l-12)/T)
    zero(reduced.det()-54*l*(l-7)/T)
    zero((M-s*p.eye(3)).det()-(l-s)*((l-s)*(l+2*Bx-s)-8*l*x))
    print("All harmonics: Proca mass, scalar kinetic action and physical masses pass.")


def example():
    X, k = Q(13, 2), Q(1, 6)
    for c, tau, expected in [(1, 1, Q(2, 3)), (Q(3, 2), Q(1, 2), Q(1, 2))]:
        zero(3*tau*k-(6-X+c*tau))
        zero(2*c*tau/3-expected)
        zero(expected-2*tau*k-Q(1, 3))
    test = p.expand(((l+Bx-2)**2-Bx**2-8*x*l).subs({x: X, l: s+40}))
    zero(test-(s*s+Q(127, 3)*s+Q(182, 3)))
    zero(27-X-Q(41, 2))
    zero((l-12+2*x)*l-2*x*l-l*(l-12))
    print("Trial calibration and both product mass gaps pass.")


def flux_repair():
    sigma, eta = p.symbols("sigma eta", positive=True)
    e = p.Matrix([0, 1/p.sqrt(y), 0])
    v = e+q/T
    r = p.Matrix([0, l, 7*p.sqrt(y)])
    h = 2*sigma*m/mu
    t = T-h
    zero(t-(3*(1-sigma/a)*l+2*(x-6-sigma)))
    # Cauchy--Schwarz losses calculated from actual inverse images.
    D = 3*l-10*x-36
    w = p.Matrix([16*p.sqrt(y)*p.sqrt(x-y)/(l*D), (D+16*y)/(l*D),
                  -4*p.sqrt(y)/(3*D)])
    zero_matrix(K*e/l-v)
    zero_matrix(S*w-r)
    zero(v.dot(e)/l-(T-2*y)/(l*y*T))
    zero(r.dot(w)-1-20*y/(3*D))
    # Independent completion of the vector square.
    corrected = K-l*mu/(2*m)*((q+h*e)*(q+h*e).T/t-q*q.T/T+h*e*e.T)
    K1, S1 = K-l*sigma*T/t*v*v.T, S-eta*r*r.T
    zero_matrix(corrected-K1)
    J = p.diag(1/p.sqrt(l), 1/p.sqrt(l), 1)
    leading = lambda mat: mat.applyfunc(lambda c: p.limit(c, l, p.oo))
    zero_matrix(leading(J*K1*J)-p.diag(1, 1-sigma/(y*(1-sigma/a)), 18))
    zero_matrix(leading(J*S1*J/l)-p.diag(1, 1-eta, 18))
    X, Y, k = Q(61, 10), Q(11, 10), Q(1, 60)
    A, B, sig, et = Q(3, 20), Q(7, 40), Q(21, 200), Q(1, 2)
    zero(27-X-Q(209, 10))
    zero(9*(B-A)-Q(9, 40))
    zero(1-sig/Y-Q(199, 220))
    zero((63*Bx-49*et*Y).subs(x, X)-Q(1967, 4))
    zero(((l+Bx-2)**2-Bx**2-8*x*l).subs({x: X, l: s+40})
         -(s*s+Q(131, 3)*s+Q(1766, 15)))
    for c, tau, cv, cs in [(A, 1, Q(9, 10), Q(11, 15)),
                            (B, Q(4, 5), Q(3, 4), Q(55, 68))]:
        params = {x: X, y: Y, sigma: sig, eta: et, a: c*tau}
        zero(3*k*tau-(6-X+c*tau))
        zero(2*c*tau/3-2*k*tau-Q(1, 15))
        zero(t.subs(params)-cv*l+Q(1, 100))
        zero((1-et)/(1-sig/(Y*(1-sig/(c*tau))))-cs)
        assert 0 < cv <= 1 and 0 < cs <= 1
        lossK = (Q(21, 55)*t*y-sigma*(T-2*y)).subs(params)
        lossS = (Q(91, 138)*3*D-eta*(3*D+20*y)).subs(params)
        frozen = 3*(1-sig/c)*l-6*k
        for poly in [lossK, lossS, (Y-sig)*frozen-3*sig**2*l/c]:
            coeff = p.Poly(poly.subs(l, s+40), s).all_coeffs()
            assert min(coeff) >= 0 and max(coeff) > 0
    print("Flux repair: both products, inverse images, uniform gaps and speeds pass.")


if __name__ == "__main__":
    expansion()
    completion()
    example()
    flux_repair()
