"""Exact certificates for Two Products with One Electric Integer."""
from math import comb, factorial

import sympy as p

Q = p.Rational
z, s, r, l, kappa, t, u = p.symbols("z s r l kappa t u")
coeff = [0, Q(1, 2), -Q(1, 40), Q(1, 420), Q(1, 10080), -Q(1, 960)]
x = 5


def ff(d, m):
    return factorial(d)//factorial(d-2*m) if 2*m <= d else 0


def product(m, e, h):
    return sum(comb(m, j)*ff(e, j)*ff(h, m-j)*z**j*s**(m-j)
               for j in range(m+1))


def value(e, h):
    return sum(c*product(m, e, h) for m, c in enumerate(coeff))


def multiplier(j):
    return 2*sum(m*coeff[m]*product(m-1, 4-j, 4+j) for m in range(1, 6))


A, B, C, D = map(multiplier, (3, 2, 1, 0))
P, PE, PI = value(4, 7), value(3, 7), value(4, 6)
V, h1, h3, h4 = p.symbols("V h1 h3 h4")
cH, cL = p.symbols("cH cL")
common = V+h1*r+h3*r**3+h4*r**4
solutions = [(p.Integer(1), cH), (Q(1, 2), cL)]


def zero(y):
    assert p.cancel(y) == 0, y


def positive(y, arg=l, at=40):
    # Coefficients in ascending powers of the distance to the left endpoint.
    result = []
    for poly in p.cancel(y).as_numer_denom():
        data = p.Poly(poly.subs(arg, t+at), t).all_coeffs()[::-1]
        assert data[0] > 0 and min(data) >= 0, (y, data)
        result.append(len(data)-1)
    return result


def isotropic(expr):
    return expr.subs({s: 1, z: r**2/100})


def derive(c):
    U = common+2*c*r**2
    a = r*U.diff(r)/4
    mu = (4*a-r*a.diff(r))/3
    return U, a, mu


def action():
    zero(PE-PI-6*C*s+3*B*z)
    zero(PE.diff(z)-3*A)
    zero(PE.diff(s)-21*C)
    zero(PI.diff(z)-6*B)
    zero(PI.diff(s)-15*D)
    zero(isotropic(PE)-12-48*r**2/125)
    zero(isotropic(PI)-54*Q(1, 7)-39*r**2/175+5961*r**4/350000)
    unknowns = [V, h1, h3, h4, cH, cL]
    eqs = []
    for R, c in solutions:
        U, a, mu = derive(c)
        for y in [isotropic(PE)-U+a-Q(5, 2), isotropic(PI)-U+Q(5, 2),
                  3*isotropic(B)*mu-2*isotropic(A)*a]:
            eqs.append(y.subs(r, R))
    M, rhs = p.linear_eq_to_matrix(eqs, unknowns)
    assert M.det()
    params = dict(zip(unknowns, M.inv()*rhs))
    for y in eqs:
        zero(y.subs(params))
    delta = (params[cL]-params[cH])/4
    zero(delta-Q(38026914218, 160648007625))
    assert Q(236, 1000) < delta < Q(237, 1000)
    for label in [cH, cL]:
        U, a, mu = derive(label)
        trial = {r: Q(1, 2), z: Q(1, 400), s: 1, **params}
        h = U+Q(5, 2)-(P-coeff[1]*product(1, 4, 7))-8*(label-cL)*r**4
        zero(h.subs(trial)-Q(7559893, 350000))
        assert 0 < mu.subs(trial) and 0 < (2*a/mu).subs(trial) < 1
    print("Unique action:", params)
    print("Trial density, pressure, ordinary period normalization and map pass.")
    return params


def spectral(R, c, params):
    # The flux variable is b=sqrt(x)*b_scaled in the matrices checked below.
    k = R**2/100
    base = {r: R, z: k, s: 1, **params}
    U, a, mu = derive(c)
    aa, bb, cc, dd, a, mu = [
        y.subs(base) for y in [A, B, C, D, a, mu]]
    assert min(aa, bb, cc, dd, a, mu) > 0
    b = 7*bb/aa
    q = 3*bb*b-12*cc
    f = 3*b*mu-14*a
    zero(f)
    M = bb*l+mu
    T = 3*M-6*aa*k
    Z = bb*T/aa
    zero(Z-3*bb**2*l/aa-2*x+12*cc)
    zero(2*a*M/(bb*mu)-6*k-T/aa)
    assert mu/aa > Q(1, 10) and mu/aa-2*k > Q(9, 100)
    assert (T/aa).subs(l, 40) > 1
    K0 = 7*q/2
    W0 = 7*(30*dd+7*x-6*bb*b*k+2*b*a)
    W1 = -3*bb*b**2+24*b*cc-30*dd
    assert W0 > K0 > 0
    # Independent homogeneous expansion via two block rescalings.
    # v is one plus the external conformal perturbation in Einstein frame.
    v = p.Symbol("v")
    potential = v**2*p.exp((7-2*b)*u)*(
        P.subs({s: p.exp(-2*u), z: k*p.exp(b*u)/v})
        -U.subs(params).subs(r, R*p.exp(b*u/2)/p.sqrt(v))
        -Q(5, 2)*p.exp(-14*u))
    at = {v: 1, u: 0}
    for i, j, expected in [(1, 0, 0), (0, 1, 0), (1, 1, -f),
                           (0, 2, -W0), (2, 0, 3*mu-6*aa*k)]:
        zero(potential.diff(v, i, u, j).subs(at)-expected)
    # Tensor and map-vector completions give two kinetic corrections.
    zero(aa*l**2/(2*M*T)+bb*l*mu/(2*M*(T/aa)*bb**2)-l/(2*Z))
    Qvec = p.Matrix([-2*x, q])
    K = p.diag(x*l, K0)-l/(2*Z)*Qvec*Qvec.T
    S = p.Matrix([[l**2*x, l*(2*b+7)*x],
                  [l*(2*b+7)*x, W0+l*W1]])+l**2/T*Qvec*Qvec.T
    zero(K.det()-6*x*cc*q*l*(l-7)/Z)
    degrees = [positive(y) for y in (K[0, 0], K.det(), (S-K)[0, 0], (S-K).det())]
    assert degrees == [[2, 1], [2, 1], [3, 1], [4, 1]]
    # Coexact vectors including Killing vectors.
    det = (cc*(kappa-12)+2*x)*kappa/bb-2*x*kappa/bb
    zero(det.subs(kappa, 12))
    assert 12+2*x/bb > 1
    positive(det-(cc*(kappa-12)+2*x)/bb-kappa+1, kappa, 21)
    speeds = [bb/aa, cc/bb, dd/cc,
              (24*bb*cc-15*bb**2*dd/cc)/(aa*q), 2*a/mu]
    zero(p.limit(S[1, 1]/(l*K[1, 1]), l, p.oo)-speeds[3])
    assert min(speeds) > Q(1, 8) and max(speeds) < Q(17, 20)
    # Kinetic Hessian restricted to spatial logarithmic scales.
    metric = p.Matrix([[-6*aa, -21*bb], [-21*bb, -42*cc]])
    zero(metric.det()+21*aa*q)
    assert metric*p.Matrix([-mu/(2*aa), 0]) == p.Matrix([3*mu, 7*a])
    print(c, "speeds squared", [round(float(i), 7) for i in speeds])
    print("Higuchi gap", float(mu/aa-2*k), "breathing", float(W0/K0))
    print("All shifted polynomial coefficients nonnegative, degrees", degrees)


if __name__ == "__main__":
    parameters = action()
    for rr, branch in solutions:
        spectral(rr, branch, parameters)
