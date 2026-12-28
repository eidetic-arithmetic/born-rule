"""Exact symbolic checks for The Volume Mode and the Lapse Constraint."""
import sympy as p

Q = p.Rational


def zero(x):
    assert p.simplify(x) == 0, x


def uniform():
    # Arbitrary two-jet in log r, plus the stationary internal potential.
    u, s, a, A, d, U = p.symbols('u s a A d U')
    mu = (4*a-A)/3
    F = U-2*a
    jet = lambda t: U+4*a*t+2*A*t**2
    L = (1+s)**2*(U-a-jet(-p.log(1+s)/2))
    zero(L.diff(s, 2).subs(s, 0)-3*mu)
    V = (1+s)**2*(d*F*u+p.exp(-d*u)*jet((d*u-p.log(1+s))/2))
    zero(V.diff(u).subs({s: 0, u: 0}))
    zero(V.diff(s, u).subs({s: 0, u: 0})-d*(3*mu-2*a))
    zero(-3*d**2/4+d*(d-1)/2+d*(d+2)/4)
    zero(Q(63, 2)-Q(49*4, 6)+Q(7, 6))
    assert Q(27, 7) < 4
    print("Isotropic jet, tensor trace source and kinetic threshold pass.")


def neck():
    N, v, beta, gamma = p.symbols('N v beta gamma', positive=True)
    # A shift in one external orthonormal spatial direction.
    block = p.Matrix([[beta**2, v*gamma**2/N**2],
                      [-v*beta**2, (1-v**2/N**2)*gamma**2]])
    zero(block.det()-(beta*gamma)**2)
    zero(p.trace(block)+2*beta*gamma-(beta+gamma)**2+v**2*gamma**2/N**2)
    X, Y = Q(61, 10), Q(11, 10)
    for a, z in [(Q(3, 20), Q(1, 60)), (Q(7, 50), Q(1, 75))]:
        zero(-21+a-3*z+27-3*X/2+X/2)
        zero(-2*(a-3*z)+Q(1, 5))
        assert 2*a/(3*Y) < Q(21, 200)/Y < 1
    print("Shift roots, background constraint and elliptic inverse sign pass.")


def tilt():
    D, E, y, sigma, eta = p.symbols("D E y sigma eta")
    I, J = D**2-E**2, -E**2
    law = -I/2+sigma*J/(2*y)+eta*(I-y)**2/(8*y)
    P = p.diff(law, E)
    L, delta = 1-eta*(I-y)/(2*y), sigma/y
    zero(P-(L-delta)*E)
    zero(-law.diff(D)-L*D)
    zero(E*(-law.diff(D))-D*P-delta*D*E)
    zero((delta/(L-delta)).subs({E: 0, D: p.sqrt(y)}).subs(
        {sigma: Q(21, 200), y: Q(11, 10)})-Q(21, 199))
    # The smearing identity is pointwise in each coordinate direction.
    x = p.Symbol("x")
    N, f = [p.Function(sym)(x) for sym in ("N", "f")]
    M = N*f
    zero(M*N.diff(x)-N*M.diff(x)+N**2*f.diff(x))
    norm = Q(4*24+12*4, 4*5*6*7)-Q(2, 5)**2
    zero(norm-Q(2, 175))
    zero(40*norm*Q(21, 199)-Q(48, 995))

    print("Legendre identities, surviving bracket and signed smearing pass.")


if __name__ == "__main__":
    uniform()
    neck()
    tilt()
