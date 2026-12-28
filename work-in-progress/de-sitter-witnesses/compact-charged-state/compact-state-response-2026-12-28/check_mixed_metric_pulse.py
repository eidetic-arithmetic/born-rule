"""Independent component checks for One Mixed Metric Pulse for the Missing Pressure.

Run with python3 -B check_mixed_metric_pulse.py. Uses Lorentzian product
coordinates, rational jets and differential forms with increasing indices.
"""
from math import cosh, pi, sqrt
from sympy import Rational as Q, symbols, diff, cancel, expand, prod, Function

coords = symbols("t x y z a b c d e f g")
t, x, y, z, a, b, c, *_ = coords
Y = tuple(range(4, 11))
EXT = tuple(range(4))
sign = [-1] + [1]*10


def cleaned(terms):
    out = {}
    for indices, coef in terms:
        if not coef or len(indices) != len(set(indices)):
            continue
        parity = sum(j > k for n, j in enumerate(indices) for k in indices[n+1:])
        key = tuple(sorted(indices))
        out[key] = out.get(key, 0) + (-1)**parity * coef
    return {idx: q for idx, val in out.items() if (q := cancel(val)) != 0}


def wedge(f, g):
    return cleaned((i+j, u*v) for i, u in f.items() for j, v in g.items())


def d(f):
    return cleaned(((k,)+i, diff(u, coords[k]))
                   for i, u in f.items() for k in range(11) if k not in i)


def delta(f):
    return cleaned((i[:j]+i[j+1:], -(-1)**j*sign[k]*diff(u, coords[k]))
                   for i, u in f.items() for j, k in enumerate(i))


def star7(f):
    assert all(set(i) <= set(Y) for i in f)
    return {tuple(k for k in Y if k not in i):
            (-1)**sum(k-4-j for j, k in enumerate(i))*u for i, u in f.items()}


def scale(q, f):
    return {i: cancel(q*u) for i, u in f.items()}


def add(*forms):
    return cleaned(pair for f in forms for pair in f.items())


def check_maxwell():
    # Flat factor metrics but nonconstant warp and kinetic coefficient.
    w, Z, B = 1+a*a+b*b, 1+c*c, Q(13, 7)
    b_field = B/(Z*w**2)
    v = delta({(0, 1): t**4*x*y, (2, 3): t*z**3*x})
    u = scale(w*Z, delta({(4, 5): a**3*b, (5, 6): a*c**3}))
    alpha = scale(1/Z, delta(star7(u)))
    Lu = star7(scale(w*Z, d(alpha)))
    Dv = delta(d(v))
    assert not delta(v) and not delta(scale(1/(w*Z), u))
    assert not delta(scale(1/(w*Z), Lu)) and Lu and Dv
    mixed = add(wedge(Dv, u), wedge(v, Lu))
    dg = scale(-B, d(wedge(v, alpha)))
    assert not d(dg)
    # Direct coordinate derivative of sqrt(|g|) Z G^{i1...i7}.
    # Diagonal inverse entries are sign[k]/w for k<4, one otherwise.
    # Cross inverse derivative is -sign[mu]*H[mu,i], with zero trace.
    metric_terms = []
    for (mu, i), value in mixed.items():
        assert mu in EXT and i in Y
        metric_terms.append((Y[:i-4]+(mu,)+Y[i-3:],
                             -sign[mu]*value*b_field*Z*w**2))
    raised = cleaned([(idx, Z*w**2*val*prod(sign[k]/w for k in idx if k < 4))
                      for idx, val in dg.items()] + metric_terms)
    divergence = cleaned((idx[:j]+idx[j+1:], (-1)**j*diff(val, coords[k]))
                         for idx, val in raised.items() for j, k in enumerate(idx))
    assert not divergence and raised
    assert {sum(i < 4 for i in idx) for idx in raised} == {1, 2}
    # Wrong sign or frozen field fails on these same jets.
    bad = cleaned(metric_terms)
    assert cleaned((idx[:j]+idx[j+1:], (-1)**j*diff(val, coords[k]))
                   for idx, val in bad.items() for j, k in enumerate(idx))
    print("Warped Maxwell divergence, Bianchi and both degrees pass. Frozen field fails.")


def check_ward():
    X, PX, UE, UB, J = symbols("X PX UE UB J")
    q9 = -5*(X+UE+UB) - (PX+7*UE+UB) - 9*J
    assert expand(q9 - (X-PX-6*X-9*J-6*UB-12*UE)) == 0
    # Vary a fixed-frame mixed endomorphism under a triangular change
    # of basis. The retained internal residual is zero.
    from sympy import eye, diag
    rho, h = symbols("rho h")
    S = diag(-rho, -2*rho)
    A = eye(2)
    A[0, 1] = h
    assert (A.inv()*S*A)[0, 1] == rho*h
    print("Full pressure factor 9 and signed frame response pass.")


def check_tube():
    s = symbols("s")
    m = Function("m")(s)
    weight = 3*(1-s)**2
    radial = -s/weight*diff(weight*4*(1-s)*diff(m, s), s)
    assert cancel(radial-12*s*diff(m, s)+4*s*(1-s)*diff(m, s, 2)) == 0
    assert [4*(1-Q(j, 16))**3 for j in (15, 13)] == [Q(1, 1024), Q(27, 1024)]
    # Phase action of A^m times the fourth power of the cycle on axis 1.
    phases = {(Q(m, 5)+Q(j, 2)) % 1 for m in range(5) for j in range(2)}
    assert phases == {Q(i, 10) for i in range(10)}
    # The mean of (1-(14+Y)/16)^3 uses E(Y^2)=1/9 and zero odd moments.
    mass = 4*(8+6*Q(1, 9))/16**3
    assert mass == Q(13, 1536)
    k = 1/3
    bound = cosh(2*sqrt(k))/sqrt(k)*10*sqrt(2)/(2*pi)*(16+10*sqrt(k)+6*k+352)/(6*k)
    assert 1277 < bound < 1278
    print("Detector mass fraction", mass, "mixed norm upper bound", bound)


if __name__ == "__main__":
    check_maxwell()
    check_ward()
    check_tube()
