"""Controls for Can Internal Forces Fix the Pressure? (Python 3, stdlib).

The identities and interpolation checks are exact. Only the last cost
illustration uses floating point. These are finite checks, not proofs of
the uniqueness or resolution theorems.
"""

from fractions import Fraction as F
from math import atanh, comb, cosh, pi, prod, cos


def trace_and_transport():
    """Independent contractions of the blocks, Ward identity and hidden mode."""
    for t in range(1, 20):
        w, dw, a, da = F(t, 5), F(13-t, 4), F(t-4, 3), F(-t, 7)
        pressure = [F(t-i*i, i+1) for i in range(7)]
        p, dp = pressure[0], F(2*t+1, 5)
        full = sum(pressure)-4*a
        retained = [v-full/9 for v in pressure]
        n = [v+sum(retained)/2 for v in retained]
        assert n == [v+2*a for v in pressure]
        assert -a-full/9 == a-sum(n)/9
        assert a-sum(pressure) == 15*a-sum(n)
        force = dp+2*(p+a)*dw/w
        assert 2*(dw*a+w*da) == 2*dw*n[0]+w*(dp+2*da)-w*force
        b, c = F(-7, 11), F(3, 2)
        a, p = b/(3*w**4)+c/w, b/(3*w**4)-2*c/w
        dp = (-4*b/(3*w**5)+2*c/w**2)*dw
        assert p+2*a == b/w**4 and dp+2*(p+a)*dw/w == 0
        assert w*(p+a) == 2*b/(3*w**3)-c


def coefficients(nodes, k):
    """Weights extracting [z^k] via multiplication of Lagrange factors."""
    weights = []
    for x in nodes:
        poly = [F(1)]
        for y in nodes:
            if x == y:
                continue
            poly = [(-y*u+v)/(x-y) for u, v in zip(poly+[0], [0]+poly)]
        weights.append(poly[k])
    return weights


def evaluate(poly, z):
    x = F(0)
    for c in reversed(poly):
        x = c+z*x
    return x


def anchors():
    """Test extrapolation including unidentified displacement and metric trace."""
    for d in (2, 3, 5, 8):
        degree = 4*d-2
        nodes = [F(i+1, degree+1) for i in range(degree+1)]
        i0, i6 = coefficients(nodes, 0), coefficients(nodes, 6)
        for k in range(degree+1):
            assert sum(v*z**k for v, z in zip(i0, nodes)) == (k == 0)
            assert sum(v*z**k for v, z in zip(i6, nodes)) == (k == 6)
        for e in (F(0), F(2, 3), F(-7, 5)):
            b, a0, c0, c1 = F(-6, 7), F(7, 3), F(13, 11), F(5, 8)
            u, v = F(-42, 5), F(13, 3)
            external = -(u+v)*e**2
            electric_internal = -u*e**2
            assert electric_internal-external == e**2*v
            blade = [int(i < 4) for i in range(7)]
            j6 = sum((u+v*p)*(p-F(4, 7)) for p in blade)
            assert j6 == F(12, 7)*v
            other = [0 if k <= 6 else F((-1)**k, k+1) for k in range(degree+1)]
            m = [a0-b*c0/3+(electric_internal-external-2*b/3)*c1*z**6
                 + evaluate(other, z) for z in nodes]
            j = [j6*z**6+3*evaluate(other, z) for z in nodes]
            vhat = F(7, 12)*sum(x*y for x, y in zip(i6, j))
            bhat = F(3, 2)*(e**2*vhat-sum(x*y for x, y in zip(i6, m))/c1)
            ahat = sum(x*y for x, y in zip(i0, m))+bhat*c0/3
            assert (ahat, bhat, vhat) == (a0, b, v)


def jet_polynomial(n):
    # Coefficients of z^n sum_j binomial(n+j-1,j)(1-z)^j.
    return [0]*n + [(-1)**k*sum(comb(n+j-1, j)*comb(j, k)
                                for j in range(k, n)) for k in range(n)]


def hermite():
    for n in range(1, 34):
        p = jet_polynomial(n)
        assert p[:n] == [0]*n
        at_one = [sum(comb(j, k)*p[j] for j in range(k, 2*n))
                  for k in range(2*n)]
        assert at_one[:n] == [1]+[0]*(n-1)
        assert [p[k]+(-1)**k*at_one[k] for k in range(2*n)] == [1]+[0]*(2*n-1)
        rho = F(1, 8)
        assert abs(evaluate(p, -rho)) <= (4*rho*(1+rho))**n
        # A moving eigenspace for two nearby eigenvalues. Test on a mixed
        # upper triangular matrix using its exact divided difference.
        x, y = F(1, 128), F(1)-F(1, 32)
        a, b = evaluate(p, x), evaluate(p, y)
        assert abs((a-b)/(x-y)-1/(y-x)) <= 2*(4*rho*(1+rho))**n/(y-x)


def branches():
    x, lam = F(5), F(39, 2)
    assert 2*lam/9+x/3 == 6
    assert 2*lam/9-2*x/3 == 1
    for alpha in (F(0), F(1, 1000), F(-1, 100)):
        k = 1/(3*(1+2*alpha))
        a, p = -6*alpha*k, 12*alpha*k
        assert 2*a+p == 0
        assert 3*k == 1-a-(7*p-4*a)/9
        assert 9*a == -54*alpha*k and a-7*p == -90*alpha*k


def price():
    for degree in (2, 6, 14, 30, 62, 126):
        a = 1/degree**2
        z = [(1+a+(1-a)*cos(pi*i/degree))/2 for i in range(degree+1)]
        total = sum(abs(prod(y/(y-x) for y in z if y != x)) for x in z)
        closed = cosh(2*degree*atanh(1/degree))
        assert abs(total-closed) < 1e-9 and closed < 5
        print(f"L={degree:3d}  intercept amplification {total:.9f}")


if __name__ == "__main__":
    trace_and_transport()
    anchors()
    hermite()
    branches()
    print("Exact block, transport, anchor, projector and curvature checks passed.")
    price()
