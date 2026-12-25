"""Exact comparisons for recovery of a gate from its integer matrices.

SymPy, integer arithmetic throughout. Neither the general polynomial
rigidity theorem nor the real limit over all labels is checked here.
"""
import itertools
import sympy as s


def span_dimension(arrays):
    return s.Matrix.hstack(*(a.reshape(len(a), 1) for a in arrays)).rank()


def power_matrix(n):
    """Multiplication by t where t^n = 2 on a degree n order."""
    t = s.zeros(n)
    t[1:, :-1] = s.eye(n-1)
    t[0, n-1] = 2
    return t


def invariant_dimension(matrices):
    n = matrices[0].rows
    basis = []
    for i, j in itertools.combinations_with_replacement(range(n), 2):
        H = s.zeros(n)
        H[i, j] = H[j, i] = 1
        basis.append(sum((m.T*H*m for m in matrices), -H))
    return len(basis) - span_dimension(basis)


def cubic_tensor(n):
    """All three derivatives of the norm or trace of relative norm."""
    x = s.Matrix(s.symbols(f'x:{n}'))

    def norm(a, b, c):
        return a**3+2*b**3+4*c**3-6*a*b*c

    if n == 3:
        poly = norm(*x)
    else:
        # t^2=theta, t^3=sqrt(2), t^5=theta*sqrt(2), t=theta^2*sqrt(2)/2.
        assert n == 6
        poly = sum(norm(x[0]+r*x[3], x[2]+r*x[5], x[4]+r*x[1]/2)
                   for r in (s.sqrt(2), -s.sqrt(2))).expand()
    H = s.hessian(poly, list(x))
    return [H.diff(y) for y in x]


def assert_cubic(matrices, expected):
    n = matrices[0].rows
    contractions = cubic_tensor(n)
    assert span_dimension(contractions) == n
    for H in contractions:
        assert sum((m.T*H*m for m in matrices), -H).is_zero_matrix
    assert invariant_dimension(matrices) == expected
    assert span_dimension([matrices[0]**i for i in range(3)]) == 3
    if n == 6:
        assert span_dimension([matrices[0]**i*matrices[1]**j
                               for i in range(3) for j in range(2)]) == 6
    print(f'{n} counters, {expected} invariant symmetric forms, '
          f'{n} independent norm contractions')


def benchmark(n):
    I, t = s.eye(n), power_matrix(n)
    theta = t if n == 3 else t**2
    a = I+theta+theta**2
    b = 30*I+24*theta+19*theta**2
    u = 13*I+10*theta+8*theta**2
    assert u.det() == 5**(n//3)
    if n == 3:
        P = [u, a, b]
    else:
        p = 5*I+4*theta+3*theta**2
        q = 49*I+39*theta+31*theta**2
        d = t**3*a**2
        P = [u, d, p, p, q]
        # The sign of sqrt(2) does not change individual moduli. The
        # difference between |1+d|^2 and |1-d|^2 is 4 sqrt(2) Re(a^2).
        # At the marked place, a^2=5+4 beta+3 beta^2 and 2 Re(beta)=-theta.
        real_twice = 10*I-4*theta-3*theta**2
        assert real_twice.det() != 0
    assert_cubic(P+P+[u], n)


def real_alternative():
    I, t = s.eye(3), power_matrix(3)
    u, b = -5*I+4*t, 9*I+2*t-7*t**2
    c, d = -5*I+8*t-3*t**2, -3*I+2*t
    assert u.det() == 3
    assert 3*u**2+2*(b**2+c**2+d**2) == I
    # Tr(x^3) is diagonal in embedding coordinates. Check all Hessian
    # coefficients of the actual integral polynomial nevertheless.
    x = s.symbols('x:3')
    f = s.trace((x[0]*I+x[1]*t+x[2]*t**2)**3).expand()
    for k in x:
        H = s.hessian(f, x).diff(k)
        assert sum((m.T*H*m for m in [u]*3+[b,c,d]*2), -H).is_zero_matrix
    print('Real alternative has irreversible return of determinant 3.')


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    benchmark(3)
    benchmark(6)
    real_alternative()
