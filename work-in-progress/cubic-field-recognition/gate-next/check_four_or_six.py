"""Exact local and tensor identities, including two four-output gates.

These tests do not estimate when equidistribution first reaches a class.
"""

from itertools import product
from sympy import Matrix, diag, eye, kronecker_product, zeros
from check_four_at_two import add, cubic, one
from check_five_or_six import test_classes

N = 10
e = Matrix([1, 0, 0])
w = Matrix([1, 1, 2, 2])


def trace_gram(f, coeff):
    a, b, c = f
    u, v, t = coeff
    H = Matrix([[b*u-c*v, a*u-c*t, u],
                [a*u-c*t, u+a*v-b*t, v], [u, v, t]])
    mult = Matrix([[0, 0, -c], [1, 0, -b], [0, 1, -a]])
    lam = u*eye(3) + v*mult + t*mult**2
    assert lam.det() == -H.det()
    assert H == lam * Matrix([[b, a, 1], [a, 1, 0], [1, 0, 0]])
    return H


def local():
    test_classes()
    H = trace_gram((0, 1, 1), (3, 2, 6))
    assert (-H.det()) % 8 == 3 and H[1:, 1:].det() % 8 == 2
    assert H[0, 0] % 4 == H[1, 1] % 4 == 1 and not H[0, 1] % 2
    for a, b, c in product(range(5), repeat=3):
        t = next(r for r in range(5) if (-r**3+a*r*r-b*r+c) % 5)
        H = trace_gram((a, b, c), (t, 1, 0))
        assert H.det() % 5 and H[1:, 1:].det() == -1
    w0 = Matrix([3, 1, 0, 0])
    for d, target in [((1, 0, -1, -1), w), ((2, -1, -1, -2), Matrix([1, 2, 1, 2]))]:
        d = Matrix(d)
        assert w0-2*d.dot(w0)*d/d.dot(d) == target
    for r in product(range(2), repeat=4):
        if sum(r[:2]) != 1 or sum(r) != 3:
            continue
        for s in product(range(2), repeat=4):
            if sum(s[:2]) != 1 or sum(s) != 2:
                continue
            assert any(r[i] and s[i] for i in (2, 3))


def cross(x):
    a, b, c = x
    return Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def gate(f, coeff, ell, xi, rows):
    Z, xi = Matrix(rows), Matrix(xi)
    H = trace_gram(f, coeff)
    D = N*ell
    B = diag(1, D, D)
    A = xi.dot(B*xi)
    R = ell*H.inv()*e
    assert -H.det() == ell and e.dot(R) == -A and A % 8 == 2
    n = xi[1]**2+xi[2]**2
    assert n % 4 == 1 and n > 0
    assert w.T*Z == 3*e.T and Z.T*Z == e*e.T+n*H
    assert abs(w.row_join(Z).det()) == n*abs(xi[0])
    _, adj, _ = cubic(*f)
    assert add(*(adj(z) for z in rows)) == one
    assert add(*(adj((i-3*x, -3*y, -3*z))
                 for i, (x, y, z) in zip(w, rows))) == one
    roots = [t for t in range(2) if (t**3+f[0]*t*t+f[1]*t+f[2]) % 2 == 0]
    if roots:
        assert any(all((x+t*y+t*t*z) % 2 for t in roots) for x, y, z in rows[2:])
    else:
        assert any(any(c % 2 for c in row) for row in rows[2:])

    # Equations (4) and (8), on the full nine-column tensor basis.
    X = B*xi
    q = (A*B-X*X.T)/D
    assert all(i.is_integer for i in q)
    G = (kronecker_product(q, H) + kronecker_product(B, e*e.T)/N
         + kronecker_product(cross(xi), cross(R)))
    assert G.rank() == 3 and G.is_positive_semidefinite
    Y = kronecker_product(xi, e)
    assert G*Y == kronecker_product(X, e)/N
    assert Y.dot(G*Y) == A/N
    J = zeros(10)
    b = 3*kronecker_product(e, e)
    J[0, 0], J[1:, 0], J[0, 1:] = N, b, b.T
    J[1:, 1:] = G+b*b.T/N
    assert J.rank() == 4 and all(i.is_integer for i in J)
    P = w.row_join(Z)
    assert J[:4, :4] == P.T*P
    extended = P.T.inv()*J[:4, :]
    assert extended.T*extended == J

    # Rational rotation about xi. The induced rotation fixes Y.
    K = D*B.inv()*cross(xi)
    t = ((1-A)*eye(3)+2*(xi*X.T+K))/(1+A)
    assert t*xi == xi and t.T*B*t == B and t.det() == 1
    action = kronecker_product(t, eye(3))
    assert action.T*G*action == G and action*Y == Y
    assert (G*(action-eye(9))).rank() == 2
    return max(i.q for i in extended)


if __name__ == "__main__":
    local()
    first = gate((-2, -3, -1), (137, 456, 423), 83, (14, 1, 0),
                 [(5, 15, 13), (4, 13, 13), (-1, -6, -6), (-2, -8, -7)])
    second = gate((1, -2, 4), (162137556099, -146777917930, 100018761262),
                  43, (926, 28, 43),
                  [(-22783473, 20625146, -14054577),
                   (-6859808, 6209964, -4231651),
                   (10244945, -9274419, 6319860),
                   (4576697, -4143136, 2823254)])
    assert first == second == 1
    print("Local conditions, two gates with integral extensions, tensor and rotation checks passed.")
