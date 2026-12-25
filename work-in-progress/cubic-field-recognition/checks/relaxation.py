"""Exact identities on K=Q[t]/(t^3-2) for the composition and relaxation tests.

Requires SymPy. Verify the opposite-orientation Gram, the universal
two-port projection, and two-site splitter invariance entry by entry.
No numerical evaluation and no claim to check the limiting arguments.
"""
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

t = s.Symbol("t")
minimal = s.Poly(t**3-2, t, domain=s.QQ)


def reduce_scalar(value):
    numerator, denominator = s.cancel(value).as_numer_denom()
    num = s.Poly(numerator, t, domain=s.QQ)
    den = s.Poly(denominator, t, domain=s.QQ)
    return (num * den.invert(minimal)).rem(minimal).as_expr()


def reduced(matrix):
    return matrix.applyfunc(reduce_scalar)


def check_zero(matrix):
    result = reduced(matrix)
    assert result == s.zeros(*result.shape), result


# Real coordinates are (Re z, Im z / Im beta) with metric diag(1, b^2).
b2 = 3*t*t/4
metric = s.diag(1, b2)
mark = s.Matrix([[1, -t/2, -t**2/2], [0, 1, -t]])
P = s.Matrix([[0, 0, 2], [1, 0, 0], [0, 1, 0]])
U = 2*s.eye(3) + 2*P + P**2
V = 3*s.eye(3) + 2*P + 2*P**2
kron = s.kronecker_product


def product_matrix(sign):
    # sign=-1 reverses the second imaginary coordinate.
    columns = []
    for i in range(3):
        r, h = mark[:, i]
        for j in range(3):
            p, k = mark[:, j]
            columns.append(s.Matrix([r*p-b2*h*sign*k, h*p+sign*r*k]))
    return reduced(s.Matrix.hstack(*columns))


def splitter_tests():
    x = s.eye(9)[:, 3] - s.eye(9)[:, 1]
    for sign in (1, -1):
        mat = product_matrix(sign)
        gram = reduced(mat.T*metric*mat)
        expected = s.S.Zero if sign == 1 else 4*b2
        assert reduce_scalar((x.T*gram*x)[0]-expected) == 0
        for site in range(2):
            operations = [kron(y, s.eye(3)) if site == 0 else kron(s.eye(3), y)
                          for y in (U, V)]
            check_zero(sum((u.T*gram*u for u in operations), s.zeros(9))-gram)
        print("orientation", sign, "coherent difference",
              reduce_scalar((x.T*gram*x)[0]))
    assert s.Matrix.hstack(*(a[:, 0] for a in (s.eye(3), U, V))).det() == 2


def projection_test():
    # Columns lift 1, t, t^2 to (beta,0), (0,beta), (0,-beta^2).
    zero = s.zeros(2, 1)
    block = s.diag(metric, metric)
    lift = s.Matrix.hstack(mark[:, 1].col_join(zero),
                           zero.col_join(mark[:, 1]),
                           zero.col_join(-mark[:, 2]))
    hidden = s.Matrix.hstack(mark[:, 0].col_join(zero),
                             zero.col_join(mark[:, 0]),
                             mark[:, 2].col_join(mark[:, 1]))
    G = reduced(hidden.T*block*hidden)
    assert reduce_scalar(G.det()-b2*(1+t**2)) == 0
    T = reduced(-G.inv()*hidden.T*block*lift)
    residual = reduced(lift+hidden*T)
    check_zero(hidden.T*block*residual)
    ell = s.Matrix([[1, t, t**2]])
    check_zero(residual.T*block*residual - b2/(1+t**2)*ell.T*ell)
    assert any(t in a.free_symbols for a in T)
    print("normal equations and projected Gram verified, hidden rank 3")


if __name__ == "__main__":
    splitter_tests()
    projection_test()
