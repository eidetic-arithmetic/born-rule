"""Exact tests of dual-cubic.md and all-directions.md. Run with SymPy."""

from math import gcd
from itertools import combinations, permutations
from sympy import Matrix, discriminant, eye, factorint, symbols, zeros

e, t, b = eye(3).columnspace()
C = Matrix([[-17, 3, 3], [3, 0, -1], [3, -1, 0]])
Z = Matrix([[1, 2, 1], [1, 1, 2], [0, -2, -2]])
w = Matrix([2, 2, 3])
p = Matrix([1, 4])


def identities():
    n, g, L = symbols("n g L")
    F = -4*g*L**3+n**2*L**2-18*n*g*L+4*n**3-27*g**2
    assert (discriminant(F, L)+16*(n**3+27*g**2)**3).expand() == 0
    assert w.dot(w) == p.dot(p) == 17
    assert Z.T*w == 4*e and Z.T*Z == C.inv()+e*e.T
    assert gcd(2*2*3, 16+36+36-16) == 12


def table(G, j):
    # Compute the fourth parameter and constants in the table.
    H = G.inv()
    assert G.det() == -1
    v, s = G[1, 2], G[2, 2]
    a, h, m = H*b
    assert m == G[0, 1]**2 == 9
    col = Matrix([v, 1, j])
    k = (col.dot(H*col)-a*s-h*j)/m
    assert k.is_integer
    T = Matrix.hstack(t, H*b, H*col)
    B = Matrix.hstack(b, H*col, H*Matrix([s, j, k]))
    assert T*B == B*T
    assert T.T*G == G*T and B.T*G == G*B
    L = int(T.trace())
    assert T.charpoly().all_coeffs() == [1, -L, G[0, 0], -3]
    assert L % 2 == 0 and G[0, 0] % 2  # irreducible modulo two

    def mul(x):
        return x[0]*eye(3)+x[1]*T+x[2]*B

    return mul, L, k


def change(mul, P):
    """Columns of P are a new basis in the old coordinates."""
    def product(x):
        return P.inv()*mul(P*x)*P
    assert P*e == e
    for x in (e, t, b):
        assert all(y.is_integer for y in product(x))
    return product


def pairing(mul, linear):
    M = Matrix.vstack(*(linear*mul(x) for x in (e, t, b)))
    assert M == M.T
    return M


def trace_pairing(mul):
    return pairing(mul, Matrix([[mul(x).trace() for x in (e, t, b)]]))


def support(mul, rows):
    # The four entries that would have to vanish must generate the unit ideal.
    for ell in (2, 3):
        for i, j in permutations(range(3), 2):
            generators = [mul(rows[k][l]) for k in range(3)
                          for l, keep in enumerate((i, j)) if k != keep]
            W = Matrix.hstack(*generators)
            assert any(W[:, ids].det() % ell for ids in combinations(range(W.cols), 3))

def example(G, j, L, ambient, gate, d, content):
    mul, actual, k = table(G, j)
    assert L == actual
    O, B = change(mul, ambient), change(mul, gate)
    P = ambient.inv()*gate
    assert all(x.is_integer for x in P)
    assert abs(P.det()) == d
    D = -trace_pairing(O).det()
    assert -trace_pairing(B).det() == D*d*d
    assert gcd(6, D*d) == 1

    # Recover the dual point in the ambient basis and test both congruences.
    alpha = d*C[0, :]*P.inv()
    assert all(x.is_integer for x in alpha)
    assert gcd(*alpha) == content
    M = pairing(O, alpha)
    assert M.det() == -d and alpha[0] == -17*d and P.T*M*P == d*C
    eta = alpha/content
    delta = d//content**3
    assert delta*content**3 == d
    assert -pairing(O, eta).det() == delta
    for x in (P*t, P*b):
        y = (x-x[0]*e)/content
        assert all(c.is_integer for c in y)
        assert (eta*y)[0] % (content*delta) == 0

    # Gate columns in the coefficient order, plus the same-field norm.
    zs = [Z[i, :].T for i in range(3)]
    rows = [(w[i]*e-4*z, z) for i, z in enumerate(zs)]
    assert all(p[0]*a+p[1]*z == w[i]*e for i, (a, z) in enumerate(rows))
    def prod(i, l):
        return sum((B(row[i])*row[l] for row in rows), zeros(3, 1))
    h = prod(1, 1)-e
    assert prod(0, 1) == -4*h and prod(0, 0) == e+16*h
    assert C*B(h) == trace_pairing(B)
    assert B(h).det() == D*d*d
    support(B, rows)
    print(f"L={L}, k={k}, discriminant={-D}, index={d}, content={content}")
    return D


if __name__ == "__main__":
    identities()
    assert factorint(example(C, 7, 76, eye(3), eye(3), 1, 1)) == {107: 1, 421: 1}
    ambient = Matrix.hstack(e, t, (b+2*e)/7)
    example(C, 1735, 15628, ambient, eye(3), 7, 1)
    G0 = Matrix([[-425, 3, 2], [3, 0, -1], [2, -1, 46]])
    gate = Matrix.hstack(e, 25*t, -2*e-255*t-5*b)
    assert gate.T*G0*gate == 25*C
    assert factorint(example(G0, 1587, 15118, eye(3), gate, 125, 5)) == {
        53: 1, 449: 1, 93811: 1}
    print("Dual cubics, multiplication tables, gate identities and supports passed.")
