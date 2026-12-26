"""Exact controls for commuting list laws. Run python3 -B check_layers.py."""
from itertools import combinations
from sympy import Matrix, Poly, eye, kronecker_product, symbols, zeros

from check_unit_return import scalar, U

X = symbols("X")
CUBIC = [(1, 1, 1), (30, 24, 19), (13, 10, 8)]


def mult(x):
    n = len(x)
    return Matrix(n, n, lambda i, j: (1 if i >= j else 2) * x[(i - j) % n])


def check_trace_identities(column, u):
    # Compare sum D ⊗ D with I on pairs of *different* roots of X^n - 2.
    # Evaluate D(s)D(t) - 1 modulo s^n - 2 and (t^n - s^n)/(t-s).
    s, t = symbols("s t")
    n = len(u)
    f = lambda x, z: sum(a * z**i for i, a in enumerate(x))
    offdiag = sum(t**i * s ** (n - i - 1) for i in range(n))
    q = sum(f(x, s) * f(x, t) for x in column) - 1
    r = Poly(q, t).rem(Poly(offdiag, t))
    assert all(Poly(c, s).rem(Poly(s**n - 2, s)).is_zero for c in r.all_coeffs())
    assert mult(u).det() == (5 if n == 3 else 1)
    if n == 4:
        assert sum(mult(x).det() for x in column) == 1
    # The chosen return expands at each real embedding.
    assert all(a >= 0 for a in u) and u[0] > 1
    assert n == 3 or not any(u[1::2])


def check_layers(column, u):
    n = len(u)
    check_trace_identities(column, u)
    # In both examples a generator with nonzero residue occurs in the list.
    g = next(mult(x) for x in column if mult(x).charpoly(X).as_poly().is_irreducible)
    p = g.charpoly(X).as_poly()
    for h in range(1, 4):
        J = eye(h)
        for j in range(1, h):
            J[j, j - 1] = 1
        G = kronecker_product(J, g)
        assert G.charpoly(X).as_poly() == p**h
        assert Matrix.hstack(*[(G**j)[:, 0] for j in range(n * h)]).rank() == n * h
        assert kronecker_product(J, mult(u)).det() == mult(u).det()**h
        for j in range(h):
            for x in set(column):
                D = kronecker_product(J, mult(x))
                k = n * j
                assert D[:k, k:] == zeros(k, n * h - k)
                assert D[k:k+n, k:k+n] == mult(x)
        print(f"degree {n}, layers {h}, cyclic dimension {n*h}")


def check_branching():
    # The two tangent directions in K[s,t]/(s,t)^2 split on the ideal.
    S, T = zeros(3), zeros(3)
    S[1, 0] = T[2, 0] = 1
    assert S*T == T*S == S*S == T*T == zeros(3)
    P = [kronecker_product(eye(3) + M, mult(x))
         for M, x in zip((S, T, zeros(3)), CUBIC, strict=True)]
    assert all(a*b == b*a for a, b in combinations(P, 2))
    # Recover the scalar field from the third operator, then both directions.
    assert Matrix.hstack(*[(a * P[-1]**j)[:, 0]
                           for a in (eye(9), *P[:2]) for j in range(3)]).rank() == 9
    assert all(a[3:, 3:] == kronecker_product(eye(2), a[:3, :3]) for a in P)
    print("branching control, top dimension 1, radical top dimension 2")


if __name__ == "__main__":
    check_layers(CUBIC * 2 + [CUBIC[-1]], CUBIC[-1])
    check_layers(list(scalar().elements()), U)
    check_branching()
