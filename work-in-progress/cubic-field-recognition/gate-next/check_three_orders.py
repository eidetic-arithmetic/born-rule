"""Exact arithmetic checks for 2026-12-26-three-orders.md, using SymPy."""

import sympy as sp


def check_gram():
    u, v, L, t = sp.symbols("u v L t")
    n = u**2 + v**2
    f = t**3 - L*t**2 - n*t - 1
    assert sp.expand(sp.discriminant(f, t) - (L**2*n**2 - 4*L**3 - 18*L*n + 4*n**3 - 27)) == 0
    assert sp.cancel(f.subs(t, -1/n) + (1 + L*n)/n**3) == 0
    inv = t**2 - L*t - n
    assert sp.rem(inv*t - 1, f, t) == 0
    c = sp.Matrix(3, 3, lambda i, j: sp.rem(inv**2*t**(i+j), f, t).expand().coeff(t, 2))
    h = sp.Matrix([[0, 1, 0], [1, n, 0], [0, 0, 1]])
    assert (h*c).applyfunc(sp.expand) == sp.eye(3)
    p = sp.Matrix([v, -u])
    q = sp.Matrix([u, v])
    # r=(r1,r2) with det(p,r)=1.
    r1 = sp.Symbol("r1")
    r = sp.Matrix([r1, (1-u*r1)/v])
    e = sp.Matrix([1, 0, 0])
    w = p.col_join(sp.zeros(1, 1))
    z = r.row_join(q).row_join(sp.zeros(2, 1)).col_join(sp.Matrix([[0, 0, 1]]))
    assert (w.T*z - p.dot(r)*e.T).applyfunc(sp.cancel) == sp.zeros(1, 3)
    assert (z.T*z - r.dot(r)*e*e.T - h).applyfunc(sp.cancel) == sp.zeros(3)
    gate = (sp.eye(2) + t*q*q.T).col_join(t**2*q.T)
    assert (gate*p - w).applyfunc(sp.cancel) == sp.zeros(3, 1)
    assert (gate*r - z*sp.Matrix([1, t, t**2])).applyfunc(sp.cancel) == sp.zeros(3, 1)
    for entry in (gate.T*gate - sp.eye(2) - t**2*sp.diff(f, t)*q*q.T):
        assert sp.rem(entry, f, t) == 0
    # For any two different roots a,b with remaining root t, the coefficient
    # of q*q.T in gate(a).T * gate(b) - I is a+b+n*a*b+(a*b)^2.
    assert sp.rem(L - t + n*inv + inv**2, f, t) == 0
    for a, disc in ((8, -695), (7, -304)):
        poly = sp.Poly(f.subs({u: 1, v: 2, L: a}), t)
        assert poly.is_irreducible and poly.discriminant() == disc
        assert (poly.eval(1) % 2 == 0) == (a == 7)
    assert gate.subs({u: 1, v: 2, t: 1}).applyfunc(lambda x: x % 2) == sp.Matrix(
        [[0, 0], [0, 1], [1, 0]]
    )


if __name__ == "__main__":
    check_gram()
    print("Passed the trace and Gram identities, ordered isometries, residue formula and examples.")
