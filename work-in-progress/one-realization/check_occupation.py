#!/usr/bin/env python3
"""Exact Fock, graph projection, phase and restriction checks using SymPy."""
from itertools import product
from sympy import I, Matrix, eye, sqrt, zeros


def creation(f):
    """Occupation strings ordered by the bit mask of increasing occupied modes."""
    dim = 1 << len(f)
    op = zeros(dim)
    for j, z in enumerate(f):
        for col in range(dim):
            if not col & (1 << j):
                sign = (-1)**((col & ((1 << j)-1)).bit_count())
                op[col | (1 << j), col] = sign*z
    return op


def occupied(*vectors):
    v = eye(1 << len(vectors[0]))[:, 0]
    for x in reversed(vectors):
        v = (creation(x)*v).expand()
    return v


def moving_blank():
    # A real pivot, two blank labels and three signal positions.
    # All tangent derivatives are exact, including the moving blank line.
    w = Matrix([1+I, 2])/6
    t = Matrix([1, 2*I, I])/5
    tt = (t.H*t)[0].expand()
    z, a = 2*t/(1+tt), (1-tt)/(1+tt)
    pivot = sqrt(a**2-(w.H*w)[0].expand())
    blank = Matrix([pivot, *w])
    r = blank.col_join(z)
    q = eye(3)[:, :1]
    c = (z.H*q)[0]
    v0 = ((-blank*c/a**2).col_join(q)).expand()
    assert (r.H*v0)[0].expand() == 0
    assert (r.H*r)[0].expand() == 1
    norm = (v0.H*v0)[0].expand()
    sea = q*q.H
    u, hole = (eye(3)-sea)*z, sea*z
    compressed = ((v0*v0.H)[3:, 3:]/norm).expand()
    assert ((sea-compressed)*(1-(u.H*u)[0])-hole*hole.H).expand() == zeros(3)
    psi = occupied(r, v0)
    assert (psi.H*psi)[0].expand() == norm
    derivs = []
    for k, b in product(range(5), (1, I)):
        d = b*eye(5)[:, k]
        dw, dz = d[:2, :], d[2:, :]
        da2 = -(dz.H*z+z.H*dz)[0].expand()
        dpiv = ((da2-(w.H*dw+dw.H*w)[0])/(2*pivot)).expand()
        db = Matrix([dpiv, *dw])
        dr = db.col_join(dz)
        d0 = (-db*c/a**2 - blank*(dz.H*q)[0]/a**2
              +blank*c*da2/a**4).col_join(zeros(3, 1)).expand()
        d1 = (occupied(dr, v0)+occupied(r, d0)).expand()
        lhs = ((psi.H*d1-v0.H*d0)[0]/norm).expand()
        rhs = (r.H*dr)[0].expand()
        assert (lhs-rhs).expand() == 0
        derivs.append((d, dr))
    for d, dr in derivs:
        for e, er in derivs:
            assert (dr.H*er-d.H*e)[0].expand().as_real_imag()[1] == 0
    print("Moving blank keeps the sharp hole and both phase connections agree.")


def run():
    t = Matrix([1, I, 2+I, 2-I])/8
    tt = (t.H*t)[0].expand()
    z, a = 2*t/(1+tt), (1-tt)/(1+tt)
    blank = eye(5)[:, 0]
    r = Matrix([a, *z])
    assert (r.H*r)[0].expand() == 1 and a > 0
    q = eye(4)[:, :2]
    sea = q*q.H
    w, u = sea*z, (eye(4)-sea)*z
    graph = (-z.H*q/a).col_join(q)
    inv = (graph.H*graph).inv().expand()
    p0 = (graph*inv*graph.H).expand()
    p1 = (p0+r*r.H).expand()
    for p in (p0, p1):
        assert (p*p-p).expand() == zeros(5)
        assert (p-p.H).expand() == zeros(5)
    assert (p0*r).expand() == zeros(5, 1)
    assert (p1-p0)[1:, 1:] == (z*z.H).expand()
    defect = (sea-p0[1:, 1:]).expand()
    assert (defect*(1-(u.H*u)[0])-w*w.H).expand() == zeros(4)
    assert defect.rank() == 1

    # No square root of the graph determinant is needed in relative prices.
    v0 = occupied(graph[:, 0], graph[:, 1])
    v1 = (creation(r)*v0).expand()
    norm = (v0.H*v0)[0].expand()
    assert (v1.H*v1)[0].expand() == norm
    assert norm == (graph.H*graph).det().expand()
    modes = [creation(eye(5)[:, j]) for j in range(5)]
    for j, c in enumerate(modes):
        assert ((v0.H*c.H*v1)[0]/norm-r[j]).expand() == 0
        assert c*c == zeros(32)
        for k, d in enumerate(modes):
            assert c.H*d + d*c.H == eye(32)*int(j == k)
            assert c*d + d*c == zeros(32)
            for v, p in ((v0, p0), (v1, p1)):
                assert ((v.H*d*c.H*v)[0]/norm-p[j, k]).expand() == 0
    print("All CAR, transition matrix elements, densities and minimal hole verified.")

    directions = [b*eye(4)[:, i] for b, i in product((1, I), range(4))]
    tangent = []
    for dz in directions:
        da = -((z.H*dz+dz.H*z)[0]/(2*a)).expand()
        dr = Matrix([da, *dz])
        dg = blank*(-dz.H*q/a+z.H*q*(da/a**2))
        l = ((eye(5)-p0)*dg*inv*graph.H).expand()
        d0 = (l+l.H).expand()
        d1 = (d0+dr*r.H+r*dr.H).expand()
        for p, d in ((p0, d0), (p1, d1)):
            assert (d*p+p*d-d).expand() == zeros(5)
        tangent.append((((eye(5)-p0)*d0*p0).expand(), ((eye(5)-p1)*d1*p1).expand()))
    for i, j in product(range(8), repeat=2):
        x, y = tangent[i], tangent[j]
        val = (x[1].H*y[1]-x[0].H*y[0]).trace().expand()
        target = (directions[i].H*directions[j])[0]
        assert (val-target).expand().as_real_imag()[1] == 0
    print("The occupied-minus-reference curvature matches all 64 tangent pairings.")


if __name__ == "__main__":
    run()
    moving_blank()
