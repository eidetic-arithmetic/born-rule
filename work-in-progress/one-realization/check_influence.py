#!/usr/bin/env python3
"""Exact occupation checks for the Fredholm formula and both variations."""
from itertools import product
from sympy import I, Matrix, diag, eye, zeros
from check_occupation import creation, occupied


def preparation(t):
    """Return the blank, graph and the unit extra write in the ambient basis."""
    t = Matrix(t)/8
    p = (t.H*t)[0].expand()
    a, z = (1-p)/(1+p), 2*t/(1+p)
    q = eye(4)[:, :2]
    g = (-z.H*q/a).col_join(q).expand()
    r = Matrix([a, *z])
    assert (r.H*g).expand() == zeros(1, 2)
    assert (r.H*r)[0].expand() == 1 and a > 0
    return g, r


def direct(g, r):
    v0 = occupied(g[:, 0], g[:, 1])
    v1 = (creation(r)*v0).expand()
    n = (v0.H*v0)[0].expand()
    assert (v1.H*v1)[0].expand() == n
    return v0, v1, n


def pair(g, r, U):
    """Use general graph coordinates. In this basis g* g need not be identity."""
    gram = (g.H*g).expand()
    gi = gram.inv().expand()
    Q = (g*gi*g.H).expand()
    C = ((eye(5)-Q)*U*g).expand()
    nw = (eye(2)-gi*C.H*C).expand()
    ne = (gi*g.H*U.H*Q*U*r).expand()
    sw, se = (r.H*U*g).expand(), (r.H*U*r).expand()
    det = nw.row_join(ne).col_join(sw.row_join(se)).det().expand()
    v0, v1, n = direct(g, r)
    w0, w1, _ = direct((U*g).expand(), (U*r).expand())
    target = ((v1.H*w1)[0]*(w0.H*v0)[0]/n**2).expand()
    assert det == target
    return det


def generators():
    e = eye(5)
    for i in range(1, 5):
        yield I*e[:, i]*e[:, i].H
        for j in range(1, i):
            f = e[:, i]*e[:, j].H
            yield f-f.H
            yield I*(f+f.H)


def variations(g, r):
    v0, v1, n = direct(g, r)
    P = (g*(g.H*g).inv()*g.H).expand()
    Q = (P+r*r.H).expand()
    data = []
    for x in generators():
        dg, dr = x*g, x*r
        d0 = (occupied(dg[:, 0], g[:, 1])+occupied(g[:, 0], dg[:, 1])).expand()
        d1 = (creation(dr)*v0+creation(r)*d0).expand()
        a0 = ((v0.H*d0)[0]/n).expand()
        a1 = ((v1.H*d1)[0]/n).expand()
        assert (a1-a0-(r.H*x*r)[0]).expand() == 0
        h = ((eye(5)-r*r.H)*dr).expand()
        T = ((eye(5)-Q)*x*P).expand()
        reset = (x-h*r.H+r*h.H).expand()
        for B in (P, Q):
            assert ((eye(5)-B)*reset*B-T).expand() == zeros(5)
        data.append(((d0-v0*a0).expand(), (d1-v1*a1).expand(),
                     ((eye(5)-P)*x*P).expand(), ((eye(5)-Q)*x*Q).expand(), dr, h, T))
    for left, right in product(data, repeat=2):
        d0, d1, c0, c1, dr, h, T = left
        e0, e1, f0, f1, er, k, U = right
        actual = (((d1.H*e1)[0]+(e0.H*d0)[0])/n).expand()
        expected = (c1.H*f1+f0.H*c0).trace().expand()
        assert actual == expected
        assert (actual-(dr.H*er)[0]).expand().as_real_imag()[1] == 0
        assert ((h.H*k)[0]+(T.H*U+U.H*T).trace()-actual).expand() == 0
        assert (c1.H*U+U.H*c0).trace().expand().as_real_imag()[1] == 0
    print("Direct wedges give both variations and the curl on 256 tangent pairs.")
    print("Reset leaves one common particle-hole block with real cross response.")


def main():
    g, r = preparation([1+I, 2-I, 1, I])
    # A regular comparison with a non-real answer and a singular one.
    f = Matrix([1, 2*I, 1, 1-I])
    s = eye(4)-(1-I)*f*f.H/(f.H*f)[0]
    U = diag(1, s).expand()
    assert (U.H*U).expand() == eye(5)
    assert pair(g, r, U).as_real_imag()[1] != 0
    swap = eye(5)
    swap.row_swap(2, 4)
    assert pair(*preparation([1+I, 0, 1, 0]), swap) == 0
    print("The joint determinant agrees at a complex overlap and at a zero.")
    variations(g, r)


if __name__ == "__main__":
    main()
