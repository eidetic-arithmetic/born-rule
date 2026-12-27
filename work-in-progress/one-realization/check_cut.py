#!/usr/bin/env python3
"""Exact tests for the separator, retuning and limiting cut responses."""
from itertools import permutations
from random import Random

import sympy as s


def separator():
    for d in range(2, 60):
        pairs = sum(j*(d-j) for j in range(d+1))
        assert 6*pairs == (d+1)*d*(d-1)
        if d <= 6:
            # 0 marks the cut between slot groups, 1 and 2 are the two slots.
            count = sum(p.index(1) < p.index(0) < p.index(2)
                        for p in permutations(range(d+1)))
            assert 6*count == s.factorial(d+1)
    print("Relative orders verified by counting positions and permutations.")


def determinant():
    rng = Random(304015)

    def mat(n, m):
        return s.Matrix(n, m, lambda i, j: rng.randrange(-2, 3))

    def sym(n):
        x = mat(n, n)
        return x+x.T

    for dim in (1, 4, 12):
        d = dim+3
        b, c = mat(3, 3), mat(dim, dim)
        h, price = s.eye(3)+b.T*b, s.eye(dim)+c.T*c
        a, field, edit = (mat(dim, 3) for _ in range(3))
        dh, dl = sym(3), sym(3)
        frame = s.eye(d)
        frame[3:, :3] = a
        joint = frame.T*s.diag(h, price)*frame

        def change(delta, da):
            y = s.zeros(d)
            y[3:, :3] = da
            return (frame.T*s.diag(delta, s.zeros(dim))*frame
                    + y.T*s.diag(h, price)*frame + frame.T*s.diag(h, price)*y)

        m, n = change(dh, field), change(dl, edit)
        # Mixed determinant by two column replacements, including the shear.
        ans = 0
        for i, j in permutations(range(d), 2):
            cols = joint.copy()
            cols[:, i], cols[:, j] = m[:, i], n[:, j]
            ans += cols.det(method="domain-ge")
        measured = ans/(2*joint.det(method="domain-ge"))
        k, l = h.inv()*dh/2, h.inv()*dl
        spatial = k.trace()*l.trace()-(k*l).trace()
        electric = (h.inv()*field.T*price*edit).trace()
        assert measured == spatial-electric
    print("Mixed determinants on 4, 7 and 15 nonorthogonal directions verified.")


def curvatures():
    # Independent ADM test on diagonal homogeneous data. Variables q_i are
    # log lengths, N is log lapse, and v, acc are first and second q jets.
    q = s.Matrix(s.symbols("q:3"))
    v = s.Matrix(s.symbols("v:3"))
    acc = s.Matrix(s.symbols("k:3"))
    lapse = s.Symbol("N")
    p = 2*s.exp(sum(q)-lapse)*(s.ones(3, 1)*sum(v)-v)
    # Time shift against uniform change, integrating spatial bump derivatives
    # to zero on a homogeneous cut.
    up = p.jacobian(q)*s.ones(3, 1)+p.diff(lapse)
    xp = p.jacobian(q)*v+p.jacobian(v)*acc
    omega = (up.dot(v)-sum(xp)).subs(lapse, 0)/s.exp(sum(q))
    ric00 = -sum(acc)-v.dot(v)
    assert s.simplify(omega-4*ric00) == 0

    # At the origin on a flat cut choose A_i=t E_i. The scaling of
    # sqrt(h) h^ij / lapse cancels and U A_i vanishes there.
    a, b, r, t, edit = s.symbols("a b r t s", real=True)
    electric = s.Matrix(s.symbols("E:3"))
    gauge = s.exp(a*edit)*s.exp(r*edit)*t*electric
    pressure = -s.exp(3*edit-2*edit-edit)*gauge.diff(t)
    answer = pressure.diff(edit).dot(gauge.diff(t))
    assert s.simplify(answer.subs(edit, 0)+(a+r)*electric.dot(electric)) == 0
    # For a pure gauge pulse integrate -U F^{i0} times the derivative
    # of the gauge parameter by parts. Check the resulting divergence.
    x = s.Matrix(s.symbols("x:3"))
    grad = s.Matrix(3, 3, range(9))
    a0i = s.exp(a*edit)*s.exp(r*edit)*t*(electric+grad*x*s.exp(r*edit))
    div = a0i.diff(t).jacobian(x).trace()
    assert div.diff(edit).subs(edit, 0) == (a+2*r)*grad.trace()

    # The signal has phase theta. Its canonical one-form is i lambda
    # times volume, modulus squared and d theta.
    amplitude, energy, charge = s.symbols("A H Y", real=True)
    norm = s.exp(3*edit)*(amplitude*s.exp(b*edit))**2
    wt = norm.diff(edit).subs(edit, 0)
    w = 3+2*b
    assert s.expand(wt-w*amplitude**2) == 0
    # R A = d e acts by minus the infinitesimal charge on the column.
    assert s.expand(-charge*wt+w*charge*amplitude**2) == 0
    assert s.expand(-energy*wt+w*energy*amplitude**2) == 0
    sol = s.solve([w-a-2*r, a+r-1, w-2], [a, b, r], dict=True)
    assert sol == [{a: 0, b: -s.Rational(1, 2), r: 1}]
    print("Direct time shifts, electric flux and charge weights verified.")


def four_faces():
    metric = s.diag(1, -1, -1, -1)
    normals = s.Matrix([[1, 0, 0, 0], [5, 3, 0, 0],
                        [5, 0, 3, 0], [5, 0, 0, 3]])
    normals = s.diag(1, *[s.Rational(1, 4)]*3)*normals
    assert (normals*metric*normals.T).diagonal() == s.ones(1, 4)
    assert normals.rank() == 4
    z = s.symbols("z:10")
    t = s.zeros(4)
    j = 0
    for i in range(4):
        for k in range(i+1):
            t[i, k] = t[k, i] = z[j]
            j += 1
    tests = []
    for n in normals.tolist():
        row = s.Matrix([n])
        for tang in (row*metric).nullspace():
            tests.append((row*t*tang)[0])
    assert s.Matrix(tests).jacobian(z).rank() == 9
    dual = (normals*metric).inv()
    trace = sum((normals[i, :]*t*dual[:, i])[0] for i in range(4))
    assert s.expand(trace-(metric*t).trace()) == 0
    assert s.Matrix(tests+[trace]).jacobian(z).rank() == 10
    print("Four rational unit normals give ranks 9 and 10 before and after trace.")


if __name__ == "__main__":
    separator()
    determinant()
    curvatures()
    four_faces()
