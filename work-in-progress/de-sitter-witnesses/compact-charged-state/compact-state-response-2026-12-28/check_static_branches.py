"""Exact checks and joint data for Two Branches with the Same Static Tests.

Run python3 -B check_static_branches.py to verify, or add --write to
reproduce the two CSV tables. Every Gram entry is divided by epsilon.
Only symbolic polynomials and rational arithmetic are used.
"""
import csv
from io import StringIO
from math import factorial, comb
from pathlib import Path
import sys
import sympy as sp

Q = sp.Rational
k, s, t, z = sp.symbols("k s t z")
point = {k: Q(1, 3), s: 1}
P = [-Q(5839, 2752), -Q(483, 5504), Q(423, 22016), -Q(99, 44032),
     Q(217, 1056768), -Q(83, 10567680)]
J = [Q(41123, 2064), -Q(195, 172), Q(419, 11008), -Q(9, 11008), 0, 0]


def falling(d, j):
    return factorial(d)//factorial(d-2*j) if d >= 2*j else 0


def product_scalar(e, h, m):
    return sum(comb(m, j)*falling(e, j)*falling(h, m-j)*k**j*s**(m-j)
               for j in range(m+1))


def value(e, h, coeff):
    return sum(c*product_scalar(e, h, m) for m, c in enumerate(coeff))


def response(e, h, coeff):
    return sum(m*coeff[m]*product_scalar(e, h, m-1) for m in range(1, 6))


def check_variations():
    f = value(4, 7, P)
    # Independent variation by changes of both product scales.
    ext, inner = value(3, 7, P), value(4, 6, P)
    assert sp.expand(ext-f+k*f.diff(k)/2) == 0
    assert sp.expand(inner-f+2*s*f.diff(s)/7) == 0
    assert sp.expand(f.subs(s, 1)) == 9*k**2-1
    assert [u.subs(point) for u in [f, ext, inner, value(4, 7, J)]] == [0, -1, -2, 0]
    C = [response(4-j, 4+j, P).subs(point) for j in range(4)]
    A = [response(4-j, 5+j, J).subs(point) for j in range(3)]
    assert C == [0, 0, -Q(1, 2), 0]
    assert A == [0, Q(1, 8), -Q(1, 12)]
    # t denotes the eigenvalue of -Delta, arbitrary including zero.
    curvature = point[k]
    source = -24*curvature*A[2]+8*A[1]*t
    assert source == Q(2, 3)+t
    frozen = 12*curvature*C[3]-6*C[2]*t
    relaxed = sp.cancel(frozen-3*source**2/(Q(2, 3)+t))
    pressure = -24*curvature*C[2]
    assert relaxed == -2 and pressure == 4 and pressure+2*relaxed == 0
    assert -ext.diff(k).subs(point) == 0
    assert inner.diff(k).subs(point) == -6
    assert sp.diff(value(4, 7, J), k).subs(point) == -1
    assert sp.diff(value(4, 7, J), s).subs(point) == 0
    print("Static tensor and scalar identities pass on all internal eigenvalues.")


def check_kernel():
    C = sp.Matrix([[m*product_scalar(4-j, 4+j, m-1).subs(s, 1)
                    for m in range(1, 6)] for j in range(4)])
    v = [(-1)**j*C[:, [i for i in range(5) if i != j]].det() for j in range(5)]
    assert (C*sp.Matrix(v)).applyfunc(sp.expand) == sp.zeros(4, 1)
    constant = -value(3, 7, [0]+v).subs(s, 1)
    assert sp.expand(value(4, 6, [constant]+v).subs(s, 1)) == 0
    d = sp.factor(value(4, 7, [constant]+v).subs(s, 1))
    cubic = 5*k**3-21*k**2+35*k-35
    assert d == -1834588569600*k**2*cubic or sp.expand(d+1834588569600*k**2*cubic) == 0
    top = sp.factor(v[-1]/d)
    assert sp.cancel(top-(5*k**3-20*k**2+29*k-16)/(552960*k*k*cubic)) == 0
    assert sp.limit(z**2*top.subs(k, z/3), z, 0) == Q(1, 134400)
    # Coefficients held fixed while the external metric is varied.
    new_density = sum(c*product_scalar(4, 7, m).subs({k: z, s: 1})
                      for m, c in enumerate([constant]+v))
    assert sp.cancel(new_density/d-z**2/k**2) == 0
    print("Vanishing full Lovelock linearization, nonzero value and order-five price pass.")


def smooth_masks():
    # Compact C-infinity law Y = sum_{n>=1} U_n / 2^n, U_n uniform on [-1,1].
    moments = [sp.Integer(1)]
    for n in range(1, 10):
        moments.append(sum(comb(n, j)*moments[j]*Q(1, n-j+1)
                           for j in range(n) if (n-j) % 2 == 0) / sp.Integer(2**n-1))

    def project(poly, level):
        # E[ integral_{level+Y/32}^1 p(x) (3/2)(1-x^2) dx ]
        primitive = sp.integrate(poly*Q(3, 2)*(1-z**2), z)
        f = sp.Poly(primitive.subs(z, 1)-primitive.subs(z, level+t/32), t)
        return sum(f.nth(i)*moments[i] for i in range(f.degree()+1))

    a, b, norm = [], [], []
    for j in range(4):
        poly = sp.gegenbauer(2*j, Q(3, 2), z)
        assert sp.expand(-4*(1-z**2)*poly.diff(z, 2)+16*z*poly.diff(z)
                         -4*j*(4*j+6)*poly) == 0
        norm.append(sp.integrate(Q(3, 2)*(1-z**2)*poly**2, (z, 0, 1)))
        a.append(project(poly, Q(3, 4)))
        b.append(project(poly, Q(1, 4)))
    gram = sp.Matrix([[a[j]**2/norm[j], b[j]**2/norm[j], a[j]*b[j]/norm[j]]
                      for j in (1, 2, 3)]).T
    assert gram.det() > Q(7, 100000)
    R, S, T = (gram.row(i) for i in range(3))
    assert T[0] > 0 and T[1] < 0 and T[2] < 0
    d = gram.inv() * sp.Matrix([0, 0, 1])
    w = sp.Matrix([-32*(T[1]+T[2])/T[0], 32, 32])
    assert all(q > 0 for q in list(w)+list(w+d))
    assert T.dot(w) == 0 and T.dot(w+d) == 1
    assert R.dot(d) == S.dot(d) == 0
    print("Projection determinant", float(gram.det()), "weights A, B",
          [list(map(float, column)) for column in (w, w+d)])
    core = sp.Matrix([[1, 0, 0, 0], a, b, a, b])
    ref = 22*core*sp.diag(*(1/x for x in norm))*core.T
    tables = {}
    for name, col in zip("AB", [w, w+d]):
        tab = ref.copy()
        tab[3, 3] += R.dot(col)
        tab[4, 4] += S.dot(col)
        tab[3, 4] += T.dot(col)
        tab[4, 3] += T.dot(col)
        for i in range(1, 6):
            assert tab[:i, :i].det() > 0
        tables[name] = tab
    diff = tables["B"]-tables["A"]
    assert diff == sp.eye(5)[:, 3:5]*sp.Matrix([[0, 1], [1, 0]])*sp.eye(5)[3:5, :]
    assert tables["A"][3, 4] == ref[1, 2]
    print("Common reference and mixed products",
          [float(tab[3, 4]) for tab in [ref, *tables.values()]])
    return tables


def write_or_check(tables, write):
    keys = ["total", "ref-inner", "ref-outer", "inner", "outer"]
    for name, table in tables.items():
        path = Path(__file__).with_name("static-branch-"+name+".csv")
        data = StringIO()
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(["Gram/epsilon"]+keys)
        for i, key in enumerate(keys):
            writer.writerow([key]+list(table.row(i)))
        if write:
            path.write_text(data.getvalue())
        assert path.read_text() == data.getvalue()


if __name__ == "__main__":
    check_variations()
    check_kernel()
    write_or_check(smooth_masks(), "--write" in sys.argv)
    print("Both exact joint records verified.")
