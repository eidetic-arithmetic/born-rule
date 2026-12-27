"""Geometry bounds and an exact two-channel check for II §§420–423 and §428.

Run python3 -B check_tube_response.py. Matrix identities use SymPy over Q[i].
Only the last printed diagnostics use decimal approximations.
"""
from fractions import Fraction as Q

from sympy import I, Matrix, Rational, diag, eye, zeros

from check_vertical_shape import exp_upper


def check_variation():
    eps = Q("1e-6")
    lo, hi = Q(".994"), Q("1.014")
    assert lo < 1/(Q("1.005")*exp_upper(3*eps))
    assert exp_upper(3*eps)/Q(".987") < hi
    assert -1-9*eps+lo/3 > Q("-.677") and -1+9*eps+hi/3 < Q("-.661")
    assert -2*hi/3 > Q("-.677") and -2*lo/3 < Q("-.661")
    assert 4*(exp_upper(3*eps)-1) < Q(".00074")
    assert 4*(1+9*eps)+2*hi/3 < Q("4.677")
    for degree, limit in ((3, "9.39"), (4, "8.07")):
        lower = -4*hi/3-2*(Q("4.677")-Q(".661")*(degree-2))
        upper = -4*lo/3+2*Q(".677")*degree
        assert -Q(limit) < lower < upper < Q(limit)
        print("degree", degree, "variation between", float(lower), float(upper))


def clean(a):
    return a.applyfunc(lambda z: z.expand().simplify())


def herm(a):
    return clean((a+a.H)/2)


def equal(a, b):
    assert clean(a-b) == zeros(*a.shape)


def positive(a):
    a = clean(a)
    assert a == a.H and a.shape == (2, 2)
    assert a[0, 0] >= 0 and a[1, 1] >= 0 and a.det().simplify() >= 0


def check_deletion(k, dk, v, dv, direct):
    # Compare inverses after deleting a complex direction in the accretive pencil.
    vi = clean(v.inv())
    a, da = clean(k+vi), clean(dk-vi*dv*vi)
    j = herm(a)
    positive(j-da.H*j.inv()*da)
    full = clean(a.inv())
    frame = Matrix([1, 2-I])
    compressed = clean(frame*(frame.H*a*frame).inv()*frame.H)
    z = clean(full-compressed)
    assert z.rank() == 1
    equal(frame.H*a*z, zeros(1, 2))
    for r in (full, compressed):
        equal(herm(r), r.H*j*r)
    positive(j.inv()-z.H*j*z)
    error = (z*da).trace().expand().simplify()
    assert (error*error.conjugate()).expand().simplify() <= 1
    # The term independent of the sign cancels in the endpoint difference.
    assert ((full*da).trace()+(vi*dv).trace()-direct).simplify() == 0


def check_channels(scale):
    c = Matrix([[1, 0, 0], [0, 1, 1]])
    # Singular real part. The imaginary coupling also sees its null direction.
    v = scale*Matrix([[2+I, I], [I, -2*I]])
    dv = scale*diag(2, 0)
    data = []
    for sign in (-1, 1):
        m = diag(3, 2, 3)+I*Matrix([[2, 1, sign], [1, sign, 2], [sign, 2, -1]])
        dm = diag(2, -2, sign)
        total = m+c.T*v*c
        dtotal = dm+c.T*dv*c
        inv = clean(m.inv())
        k = clean(c*inv*c.T)
        dk = clean(-c*inv*dm*inv*c.T)
        a = clean(eye(2)+v*k)
        assert (total.det()/m.det()-a.det()).simplify() == 0
        direct = (total.inv()*dtotal-inv*dm).trace()
        reduced = (a.inv()*(dv*k+v*dk)).trace()
        assert (direct-reduced).simplify() == 0
        check_deletion(k, dk, v, dv, direct)
        data.append((k, dk, a, direct))
    (km, dkm, am, minus), (kp, dkp, ap, plus) = data
    assert (ap*am.inv()).det().simplify() == (ap.det()/am.det()).simplify()
    assert clean(v*kp-kp*v) != zeros(2)
    assert (plus-minus).simplify() != 0
    for t in (-1, Rational(-1, 3), 0, Rational(1, 2), 1):
        k = clean(((1-t)*km+(1+t)*kp)/2)
        dk = clean(((1-t)*dkm+(1+t)*dkp)/2)
        h, g = herm(k), herm(v)
        l = clean((eye(2)+v*k).inv()*v)
        f, fp = clean(eye(2)-k*l), clean(eye(2)-l*k)
        dl = clean(fp*dv*f-l*dk*l)
        dl_direct = clean((eye(2)+v*k).inv()*(dv-(dv*k+v*dk)*l))
        equal(dl, dl_direct)
        equal(herm(l), l.H*h*l+f.H*g*f)
        equal(herm(l), l*h*l.H+fp*g*fp.H)
        positive(h-dk.H*h.inv()*dk)
        positive(h.inv()-l.H*h*l)
        positive(h.inv()-dl.H*h*dl)
    print("core scale", scale, "log derivative", complex((plus-minus).evalf()))


if __name__ == "__main__":
    check_variation()
    check_channels(1)
    check_channels(10**6)
