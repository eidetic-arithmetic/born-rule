"""Exact local checks for one-on-ten.md and weighted-contacts.md.

The infinite-word and operator estimates are proved in the notes.
"""
from itertools import product

from sympy import Matrix, Rational, diag, eye, ones, sqrt, symbols, zeros


def actions():
    a = 1 + sqrt(2)
    norm = diag(1, 1, -a, -a)
    identity = eye(4)
    ri = Matrix([[0, -1, 0, 0], [1, 0, 0, 0],
                 [0, 0, 0, 1], [0, 0, -1, 0]])
    t = Matrix([[0, 0, a, 0], [0, 0, 0, a], [1, 0, 0, 0], [0, 1, 0, 0]])
    li = diag(ri[:2, :2], -ri[2:, 2:])
    lj = diag(1, -1, 1, -1)*t
    r = (identity+ri)/sqrt(2)
    assert r**4 == -identity
    assert (t*r-r.T*t).expand() == zeros(4) and t*t == a*identity
    assert (r.T*norm*r).expand() == norm
    assert (t.T*norm*t+a*norm).expand() == zeros(4)
    for g in (lj, li*lj):
        u = a*identity + sqrt(2)*g
        assert (u.T*norm*u-norm).expand() == zeros(4)
        assert (r*u-u*r).expand() == (t*u-u*t).expand() == zeros(4)
    ell = Matrix([[1, 2, 3, 4]])
    for p, q in product(range(2), repeat=2):
        rows = [ell*r**i for i in (p, p+2)] + [ell*r**i*t for i in (q, q+2)]
        assert Matrix.vstack(*rows).det().expand().simplify() != 0
    print("Quadratic actions, both free generators and four parity bases")

def operators():
    r = eye(8)[[1, 2, 3, 0, 5, 6, 7, 4], :]
    t = eye(8)[[4, 7, 6, 5, 0, 3, 2, 1], :]
    assert t*r*t == r.T
    p = (eye(8)+r+r**2+r**3)/4
    e = (eye(8)-r+r**2-r**3)/4
    f = (eye(8)+t)*p/2
    d = eye(8)-e-f
    assert [m.rank() for m in (e, f, d)] == [2, 1, 5]
    for u, v in product((e, f, d), repeat=2):
        assert u*v == (u if u == v else zeros(8))

    z = symbols("z")
    fh = (eye(8)+z*t)*p/2
    dh = eye(8)-e-fh
    assert all((e*m).expand() == (m*e).expand() == zeros(8)
               for m in (fh, dh))
    for left, right in product(range(8), range(4)):
        group = e[0, left]*e[0, right] + 2*fh[0, left]*p[0, right]
        shift = dh[0, left]*e[0, right] + 8*fh[0, left]*p[0, right]
        for coefficient in (group, shift):
            scaled = (32*coefficient/(z if left >= 4 else 1)).expand()
            assert scaled.is_integer and scaled >= 0
    print("Exact quotient for symbolic reflection weight and 64 coefficients")
    return d, e


def rows():
    d, e = operators()
    count, patterns, bound = 0, set(), 0
    for bits in product(range(2), repeat=8):
        mask = list(bits)
        fill = [j for j in [0, 4] if any(
            mask[j+i] and mask[j+i+2] for i in range(2))]
        if len(fill) >= 2:
            continue
        count += 1
        extra = zeros(8)
        for j in fill:
            mask[j:j+4] = [1]*4
            # Add the orthogonal projection on the forbidden alternating data.
            extra[j:j+4, j:j+4] = e[j:j+4, j:j+4]
        idx = tuple(i for i, v in enumerate(mask) if v)
        if idx in patterns:
            continue
        patterns.add(idx)
        if not idx:
            continue
        inv = (d+extra).extract(idx, idx).inv()
        bound = max(bound, max(sum(abs(y) for y in inv.row(j))
                               for j in range(len(idx))))
        u = eye(8)[:, idx]*inv*ones(len(idx), 1)
        assert extra*u == zeros(8, 1)
        z = ones(8, 1)-d*u
        assert e*z == zeros(8, 1) and sum(z) == 8
        for j in range(8):
            assert z[j] == 0 if mask[j] else z[j] >= Rational(2, 3)
    assert (count, len(patterns)) == (207, 99)
    print(count, "contact patterns,", len(patterns), "completed, inverse bound", bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    actions()
    rows()
