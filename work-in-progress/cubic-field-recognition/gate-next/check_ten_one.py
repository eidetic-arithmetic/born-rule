"""Small exact checks for ten-counter-one-entry.md.

No finite enumeration is used to claim a bound for all input words.
"""

from itertools import product
from sympy import Matrix, diag, eye, sqrt, zeros, simplify, Rational as Q

G = list(product(range(4), range(2)))


def multiply(g, h):
    a, b = g
    c, d = h
    return (a + (-1)**b*c) % 4, (b+d) % 2


def xi(g):
    return (-1)**g[0]


def zeta(g):
    return (-1)**g[1]


def translate(h):
    return Matrix([[int(multiply(a, h) == b) for b in G] for a in G])


def proj(fn):
    return sum((fn(h)*translate(h) for h in G), zeros(8))/8


P = proj(lambda h: 1)
E = proj(xi)
R = proj(zeta)
F = proj(lambda h: xi(h)*zeta(h))
D = eye(8)-P-E-R-F


def orbits():
    assert D == (eye(8)-translate((2, 0)))/2
    for a, b in product((P, E, R, F, D), repeat=2):
        assert a*b == (a if a == b else zeros(8))
    classes = [[(a, b), (a+2, b)] for b in range(2) for a in range(2)]
    count = 0
    for mask in product(range(2), repeat=8):
        hits = {g for g, j in zip(G, mask) if j}
        full = {x[0][1] for x in classes if set(x) <= hits}
        if len(full) > 1:
            continue
        target = {}
        for pair in classes:
            mean = 0 if not full else 1 if pair[0][1] in full else -1
            for g in pair:
                target[g] = 1 if g in hits else (
                    2*mean-1 if set(pair) & hits else mean)
        b = Matrix([target[h] for h in G])
        assert all(-3 <= v <= 1 for v in b)
        assert all(target[g] == 1 for g in hits)
        assert (D+R)*b == b
        count += 1
    print(count, "admissible contact patterns")


def coefficients():
    eta = sqrt(2)-1
    assert simplify(eta**-2 - 5 - 2*eta) == 0
    k = 3
    a, ap = 64*k*(3+eta), 64*k*(3-eta)
    assert simplify(a - 32*k*(1+eta**-2)) == 0
    u, v = 12, 29
    p, pp = 64*(u+v*eta), 64*(u-v*eta)
    sample = eye(8)[[1, 3, 5, 7, 0, 2, 4, 6], :]
    block, shift = zeros(8), zeros(8)
    for h, l in product(G, repeat=2):
        sign = zeta(h)*zeta(l)
        value = (p+pp*sign+(a+ap*sign)*xi(h)*xi(l))/64
        vh = Q(int(h == (0, 0))-int(h == (2, 0)), 2)+Q(zeta(h), 8)
        moved = (p+pp*sign)*(8*vh*xi(l)+8)/64
        scale = 1 if sign == 1 else eta
        for w in (value, moved):
            count = simplify(w/scale)
            assert count.is_integer and count >= 0
        term = translate(h)*sample*translate(l)
        block += value*term
        shift += moved*term
    target = a*E*sample*E+ap*F*sample*F+p*P*sample*P+pp*R*sample*R
    correction = (p*((D+R)*sample*E+8*P*sample*P)
                  + pp*((D+P)*sample*F+8*R*sample*R))
    assert (target-block).applyfunc(simplify) == zeros(8)
    assert (correction-shift).applyfunc(simplify) == zeros(8)
    assert E*correction == F*correction == zeros(8)
    # Convergents to eta give a large first member and a small second one.
    u, v = 0, 1
    for _ in range(40):
        u, v = v, 2*v+u
    assert (u+v*eta) > 10**12 and abs(u-v*eta) < Q(1, 10**12)
    print("64 pairs of fixed and shift coefficients, two triangular blocks")


def quaternions():
    alpha = 1+sqrt(2)
    q = diag(1, -alpha, -alpha, alpha**2)
    ri = Matrix([[0, alpha, 0, 0], [1, 0, 0, 0],
                 [0, 0, 0, -alpha], [0, 0, -1, 0]])
    rj = Matrix([[0, 0, alpha, 0], [0, 0, 0, alpha],
                 [1, 0, 0, 0], [0, 1, 0, 0]])
    rot = ((eye(4)+rj*ri/alpha)/sqrt(2)).applyfunc(simplify)
    assert (rot**4 + eye(4)).applyfunc(simplify) == zeros(4)
    assert (rot.T*q*rot-q).applyfunc(simplify) == zeros(4)
    assert (ri.T*q*ri+alpha*q).applyfunc(simplify) == zeros(4)
    assert (rot*ri*rot-ri).applyfunc(simplify) == zeros(4)
    row = Matrix([[1, 2, 3, 4]])
    for i, j in product(range(2), repeat=2):
        rows = [row*rot**k for k in (i, i+2)]
        rows.extend(row*rot**k*ri for k in (j, j+2))
        assert simplify(Matrix.vstack(*rows).det()) != 0
    print("dihedral similarities and four two-sided row tests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    orbits()
    coefficients()
    quaternions()
