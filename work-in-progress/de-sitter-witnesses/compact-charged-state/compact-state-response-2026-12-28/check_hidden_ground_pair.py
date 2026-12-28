"""Exact finite checks for A Hidden Ground Pair and the Returning Modes.

Python standard library only. Clifford generator squares are +1.
We keep coefficients in Q(i), never allocating full spin matrices.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def add(*args):
    out = {}
    for a in args:
        for k, v in a.items():
            out[k] = out.get(k, F(0)) + v
    return {k: v for k, v in out.items() if v}


def scale(a, t=1, imag=0):
    """Multiply a by t i^imag."""
    return {(m, (b + imag) % 2): t * (-1)**((b + imag) // 2) * v
            for (m, b), v in a.items() if t}


one = {(0, 0): F(1)}


def mul(*args):
    out = one
    for a in args:
        terms = []
        for (m, i), c in out.items():
            for (n, j), d in a.items():
                inv = sum((m >> (k + 1)).bit_count()
                          for k in range(n.bit_length()) if n & (1 << k))
                terms.append({(m ^ n, i ^ j): c*d*(-1)**(inv + i*j)})
        out = add(*terms)
    return out


def adj(a):
    return {(m, i): (-1)**(i+comb(m.bit_count(), 2))*c for (m, i), c in a.items()}


def generator(k):
    return {(1 << (k - 1), 0): F(1)}


def conj(u, a):
    return mul(u, a, adj(u))


def anti(a, b):
    return add(mul(a, b), mul(b, a))


def check_spin():
    c = [None] + [generator(k) for k in range(1, 12)]
    k, kp = (scale(mul(c[j], c[j+1]), imag=1) for j in (5, 7))
    pp, pm = (scale(add(one, scale(k, s)), F(1, 2)) for s in (1, -1))
    u, v, z = c[1], add(mul(c[1], pp), mul(c[3], pm)), c[9]
    for a in (k, kp, u, v, z):
        assert adj(a) == a and mul(a, a) == one
    assert mul(pp, pm) == {} and add(pp, pm) == one
    for p in (pp, pm):
        assert adj(p) == p and mul(p, p) == p
    for a in (u, v, z):
        assert anti(a, c[11]) == {}
        assert all(m.bit_count() % 2 == 1 for m, _ in a)
    assert anti(u, z) == anti(v, z) == {}
    assert anti(u, v) == scale(pp, 2)
    s = mul(c[5], c[7])
    ell = scale(mul(add(c[1], scale(c[3], -1)), add(c[2], scale(c[4], -1))), F(1, 2))
    assert mul(s, ell) == mul(ell, s)
    for a in (s, ell):
        assert mul(a, adj(a)) == one and mul(a, a) == scale(one, -1)
        for b in (z, c[11]):
            assert conj(a, b) == b
    for b in (k, kp):
        assert conj(s, b) == scale(b, -1) and conj(ell, b) == b
    for j in (1, 2, 3, 4):
        assert conj(ell, c[j]) == c[j+2 if j <= 2 else j-2]
    assert conj(s, u) == u and conj(mul(s, ell), v) == v
    # Transverse parity of two paired transverse coordinates.
    pc = scale(mul(*c[1:5]), -1)
    for a in c[1:5]:
        assert anti(pc, a) == {}
    assert conj(pc, c[5]) == c[5]
    assert 20*comb(9, 3) == 1680 and 20*comb(9, 2) == 720
    assert (720 + comb(10, 3)) // 2 == 420
    print("Clifford identities, conjugations, parity and first-shell counts pass.")


def sign(parts):
    order = sum((tuple(sorted(p)) for p in parts), ())
    assert sorted(order) == list(range(9))
    return (-1)**sum(i > j for i, j in combinations(order, 2))


def check_hodge():
    space = frozenset(range(9))
    triples = list(map(frozenset, combinations(space, 3)))
    terms = 0
    counts = [0]*4
    for a, b in product(triples, repeat=2):
        r, p, q = a & b, a - b, b - a
        c = len(r)
        counts[c] += 1
        images = set()
        for s in map(frozenset, combinations(space - (a | b), 3)):
            i, j = space - s - a, space - s - b
            u = i & j
            assert i - j == q and j - i == p and len(u) == c and not (r & u)
            assert sign([s, r, p, u, q])*sign([s, r, q, u, p]) == (-1)**(3 - c)
            images.add(u)
            terms += 1
        assert len(images) == comb(3+c, c)
    assert sum(counts) == 84**2 and terms == 84*20**2
    assert counts == [84*comb(3, c)*comb(6, 3-c) for c in range(4)]
    print("Hodge contraction on", sum(counts), "inputs,", terms, "signed terms.")
    for c in range(4):
        ambient = range(3+2*c)
        blades = list(map(frozenset, combinations(ambient, c)))
        scalars = []
        for j in range(c+1):
            factor = comb(3+c-j, c-j)
            scalars.append((-1)**j * factor)
            # All sets A of size j are equivalent under permutations.
            a = frozenset(range(j))
            subsets = [frozenset(b) for k in range(j+1) for b in combinations(a, k)]
            for r in blades:
                count = sum(a <= u and not (u & r) for u in blades)
                assert count == factor * sum((-1)**len(b) for b in subsets if b <= r)
        assert all(scalars)
        print("Intersection", c, "filtration scalars", scalars)


def check_second_shell():
    axes = {tuple(s*int(i == j) for j in range(10))
            for s in (-1, 1) for i in range(10)}
    labels = axes | {tuple(x+y for x, y in zip(a, b))
                     for a, b in product(axes, repeat=2)
                     if not sum(x*y for x, y in zip(a, b))}
    assert len(labels) == 200
    for ell in labels:
        basis = {}
        for q in labels:
            if tuple(x-y for x, y in zip(ell, q)) not in labels:
                continue
            v = list(map(F, q))
            for j, col in basis.items():
                v = [x-v[j]*y for x, y in zip(v, col)]
            if any(v):
                j = next(i for i, x in enumerate(v) if x)
                basis[j] = [x/v[j] for x in v]
                if len(basis) == 10:
                    break
        assert len(basis) == 10
    print("All 200 nonzero labels through the second shell have full splitting span.")


if __name__ == "__main__":
    check_spin()
    check_hodge()
    check_second_shell()
