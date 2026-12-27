#!/usr/bin/env python3
"""Exact checks of coefficient synchronization, the response query and cuts."""
from itertools import product
from math import comb
import numpy as np


def check_balance():
    # Ordinary real list price on one Eisenstein line with basis 1, sqrt(-3).
    h = np.diag([1, 3])
    j = np.array([[0, -3], [1, 0]])
    mu = np.array([[1, 0, 0, -3], [0, 1, 1, 0]])
    # Adjoint of mu times 3 for the product price.
    star = np.array([[3, 0], [0, 3], [0, 3], [-1, 0]])
    assert np.array_equal(np.kron(h, h)@star, 3*mu.T@h)
    assert np.array_equal(mu@star, 6*np.eye(2))
    assert np.array_equal(star@mu, 3*np.eye(4)-np.kron(j, j))
    print("Two copies agree on the balanced scalar with squared gain 2.")


def check_decoder(p):
    # Compute p^2 times the rational orthogonal extension, including constants.
    pairs = list(product(range(p), repeat=2))
    u = -np.ones((p**3, p**3), dtype=np.int64)
    for i, (s, t) in enumerate(pairs):
        u[i*p:(i+1)*p, i*p:(i+1)*p] += p
        for j, (a, c) in enumerate(pairs):
            shift = (a*s+c*t) % p
            for b in range(p):
                u[i*p+(b+shift) % p, j*p+b] += p
    assert np.array_equal(u.T@u, p**4*np.eye(p**3, dtype=np.int64))
    # One coherent response followed by the inverse reads every slope.
    for i, (a, c) in enumerate(pairs):
        w = np.zeros(p, dtype=np.int64)
        w[:4] = [1, -1, 1, -1]
        raw = np.stack([np.roll(w, a*s+c*t) for s, t in pairs])
        expected = np.zeros(p**3, dtype=np.int64)
        expected[p*i:p*i+p] = p**3*w
        assert np.array_equal(u.T@raw.reshape(-1), expected)
        assert np.array_equal(raw.sum(axis=0), w*p**2 if i == 0 else 0*w)
    print(f"All {p**2} slopes over F_{p} decoded and their zero test verified.")


def check_scalar_cuts(p):
    top = 4*(p-1)
    # At each degree exactly one monomial is killed by all raising maps.
    counts = [0]*(top+1)
    leading = [0]*(top+1)
    for alpha in product(range(p), repeat=4):
        counts[sum(alpha)] += 1
        if all(alpha[j] == 0 or alpha[i] == p-1 for i in range(4) for j in range(i+1, 4)):
            leading[sum(alpha)] += 1
    assert leading == [1]*(top+1)
    assert counts == counts[::-1]
    for k in range(p):
        assert sum(counts[-1-k:]) == comb(k+4, 4)
    print(f"All {p**4} monomials pass the shear and dual-degree checks.")


def check_frames(p):
    # Independently invert each radial coordinate-correction block.
    # For random v_mu homogeneous of degree r+1 form the metric shift
    # by symmetrized derivatives before contracting with the coordinate.
    rng = np.random.default_rng(45)

    def index(alpha, i, n):
        return tuple(t+(n if j == i else 0) for j, t in enumerate(alpha))

    def add(poly, alpha, val):
        poly[alpha] = (poly.get(alpha, 0) + int(val)) % p

    for r in range(1, 9):
        mon = [a for a in product(range(r+2), repeat=4) if sum(a) == r+1]
        v = [dict(zip(mon, rng.integers(0, p, size=len(mon)))) for _ in range(4)]
        shift = [{} for _ in range(4)]
        for mu, nu in product(range(4), repeat=2):
            for j, k in ((mu, nu), (nu, mu)):
                for a, value in v[k].items():
                    if a[j]:
                        add(shift[mu], index(index(a, j, -1), nu, 1), value*a[j])
        xv = {}
        for mu, part in enumerate(shift):
            for a, value in part.items():
                add(xv, index(a, mu, 1), value*pow(2*(r+1), -1, p))
        for mu, part in enumerate(shift):
            for a in mon:
                recover = (part[a]-(a[mu]+1)*xv[index(a, mu, 1)])*pow(r, -1, p) % p
                assert recover == v[mu][a]
    print("Radial changes inverted from symmetrized derivatives through degree 8.")


def free(k):
    c = lambda j: comb(j+3, 3)
    d = lambda j: comb(j+4, 4)
    f = 42*c(k+2)+222*c(k+1)-16*c(k)-6
    b = f-16*c(k+3)+28
    # Time/temporal controls, based coordinate changes and internal changes.
    assert b == f+(16*d(k+2)-4)-4*(d(k+3)-5)-12*(d(k+3)-1)
    return b


def check_flow():
    sizes = [free(k) for k in range(30)]
    assert sizes[0] == 994 and all(s % 2 == 0 for s in sizes)
    assert all(a < b for a, b in zip(sizes, sizes[1:]))
    # Basis entries of the contrast projections in two consecutive cuts.
    # m,n are the actual refinement multiplicities for orders 0,1,2.
    p = 13
    m, n = (p**(sizes[j+1]-sizes[j]) for j in (0, 1))
    assert m*n == p**(sizes[2]-sizes[0])
    for equal_fine, equal_middle in [(True, True), (False, True), (False, False)]:
        # Multiply every projector entry by m*n to stay over integers.
        direct = (m*n if equal_fine else 0)-1
        first = (m*n if equal_fine else 0)-(m if equal_middle else 0)
        second = (m if equal_middle else 0)-1
        assert direct == first+second
    assert all(sizes[j+3]-3*sizes[j+2]+3*sizes[j+1]-sizes[j] == 232
               for j in range(len(sizes)-3))
    print("Pointed counts, third difference 232 and exact composition verified.")


def check_retention():
    # Span the orbit of a nonhomogeneous residual under actual reversible
    # scalar edits on a pair of coordinates. Use no derivative operations.
    p, k = 7, 3
    mon = [a for a in product(range(k+1), repeat=4) if sum(a) <= k]
    index = {a: i for i, a in enumerate(mon)}
    d = len(mon)
    identity = np.eye(d, dtype=np.int64)
    ops = []
    for i in range(4):
        unit = identity.copy()
        for a in mon:
            if sum(a) < k:
                b = list(a)
                b[i] += 1
                unit[index[tuple(b)], index[a]] += 1
        ops.append(unit)
        for j in range(4):
            if i == j:
                continue
            shear = identity.copy()
            for a in mon:
                for l in range(1, a[i]+1):
                    b = list(a)
                    b[i] -= l
                    b[j] += l
                    shear[index[tuple(b)], index[a]] += comb(a[i], l)
            ops.append(shear)
    generators = [np.kron(np.eye(2, dtype=np.int64), op) for op in ops]
    generators.extend(np.kron(np.array(e), identity)
                      for e in ([[1, 1], [0, 1]], [[1, 0], [1, 1]]))
    rng = np.random.default_rng(238)
    for j in range(k+2):
        allowed = [i for i in range(2*d) if sum(mon[i % d]) >= j]
        q = np.zeros(2*d, dtype=np.int64)
        q[allowed] = rng.integers(1, p, size=len(allowed))
        base = {}
        queue = [q]
        while queue:
            v = queue.pop()
            for i in sorted(base):
                if v[i]:
                    v = (v-v[i]*base[i]) % p
            if v.any():
                t = np.flatnonzero(v)[0]
                base[t] = (v*pow(int(v[t]), -1, p)) % p
                assert t in allowed
                queue.extend((op@base[t]) % p for op in generators)
        assert sorted(base) == allowed
    print("All five failure orders give the predicted dual orbit at k=3.")

    # Check the exact mark of every coset-uniform vector via shifts of a
    # shared zero-mean answer. Entries multiplied by |V|*p are integers.
    p = 5
    v = np.array(list(product(range(p), repeat=2)))
    zero_mean = p*np.eye(p, dtype=np.int64)-np.ones((p, p), dtype=np.int64)
    for depth in (0, 1, 2):
        y = v[:, :depth]
        cosets = (y[:, None] == y[None, :]).all(axis=2)
        total = np.zeros((p**3, p**3), dtype=np.int64)
        for f in product(range(p), repeat=depth):
            shifts = y@np.array(f, dtype=np.int64)
            rows = np.vstack([np.roll(np.eye(p, dtype=np.int64), i, axis=0)
                              for i in shifts])
            proj = rows@zero_mean@rows.T
            assert not (total@proj).any()
            assert np.array_equal(proj@proj, p**3*proj)
            total += proj
        assert np.array_equal(total, p**depth*np.kron(cosets, zero_mean))
    print("Exact joint marks work at every quotient dimension on the two-address test.")


if __name__ == "__main__":
    check_balance()
    check_decoder(5)
    check_decoder(7)
    check_scalar_cuts(13)
    check_frames(13)
    check_flow()
    check_retention()
