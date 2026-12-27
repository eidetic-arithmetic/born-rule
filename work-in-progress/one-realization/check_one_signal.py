#!/usr/bin/env python3
"""Integer minor certificate for the one-signal inverse.

Reduce the Gaussian integer equation and its complex conjugate at i=5 mod
13. Stacking them is an invertible change from real and imaginary rows.
Only Python integer arithmetic is used. No input data files are required.
"""
from itertools import combinations, product

PRIME = 13
PAIRS = list(combinations(range(5), 2))


def generators(i):
    for lo, hi in ((0, 3), (3, 5)):
        for x, y in combinations(range(lo, hi), 2):
            yield {(x, y): 1, (y, x): -1}
            yield {(x, y): i, (y, x): i}
        for x in range(lo, hi-1):
            yield {(x, x): i, (x+1, x+1): -i}
    yield {(x, x): i*a for x, a in enumerate((-2, -2, -2, 3, 3))}


def act(x, v):
    """The induced action on the ten pairs followed by the dual five."""
    out = [0]*15

    def put(j, k, y):
        if j != k:
            out[PAIRS.index((min(j, k), max(j, k)))] += (1 if j < k else -1)*y

    for (a, b), value in x.items():
        for n, (s, t) in enumerate(PAIRS):
            if s == b:
                put(a, t, value*v[n])
            if t == b:
                put(s, a, value*v[n])
        out[10+b] -= value*v[10+a]
    return out


def table(i):
    assert (i*i+1) % PRIME == 0
    seq = iter([pow(n+11, 7, 1009) % 5 - 2 for n in range(720)])

    def number():
        return next(seq)+i*next(seq)

    # Four arrays in order: value and three spatial derivatives.
    blocks = [[[[number() for _ in range(15)] for _ in range(2)]
               for _ in range(3)] for _ in range(4)]
    w = blocks[0]
    c = [(1, 0, 0, 1), (0, 1, 1, 0), (0, -i, i, 0), (1, 0, 0, -1)]

    def spin(b, u):
        return [[[b[2*j]*s+b[2*j+1]*t for s, t in zip(*v)]
                 for j in range(2)] for v in u]

    def column(u):
        return [z % PRIME for v in u for row in v for z in row]

    dt = [spin(c[j], blocks[j]) for j in (1, 2, 3)]
    blocks[0] = [[[-sum(d[f][k][m] for d in dt) for m in range(15)]
                  for k in range(2)] for f in range(3)]
    cols = [column(spin(b, u)) for u in blocks for b in c]
    for j, z in product(range(4), (1, i)):
        cols.append(column(spin([z*int(s == j) for s in range(4)], w)))
    for b, x in product(c, generators(i)):
        cols.append(column(spin(b, [[act(x, row) for row in v] for v in w])))
    assert len(cols) == 72
    return list(zip(*cols))


def pivots(matrix):
    basis = {}
    chosen = []
    product_of_pivots = 1
    for n, row in enumerate(matrix):
        v = list(row)
        for j in range(len(v)):
            if v[j]:
                if j not in basis:
                    a = pow(v[j], -1, PRIME)
                    product_of_pivots = product_of_pivots*v[j] % PRIME
                    basis[j] = [a*z % PRIME for z in v]
                    chosen.append(n)
                    break
                v = [(s-v[j]*t) % PRIME for s, t in zip(v, basis[j])]
    return list(basis), chosen, product_of_pivots


def check_cotton():
    # Compute the stress derivative directly with both metrics in
    # F_{mu alpha} F_nu{}^alpha and its trace. The output is twice
    # the stress variation, ordered by i<j and then k.
    free = [(l, i, j) for l, i, j in product(range(2), range(3), range(3))
            if (i, j) != (2, 2)]
    sign = [1, -1, -1, -1]

    def curl(x):
        return [x[(i+1) % 3][(i+2) % 3]-x[(i+2) % 3][(i+1) % 3]
                for i in range(3)]

    def field(e, b):
        f = [[0]*4 for _ in range(4)]
        for i in range(3):
            f[0][i+1], f[i+1][0] = e[i], -e[i]
            j, k = (i+1) % 3+1, (i+2) % 3+1
            f[j][k], f[k][j] = b[i], -b[i]
        return f

    f = field([1, 0, 0], [0, 0, 0])

    def variation(m):
        e, b = [[[int(m == (l, i, j)) for j in range(3)] for i in range(3)]
                for l in range(2)]
        for t in (e, b):
            t[2][2] = -t[0][0]-t[1][1]
        df = [field([-z for z in curl(b)], curl(e))]
        df += [field(x, y) for x, y in zip(e, b)]

        def stress(i, j, k):
            d = df[i]
            dot = sum(sign[a]*sign[h]*f[a][h]*d[a][h]
                      for a, h in product(range(4), repeat=2))
            return sign[j]*int(j == k)*dot - 2*sum(
                sign[h]*(d[j][h]*f[k][h]+f[j][h]*d[k][h]) for h in range(4))

        return [(stress(i, j, k)-stress(j, i, k)) % PRIME
                for i, j in combinations(range(4), 2) for k in range(4)]

    cols, _, _ = pivots(list(zip(*(variation(m) for m in free))))
    assert len(cols) == 16
    print("All 16 independent central gauge derivatives detected in the scale test.")


def main():
    rows = table(5) + table(-5)
    assert len(rows) == 180 and all(len(v) == 72 for v in rows)
    assert all(sum(v[5*j] for j in range(4)) % PRIME == 0 for v in rows)
    cols, chosen, product_ = pivots(rows)
    print("Rank:", len(cols), "omitted columns:", sorted(set(range(72))-set(cols)))
    print("Original row indices:", chosen)
    print("Product of successive unnormalized pivots:", product_)
    assert len(cols) == 71
    assert chosen == [*range(62), 75, 76, *range(90, 95), 105, 107]
    assert set(cols) == set(range(72))-{15}
    inversions = sum(a > b for j, a in enumerate(cols) for b in cols[j+1:])
    assert (product_, inversions % 2) == (7, 1)

    # Independent determinant by pivoting on successive columns
    # of the specified square submatrix, without normalizing the rows.
    a = [[z for j, z in enumerate(rows[k]) if j != 15] for k in chosen]
    det = 1
    for j in range(71):
        i = next(i for i in range(j, 71) if a[i][j] != 0)
        if i != j:
            a[j], a[i] = a[i], a[j]
            det = -det
        det = det*a[j][j] % PRIME
        for k in range(j+1, 71):
            factor = a[k][j]*pow(a[j][j], -1, PRIME)
            a[k] = [(x-factor*y) % PRIME for x, y in zip(a[k], a[j])]
    assert det == 6
    print("Specified 71-square determinant mod 13:", det)
    check_cotton()


if __name__ == "__main__":
    main()
