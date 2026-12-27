#!/usr/bin/env python3
"""Compare ordinary high-coordinate trials to independently marked derivatives.

Use the 11 metric variation density of a diagonal time-dependent spatial
metric (a²,b²,c²) with temporal gauge and A_2=uX, A_3=vY, A_1=0.
The three generators X,Y,[X,Y] are orthogonal of squared length 2/5.
Check the full row, its gravitational and gauge pieces, and a gauge row.
All coefficients are reduced modulo p. No numerical differencing is used.
"""
from itertools import product
from random import Random


class Series:
    """A series in time and commuting individually square-zero markers."""
    p = 103
    k = 8

    def __init__(self, rows):
        self.rows = {mask: [z % self.p for z in row[:self.k+1]]
                     for mask, row in rows.items()}

    def __add__(self, other):
        h = {}
        for mask in self.rows.keys() | other.rows.keys():
            l = self.rows.get(mask, [])
            r = other.rows.get(mask, [])
            h[mask] = [(l[j] if j < len(l) else 0) + (r[j] if j < len(r) else 0)
                       for j in range(max(len(l), len(r)))]
        return Series(h)

    def __mul__(self, other):
        if isinstance(other, int):
            return Series({k: [other*z for z in r] for k, r in self.rows.items()})
        h = {}
        for i, l in self.rows.items():
            for j, r in other.rows.items():
                if i & j:
                    continue
                out = h.setdefault(i | j, [0]*(self.k+1))
                for s, x in enumerate(l):
                    if x:
                        for t, y in enumerate(r[:self.k+1-s]):
                            out[s+t] += x*y
        return Series(h)

    def derivative(self):
        return Series({m: [i*x for i, x in enumerate(r) if i]
                       for m, r in self.rows.items()})

    def inverse(self):
        # Solve one triangular system in each subset of the labels.
        h = {}
        a = pow(self.rows[0][0], -1, self.p)
        for m in range(1 << max(self.rows).bit_length()):
            h[m] = []
            for k in range(self.k+1):
                b = int(k == m == 0)
                for j, r in self.rows.items():
                    if m & j != j:
                        continue
                    for l in range(int(j == 0), min(k+1, len(r))):
                        b -= r[l]*h[m ^ j][k-l]
                h[m].append((a*b) % self.p)
        return Series(h)


def equations(values):
    a, b, c, u, v = values
    ai, bi, ci = a.inverse(), b.inverse(), c.inverse()
    du, dv, db, dc = [f.derivative() for f in (u, v, b, c)]
    h = (db.derivative()*c + dc.derivative()*b + db*dc)*ai
    j = (c*bi*du*du + b*ci*dv*dv + u*u*v*v*bi*ci*(-1))*ai*pow(10, -1, Series.p)
    # Variation with respect to u divided by 2/5.
    e = (a*c*bi*du).derivative()+a*bi*ci*u*v*v
    return (h, j, h+j, e)


def check(a, r):
    rng = Random(97*a+r)
    p = Series.p
    k = a*(r+5)+r
    assert p > k+3
    base = [[1]+[rng.randrange(p) for _ in range(k+2)] for _ in range(5)]
    directions = [[[rng.randrange(p) for _ in range(r+3)] for _ in range(5)]
                  for _ in range(a)]
    Series.k = r+2
    marked = [Series({0: base[i], **{1 << j: d[i] for j, d in enumerate(directions)}})
              for i in range(5)]
    expected = [f.rows[(1 << a)-1][:r+1] for f in equations(marked)]
    assert all(any(row) for row in expected)

    got = [[0]*(r+1) for _ in expected]
    for q in (r+3, r+4, r+5):
        Series.k = a*q+r+2
        weight = 1
        for z in (r+3, r+4, r+5):
            if z != q:
                weight *= z*pow(z-q, -1, p)
        for choice in product([0, 1], repeat=a):
            changed = []
            for i, x in enumerate(base):
                y = x.copy()
                for d, take in zip(directions, choice):
                    if take:
                        for j, z in enumerate(d[i]):
                            y[q+j] += z
                changed.append(Series({0: y}))
            for row, f in zip(got, equations(changed)):
                for j in range(r+1):
                    row[j] += weight*(-1)**(a-sum(choice))*f.rows[0][a*q+j]
    assert [[z % p for z in row] for row in got] == expected
    print(f"All four responses match with {a} directions through {r}, highest query {k}.")


if __name__ == "__main__":
    for count in range(1, 6):
        for degree in (0, 7):
            check(count, degree)
