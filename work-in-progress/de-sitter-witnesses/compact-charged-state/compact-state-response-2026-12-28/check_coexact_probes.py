"""Direct exterior-algebra check of Proposition 2.1.

Run python3 -B check_coexact_probes.py.  The calculation loops through
transverse triples at each individual label and assembles the *whole*
84 by 84 matrix in the basis of exact four-forms at each output type.
We do not use the angle formula for a pair of frequencies.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

DIM = 10
ALL = (1 << DIM)-1


def coordinate(i):
    return tuple(int(i == j) for j in range(DIM))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def negative(v):
    return tuple(-a for a in v)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def labels(bound_squared):
    for length in range(1, bound_squared+1):
        for ix in combinations(range(DIM), length):
            for signs in product((-1, 1), repeat=length):
                p = [0]*DIM
                for i, sign in zip(ix, signs):
                    p[i] = sign
                yield tuple(p)


def perpendicular(p):
    nz = [i for i, a in enumerate(p) if a]
    assert 1 <= len(nz) <= 2
    frame = [coordinate(i) for i in range(DIM) if i not in nz]
    if len(nz) == 2:
        frame.append(tuple(a if i == nz[0] else -a for i, a in enumerate(p)))
    assert all(dot(p, x) == 0 for x in frame)
    assert all(dot(x, y) == 0 for x, y in combinations(frame, 2))
    return frame


@lru_cache(None)
def parity(a, b):
    """Sign of e_a wedge e_b in increasing order. Inputs are bit masks."""
    count = 0
    while a:
        low = a & -a
        count += (b & (low-1)).bit_count()
        a -= low
    return (-1)**count


def wedge(a, b):
    out = defaultdict(int)
    for i, x in a:
        for j, y in b:
            if not (i & j):
                out[i | j] += x*y*parity(i, j)
    return tuple((i, x) for i, x in out.items() if x)


def blade(vectors):
    out = ((0, 1),)
    norm = 1
    for v in vectors:
        out = wedge(out, tuple((1 << i, x) for i, x in enumerate(v) if x))
        norm *= dot(v, v)
    assert norm == sum(x*x for _, x in out)
    return out, norm


@lru_cache(None)
def triples(p):
    return [blade(vectors) for vectors in combinations(perpendicular(p), 3)]


def check(m, n, expected):
    frame = perpendicular(m)
    reverse = defaultdict(list)
    norms = []
    for index, vectors in enumerate(combinations(frame, 3)):
        terms, norm = blade((m,)+vectors)
        norms.append(norm)
        for mask, coef in terms:
            reverse[ALL ^ mask].append((index, coef*parity(ALL ^ mask, mask)))
    assert len(norms) == 84
    moment = defaultdict(Fraction)
    retained = set(labels(n))
    pairs = [(p, add(m, negative(p))) for p in retained
             if add(m, negative(p)) in retained]
    for p, q in pairs:
        for a, aa in triples(p):
            for b, bb in triples(q):
                if a[0][0] & b[0][0] and len(a) == len(b) == 1:
                    continue
                row = defaultdict(int)
                for mask, value in wedge(a, b):
                    for i, coef in reverse[mask]:
                        row[i] += value*coef
                for i, x in row.items():
                    for j, y in row.items():
                        moment[i, j] += Fraction(x*y, aa*bb)
    assert all(i == j or x == 0 for (i, j), x in moment.items())
    histogram = defaultdict(int)
    for i, norm in enumerate(norms):
        histogram[moment[i, i]/norm] += 1
    assert histogram == expected, histogram
    print("N^2 =", n, "  m =", m[:2], "  ordered pairs =", len(pairs),
          "  eigenvalue counts =", {str(x): n for x, n in histogram.items()})


if __name__ == "__main__":
    unit = coordinate(0)
    diagonal = add(unit, coordinate(1))
    check(unit, 1, {0: 84})
    check(unit, 2, {360: 84})
    check(diagonal, 2, {300: 56, 440: 28})
