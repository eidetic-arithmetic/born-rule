"""Exact path and conditional-expectation checks for unary-density and unary-bridges.

Take r=2, z=1/28, pi=(1,2,4)/7.  Use the two scalar rotations and
keep parallel slot edges distinct.  The coefficients through t^3 of

    V_H(e) = F_e(t) product_{splits g in H} (1 + w(e_g) t)

give nonconstant examples through order four.  F_e is defined backwards
by the operated equation, with a constant terminal value.  Scaling back
by z^|H| 2^e gives the original operated total.  These are signed tests
without probability normalization.
"""

from itertools import combinations

N = 10
LIMIT = 22
BASE = 7**LIMIT  # Clear all denominators of the backwards recursion.
ONE = (1, 0, 0, 0)
WEIGHTS = (1, 2, 4)


def mul(a, b):
    return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(4))


def factor(e):
    return (1, 1 + e % 5, 0, 0)


def potentials():
    f = [(BASE, 0, 0, 0)] * (LIMIT+4)
    for e in reversed(range(LIMIT)):
        totals = [sum(w*f[e+j][k] for j, w in enumerate(WEIGHTS, 2))
                  for k in range(4)]
        assert all(x % 7 == 0 for x in totals)
        f[e] = mul(factor(e), tuple(x//7 for x in totals))
    return f


def history(exponents):
    p = ONE
    for e in exponents:
        p = mul(p, factor(e))
    return p


def check_differences(f):
    past = (0, 3, 6)
    gates = (2, 4, 7, 10)
    for e in range(LIMIT):
        now = mul(history(past), f[e])
        after = [mul(history((*past, e)), f[e+j]) for j in range(2, 5)]
        assert all(7*x == sum(w*y[k] for w, y in zip(WEIGHTS, after))
                   for k, x in enumerate(now))
    for d in range(1, 4):
        for degree in (d, d+1):
            cube = gates[:degree]
            for marker in (2, 3, 11):
                val = sum((-1)**(degree-k)*mul(history(past+face), f[marker])[d]
                          for k in range(degree+1) for face in combinations(cube, k))
                assert val == (BASE*history(cube)[d] if degree == d else 0)


def paths(word=(), state=(0, 1), weight=1):
    if len(word) == N:
        yield word, state, weight
        return
    a, p = state
    if a:
        edge = (state, None, (a-1, p))
        yield from paths(word+(edge,), edge[-1], 14*weight)
    else:
        for slot, rotations in enumerate(((-1, 1, 1), (1, -1, 1))):
            for j, (w, rot) in enumerate(zip(WEIGHTS, rotations), 2):
                edge = (state, slot, (j-1, p*rot))
                yield from paths(word+(edge,), edge[-1], w*weight)


def accumulate(table, key, poly, weight):
    row = table.setdefault(key, [0]*5)
    row[0] += weight
    for k, v in enumerate(poly):
        row[k+1] += weight*v


def delta(a, b):
    """Difference of two conditional mean polynomials, with denominator."""
    return tuple(x*b[0]-y*a[0] for x, y in zip(a[1:], b[1:])), a[0]*b[0]


def check_bridges(f):
    # Enumerate the whole chain. Compute conditional means in two ways,
    # by literal path prefixes and by grouping only by the current edge.
    chosen = {(0, 1): ONE}
    front, back, records = {}, {}, []
    mass = changed = 0
    for word, end, weight in paths():
        mass += weight
        last = (N+end[0], end[1])
        prefix = [ONE]
        for n, (start, slot, stop) in enumerate(word):
            prefix.append(mul(prefix[-1], factor(n)) if slot is not None else prefix[-1])
            chosen.setdefault((n+1+stop[0], stop[1]), prefix[-1])
        value = mul(prefix[-1], f[last[0]])
        total = list(mul(chosen[last], f[last[0]]))
        suffix = f[last[0]]
        accumulate(front, (end, word), value, weight)
        for n in reversed(range(N)):
            edge = word[n]
            start, slot, stop = edge
            if slot is not None:
                first = mul(chosen[n, start[1]], factor(n))
                second = chosen[n+1+stop[0], stop[1]]
                diff = tuple(x-y for x, y in zip(first, second))
                assert diff[0] == 0  # A pair of preparations drops one order.
                changed += int(any(diff))
                total = [x+y for x, y in zip(total, mul(diff, suffix))]
                suffix = mul(factor(n), suffix)
            accumulate(front, (end, word[:n]), value, weight)
            accumulate(back, (end, n, edge), suffix, weight)
            accumulate(back, (end, n, start), suffix, weight)
        assert tuple(total) == value
        records.append((word, end, prefix))
    assert mass == 14**N and changed > 0
    nonzero = 0
    for word, end, prefix in records:
        for n, edge in enumerate(word):
            actual, den = delta(front[end, word[:n+1]], front[end, word[:n]])
            local, scale = delta(back[end, n, edge], back[end, n, edge[0]])
            assert local[0] == 0  # Degree d uses prefix degrees at most d-1.
            predicted = mul(prefix[n], local)
            assert all(a*scale == b*den for a, b in zip(actual, predicted))
            nonzero += int(any(actual))
    assert nonzero > 0
    return len(records), changed, nonzero


if __name__ == "__main__":
    f = potentials()
    check_differences(f)
    print("Paths, changed preparations, nonzero bridge differences:", check_bridges(f))
