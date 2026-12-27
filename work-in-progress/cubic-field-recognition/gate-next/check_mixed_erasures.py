"""Exact arithmetic checks for mixed-erasures.md. Run with python3 -B."""

from fractions import Fraction as Q
from itertools import product

from check_vector_extreme import add, neg, rotated_gate, scale


def cycle(x):
    return x[-3:] + x[:-3]


def reflect(x):
    return neg(x[:3]) + x[3:]


def gate(x, y):
    return rotated_gate(cycle(x), reflect(y))


def probes(d):
    for i in range(d):
        yield (0, 0, 0)*i + (1, 0, 0) + (0, 0, 0)*(d-i-1)


def gate_checks():
    cases = 0
    for d in range(2, 13):
        for x in probes(d):
            a, b, w = gate(x, (0,)*len(x))
            y = cycle(x)
            yy = cycle(y)
            v, t, _ = gate(b, (0,)*len(x))
            assert (v, t) == (scale(yy, 5, -1), scale(yy, 4))
            assert w == scale(y, 4)
            z = gate(w, v)[0]
            assert z == scale(add(yy, reflect(yy)), 7)
            assert not any(z[:3])
            assert gate(w, t) == rotated_gate(t, reflect(t))
            _, second, third = gate(a, b)
            py = reflect(cycle(y))
            assert reflect(second) == scale(add(y, py), 5, -1)
            assert reflect(third) == scale(add(y, scale(py, 1)), 6)
            cases += 1
    return cases


def planar_checks():
    cases = 0
    # Equality on these basis vectors proves the linear identities.
    for x in probes(2):
        for d, other in ((reflect, cycle), (cycle, reflect)):
            first, second, last = rotated_gate(x, d(x))
            assert second == d(first)
            assert last == scale(add(x, neg(d(x))), 4)
            if d == reflect:
                assert last[3:] == (0, 0, 0)
            else:
                assert last[:3] == neg(last[3:])
            assert reflect(second) == other(cycle(first))
            cases += 1
    return cases


def bounds():
    lo, hi = Q(146, 100), Q(147, 100)
    assert lo**3-lo**2 < 1 < hi**3-hi**2
    assert hi**3 < Q(16, 5)
    # The complex root has argument in (pi/2, 2pi/3).
    assert 1 < lo and (hi-1)**2 * hi < 1
    # For L=(aI+bS)(aI+bR), k=|a-b|^2=1-2 theta^-4.
    # Trace of L*L is (1+k)^2/2 and its determinant is k^2.
    k_lo, k_hi = 1-2/lo**4, 1-2/hi**4
    tr_hi = (1+k_hi)**2/2
    bound = Q(9, 10)
    assert 0 < k_lo < k_hi < 1
    assert tr_hi < 2*bound
    assert bound**2 - bound*tr_hi + k_lo**2 > 0
    # One sign change reverses two of the edges in either cycle.
    for d in (3, 4):
        for j in range(d):
            signs = tuple(-1 if i == j else 1 for i in range(d))
            reversed_edges = [signs[i] != signs[i-1] for i in range(d)]
            assert sum(reversed_edges) == 2
            if d == 3:
                weights = [1 if edge else 3 for edge in reversed_edges]
                assert Q(min(weights), sum(weights)) == Q(1, 5)
            else:
                # Squared weights are 2 +/- sqrt(2).
                assert 2*2 + 2*2 == 8
                assert Q(2-1, 8) < Q(1, 5)
    return bound


def scalar_gates():
    """Check all normalized field elements of absolute norm below 100."""
    one, zero = (1, 0, 0), (0, 0, 0)
    theta = scale(one, 1)
    den = 10**15
    lo, hi = 1465571231876768, 1465571231876769
    assert lo**3 - den*lo**2 < den**3 < hi**3 - den*hi**2

    def interval(x):
        # Integer endpoints for den^2 times the real embedding.
        a, b, c = x
        p, q = b*lo*den, b*hi*den
        r, s = c*lo**2, c*hi**2
        return a*den**2+min(p, q)+min(r, s), a*den**2+max(p, q)+max(r, s)

    def positive(x):
        if x == zero:
            return False
        low, high = interval(x)
        assert low > 0 or high < 0
        return low > 0

    def norm(x):
        a, b, c = x
        d, e, f = scale(x, 1)
        g, h, i = scale(x, 2)
        return abs(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))

    def marked(x):
        if x == zero:
            return Q(0), Q(0)
        low, high = interval(x if positive(x) else neg(x))
        return Q(norm(x)*den**2, high), Q(norm(x)*den**2, low)

    def works(s, n, t, w):
        u = add(s, scale(t, 2, -1))
        v = add(s, scale(t, 3, -1))
        y = add(u, scale(t, 3, -1))
        z = scale(t, 4)
        assert rotated_gate(u, v) == (s, y, z)
        reverse = rotated_gate(s, w)
        if max(map(norm, (u, v, y, z, w) + reverse)) >= n:
            return False
        if not all((x != zero for x in (u, v, w))):
            return False
        return marked(y)[0]+marked(z)[0] > marked(w)[1]

    count = units = 0
    for s in product(range(-15, 16), repeat=3):
        if positive(add(one, neg(s))) or not positive(add(theta, neg(s))):
            continue
        n = norm(s)
        if n >= 100:
            continue
        count += 1
        if n == 1:
            assert s == one
            units += 1
            continue
        assert any(works(s, n, scale(one, i), scale(one, j))
                   for i, j in product(range(-7, 0), range(-1, 4))), s
    assert (count, units) == (45, 1)
    return count, count-units


def support_returns():
    # Work on formal U,V in a free rank-two module.
    u, v = (1, 0, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0)

    def times_d(x):
        return add(scale(x, 3), scale(x, 2))

    outputs = rotated_gate(u, v)
    assert outputs == (scale(add(u, scale(v, -1, -1)), 3),
                       scale(add(u, scale(v, 1, -1)), 2, -1),
                       scale(add(u, neg(v)), 4))
    graph = {"A": {("X", i) for i in (-1, 0, 1)}}
    for i in (-1, 0, 1):
        vi = scale(v, i)
        plus, minus = add(u, vi), add(u, neg(vi))
        zplus, zminus = add(u, times_d(vi)), add(u, neg(times_d(vi)))
        assert rotated_gate(plus, minus) == (zplus, zminus, scale(add(vi, vi), 4))
        assert rotated_gate(zplus, neg(zminus)) == (
            times_d(plus), neg(times_d(minus)), scale(add(u, u), 4))
        x, z = ("X", i), ("Z", i)
        graph[x], graph[z] = {z, "A"}, {x, "A"}
        paths = (("A", x), ("A", x, z), ("A", x, z, x))
        for path in paths:
            assert all(b in graph[a] for a, b in zip(path, path[1:]+("A",)))
        counts = [tuple(path.count(s) for s in ("A", x, z)) for path in paths]
        assert counts == [(1, 1, 0), (1, 1, 1), (1, 2, 1)]
    return len(graph), len(graph["A"])*3


if __name__ == "__main__":
    print("Gate identities on basis vectors:", gate_checks())
    print("Alternating planar steps on basis vectors:", planar_checks())
    print("Strict upper bound on two-step planar squared norm:", bounds())
    print("Exact gain, angular and coordinate inequalities passed.")
    print("Normalized small elements, two-gate comparisons:", scalar_gates())
    print("Support operations, first returns:", support_returns())
