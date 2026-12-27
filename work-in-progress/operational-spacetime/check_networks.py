"""Exact tests of anonymous comparison patterns, transfer scores and holonomy."""
from fractions import Fraction as Q
from itertools import product

from check_detours import dot, add, mul, sub, cross, polytope


def eye(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def transpose(a):
    return tuple(zip(*a))


def matmul(a, b):
    return tuple(tuple(dot(x, y) for y in transpose(b)) for x in a)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def power(a, r):
    v = eye(len(a))
    for _ in range(r):
        v = matmul(a, v)
    return v


def moments(p):
    sides = polytope(p)
    total = sum(cross(a, b) for a, b in sides)
    far, near = [], []
    for a, b in sides:
        t = cross(a, b)/total
        z = mul(Q(1, 2), add(a, b))
        slope = max(p, key=lambda v: dot(z, v))
        far.append((slope, t))
        for v, k in zip((a, z, b), (1, 4, 1)):
            near.append((v, k*t/6, slope))
    # Uncentered and centered paths, computed by explicitly summing over
    # the fresh partner in every term. No use of the covariance formula.
    def kernel(x, y):
        u, _, a = x
        v, weight, b = y
        xmean = ymean = corr = 0
        for w, t in far:
            first = dot(u, sub(a, w))-1
            second = dot(v, sub(b, w))-1
            xmean += t*first
            ymean += t*second
            corr += t*first*second
        return weight*corr, weight*(corr-xmean*ymean)
    rows = [[kernel(x, y) for y in near] for x in near]
    k, k0 = (tuple(tuple(z[j] for z in row) for row in rows) for j in [0, 1])
    assert trace(k) >= trace(k0) > Q(1, 2)
    for j in (2, 3, 4):
        assert trace(power(k, j)) >= trace(power(k0, j)) > Q(1, 2**(2*j-1))
    # Recover the two nonzero squared eigenvalues by power sums.
    p1, p2, p3 = [trace(power(k0, j)) for j in (2, 4, 6)]
    e2 = (p1**2-p2)/2
    assert e2 > 0 and p3-p1*p2+e2*p1 == 0


def join(a, b):
    """Uniform signed coordinate partners have the required second moment."""
    return sum(Q(dot(a, v)*dot(b, v), len(a)) for v in eye(len(a)))


def transfer_score(samples):
    d = len(samples[0][0])
    e = len(samples[0][1])
    return Q(d*d*e, len(samples)**2)*sum(join(a, b)*join(s, t)
                                        for (a, s), (b, t) in product(samples, repeat=2))


def walk(edges):
    """Enumerate independent edge trials, rather than composing their actions."""
    d, count = len(edges[0][0]), len(edges)
    expectation = 0
    # Independent sign reversals of input and output occur twice and cancel.
    for starts in product(eye(d), repeat=count):
        endpoints = []
        for (a, forward), u in zip(edges, starts):
            v = tuple(dot(row, u) for row in a)
            endpoints.append((u, v) if forward else (v, u))
        local = 1
        for i in range(count):
            local *= join(endpoints[i-1][1], endpoints[i][0])
        expectation += local / d**count
    return d**(2*count)*expectation


def holonomy():
    r = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    t = ((1, 0), (0, -1))
    u = eye(2)
    samples = [(a, tuple(dot(row, a) for row in r))
               for v in u for a in [v, mul(-1, v)]]
    assert transfer_score(samples) == 1
    assert transfer_score([(v, w) for v, w in product([a for a, _ in samples], repeat=2)]) == 0
    assert transfer_score([(a, b+(0,)) for a, b in samples]) == 1
    for n in range(1, 5):
        for choices in product([(r, True), (r, False), (t, True)], repeat=n):
            m = u
            for a, forward in choices:
                m = matmul(a if forward else transpose(a), m)
            assert walk(choices) == trace(m)
    for d in range(1, 9):
        x = eye(d)
        a = x[1:]+x[:1]
        b = x[1:]+(mul(-1, x[0]),)
        for j in range(1, d):
            assert trace(power(a, j)) == trace(power(b, j)) == 0
        assert trace(power(a, d)) == d and trace(power(b, d)) == -d


if __name__ == "__main__":
    moments([(1, 0), (-1, 0), (0, 1), (0, -1)])
    moments([(3, 0), (0, 3), (-3, -3)])
    holonomy()
    print("cycle moments, rank recovery, isometries, 120 walks and signed shifts through d=8 passed")
