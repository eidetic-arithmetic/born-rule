"""Recover a finite-dimensional system using only word losses. Standard library."""
from collections import deque
from fractions import Fraction as Q
from functools import cache
from itertools import product


def solve(g, rhs):
    """Solve the positive definite Gram system in exact arithmetic."""
    a = [list(map(Q, row)) + [Q(z)] for row, z in zip(g, rhs, strict=True)]
    for i in range(len(a)):
        assert a[i][i] > 0
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(len(a)):
            if i != j:
                a[j] = [x - a[j][i]*y for x, y in zip(a[j], a[i])]
    return tuple(r[-1] for r in a)


def learn(stations, edges, loss):
    """Edges map command names to (tail, head). No dimension bound."""
    basis = {i: [] for i in stations}
    todo = deque((i, ()) for i in stations)
    counts = [0, 0, 0]

    @cache
    def query(i, x, y):
        if x == y:
            return 0
        if x > y:
            return query(i, y, x)
        counts[0] += 1
        counts[1] = max(counts[1], len(x) + len(y))
        return Q(loss(i, x, y))

    def dot(i, x, y):
        return Q(query(i, (), x) + query(i, (), y) - query(i, x, y), 2)

    def gram(i):
        return [[dot(i, x, y) for y in basis[i]] for x in basis[i]]

    def project(i, x):
        rhs = [dot(i, y, x) for y in basis[i]]
        coef = solve(gram(i), rhs)
        residual = dot(i, x, x) - sum(c*b for c, b in zip(coef, rhs))
        assert residual >= 0
        return coef, residual

    coordinates = {}
    while todo:
        j, w = todo.popleft()
        for e, (i, head) in edges.items():
            if j == head:
                counts[2] += 1
                x = (e,) + w
                coef, residual = project(i, x)
                if residual:
                    coef = (0,) * len(basis[i]) + (1,)
                    basis[i].append(x)
                    todo.append((i, x))
                coordinates[i, x] = coef

    def lookup(i, w):
        a = coordinates[i, w]
        return a + (0,) * (len(basis[i]) - len(a))

    used = counts[:]
    charts = {}
    for e, (i, j) in edges.items():
        b = lookup(i, (e,))
        cols = []
        for w in basis[j]:
            a = lookup(i, (e,) + w)
            cols.append(tuple(u - v for u, v in zip(a, b)))
        charts[e] = b, cols
    matrices = {i: gram(i) for i in stations}
    assert counts == used  # the certificate also gives the map data
    return basis, matrices, charts, tuple(counts)


def replay():
    edges = {"a": (0, 1), "b": (1, 0), "r": (1, 1), "c": (0, 0)}

    def truth(i, w):
        if not w:
            return Q(0), Q(0), Q(0)
        e, *v = w
        tail, j = edges[e]
        assert i == tail
        x, y, z = truth(j, v)
        return {"a": (2*x+1, 2*y, 2*z), "b": (x/2, y/2, z/2),
                "r": (-z, x, y), "c": (x, -y, z)}[e]

    def loss(i, u, v):
        return sum((x-y)**2 for x, y in zip(truth(i, u), truth(i, v)))

    basis, gram, charts, costs = learn(range(2), edges, loss)
    assert [len(b) for b in basis.values()] == [3, 3]
    assert costs[1] <= 13 and costs[2] == 16

    def inferred(i, w):
        if not w:
            return (0,) * len(basis[i])
        e, *v = w
        b, cols = charts[e]
        a = inferred(edges[e][1], v)
        return tuple(x + sum(t*col[k] for t, col in zip(a, cols))
                     for k, x in enumerate(b))

    for i in range(2):
        words = [(i, ())]
        for h in range(7):
            words += [(j, w + (e,)) for k, w in words if len(w) == h
                      for e, (t, j) in edges.items() if k == t]
        for _, w in words:
            coef = inferred(i, w)
            got = tuple(sum(t*truth(i, v)[k] for t, v in zip(coef, basis[i]))
                        for k in range(3))
            assert got == truth(i, w)
    print("two stations, rank 3, readings / depth / extensions", costs)


def move(d, x, s):
    y = x + (1 if x % 2 == s else -1)
    return y if 0 <= y <= d else x


def simplex_loss(d, i, x, y):
    def walk(w):
        z = 0
        for s in reversed(w):
            z = move(d, z, s)
        return z
    return int(walk(x) != walk(y))


def first_difference(d):
    """All pairs of words reduce to a single inverse-word product."""
    todo = deque([(0, 0, 0)])
    seen = {(0, 0)}
    while todo:
        x, y, k = todo.popleft()
        if (x == 0) != (y == 0):
            return k
        for s in (0, 1):
            z = move(d, x, s), move(d+1, y, s)
            if z not in seen:
                seen.add(z)
                todo.append((*z, k+1))
    raise AssertionError("no distinguishing word")


def loops():
    def rotate(v, k):
        x, y = v
        for _ in range(k % 4):
            x, y = -y, x
        return x, y

    def loss(v, w, k):
        return sum((a-b)**2 for a, b in zip(v, rotate(w, k)))
    for v in product(range(-3, 4), repeat=2):
        for k in range(4):
            assert loss(v, v, k) == loss(v, v, -k)
    assert [loss((0, 1), (1, 0), k) for k in [1, -1]] == [0, 4]
    assert loss((0, 0), (0, 0), 1) == 0
    assert loss((1, 0), (1, 0), 2) < 4*loss((1, 0), (1, 0), 1)


if __name__ == "__main__":
    replay()
    loops()
    for d in range(13):
        assert first_difference(d) == 2*d+1
        basis, _, _, costs = learn([0], {s: (0, 0) for s in range(2)},
                                   lambda *args: simplex_loss(d, *args))
        assert len(basis[0]) == d and costs[1] == 2*d+1
    print("mixed quarter-turn probes and sharp simplex depth for d=0..12 passed")
