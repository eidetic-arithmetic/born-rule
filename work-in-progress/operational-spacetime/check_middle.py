"""Finite witnesses for the unordered triple reader in two null coordinates."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def before(x, y):
    return x[0] < y[0] and x[1] < y[1]


def vol(x, y):
    assert before(x, y)
    return (y[0]-x[0])*(y[1]-x[1])


def accept(triple, threshold):
    x, p, y = sorted(triple)
    if not (before(x, p) and before(p, y)):
        return False
    a, b = vol(x, p), vol(p, y)
    return min(a, b) >= threshold(p)*max(a, b)


def component(a, pool, linked):
    group, active = {a}, [a]
    while active:
        u = active.pop()
        for b in pool-group:
            if linked(u, b):
                group.add(b)
                active.append(b)
    return group


def recover(size, threshold):
    # Only the co-occurrence relation on a finite grid is supplied. Include
    # a witness for each comparable pair as well as all original grid triples.
    points = list(product(range(size), repeat=2))
    Random(96).shuffle(points)
    graph = [set() for _ in points]
    for i, j in combinations(range(len(points)), 2):
        x, y = points[i], points[j]
        mid = tuple(Q(a+b, 2) for a, b in zip(x, y))
        if any(accept([x, y, w], threshold) for w in [mid]+points):
            graph[i].add(j)
            graph[j].add(i)
    # Omit the two isolated corners. Work on this connected component only.
    first = next(i for i, g in enumerate(graph) if g)
    pending = [(first, next(iter(graph[first])), True)]
    future = {}
    while pending:
        i, j, orient = pending.pop()
        if i in future:
            assert (j in future[i]) == orient
            continue
        group = component(j, graph[i], lambda x, y: x not in graph[y])
        future[i] = group if orient else graph[i]-group
        for k in graph[i]:
            pending.append((k, i, k not in future[i]))
    assert len(future) == size*size-2
    signs = {(j in future[i]) == before(points[i], points[j])
             for i in future for j in graph[i]}
    assert len(signs) == 1


def compare(lam):
    # The negative branch gives comparable witnesses at all band endpoints.
    p = (0, 0)
    candidates = list(product(range(1, 5), repeat=2))
    levels = {r*vol(p, y) for r in (lam, Q(1), 1/lam) for y in candidates}
    past = [(-t/(1+t), -(1+t)) for t in levels]
    witnesses = {x: {z for z in past if accept([z, p, x], lambda _: lam)}
                 for x in candidates}
    for x, y in product(candidates, repeat=2):
        result = all(any(z == w or before(z, w) for w in witnesses[x])
                     for z in witnesses[y])
        assert result == (vol(p, x) <= vol(p, y))


def zigzag():
    # Two independent translations along pairs of intervals of area four.
    starts = {(2*i-j, -i+2*j) for i, j in product(range(7), repeat=2)}
    intervals = {(p, (p[0]+a, p[1]+b)) for p in starts
                 for a, b in ((1, 4), (2, 2), (4, 1))}
    assert {vol(x, y) for x, y in intervals} == {4}
    reached = component(next(iter(intervals)), intervals,
                        lambda s, t: s[0] == t[0] or s[1] == t[1])
    assert reached == intervals


if __name__ == "__main__":
    recover(8, lambda _: Q(1))
    recover(8, lambda p: Q(1, 3) if p[0] >= p[1] else Q(9, 10))
    for lam in (Q(1), Q(9, 10), Q(2, 5), Q(1, 1000)):
        compare(lam)
    zigzag()
    print("Two orientations up to reversal, 1024 ordinal tests and 147 linked intervals")
