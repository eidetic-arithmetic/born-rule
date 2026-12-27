"""Check the exit graph against full routing, the two hexagons and sharp families."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt

from check_adaptation import disk, first
from check_cap_load import norm, polar, times
from check_cuts import V, atom, det, matching, positive, sub


def excess(edges):
    # A loop contributes two to the total degree of its vertex.
    links = defaultdict(list)
    for s, t in edges:
        links[s].append(t)
        links[t].append(s)
    left, total = set(links), 0
    while left:
        vertices = 0
        deg = 0
        pending = [left.pop()]
        while pending:
            v = pending.pop()
            vertices += 1
            deg += len(links[v])
            for u in links[v]:
                if u in left:
                    left.remove(u)
                    pending.append(u)
        total += max(0, deg//2-vertices)
    return total


def graph(h, n, points):
    edges = []
    for r in points:
        g = sub(times(n, h), r)
        k = det(g)
        if k == 0:
            m = gcd(*g)
            s = tuple(a//m for a in g)
            assert m*polar(h, s) == n*det(h) and m % n and atom(s)
            edges.append((s, s))
            continue
        assert k >= n and k % n == 0
        for t in points:
            if polar(h, t)*k > n*det(h) or polar(g, t) != 1:
                continue
            s = sub(g, times(k, t))
            assert {x for x in points if positive(sub(g, x))} == {s, t}
            p, q, l = polar(h, t), polar(h, s), k//n
            d = det(h)-p*l
            assert polar(s, t) == 1 and d >= 1 and d != 2 and q == n*d+l
            edges.append((s, t))
            break
    return edges


def full_match():
    tally = Counter()
    for h in [(1, 6, 0, 0), (1, 8, 0, 0), (2, 3, 1, 0), (2, 4, 1, 0),
              (2, 4, 0, 0), (3, 3, 1, 1), (3, 4, 1, 1), (4, 4, 2, 0)]:
        for n in range(3, 8):
            v = times(n, h)
            points = sorted(first(v))
            edges = graph(h, n, points)
            lost = len(points)-matching(v, points)
            assert excess(edges) == lost, (h, n, lost, excess(edges))
            tally[lost] += 1
    print("Graph and full table, deficit frequencies", dict(sorted(tally.items())))


def rotations(x, y):
    for _ in range(6):
        yield x, y
        x, y = -y, x+y


def hexagons():
    # Work at three times the scale to use only Eisenstein integers.
    outer = set(rotations(3, 0))
    inner = set(rotations(1, 1))
    points = outer | inner
    for x, y in points:
        assert {p for p in points if 2*norm((x, y)) ==
                (2*x+y)*p[0]+(2*y+x)*p[1]} == {(x, y)}
    runs = {frozenset((u, v) for u, v in points if (u-x)*(b-y) == (v-y)*(a-x))
            for (x, y), (a, b) in combinations(points, 2)}
    four = [p for p in points if 2*p[0]+p[1] == 3]
    assert len(four) == 4
    assert {r for r in runs if len(r) > 2} == {
        frozenset(v) for v in zip(*(rotations(*p) for p in four))}


def candidates(a, q):
    # Solve the two projection equations with an axis of norm 1 or 3.
    for kind in (1, 3):
        k = 4*a-kind*q*q
        if k < 0:
            continue
        value = isqrt(k//(4-kind))
        if k != (4-kind)*value*value or (value-q) % 2:
            continue
        for t in {value, -value}:
            x, y = (q, t) if kind == 1 else (t, q)
            for w in rotations((x-y)//2, y):
                assert norm(w) == a
                yield w


def shared(limit):
    sizes = Counter()
    for n in range(20, limit+1):
        for p in range(n//4+1, n+2):
            for l in range(1, (n+1)//p+1):
                for d in range(1, min(n+2-p*l, (4*p-1-l)//n)+1):
                    if d == 2:
                        continue
                    q = n*d+l
                    a = d*(n*p-1)
                    ws = list(candidates(a, q))
                    assert len(ws) == len(set(ws))
                    assert not ws or p < n
                    buckets = Counter((x % p, y % p) for x, y in ws)
                    assert max(buckets.values(), default=0) <= 2
                    sizes.update(buckets.values())
    print("Local collision class sizes:", dict(sizes))


def last_failure():
    for j, m in enumerate((1, 7, 7*13, 7*13*19)):
        d = 4*(m+1)
        n = d-3
        h = (n, n*d, 0, 0)
        edges = []
        for x, y, w in disk(12*m):
            if w == 12*m:
                z = (x, y)
                s = (1, w, *z)
                r = sub(sub(h, s), times(n*n, V))
                r2 = sub(h, times(m+1, s))
                assert atom(s) and atom(r) and atom(r2)
                assert r[:2] == (4*m, 3) and r2[:2] == (3*m, 4*(m+1)**2)
                edges.extend([(s, s), (s, V)])
        assert excess(edges) == 6*2**j-1
        print("Base determinant", d, "at", n, "repeats, forced deficit", excess(edges))


if __name__ == "__main__":
    hexagons()
    last_failure()
    shared(300)
    full_match()
