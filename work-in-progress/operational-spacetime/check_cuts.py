"""Finite regression checks for Sections 1 and 2. Python 3.10+, no packages."""
from collections import Counter, deque
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from sys import argv

# Coordinates [a,b,x+y*omega]. Enumerate all integral matrices, without
# decomposing columns, finding a reduced basis or using an orbit bound.
ZERO = (0, 0, 0, 0)
U = (1, 0, 0, 0)
V = (0, 1, 0, 0)


def add(v, w):
    return tuple(x + y for x, y in zip(v, w))


def sub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def det(h):
    a, b, x, y = h
    return a * b - x * x - x * y - y * y


def positive(h):
    return h[0] >= 0 and h[1] >= 0 and det(h) >= 0


def atom(h):
    return positive(h) and det(h) == 0 and gcd(*h) == 1


@lru_cache(None)
def box(a, b):
    radius = isqrt(4 * a * b // 3)
    strip = range(-radius, radius + 1)
    return tuple(h for h in product(range(a + 1), range(b + 1), strip, strip)
                 if det(h) >= 0)


def interval(h):
    return {x for x in box(*h[:2]) if positive(sub(h, x))}


def matching(h, steps):
    # Augment the two-copy table. No interior vertex is consulted.
    allowed = {r: [s for s in steps if positive(sub(sub(h, r), s))] for r in steps}
    owner = {}

    def extend(r, seen):
        for s in allowed[r]:
            if s not in seen:
                seen.add(s)
                if s not in owner or extend(owner[s], seen):
                    owner[s] = r
                    return True
        return False

    for r in steps:
        extend(r, set())
    # Alternating reachability certifies optimality by an explicit Hall set.
    left = set(steps) - set(owner.values())
    queue = deque(left)
    while queue:
        for s in allowed[queue.popleft()]:
            if owner[s] not in left:
                left.add(owner[s])
                queue.append(owner[s])
    right = {s for r in left for s in allowed[r]}
    assert len(left) - len(right) == len(steps) - len(owner)
    return len(owner)


def flow(h, points, weights=None):
    """Independent directed max flow on all vertices, with integer capacities."""
    cap = {x: {} for x in product(points, (0, 1))}

    def arc(u, v, c):
        cap[u][v] = c
        cap[v][u] = 0

    bound = 1 + (len(points) if weights is None else sum(weights.values()))
    moves = [s for s in points if atom(s)]
    for x in points:
        arc((x, 0), (x, 1), 1 if weights is None else weights[x])
        a, b, c, d = x
        for p, q, z, t in moves:
            y = (a + p, b + q, c + z, d + t)
            if y in points:
                arc((x, 1), (y, 0), bound)

    source, sink = (ZERO, 1), (h, 0)
    value = 0
    while True:
        previous = {source: None}
        queue = deque([source])
        while queue and sink not in previous:
            u = queue.popleft()
            for v, c in cap[u].items():
                if c and v not in previous:
                    previous[v] = u
                    queue.append(v)
        if sink not in previous:
            cut = {x for x in points if (x, 0) in previous and (x, 1) not in previous}
            assert value == (len(cut) if weights is None else sum(weights[x] for x in cut))
            return value
        v, amount = sink, bound
        while v != source:
            u = previous[v]
            amount = min(amount, cap[u][v])
            v = u
        value += amount
        v = sink
        while v != source:
            u = previous[v]
            cap[u][v] -= amount
            cap[v][u] += amount
            v = u


def scalar_routes(k, tail):
    """Replay the stated words, also with a translated common suffix."""
    start = (k, k, 0, 0)
    h = start
    for t in tail:
        h = add(h, t)
    used = set()
    starts = sorted(filter(atom, interval(start)))
    for r in starts:
        a, b, x, y = r
        reflected = (b, a, -x, -y)
        word = [r] + [U, V] * (k - a - b) + tail + [reflected]
        p = ZERO
        for increment in word:
            assert atom(increment)
            p = add(p, increment)
            if p != h:
                assert p not in used
                used.add(p)
        assert p == h
    return len(starts)


def cost_check(h, points, steps):
    # A strictly log-concave cost in the trace. Compare all boundary covers.
    weights = {x: 1 + (x[0] + x[1]) * (sum(h[:2]) - x[0] - x[1]) for x in points}
    optimum = sum(weights.values())
    for mask in range(1 << len(steps)):
        cut = {s for i, s in enumerate(steps) if mask >> i & 1}
        remaining = set(steps) - cut
        cut.update(sub(h, s) for s in steps
                   if any(positive(sub(sub(h, r), s)) for r in remaining))
        optimum = min(optimum, sum(weights[x] for x in cut))
    assert optimum == flow(h, points, weights)


def test(limit):
    assert __debug__ and limit >= 4
    tally = Counter()
    cases = {(3, 9, 1, 0), (4, 10, 0, 0), (3, 5, -1, 2), (1, 17, 0, 0)}
    # One sector of sheared forms plus particular off-sector cases.
    for a in range(1, limit + 1):
        for b in range(a, limit + 1):
            for x in range(a // 2 + 1):
                for y in range(min(x, a - 2 * x) + 1):
                    cases.add((a, b, x, y))
    for h in sorted(cases):
        points = interval(h)
        steps = sorted(filter(atom, points))
        routes = flow(h, points)
        assert matching(h, steps) == routes, h
        tally[len(steps) - routes] += 1
        if len(steps) <= 8 and len(points) <= 50:
            cost_check(h, points, steps)
        if h == (4, 4, 2, 0):
            assert (len(points), len(steps), routes) == (63, 14, 10)
        if h == (3, 9, 1, 0):
            assert (len(points), len(steps), routes) == (228, 24, 23)
        if h[0] == h[1] and h[2:] == (0, 0):
            assert routes == scalar_routes(h[0], [])
            assert routes == scalar_routes(h[0], [(1, 1, 0, 1), V, U])
    print(f"{len(cases)} intervals, deficits and frequencies {dict(sorted(tally.items()))}")
    print("Scalar words, common suffixes, weighted cuts and both obstructions passed.")


if __name__ == "__main__":
    test(int(argv[1]) if len(argv) > 1 else 6)
