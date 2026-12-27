"""Two independently enumerated views of the oriented conflict equations."""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt

from check_adaptation import first
from check_cap_load import polar, times
from check_cuts import det, sub, positive
from check_perfect import graph


def choices(h, n):
    points = sorted(first(times(n, h)))
    edges = graph(h, n, points)
    used = defaultdict(list)
    d = det(h)
    loops = set()
    for s, t in edges:
        if t == s:
            assert n*d % polar(h, s) == 0
            loops.add(s)
            continue
        ps, pt = polar(h, s), polar(h, t)
        l, rem = divmod(n*d-ps, n*pt-1)
        assert rem == 0 and l > 0
        v, u = (s, t) if ps >= pt else (t, s)
        z, x = polar(h, v), polar(h, u)
        chosen_small = v == s
        assert (x*n*l+z if chosen_small else x+z*n*l) == n*d+l
        used[v].append((u, x, l, chosen_small))
    tally = Counter()
    for v, contests in used.items():
        z = polar(h, v)
        if v in loops:
            tally["loop"] += len(contests)
        for (u, x, a, e), (up, y, c, f) in combinations(contests, 2):
            if u == up:
                assert e != f
                tally["parallel"] += 1
                continue
            b = polar(u, up)
            assert b in (1, 3, 4) and z >= x and z >= y
            k = 4*b*(z*x-d)-(x+b*z-y)**2
            assert k >= 0 and 3*isqrt(k//3)**2 == k
            tally["projected"] += 1
    return tally


def nonrepeated(h):
    # An independent direct scan for the asymmetric edges with h > 1.
    g = sorted(first(h))
    ans = Counter()
    uses = defaultdict(list)
    for r in g:
        rem = sub(h, r)
        k = det(rem)
        if k <= 1:
            continue
        for t in g:
            if polar(rem, t) != 1:
                continue
            s = sub(rem, times(k, t))
            assert positive(s) and polar(s, t) == 1
            u, v = sorted((s, t), key=lambda x: (polar(h, x), x))
            uses[v].append(u)
            break
    for v, rows in uses.items():
        z = polar(h, v)
        for u, t in combinations(rows, 2):
            if u == t:
                ans["parallel"] += 1
                continue
            b = polar(u, t)
            x, y = polar(h, u), polar(h, t)
            k = 4*b*(z*x-det(h))-(x+b*z-y)**2
            assert b in (1, 3, 4) and k >= 0 and 3*isqrt(k//3)**2 == k
            ans["projected"] += 1
    return ans


if __name__ == "__main__":
    tally = Counter()
    for h in ((1, 8, 0, 0), (2, 4, 1, 0), (3, 4, 1, 1), (4, 4, 2, 0)):
        for n in range(3, 7):
            tally.update(choices(h, n))
    for a in range(3, 11):
        for b in range(a, a+4):
            for z in range(a//2+1):
                tally.update(nonrepeated((a, b, z, 0)))
    assert all(tally[key] for key in ("loop", "parallel", "projected"))
    print("Competing assignments", dict(tally))
