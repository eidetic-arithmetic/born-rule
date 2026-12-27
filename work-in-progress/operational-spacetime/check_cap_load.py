"""Finite tests of the exceptional exit and growing-short-side formulas."""
from collections import Counter
from math import gcd

from check_adaptation import disk, first
from check_cuts import V, add, atom, det, matching, positive, sub


def times(k, r):
    return tuple(k*x for x in r)


def norm(z):
    x, y = z
    return x*x+x*y+y*y


def polar(h, t):
    return det(add(h, t))-det(h)-det(t)


def test(h, repetition, tally):
    a = h[0]
    d = det(h)
    points = sorted(first(h))
    loss = len(points)-matching(h, points)
    tally["loss"] += loss
    tally["intervals"] += 1
    for r in points:
        tally["starts"] += 1
        rem = sub(h, r)
        small = det(rem)
        assert small == d-polar(h, r) and small % repetition == 0
        p = r[0]
        assert norm(sub(times(a, r[2:]), times(p, h[2:]))) == p*((a-p)*d-a*small)
        if p == a-1:
            t = sub(h, r)
            s = (1, norm(t[2:]), *t[2:])
            assert s in points and sub(t, s) == times(small, V)
            tally["vertical"] += 1
        if not small:
            continue
        # Search for a short dual vector by the polar equality. It is
        # enough to examine starts, since small*t then lies below rem.
        for t in points:
            if polar(h, t)*small > d or polar(rem, t) != 1:
                continue
            s = sub(rem, times(small, t))
            assert atom(s) and polar(s, t) == 1
            assert {v for v in points if positive(sub(rem, v))} == {s, t}
            assert polar(h, s)+small*(polar(h, t)-1) == d
            if t != V:
                assert small <= a and polar(h, t)*a >= d
                tally["other"] += 1
            if small > 1:
                break


def growing():
    counts = []
    for m, n in ((3, 7), (7, 13), (9, 7*13), (13, 7*19), (27, 7*13*19)):
        assert gcd(m, n) == 1
        a = m+1
        h = (a, a*m*m*n, 0, 0)
        starts, exits = set(), {V}
        for x, y, d in disk(m*n):
            if d != m*n:
                continue
            r, t, s = (1, m**3*n, -m*x, -m*y), (m, n, -x, -y), (1, m*n, x, y)
            assert atom(r) and atom(t) and atom(s)
            assert sub(h, r) == times(m, s)
            assert sub(sub(h, t), s) == times(det(sub(h, t)), V)
            starts.update([r, t])
            exits.add(s)
        assert len(starts) == 2*(len(exits)-1) and not starts.intersection(exits)
        counts.append(len(starts)-len(exits))
    return counts


if __name__ == "__main__":
    tally = Counter()
    for a in range(2, 9):
        for h in [(a, a, a//2, 0), (a, a+4, 1, 0), (a, a+7, a//3, a//3)]:
            test(h, 1, tally)
    for k in range(2, 5):
        for h in [(1, 8, 0, 0), (2, 5, 1, 0), (3, 4, 1, 1)]:
            test(times(k, h), k, tally)
    assert min(tally.values()) > 0 and tally["intervals"] == 30
    print(dict(tally))
    print("Certified deficits at growing shortest values", growing())
