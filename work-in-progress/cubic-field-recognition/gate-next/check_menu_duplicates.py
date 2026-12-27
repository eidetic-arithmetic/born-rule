"""Exact multiplicities for the pure-word branch of menu-duplicates.md."""
from collections import Counter
from math import comb

from check_menus import ZERO, check_b_only


def advance(counts, depth):
    """One split has the three indexed exponents 1, 1, 3."""
    for _ in range(depth):
        nxt = Counter()
        for i, n in counts.items():
            nxt[i+1] += 2*n
            nxt[i+3] += n
        counts = nxt
    return counts


def duplicate_column(m):
    n = m*m
    # For c of index i, use c' of index i+1 (cyclically).
    # These are three different pairs despite the identical first values.
    full = advance(Counter({0: 1}), 2*m)
    reserve = comb(2*m, m)
    tail = Counter()
    for c, u in ((1, 1), (1, 3), (3, 1)):
        start = m*(c+u)
        full[start] -= reserve
        assert full[start] >= 0 and reserve >= 4
        tail[start] += reserve - 2
        # u V = W for W equal to k copies of the selected c.
        k = (u+c-1)//c
        v = k*c-u
        assert n-2*m >= k*m and v >= 0
        extra = (n-2*m-k*m)*c + m*c + m*v
        assert start+extra == n*c
        # Advance the two reserved wires in lockstep by single exponents.
        for s in range(start, n*c):
            tail[s+1] += 2
            tail[s+3] += 2
        tail[n*c] += 2
    result = advance(full, n-2*m)
    result.update(tail)
    assert min(result.values()) >= 2
    # The marked square of alpha^j is beta^j, where beta^3+2 beta = 1.
    reduced = result.copy()
    for s in range(max(reduced), 2, -1):
        value = reduced.pop(s, 0)
        reduced[s-3] += value
        reduced[s-2] -= 2*value
    assert [reduced[i] for i in range(3)] == [1, 0, 0]


if __name__ == "__main__":
    for m in range(5, 13):
        duplicate_column(m)
    first = Counter(x for x, _ in check_b_only() if x != ZERO)
    assert sorted(first.values()) == [2, 2, 3]
    print("Eight exact pure-word forests and the mixed B example passed.")
