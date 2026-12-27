"""Exact checks for copy-obstructions.md. Run with python3 -B."""

from itertools import permutations

from check_active_pairings import ONE, ZERO, add, gate, neg, scale, smul, weight
from check_disjoint_pair_trials import norm


def positive(x):
    """Certify positivity at the real root with rational interval arithmetic."""
    lo = 1465571231876768
    hi = lo + 1
    n = 10**15
    assert lo**3 < n*lo**2 + n**3 and hi**3 > n*hi**2 + n**3
    a, b, c = x
    return a*n*n + min(b*lo, b*hi)*n + min(c*lo*lo, c*hi*hi) > 0


def slopes():
    for pair in ((ONE, ZERO), (ZERO, ONE)):
        assert sorted(map(norm, gate(*pair))) == [-1, 1, 1]
    d, e, r = gate(ONE, ONE)
    assert e == neg(d) and norm(d) == 3 and r == smul(2, scale(ONE, 4))
    assert add(weight(d), smul(2, scale(ONE, -4))) == ONE
    assert positive(add(smul(2, weight(d)), neg(ONE)))
    assert gate(ONE, neg(ONE)) == (ONE, ONE, ZERO)
    for k in (-1, 1):
        out = gate(ONE, scale(ONE, k, -1))
        assert ZERO in out and sorted(abs(norm(t)) for t in out) == [0, 1, 3]
    y = scale(ONE, 2)
    a, b, c = gate(ONE, y)
    assert c == scale(ONE, 7)
    assert gate(y, ONE) == (neg(b), neg(a), c)


def duplicates():
    pairs = {(ONE, ONE)}
    for depth, expected in enumerate((6, 10, 12, 4, 0), 1):
        nxt = set()
        for x, y in pairs:
            z = gate(x, y)
            for s in z:
                assert positive(add(smul(87, ONE), smul(-100, weight(s))))
            for u, v in permutations(z, 2):
                loss = add(ONE, neg(add(weight(u), weight(v))))
                if not positive(loss):
                    assert positive(neg(loss)) or loss == ZERO
                    nxt.add((u, v))
        print(depth, len(pairs), len(nxt))
        assert len(nxt) == expected
        pairs = nxt


if __name__ == "__main__":
    slopes()
    duplicates()
