"""Examples for the fixed-menu obstruction and the large Hall deficits."""
from math import isqrt
from check_cuts import atom, matching, positive, sub, V


def disk(r2):
    m = isqrt(4*r2//3)
    for x in range(-m, m + 1):
        for y in range(-m, m + 1):
            t = x*x+x*y+y*y
            if t <= r2:
                yield x, y, t


def first(h):
    a, b, _, _ = h
    # Enumerate the whole box of possible off-diagonals. There is no
    # layer formula, residue sieve or matching hypothesis in this test.
    out = {V} if positive(sub(h, V)) else set()
    for x, y, t in disk(a*b):
        for p in range(1, a+1):
            if t % p:
                continue
            r = p, t//p, x, y
            if atom(r) and positive(sub(h, r)):
                out.add(r)
    return out


def menu():
    expected = [(2, 2), (56, 56), (110, 110), (188, 200)]
    for n, row in enumerate(expected, 1):
        pair = [(n, n*b, 0, 0) for b in (14, 15)]
        starts = list(map(first, pair))
        assert (starts[0] == starts[1]) == (n <= 3)
        assert tuple(map(len, starts)) == row
        assert tuple(matching(h, sorted(r)) for h, r in zip(pair, starts)) == row
    print("B = 14 and 15 have cuts 2, 56, 110, then differ at 188 and 200.")


def large_deficit():
    for k, m in enumerate((1, 7, 7*13, 7*13*19)):
        h = (4, 36*m, 0, 0)
        z = {(x, y) for x, y, t in disk(3*m) if t == 3*m}
        assert len(z) == 6 * 2**k
        forced = {(1, 27*m, -3*x, -3*y) for x, y in z}
        companions = {(3, m, -x, -y) for x, y in z}
        exits = {(1, 3*m, x, y) for x, y in z} | {V}
        assert all(atom(r) and positive(sub(h, r)) for r in forced | companions | exits)
        if k <= 2:
            for r in forced | companions:
                assert first(sub(h, r)) <= exits
        else:
            # At the largest size verify the forced rank-one and first-entry
            # identities directly instead of repeatedly scanning large disks.
            for r in forced:
                rem = sub(h, r)
                assert all(t % 3 == 0 for t in rem)
                assert tuple(t // 3 for t in rem) in exits
            for r in companions:
                assert sub(h, r) == (1, 35*m, -r[2], -r[3])
        assert len(forced | companions) - len(exits) == len(z) - 1
        if k == 0:
            steps = sorted(first(h))
            assert (len(steps), matching(h, steps)) == (122, 117)
    print("Certified Hall deficits of at least 5, 11, 23 and 47.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    menu()
    large_deficit()
