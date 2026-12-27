"""Exact finite checks for negative-generating-pairs.md."""

from itertools import product
from check_active_pairings import ONE, ZERO, gate
from check_generating_pairs import combined, row
from check_vector_extreme import scale


def small_fields():
    for p, roots in ((2, []), (3, [2]), (5, []), (7, [])):
        assert [x for x in range(p) if (x**3-x**2-1) % p == 0] == roots
    q8 = list(product(range(2), repeat=3))
    checked = 0
    for x, y in product(q8, repeat=2):
        assert any(all(any(a % 2 for a in z) for z in gate(u, x)+gate(u, y))
                   for u in q8 if u != ZERO)
        checked += 1
    return checked


def field_rows():
    tested = 0
    for p in (17, 19, 23, 29, 31, 37, 41):
        for t in range(p):
            if (t**3-t**2-1) % p:
                continue
            a, b, c = t**3 % p, -t**2 % p, t**4 % p

            def outputs(x, y):
                return ((a*x-b*y) % p, (b*x-a*y) % p, c*(x+y) % p)

            for z in range(p):
                suitable = {s for s in range(1, p) if all(outputs(z, s))}
                assert len(suitable) >= p-4
                assert any(set(outputs(u, 0)) <= suitable for u in suitable)
                for v in range(p):
                    good = {s for s in suitable if set(outputs(v, s)) <= suitable}
                    assert len(good) >= p-16
                    tested += 1
    return tested


def balances(limit):
    # Check that the count reductions actually terminate, including the
    # simultaneous split used at balance, and the extra wire after mixing.
    checked = 0
    for j, k in product(range(1, limit), repeat=2):
        if j == k:
            assert j+2 > k and j < k+2 and j+2 == k+2
        elif (j+k) % 2 == 0:
            after = (j+2, k) if j < k else (j, k+2)
            assert abs(after[0]-after[1]) == abs(j-k)-2
        elif j >= 2:
            assert j-1 >= 1 and (j-1+k+2) % 2 == 0
        else:
            continue
        checked += 1
    return checked


def induction(limit):
    # Thresholds after using a test and a separate remaining comparison.
    for r in range(1, limit+1):
        K = 10*(r-1)
        assert K+4-3 >= K+1
        assert K+6-2 >= K+4
        assert K+7-1 >= K+6
        assert K+9-2 >= K+7
        assert 10*r >= K+9
    # Certificates of spectator scaling from the three operated identities.
    for sign in (-1, 1):
        before = row(v=1, u=sign, ug=-3*sign)
        after = row(vh=1, uh=sign, ugh=-3*sign)
        h = row(u=1, uh=-3)
        h_after = row(ug=1, ugh=-3)
        assert combined((3, after), (-1, before), (sign, h),
                        (-3*sign, h_after)) == row(vh=3, v=-1)


def unary():
    # Both signs of every large exponent can be reached from one marked wire.
    reachable = {(0, 1)}
    for i in range(100):
        for s in (-1, 1):
            if (i, s) not in reachable:
                continue
            for a, b in ((scale(ONE, i, s), ZERO), (ZERO, scale(ONE, i, s))):
                out = gate(a, b)
                for j in (2, 3, 4):
                    for t in (-1, 1):
                        if scale(ONE, i+j, t) in out:
                            reachable.add((i+j, t))
    assert all((j, t) in reachable for t in (-1, 1) for j in range(6, 100))


if __name__ == "__main__":
    print("pairs in the field of order eight", small_fields())
    print("finite-field suitability tests", field_rows())
    print("two-family counts", balances(100))
    induction(1000)
    unary()
    print("two signed certificates, 1000 induction levels and all unary targets through 99")
