"""Rational binary-orbit witnesses and bounds on the rotations in each larger block."""
from fractions import Fraction as Q
from check_split_bits import spaces, signs


def character(i, w):
    return 1-2*((i & w).bit_count() % 2)


def case(l, m):
    # W has dimension l with characters 1 and 2, and g=3. When l=2
    # the second bit belongs to the pilot and all stabilizers avoid it.
    nw = 2**l
    nh = 2**m
    x, y, g = 1, 2, 3
    eps = Q(1, 2**92)
    sigma = Q(1, 2**34)
    d = [Q(0)]*nw
    cells = range(4) if l >= 3 else (1, 2)
    for j in cells:
        group = [w for w in range(nw) if w % 4 == j and w != g]
        for w in group:
            d[w] = Q(1, 2**9*len(group))
    a = [Q(1, 2**(w+12)) for w in range(nw)]
    a[g] = -eps
    a[0] = 1-sum(d)-sum(a[1:])
    assert a[0] > Q(95, 100)
    assert all(sum(d[w]*character(i, w) for w in range(nw)) == 0 for i in (x, y))
    vals = [sum(s*(b+c) for s, b, c in zip(row, a, d)) for row in signs(l)]
    assert len(set(vals)) == nw and min(vals) > Q(9, 10)
    assert min(vals) > Q(4, 5)  # Interior eigenvalue used in the lifted experiment.
    # f and menu are rational even though the rotations may be irrational.
    f = [d[w]/nh+(a[w] if t == 0 else 0) for t in range(nh) for w in range(nw)]
    p = [sum(v*f[i ^ j] for i, v in enumerate(f)) for j in range(len(f))]
    assert sum(f) == sum(p) == 1 and p[0] > Q(9, 10) and min(p) > 0
    assert [j for j, v in enumerate(f) if v < 0] == [g]

    tested = 0
    for k in spaces(m+l):
        if l == 2 and any(w & 2 for w in k):
            continue
        observed = sum(f[w ^ g] for w in k)
        if any(w % nw for w in k):
            assert observed > 0
        elif len(k) == nh:
            assert observed == -eps
        else:
            # A nontrivial T remains. Bound both changes in a rotated pair
            # by s^2/(2b) <= b - sqrt(b^2-s^2) <= s^2/b.
            assert observed == -eps
            for w in range(nw):
                on = a[w]+d[w]*len(k)/nh
                off = d[w]*len(k)/nh
                if w == g:
                    assert on+sigma**2/nw > 0
                else:
                    assert on-3*sigma**2/nw > Q(4, 5)*int(w == 0)
                if character(x, w) != character(y, w):
                    assert off-2*sigma/nw > 0
        tested += 1
    return tested


if __name__ == "__main__":
    nums = [case(l, 6-l) for l in range(2, 7)]
    print(f"{sum(nums)} exact subgroup checks at target dimensions 2 through 6")
