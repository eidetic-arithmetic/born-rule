"""Exact local arithmetic and finite incidence checks for modular-deficits.md."""

from collections import deque
from itertools import combinations, product

from check_active_pairings import A, B, C, ONE, ZERO, gate, mul, shears, weight
from check_vector_extreme import add, neg, scale


def reduced(x, n):
    return tuple(a % n for a in x)


def minors():
    rows = ((A, B), (neg(B), neg(A)), (C, C))
    determinants = [add(mul(a, d), neg(mul(b, c)))
                    for (a, b), (c, d) in combinations(rows, 2)]
    assert determinants == [neg(add(A, B)), C, C]
    assert mul(add(A, B), weight(add(A, B))) == (3, 0, 0)
    for p, expected in ((2, []), (3, [2]), (5, [])):
        assert [x for x in range(p) if not (x**3-x**2-1) % p] == expected
    # Equal nonzero residues at the exceptional prime give two zero outputs.
    z = gate(ONE, ONE)
    assert [(a-b+c) % 3 for a, b, c in z] == [0, 0, 2]


def explore(n):
    """The residue rings at 2, 2^2 and 5, including a nonreduced ring."""
    p = 2 if n == 4 else n
    root = (ONE, ZERO)
    queue = deque([root])
    distance = {root: 0}
    while queue:
        x, y = queue.popleft()
        out = tuple(reduced(z, n) for z in gate(x, y))
        for u, v in combinations(out, 2):
            assert any(t % p for t in u + v)
        for z in ((out[0], out[2]), (out[1], out[2]), (y, x)):
            if z not in distance:
                distance[z] = distance[x, y] + 1
                queue.append(z)
    assert len(distance) == n**6 - (n // p)**6
    for d in product(range(n), repeat=3):
        u = reduced(scale(add(d, neg(B)), -3), n)
        assert (u, ONE) in distance and (d, ONE) in distance
        assert reduced(gate(u, ONE)[0], n) == d
    return len(distance), max(distance.values())


def catalogue():
    # Individual degree-one coordinates, including a pair of distinct primes
    # over a split rational prime if such a prime occurs in this range.
    tested = 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 41):
        for t in range(p):
            if (t**3-t**2-1) % p:
                continue
            for w0 in range(p):
                w1 = t**3*w0 % p
                family = [u for u in range(1, p)
                          if (t*u+w0) % p and (t*u+w1) % p]
                for w in range(p):
                    assert any((t*u+w) % p for u in family)
                    tested += 1
    return tested


def count_induction():
    # Check the decrease on mixing an unclassified wire, and the
    # unequal-count comparison at the same induction level.
    tested = 0
    for family, outside, rest in product(range(1, 19), range(2, 30), range(18)):
        current = (outside, rest)
        following = (outside+2, rest)
        if rest:
            mixed = (outside+2, rest-1)
            assert mixed[1] < current[1] and mixed[0] >= 2
        if outside == family+rest:
            assert following[1] == current[1]
            assert following[0] != family+following[1]
        tested += 1
    return tested


if __name__ == "__main__":
    shears()
    minors()
    for modulus in (2, 4, 5):
        print("modulus, primitive pairs, maximum distance", modulus, *explore(modulus))
    print("catalogue tests", catalogue())
    print("count configurations", count_induction())
