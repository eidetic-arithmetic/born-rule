"""Check the two mixed mass expressions and recovery by the first two queries."""
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd

from check_adaptation import disk, first
from check_cuts import det, matching
from check_cap_load import times


def verify_coefficients(n):
    # Invert the ideal count to obtain the norm sums of ideal Möbius.
    f = [0]*(n+1)
    for x, y, j in disk(n):
        if j > 0:
            f[j] += 1
    f = [v//6 for v in f]
    mu = [0]*(n+1)
    mu[1] = 1
    for j in range(1, n+1):
        for t in range(2, n//j+1):
            mu[t*j] -= mu[j]*f[t]
    # Independently count the permitted residues in each original layer.
    g = [0]
    for j in range(1, n+1):
        count = 0
        for x in range(j):
            for y in range(j):
                d = x*x+x*y+y*y
                if d % j == 0 and gcd(x, y, d//j, j) == 1:
                    count += 1
        g.append(Q(count, j))
    for a in range(1, n+1):
        mixed = sum((a-p)*g[p] for p in range(1, a))
        weights = sum(mu[j]*sum((Q(a, j)-i)*f[i] for i in range(1, a//j+1))
                      for j in range(1, a+1))
        assert mixed == weights


def recovery():
    candidates = [(a, b, z, w) for a in range(1, 5) for b in range(a, 11)
                  for z, w, s in disk(a*a//3) if z >= w >= 0 and 2*z+w <= a]
    candidates.extend([(1, 14, 0, 0), (1, 15, 0, 0)])
    def observe(h, n):
        g = times(n, h)
        return matching(g, sorted(first(g)))
    lists = defaultdict(list)
    for h in candidates:
        lists[observe(h, 2)].append(h)
    largest = 0
    for group in lists.values():
        if len({det(h) for h in group}) == 1:
            continue
        for n in range(1, 13):
            table = defaultdict(set)
            for h in group:
                table[observe(h, n)].add(det(h))
            if all(len(d) == 1 for d in table.values()):
                largest = max(largest, n)
                break
        else:
            raise AssertionError(group)
    assert largest >= 4
    print("Finite list only:", len(candidates), "forms,", len(lists),
          "first answers, largest second repetition", largest)


if __name__ == "__main__":
    verify_coefficients(90)
    print("Mixed-integral identity and independent residue counts through 90")
    recovery()
