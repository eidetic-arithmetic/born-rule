"""Exact checks for twin-unary.md. Run with python3 -B."""

from fractions import Fraction
from math import comb
from random import Random

from check_active_pairings import ONE, ZERO, add, gate, mul, neg, scale, weight
from check_mixed_erasures import scalar_gates
from check_unused_copies import copies, group_size


def insertions():
    rng = Random(27122026)
    for _ in range(250):
        x, y, u, v = (tuple(rng.randrange(-30, 31) for _ in range(3))
                      for _ in range(4))
        w = add(mul(u, x), mul(v, y))
        for sign in (-1, 1):
            k = rng.randrange(10, 50)
            first, second = scale(mul(u, x), k-4, sign), scale(mul(v, y), k-4, sign)
            a, b, c = gate(first, second)
            assert c == scale(w, k, sign)
            assert add(weight(first), weight(second)) == add(
                weight(a), add(weight(b), weight(c)))
            assert gate(ZERO, gate(ZERO, x)[0])[0] == gate(ZERO, x)[2]
    copies(ONE)
    assert group_size(1)+4 == 22


def binomial():
    # Solve arbitrary terminal data backwards and compare against convolution.
    for p, r in ((Fraction(2, 9), Fraction(5, 8)),
                 (Fraction(1, 3), Fraction(2, 3))):
        t = p/r
        for n in range(1, 28):
            row = [Fraction((i+2)**3 % 41, 41) for i in range(n+2)]
            coeff = [comb(n, i) * t**i * (1-t)**(n-i) for i in range(n+1)]
            tv = sum(abs(a-b) for a, b in zip([0]+coeff, coeff+[0])) / 2
            assert tv == max(coeff)
            answers = [sum(c*y for c, y in zip(coeff, row[j:])) for j in (0, 1)]
            for _ in range(n):
                other = [(b-(1-r)*a)/r for a, b in zip(row, row[1:])]
                row = [(1-p)*a+p*b for a, b in zip(row, other)]
            assert row == answers
            assert abs(row[0]-row[1]) <= tv


if __name__ == "__main__":
    insertions()
    binomial()
    print("500 ideal insertions, 54 binomial tests, arithmetic cases", scalar_gates())
