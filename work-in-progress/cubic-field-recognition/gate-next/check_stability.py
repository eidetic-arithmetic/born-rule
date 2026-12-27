"""Exact power-basis checks of the forward/backward comparison and ball mixture."""
from fractions import Fraction
from itertools import product
from random import Random

ZERO, ONE = (0, 0, 0), (1, 0, 0)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def mul(x, y):
    r = [0]*5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            r[i+j] += a*b
    # theta^k = theta^(k-1) + theta^(k-3).
    for k in (4, 3):
        r[k-1] += r[k]
        r[k-3] += r[k]
    return tuple(r[:3])


def power(n):
    x = ONE
    t = (0, 1, 0) if n >= 0 else (0, -1, 1)
    for _ in range(abs(n)):
        x = mul(x, t)
    return x


A, B, C, INV = power(3), neg(power(2)), power(4), power(-4)
assert add(A, B) == ONE and mul(C, INV) == ONE


def gate(x, y):
    # Dimension one, R = -1.
    return (add(mul(A, x), neg(mul(B, y))),
            add(mul(B, x), neg(mul(A, y))), mul(C, add(x, y)))


def reverse(u, v, w):
    # Twice the two inputs. The redundant equation must still be verified.
    total, diff = mul(w, INV), add(u, v)
    return add(total, diff), add(total, neg(diff))


def double(x):
    return add(x, x)


def valid(triple):
    return gate(*reverse(*triple)) == tuple(map(double, triple))


def apply_rows(operation, *labels):
    return tuple(zip(*(operation(*column) for column in zip(*labels))))


def comparisons():
    scalar = list(product((-1, 0, 1), repeat=3))
    for x, y in product(scalar, repeat=2):
        assert reverse(*gate(x, y)) == (double(x), double(y))
    # A formally inconsistent triple can appear to work on specialization.
    # Example from the linear relation c(u-v) = (a-b) w.
    trial = ((ONE, ZERO), (ZERO, ONE), (ZERO, ZERO))
    assert not all(valid(t) for t in zip(*trial))
    assert valid((ONE, ONE, ZERO))

    rng = Random(1729)
    comparisons = candidates = aliases = 0
    for length in range(1, 9):
        depth = length+2
        height = 1+5*depth
        # (7/5)^3 > 2 and theta > 7/5.
        n = 9*height
        assert 7**n > (2**height)**3 * 5**n
        starts = (power(n), add(ONE, power(n)))
        level = [(ONE, ZERO), (ZERO, ONE), (ZERO, ZERO)]
        for _ in range(depth):
            promoted = [tuple(map(double, x)) for x in level[:3]]
            for _ in range(22):
                x, y = rng.choices(level, k=2)
                outputs = apply_rows(gate, x, y)
                assert apply_rows(reverse, *outputs) == tuple(
                    tuple(map(double, h)) for h in (x, y))
                promoted.extend(tuple(map(double, h)) for h in outputs)
                triple = rng.choices(level, k=3)
                promoted.extend(apply_rows(reverse, *triple))
                for test in (triple, outputs):
                    formal = all(valid(t) for t in zip(*test))
                    for z in starts:
                        actual = [add(p, mul(q, z)) for p, q in test]
                        assert valid(actual) == formal
                        candidates += 1
            level = promoted
            for z in starts:
                seen = {}
                for p, q in level:
                    actual = add(p, mul(q, z))
                    aliases += actual in seen
                    assert seen.setdefault(actual, (p, q)) == (p, q)
                    comparisons += 1
    print("Inverse identities", len(scalar)**2, "inverse candidates", candidates,
          "label checks", comparisons, "repeats", aliases)


def cutoff():
    count = 0
    for n in range(2, 16):
        for k in range(1, n):
            delta = Fraction(k, n)
            for length in range(1, 20):
                # Recurrence for the optimal one-edge bound and the flat law.
                w = [1-(1-delta)**(length-s) for s in range(length+1)]
                flat = [1-Fraction(s, length) for s in range(length+1)]
                assert w[-1] == flat[-1] == 0 and flat[0] == 1
                for s in range(length):
                    t = w[s+1]
                    assert t*delta + w[s]-t == delta
                    assert flat[s]-flat[s+1] == Fraction(1, length)
                    count += 1
    print("Cutoff edges", count)


if __name__ == "__main__":
    comparisons()
    cutoff()
