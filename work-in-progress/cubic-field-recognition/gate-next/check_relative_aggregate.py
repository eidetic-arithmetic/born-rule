"""Finite checks for the single aggregate comparison. Run from this directory."""
from collections import Counter
from fractions import Fraction as F
from random import Random

from check_relative import Circuit, basis_label, move


def orbits(d):
    # The generic row orbit has no stabilizer. Also test a degenerate vector.
    initial = basis_label(d, 0)
    for base in (initial, (initial[0],)*d):
        seen, stack = {base}, [base]
        while stack:
            vertex = stack.pop()
            for letter in 'SR':
                new = move(vertex, letter)
                if new not in seen:
                    seen.add(new)
                    stack.append(new)
        if base == initial:
            assert len(seen) == d*2**d  # Only the cyclic shift and sign changes.
        else:
            assert len(seen) == 2**d
        before, after = Counter(), Counter()
        for vertex in seen:
            c = Circuit(d)
            x, y = move(vertex, 'S'*(d-1)), move(vertex, 'R')
            ids = c.gate(c.make(x, 1), c.make(y, 2))
            assert [c.wires[t][0] for t in ids] == [vertex, vertex, c.zero]
            before.update((x, y))
            after.update((vertex, vertex))
        assert before == after
        yield len(seen)


def return_bounds():
    lo = (1-F(5, 4)/2)**2
    assert lo == F(9, 64) > F(1, 8)
    assert 8*(F(1, 16)/4+F(1, 1000)) < F(1, 7)
    assert 8*(F(1, 16)*F(11, 10)+F(1, 1000)) < F(3, 5)


def tail_bounds(rng, n):
    q = sorted((F(rng.randint(1, 128), 2**rng.randrange(16))
                for _ in range(n)), reverse=True)
    p = [F(rng.randint(0, 100)) for _ in range(n)]
    p[0] += 1
    total_q, total_p = sum(q), sum(p)
    q, p = [x/total_q for x in q], [x/total_p for x in p]
    u = v = F(1)
    bound = F()
    for pi, qi in zip(p, q):
        residual = u-v*pi/qi
        bound = max(bound, abs(residual))
        assert abs(u-v) <= bound
        assert abs(pi-qi) <= 2*bound*qi/v
        if qi < v:
            assert ((u-pi)/(v-qi)-u/v
                    == residual*(1/(v-qi)-1/v))
        u, v = u-pi, v-qi
    assert u == v == 0


if __name__ == "__main__":
    count = sum(x for d in range(1, 7) for x in orbits(d))
    return_bounds()
    random = Random(1729)
    for size in range(2, 67):
        for _ in range(6):
            tail_bounds(random, size)
    print(count, "orbit gates, return bounds and 390 tail recurrences passed.")
