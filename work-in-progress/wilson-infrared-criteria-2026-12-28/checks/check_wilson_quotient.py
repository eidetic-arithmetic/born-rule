"""Independent small checks for Wilson-quotient, sections 3 to 8."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod, log

import numpy as np


def subsets(items):
    for bits in range(1 << len(items)):
        yield [item for i, item in enumerate(items) if (bits >> i) & 1]


def gas(flags, rows):
    return sum(prod(w for x, w in parts) for parts in subsets(rows)
               if disjoint(parts) and flags <= union(parts))


def disjoint(rows):
    return len(union(rows)) == sum(len(x) for x, _ in rows)


def union(rows):
    return frozenset().union(*(x for x, _ in rows))


def decorate(flags, rows, factors):
    # At fixed flags each nonzero row's inventory equals support intersect flags.
    packets = defaultdict(F)
    for old in subsets(rows):
        if not old or not disjoint(old):
            continue
        for chosen in subsets(factors):
            mixed = old + chosen
            sites = union(mixed)
            if sites & flags != union(old) & flags:
                continue
            reach = mixed[0][0]
            for _ in mixed:
                reach = union([(x, w) for x, w in mixed if x & reach])
            if reach == sites:
                packets[sites] += prod(w for x, w in mixed)
    return [(x, w) for x, w in packets.items() if w]


def decorations():
    count = 0
    for binary in product([False, True], repeat=4):
        flags = frozenset(i for i, b in enumerate(binary) if b)
        for sign in [-1, 0, 1]:
            rows = [(frozenset({i}), F(1, 3)) for i in flags]
            if 0 in flags:
                rows.append((frozenset({0}), F(sign, 3)))
            if {1, 2} & flags:
                rows.append((frozenset({1, 2}), F(-1, 4)))
            expected = gas(flags, rows)
            for sets in [[{0, 1}, {0, 1}, {2, 3}], [{0, 3}, {1, 2, 3}]]:
                factors = [(frozenset(a), F((-1)**i, 7 + i))
                           for i, a in enumerate(sets) if a & flags]
                rows = decorate(flags, rows, factors)
                expected *= prod(1 + w for x, w in factors)
                assert gas(flags, rows) == expected
                count += 1
    return count


def vacuum():
    # On a cycle compare the entire log determinant to its paid closed walks.
    t = .16
    for small in range(5, 17):
        def terms(n):
            step = np.roll(np.eye(n), 1, axis=1)
            h = t * (step + step.T)
            p = np.eye(n)
            out = []
            for i in range(1, small):
                p = p @ h
                out.append(-np.trace(p) / (n * i))
            return out, np.linalg.slogdet(np.eye(n) - h)[1] / n

        a, x = terms(small)
        b, y = terms(2 * small + 1)
        np.testing.assert_allclose(a, b, atol=1.e-16)
        assert abs(x - y) <= 2 * (2*t)**small / (small * (1 - 2*t))
    return small - 4


def link_chart():
    count = 0
    for q in range(5, 11):
        n = 2*q + 1
        eta = F(1, n*n)
        # The large sum vanishes. Its last long term is omitted on the short side.
        def evaluate(x):
            def local(i):
                a, b = x[i-1], x[i]
                return (a - b) * 10**12 + eta * a * b / 2
            return sum(map(local, range(len(x))))
        for x in product((0, 1), repeat=q):
            X = list(x) + [0] * (n - q)
            X[-1] = x[-1]
            X[q] = x[0]
            u, v = list(x), X.copy()
            u[0] ^= 1
            v[0] ^= 1
            assert evaluate(u)-evaluate(x) == evaluate(v)-evaluate(X)
            assert abs(evaluate(x)) <= q * eta
            count += 1
    return count


def cubature():
    rng = np.random.default_rng(3810)
    count = 0
    for n in [10, 17, 28]:
        for m in [1, 2, 3]:
            a = rng.random((n, n))
            gram = a @ a.T
            half = np.linalg.matrix_power(gram / np.linalg.norm(gram, 2), 2)
            w = half @ half.T
            e, p = np.linalg.eigh(w)
            small = p[:, -m:].T @ half
            rows = [np.ones(n), np.sum(half**2, axis=0)]
            rows.extend(small[i]*small[j] for i in range(m) for j in range(i+1))
            b = np.stack(rows)
            weights = np.ones(n)
            while (weights > 0).sum() > len(rows):
                indices = np.flatnonzero(weights > 0)
                vector = np.linalg.svd(b[:, indices], full_matrices=True)[2][-1]
                j = np.argmax(vector / weights[indices])
                assert vector[j] > 0
                weights[indices] -= vector * (weights[indices[j]] / vector[j])
                weights[indices[j]] = 0
                assert weights.min() >= -1.e-12
            sparse = (half * weights) @ half.T
            np.testing.assert_allclose(b @ weights, b.sum(axis=1), atol=1.e-11)
            delta = sum(e[:-m])
            assert np.linalg.norm(w - sparse, 'nuc') <= (
                2 * delta + 2 * np.sqrt(delta * e.sum()) + 1.e-12)
            count += 1
    return count


if __name__ == "__main__":
    print(decorations(), "signed gas checks,", vacuum(), "determinants,",
          link_chart(), "link lifts,", cubature(), "positive cubatures")
