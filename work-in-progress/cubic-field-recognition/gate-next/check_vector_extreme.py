"""Exact finite checks for vector-extreme.md. Uses only the standard library."""

from collections import deque
from itertools import combinations, product
from random import Random


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def scale(x, k, sign=1):
    # theta^3 = 1 + theta^2 and theta^-1 = theta^2 - theta.
    for _ in range(abs(k)):
        triples = zip(x[::3], x[1::3], x[2::3])
        if k >= 0:
            x = tuple(y for a, b, c in triples for y in (c, a, b+c))
        else:
            x = tuple(y for a, b, c in triples for y in (b, c-a, a))
    return x if sign == 1 else neg(x)


def rotated_gate(u, v):
    return (add(scale(u, 3), scale(v, 2, -1)),
            add(scale(u, 2, -1), scale(v, 3)),
            scale(add(u, neg(v)), 4))


def slope_checks():
    # Check the identities as linear combinations of formal U,V.
    u, v = (1, 0, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0)

    def w(sign, k):
        return add(scale(u, k, sign), v)

    assert rotated_gate(u, v) == (scale(w(-1, 1), 2, -1),
                                  scale(w(-1, -1), 3), scale(w(-1, 0), 4, -1))
    graph = {}
    for sign, k in product((-1, 1), range(-3, 3)):
        t_u = scale(u, k, sign)
        if k >= 0:
            successors = ((sign, k-3), (-sign, k-2))
            expected = (scale(w(*successors[0]), 3),
                        scale(w(*successors[1]), 2, -1), scale(v, 4))
            actual = rotated_gate(w(sign, k), t_u)
        else:
            successors = ((sign, k+3), (-sign, k+2))
            expected = (w(*successors[0]), w(*successors[1]), scale(t_u, 4))
            actual = rotated_gate(w(sign, k), v)
        assert actual == expected
        graph[sign, k] = successors

    def longest(start, visited):
        if start in visited:
            return 0
        return 1 + max(longest(s, visited | {start}) for s in graph[start])

    length = max(longest((-1, k), set()) for k in (-1, 0, 1))
    assert length <= 12
    return len(graph), length


def rotations(x):
    return x[-1:] + x[:-1], (-x[0],) + x[1:]


def eligible_checks():
    checked = 0
    for d in range(1, 9):
        for base in ((1,)*d, (0,) + (1,)*(d-1)):
            if not any(base):
                continue
            seen, todo = {base}, deque([base])
            while todo:
                x = todo.popleft()
                sx, rx = rotations(x)
                if sx[0] == 0 or sx == x:
                    # Split the b child once more in the designated slot.
                    sy = tuple(a for i in sx for a in (i, 0, 0))
                    ty = rotations(sx)[int(sx[0] == 0)]
                    ty = tuple(a for i in ty for a in (i, 0, 0))
                    assert scale(scale(ty, 2, -1), 2, -1) == scale(sy, 4)
                for y in (sx, rx):
                    if y not in seen:
                        seen.add(y)
                        todo.append(y)
            assert len(seen) == (2**d if base[0] else d*2**(d-1))
            checked += len(seen)
    return checked


def skew_checks():
    # Recover every pre-gate row sum at the spectators by transfer across
    # the new block. Splitting two disjoint blocks yields opposite totals.
    rng = Random(748077)
    cases = 0
    for n in range(2, 10):
        wires = range(n)
        b = [[0]*n for _ in wires]
        for i, j in combinations(wires, 2):
            b[i][j] = rng.randint(-99, 99)
            b[j][i] = -b[i][j]
        blocks = [s for r in (1, 2) for s in combinations(wires, r)]
        for a in blocks:
            c = set(wires).difference(a)
            assert sum(sum(b[i]) for i in c) == sum(b[i][j] for i in c for j in a)
            for d in blocks:
                if not c.issuperset(d):
                    continue
                left = sum(b[i][j] for i in d for j in a)
                right = sum(b[i][j] for i in a for j in d)
                assert left + right == 0
                for i in c.difference(d):
                    total = sum(b[i])
                    bg = sum(b[i][j] for j in a)
                    bh = sum(b[i][j] for j in d)
                    for z, w in product((-1, 0, 1), repeat=2):
                        post_g = z*total + (1-z)*bg
                        post_h = w*total + (1-w)*bh
                        final = w*post_g + (1-w)*z*bh
                        assert final == z*post_h + (1-z)*w*bg
                        assert final-w*post_g-z*post_h+w*z*total == 0
                cases += 1
    return cases


def interpolation_checks():
    rng = Random(520841)
    checked = 0
    for k in (1, 2, 3):
        for m in (0, 1, 2):
            n = m+2*k+1
            full = (1 << n)-1
            designated = (1 << (n-k))-1
            pool = range(n)
            basis = [0] + [sum(1 << i for i in b)
                           for d in range(1, k) for b in combinations(pool, d)]

            def evaluate(coeffs, mask):
                return sum(v for b, v in coeffs.items() if b & mask == b)

            def recover(values, degree):
                # Interpolate in off variables, using only the top corners.
                ans = {}
                for d in range(degree+1):
                    for b in combinations(pool, d):
                        off = sum(1 << i for i in b)
                        ans[off] = values[full ^ off] - evaluate(ans, off)
                return ans

            pp = [{b: rng.randint(-10, 10) for b in basis if not (b >> i) & 1}
                  for i in range(n+1)]  # n is a spare wire
            for p in pp:
                values = {a: evaluate(p, a) for a in range(full+1)
                          if (a & designated).bit_count() >= m}
                q = recover(values, k-1)
                assert all(evaluate(q, full ^ a) == v for a, v in values.items())
                checked += len(values)
            totals = {a: sum((-1)**((a >> i) & 1)*evaluate(p, a)
                             for i, p in enumerate(pp))
                      for a in range(full+1) if (a & designated).bit_count() > m}
            top = recover(totals, k)
            assert all(evaluate(top, full ^ a) == v for a, v in totals.items())
            for b in combinations(pool, k):
                bits = sum(1 << i for i in b)
                assert (-1)**k * top[bits] == -2*sum(pp[i][bits ^ (1 << i)] for i in b)
    return checked


def unary_examples():
    # A chain's newest daughter can coincide with a discarded sibling
    # only across the last two steps. Test every pair of slots.
    checked = 0

    def split(y, slot):
        p = rotations(y)[slot]
        return ((1, 3, p), (-1, 2, p), (1-2*slot, 4, p))

    for d in range(2, 6):
        for y in product((-2, -1, 1, 2), repeat=d):
            if len(set(map(abs, y))) < 2:
                continue
            for s, t in product(range(2), repeat=2):
                first = split(y, s)
                for sign, k, p in first:
                    for h, j, q in split(p, t):
                        assert all(k+j != l or tuple(sign*h*u for u in q) !=
                                   tuple(v*r for r in z)
                                   for v, l, z in first)
                        checked += 1
    return checked


if __name__ == "__main__":
    states, length = slope_checks()
    print(states, "slope identities, longest unrepeated path", length)
    print(eligible_checks(), "signed orientations,", skew_checks(), "ordered block pairs")
    print(interpolation_checks(), "high-corner evaluations")
    print(unary_examples(), "unary noncollisions")
