"""Replay the two branches of the history theorem on formal matrix inputs."""
from collections import Counter


def combine(x, y, sign=1):
    return tuple(tuple(a + sign * b for a, b in zip(r, t))
                 for r, t in zip(x, y))


def product(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in zip(*b))
                 for r in a)


def power(a, n):
    z = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    for _ in range(n):
        z = product(a, z)
    return z


def inputs(d):
    return tuple(tuple(tuple(int(i + k * d == j) for j in range(2 * d))
                       for i in range(d)) for k in range(2))


class Replay:
    def __init__(self, operators, u, x, y):
        self.ops = operators
        self.u = u
        self.zero = combine(x, x, -1)
        self.pool = Counter([x, y])
        self.pool.pop(self.zero, None)

    def joint(self, x, y):
        for a in (x, y):
            if a != self.zero:
                assert self.pool[a] > 0
                self.pool[a] -= 1
        for d in self.ops:
            for sign in (1, -1):
                self.pool[product(d, combine(x, y, sign))] += 1
        self.pool.update([product(self.u, x), product(self.u, y)])
        self.pool.pop(self.zero, None)

    def separate(self, x, y):
        self.joint(x, self.zero)
        self.joint(y, self.zero)


def check(ops, u, s, x, y):
    v = power(u, s)
    assert Counter(product(d, v) for d in ops) == Counter(product(v, d) for d in ops)
    a, b = Replay(ops, u, x, y), Replay(ops, u, x, y)
    a.joint(x, y)
    b.separate(x, y)
    r, t = product(u, x), product(u, y)
    for _ in range(1, s):
        a.separate(r, t)
        b.separate(r, t)
        r, t = product(u, r), product(u, t)
    for d in ops:
        p, q = product(d, x), product(d, y)
        for _ in range(s):
            a.separate(combine(p, q), combine(p, q, -1))
            b.joint(p, q)
            b.joint(p, q)
            p, q = product(u, p), product(u, q)
    a.separate(r, t)
    b.joint(r, t)
    assert a.pool == b.pool


def examples():
    swap = ((0, 1), (1, 0))
    upper = ((0, 1), (0, 0))
    lower = ((0, 0), (1, 0))
    yield [upper, lower], swap, 1
    yield [upper, upper, lower, lower], swap, 3
    yield [upper, lower, swap], upper, 2
    yield [upper, lower, swap], upper, 4
    yield [((1, 0), (0, 0)), ((2, 0), (0, 3))], ((2, 0), (0, 0)), 1
    # Multiplication by alpha in the basis 1, alpha, alpha^2.
    mul = ((0, 0, 1), (1, 0, 0), (0, 1, 2))
    cube = power(mul, 3)
    for d in range(1, 7):
        n = 3 * d
        shift = tuple(tuple(mul[i % 3][j % 3] * (i // 3 == (j // 3 + 1) % d)
                            for j in range(n)) for i in range(n))
        ret = tuple(tuple(cube[i % 3][j % 3] * (i // 3 == j // 3)
                          * (-1 if i < 3 else 1)
                          for j in range(n)) for i in range(n))
        yield [shift], ret, 2


if __name__ == "__main__":
    count = 0
    for family, pure, period in examples():
        x, y = inputs(len(pure))
        zero = combine(x, x, -1)
        for pair in [(x, y), (x, x), (zero, y), (x, zero)]:
            check(family, pure, period, *pair)
            count += 1
    print(f"{count} pairs of histories agree with multiplicities.")
