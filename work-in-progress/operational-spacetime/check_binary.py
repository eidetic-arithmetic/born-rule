"""Exact two-command certificate and independent witnesses for each omitted test.

A rational basis with a nonidentity Gram matrix keeps all motions rational.
Use the earlier learner with no knowledge of the realization.
"""
from fractions import Fraction as Q
from itertools import product

from check_agreement import learn
from check_detours import add, mul, sub, dot
from check_networks import eye


def action_system(omitted):
    size = [3, 4, 4, 4, 5, 4, 4][omitted]
    basis = eye(size)
    u, v, w = basis[:3]
    zero = mul(0, u)
    d = 4 if omitted == 2 else 3
    extra = {1: 5, 3: Q(5, 6), 4: 2, 5: Q(5, 6), 6: Q(5, 6)}.get(omitted)

    def entry(i, j):
        if i < d and j < d:
            return 1 if i == j else 0 if omitted == 4 else Q(1, 3)
        return extra if i == j else 0
    gram = [[entry(i, j) for j in range(size)] for i in range(size)]

    def ip(x, y):
        return dot(x, tuple(dot(g, y) for g in gram))

    def normal_turn(x, n, k):
        e = basis[k]
        h = ip(n, n)
        assert h == ip(e, e) and ip(n, e) == 0
        return add(x, add(mul(ip(x, n)/h, sub(e, n)), mul(-x[k], add(n, e))))

    def half(x):
        y = sub(mul(2*ip(x, u), u), x)
        return y[:d] + x[d:]

    def a(x):
        if omitted == 4:
            y = list(x)
            for j in [1, 2]:
                y[j] = Q(-7*x[j]-8*x[j+2], 9)
                y[j+2] = Q(4*x[j]-7*x[j+2], 9)
            return add(u, y)
        y = half(x)
        if omitted in [3, 5, 6]:
            i = {3: 0, 5: 1, 6: 2}[omitted]
            normal = sub(basis[i], mul(Q(1, 4), add(basis[(i+1) % 3], basis[(i+2) % 3])))
            y = normal_turn(y, half(normal), 3)
        return add(u, y)

    def b(x):
        y = (x[d-1],)+x[:d-1]+x[d:]
        if omitted != 1:
            return y
        n = add(u, add(v, w))
        center = mul(Q(1, 3), n)
        return add(center, normal_turn(sub(y, center), n, 3))

    # Check actual isometries rather than just the six special readings.
    for f in [a, b]:
        for x, y in product(basis, repeat=2):
            assert ip(sub(f(x), f(zero)), sub(f(y), f(zero))) == ip(x, y)

    def state(word):
        x = zero
        for s in reversed(word):
            x = (a if s == 'a' else b)(x)
        return x

    def loss(i, x, y):
        dx = sub(state(x), state(y))
        return ip(dx, dx)

    return loss, state, ip, size


def main():
    tests = [("", "b", 0), ("a", "bbba", 0), ("", "aa", 4),
             ("a", "ba", Q(4, 3)), ("aba", "ba", Q(41, 9)),
             ("abba", "bba", Q(41, 9))]
    for omitted in range(7):
        loss, state, ip, size = action_system(omitted)
        wrong = [i+1 for i, (x, y, z) in enumerate(tests) if loss(0, x, y) != z]
        assert wrong == ([omitted] if omitted else [])
        b, _, _, costs = learn([0], {'a': (0, 0), 'b': (0, 0)}, loss)
        assert len(b[0]) == size and costs[1] <= 2*size+1
        if not omitted:
            assert state("aa") == mul(2, state("a"))
            assert loss(0, "a"*20, "b"*20) == 400
            for word in product("ab", repeat=6):
                assert loss(0, (), word) <= word.count('a')**2
        print("omitted", omitted, "observed dimension", size, "exact learner depth", costs[1])


if __name__ == "__main__":
    main()
