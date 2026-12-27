"""Independent loss contractions and two coarse-reader behaviours."""
from fractions import Fraction as Q
from itertools import product

from check_detours import add, dot, mv, sub
from check_networks import eye, matmul
from check_velocity import build


def join(first, second):
    r, x = first
    s, y = second
    return matmul(r, s), add(x, mv(r, y))


def record(word):
    value = (eye(4), (0,)*4)
    for a in word:
        value = join(value, motions[a])
    return value


def loss(p, q):
    z = sub(p[1], q[1])
    return dot(z, z)


def average_test():
    words = [(), (0,), (1,), (2,), (0, 1), (1, 0, 0)]
    items = [record(w) for w in words]
    # Weight the quarter turn 1/3 and identity 2/3. Recompute independently
    # by scalar losses and by the known mean of the rotations.
    for n in range(1, 5):
        pool = [(record(w), Q(1, n*3**j)) for j in range(n)
                for w in product(range(3), repeat=j)]
        def basis_mean(v):
            total = [0]*4
            for p, weight in pool:
                for i, a in enumerate(mv(p[0], v)):
                    total[i] += weight*a
            return total
        x, y = items[4:6]
        actual = sum(a*b*(loss(px, q)+loss(p, qy)-loss(px, qy)-loss(p, q))/2
                     for p, a in pool for q, b in pool
                     for px, qy in [(join(p, x), join(q, y))])
        assert actual == dot(basis_mean(x[1]), basis_mean(y[1]))
        assert abs(actual-x[1][2]*y[1][2]) <= Q(200, n*n)
        assert sum(a*(loss(join(p, x), p)+loss(p, join(p, y))
                      -loss(join(p, x), join(p, y)))/2
                   for p, a in pool) == dot(x[1], y[1])


def behaviours():
    def stable(w):
        return record(w)[1][2] + int(bool(w))

    def unstable(w):
        return sum((a, b) == (0, 2) for a, b in zip(w, w[1:]))

    small = [w for j in range(3) for w in product(range(3), repeat=j)]
    for reader in [stable, unstable]:
        assert max(abs(reader(x+y)-reader(x)-reader(y))
                   for x, y in product(small, repeat=2)) == 1

    for t in range(6, 50):
        for tag in [0, 1]:
            k = t//2-(t//2-tag) % 2
            a = (0, 2)*k+(0,)*(t-2*k)
            b = (2,)*k+(0,)*(t-k)
            assert k % 2 == tag and record(a) == record(b)
            assert stable(a) == stable(b) == 2*t+1
            assert unstable(a)-unstable(b) == k >= t/4


if __name__ == "__main__":
    motions = build()
    average_test()
    behaviours()
    print("independent and shared prefixes, sharp defect and equal-record witnesses passed")
