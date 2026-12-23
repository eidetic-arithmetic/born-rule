"""Interlacing and determinant checks for BFSS-Zero-Channels.md."""
from itertools import product, combinations, combinations_with_replacement
from functools import lru_cache
import numpy as np

SLOW = [(4, 0, 0, 0), (2, 2, 2, 0), (3, 1, 1, 1)]


def step(weight, odd):
    x = list(weight)
    if not odd:
        x[-1] = abs(x[-1])
    intervals = [range(b, a+1, 2) for a, b in zip(x, x[1:])]
    if odd:
        intervals.append(range(-x[-1], x[-1]+1, 2))
    return product(*intervals)


@lru_cache(None)
def restrict(weight, count):
    if count == 0:
        return {weight}
    return set().union(*(set(step(w, count % 2 == 1)) for w in restrict(weight, count-1)))


def branching():
    for count in (2, 3, 4):
        w = set().union(*(restrict(s, count) for s in SLOW))
        sums = {tuple(map(sum, zip(*v))) for v in product(w, repeat=count)}
        for parity in (0, 1):
            for sub in combinations_with_replacement(range(parity, 17, 2), 5-count):
                target = tuple(reversed(sub))
                if count == 2:
                    expected = target[0]+target[1] <= 8
                    small = (target[0], target[1], parity)
                elif count == 3:
                    expected = target[0] <= 12
                    small = (target[0], parity, parity)
                else:
                    expected = True
                    small = (parity, parity)
                assert (small in sums) == expected
                test = [max(target[0], 4+parity)]*(count-1)+list(target)
                assert small in restrict(tuple(test), count)
    print("PASS Spin(7), Spin(6), Spin(5) minimal constituents and sums")


def minors(n, rng):
    w = (np.eye(9)[::2][:n]+1j*np.eye(9)[1::2][:n])
    x, z = rng.normal(size=(3, 9)), rng.normal(size=(n-2, 9))

    def form(y, c):
        return sum(np.linalg.det(w@np.vstack([y[i], y[j], c]).T)**2
                   for i, j in combinations(range(3), 2))

    initial = form(x, z)
    O = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    A = np.linalg.qr(rng.normal(size=(n-2, n-2)))[0]
    assert abs(initial) > 1.e-9
    np.testing.assert_allclose(form(O@x, A@z), initial, rtol=1.e-10)
    np.testing.assert_allclose(form(2*x, z), 16*initial, rtol=1.e-10)
    np.testing.assert_allclose(form(x, 2*z), 4**(n-2)*initial, rtol=1.e-10)


if __name__ == "__main__":
    branching()
    rng = np.random.default_rng(192)
    for _ in range(30):
        for n in (3, 4):
            minors(n, rng)
    print("PASS gauge contractions, Jacobi transformations, homogeneous degrees")
