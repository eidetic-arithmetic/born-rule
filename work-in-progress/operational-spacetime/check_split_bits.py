"""Exact enclosures for powered binary walks using integer square and cube roots."""
from math import isqrt


def root(n, q):
    if q == 2:
        r = isqrt(n)
    else:
        assert q == 3 and n > 0
        r = 1 << ((n.bit_length()+2)//3)
        while True:
            new = (2*r+n//(r*r))//3
            if new >= r:
                break
            r = new
    assert r**q <= n < (r+1)**q
    return r


def spaces(m):
    # Every subspace has a unique intersection with the lower hyperplane
    # and, unless it lies therein, one additional coset in its complement.
    if not m:
        yield (0,)
        return
    for h in spaces(m-1):
        yield h
        for x in range(1 << (m-1), 1 << m):
            if all(x <= x ^ u for u in h):
                yield h + tuple(sorted(x ^ u for u in h))


def signs(m):
    return [[1-2*((a & b).bit_count() % 2) for b in range(1 << m)]
            for a in range(1 << m)]


def powered(m, prob, scale, p, q, bits):
    assert 2*sum(prob) < scale
    # The full matrix is determined by its eigenvalues indexed by characters.
    eig = [scale-2*sum(v for j, v in enumerate(prob) if a >> j & 1)
           for a in range(1 << m)]
    if q == 2:
        assert len(set(eig)) == len(eig)
        assert 2*(scale-sum(prob))**p > scale**p
    # Floor at a common denominator. The total error in the unnormalized
    # inverse Fourier sum on any dual subspace is strictly below its size.
    return [root((a**p << (bits*q)) // scale**p, q) for a in eig]


def nonnegative(values, h, table):
    # h is the annihilator of the relation space.
    for row in table:
        x = sum(row[i]*values[i] for i in h)
        if x < -len(h):
            return False
        assert x > len(h), ("insufficient precision", x)
    return True


def signs_of_quotients():
    m = 6
    subs = list(spaces(m))
    assert len(subs) == 2825
    table = signs(m)
    tests = 0
    for k in range(1, m):
        costs = []
        for j in range(1, m+1):
            costs.append(j + sum(costs[-(k+1):]))
        scale = 1 << (8*costs[-1])
        prob = [scale >> (8*c) for c in costs]
        for p, q in [(3*k-2, 3), (2*k-1, 2)]:
            v = powered(m, prob, scale, p, q, 8*sum(costs)+80)
            for h in subs:
                assert nonnegative(v, h, table) == (len(h) <= 2**k)
                tests += 1
    # Independence even for equal odds in the odd root case.
    for p, q, prob in [(3*m-5, 3, [32]*m),
                       (2*m-3, 2, [64+(1 << j) for j in range(m)])]:
        v = powered(m, prob, 1 << 16, p, q, 200)
        for h in subs:
            assert nonnegative(v, h, table) == (len(h) < 1 << m)
            tests += 1
    print(f"{len(subs)} binary relation spaces, {tests} certified split decisions")


if __name__ == "__main__":
    signs_of_quotients()
