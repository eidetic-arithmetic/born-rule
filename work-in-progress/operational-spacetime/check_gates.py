"""Exact second-order gate tests over Gaussian integers, no external packages.

Work with jets in h = 1/sqrt(n). All real/imaginary entries in this test
are small integers exactly represented by complex binary floats. The limits
are the h^2 coefficients, with no finite-setting truncation error in them.
"""
from itertools import permutations, product


class Jet(tuple):
    """Complex coefficient at each power 0,1,2, with multiplication modulo h cubed."""

    def __new__(cls, a=0, b=0, c=0):
        return tuple.__new__(cls, (a, b, c))

    def __add__(self, other):
        return Jet(*(x+y for x, y in zip(self, other)))

    def __mul__(self, other):
        return Jet(*(sum(self[r]*other[k-r] for r in range(k+1)) for k in range(3)))

    def star(self):
        return Jet(*(x.conjugate() for x in self))


def inner(x, y):
    return sum((a.star()*b for a, b in zip(x, y)), Jet())


def mul(a, b):
    return tuple(tuple(sum((x*y for x, y in zip(row, col)), Jet())
                       for col in zip(*b)) for row in a)


def eye(n):
    return tuple(tuple(Jet(int(i == j)) for j in range(n)) for i in range(n))


def qubit(z):
    """exp h [[0,-conj(z)],[z,0]] with |z|=2."""
    assert z*z.conjugate() == 4
    c = Jet(1, 0, -2)
    return ((c, Jet(0, -z.conjugate())), (Jet(0, z), c))


def diagonal(weights):
    assert sum(weights) == 0 and all(w % 2 == 0 for w in weights)
    n = len(weights)
    return tuple(tuple(Jet(1, 1j*w, -w*w//2) if i == j else Jet()
                       for j in range(n)) for i, w in enumerate(weights))


def act(m, state):
    return tuple(sum((x*y for x, y in zip(row, state)), Jet()) for row in m)


def read(x, y, origin):
    norm = inner(origin, origin)
    assert inner(x, x) == inner(y, y) == norm
    a = inner(x, y)
    overlap = a * a.star()
    assert overlap[:2] == (norm[0]**2, 0)
    # Undo the weights of the unnormalized initial vector.
    loss = -overlap[2]/norm[0]**2
    phase = (inner(origin, x) * a * inner(y, origin))[2].imag/norm[0]**3
    return loss, phase


def test_plane():
    # The two real displacements are 2 and 2i. Swapping word order
    # changes the operator yet never changes the limiting displacement.
    origin = Jet(1), Jet()
    gates = {z: qubit(z) for z in [2, -2, 2j, -2j]}
    comm = mul(mul(gates[2], gates[2j]), mul(gates[-2], gates[-2j]))
    assert comm[0][0] == Jet(1, 0, -8j) and comm[1][1] == Jet(1, 0, 8j)
    states = []
    for word in product(gates, repeat=3):
        u = eye(2)
        for z in word:
            u = mul(u, gates[z])
        states.append((sum(word), act(u, origin)))
    for (z, a), (w, b) in product(states, repeat=2):
        loss, phase = read(a, b, origin)
        assert loss == (z-w)*(z-w).conjugate()
        assert phase == (z.conjugate()*w).imag


def test_commuting():
    origin = (Jet(1),)*3
    u, v = diagonal((6, -6, 0)), diagonal((0, 6, -6))
    assert mul(u, v) == mul(v, u)
    assert read(act(u, origin), act(v, origin), origin) == (72, 0)


def test_motion():
    # Four labels for the square. The observed quarter turn is faithful.
    origin = (Jet(1),)*4
    p = eye(4)
    r = p[-1:] + p[:-1]
    assert mul(mul(r, r), mul(r, r)) == p
    u, v = diagonal((2, 0, -2, 0)), diagonal((0, 2, 0, -2))
    assert mul(r, u) == mul(v, r)
    assert read(act(u, origin), act(v, origin), origin) == (4, 0)
    for n in range(1, 4):
        for s in permutations(range(n)):
            assert tuple(s[s[s[s[i]]]] for i in range(n)) != tuple(range(n)) or \
                   tuple(s[s[i]] for i in range(n)) == tuple(range(n))


if __name__ == "__main__":
    test_plane()
    test_commuting()
    test_motion()
    print("two-level oriented area, three-level commuting gates and four-label motion passed")
