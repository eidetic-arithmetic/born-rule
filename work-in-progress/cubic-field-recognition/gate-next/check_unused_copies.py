"""Exact checks for unused-copies.md. Run with python3 -B."""

from collections import Counter
from random import Random

from check_active_pairings import add, gate, neg, scale, slots
from check_mixed_erasures import cycle, reflect


def split(x):
    return gate((0,)*len(x), x)


def neighbors(three):
    for i, x in enumerate(three):
        assert scale(x, 1 if i == 0 else -1, -1) == three[1 if i == 0 else i-1]


def copies(z):
    neighbors(split(z))
    x = split(split(z)[0])[0]
    v = split(z)[2]
    assert x == scale(z, 4) and v == neg(reflect(x))
    assert split(v) == tuple(neg(reflect(t)) for t in split(x))
    grandchildren = Counter(g for t in split(v) for g in split(t))
    assert grandchildren == Counter({scale(v, k, (-1)**k): n
                                     for k, n in enumerate((1, 2, 3, 2, 1), 4)})
    third = Counter(g for t, n in grandchildren.items()
                    for _ in range(n-1) for g in split(t))
    assert third[scale(reflect(v), 9)] == 4
    for b in range(4, 30):
        assert (b-2)*grandchildren[scale(v, 6)] == 3*(b-2) > b


def recover(x, y):
    # Each mixed output with second input in a stable module recovers the
    # first input modulo that module, including in residue characteristic 3.
    for output, (power, sign, other, other_sign) in zip(
            gate(x, y), ((3, 1, 2, -1), (2, -1, 3, 1), (4, 1, 4, -1))):
        contribution = scale(reflect(y), other, other_sign)
        assert scale(add(output, neg(contribution)), -power, sign) == cycle(x)
    u, v = scale(x, -4), scale(y, -4, -1)
    assert gate(u[3:]+u[:3], reflect(v))[2] == add(x, y)


def group_size(d):
    h0 = slots(d)
    b, h = 4, h0
    while 2*b < 4+h0+5:
        b, h = 3*(b-2), h+6
    for e in range(h, h+100):
        extra, residue = divmod(e-h, 6)
        n = 3+(b-3)*3**extra
        assert 2*(n-2) >= h0+residue
    depth = (h+1)//2
    return 8+2*depth+2


if __name__ == "__main__":
    rng = Random(27122026)
    for d in range(1, 10):
        for _ in range(25):
            x, y = [tuple(rng.randrange(-11, 12) for _ in range(3*d))
                    for _ in range(2)]
            copies(x)
            recover(x, y)
        print(d, group_size(d))
