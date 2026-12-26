"""Exact checks for relative maps, projective contacts and surviving phases."""
from itertools import product
from fractions import Fraction as F
from math import prod


def mul(x, y):
    """Represent a+b*alpha as (a,b), with alpha^2=3 alpha-1."""
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c+3*b*d


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def power(k):
    v = (1, 0)
    for _ in range(abs(k)):
        v = mul(v, (0, 1) if k > 0 else (3, -1))
    return v


def contacts():
    one = power(0)
    assert add(add(one, power(1)), power(2)) == (0, 4)
    assert mul(power(-1), power(1)) == one
    for k in [-15, -4, -1, 1, 2, 5, 25]:
        x, inv = power(k), power(-k)
        middle = (-1-x[0], -x[1])
        assert add(add(mul(x, x), mul(middle, power(2*k))), power(3*k)) == (0, 0)
        assert mul(x, inv) == one
        for h in range(-14, 15):
            if not h or h == k:
                continue
            y = power(h)
            a, b = add(x, (-y[0], -y[1]))
            c, d = add(one, mul(x, y))
            # The ratio cannot be rational and has zero trace.
            assert a*d-b*c
            assert 2*a*c+3*(a*d+b*c)+2*b*d == 0


def rotations():
    pairs = [(2, 1), (3, 2), (4, 1), (5, 2), (6, 1)]
    L = prod(a*a+b*b for a, b in pairs)
    for a, b in pairs:
        p = a*a+b*b
        x, y = (a*a-b*b)*(L//p), 2*a*b*(L//p)
        assert x*x+y*y == L*L and (6*x) % p
    assert F(1, 6) + 2*(len(pairs)+1)*3*12*L**2*F(1, 6)**30 < 1


def rank_one():
    mats = [(1+4, 0, 0, 1-4), (1-4, 0, 0, 1+4),
            (1, 2, -2, 1), (1, -2, 2, 1)]
    for i, (a, b, c, d) in enumerate(mats):
        assert (a*d-b*c) % 5 == 0 and (a+d) % 5
        for j, (e, f, g, h) in enumerate(mats):
            out = a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h
            assert any(x % 5 for x in out) == (j != (i ^ 1))


def phase_check():
    # Equal weights on 1,g,h. The character gives g,h opposite cube roots.
    for u, v in product(range(-8, 9), repeat=2):
        def reading(x, y):
            return 0 if (x-y) % 3 == 0 else F(3, 2)
        assert reading(u, v)+reading(u+1, v)+reading(u, v+1) == 3
    assert 2*F(1, 6) < 1


if __name__ == '__main__':
    contacts()
    rotations()
    rank_one()
    phase_check()
    print('shared kernel: conjugate contacts, integral rotations, free generators and phases passed')
