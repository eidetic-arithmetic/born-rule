"""Exact checks for the equal-weight and unequal-weight pair of gates."""
from fractions import Fraction as Q
from itertools import product


def matvec(a, v):
    return tuple(sum(x*y for x, y in zip(row, v)) for row in a)


def surplus(v):
    a, middle, c = v
    assert a+middle+c == 0
    weight = a*a+c*c
    return 0 if a*c > 0 else weight if a*c < 0 else Q(weight, 2)


def reflect(v):
    a, _, c = v
    return (-a, a-c, c)


def check():
    d = ((2, -1, -1), (-1, 2, -1), (-1, -1, 2))
    e = tuple(zip(*(reflect(col) for col in zip(*d))))
    assert sum(x*x for row in d for x in row) == 18
    assert sum(x*x for row in e for x in row) == 30
    beta = Q(3, 5)
    assert beta+2*beta**11*(18+30) < 1
    for v in product(range(-5, 6), repeat=3):
        x = matvec(d, v)
        y = matvec(e, v)
        assert matvec(d, x) == tuple(3*t for t in x)
        assert reflect(y) == x and y == reflect(x)
        assert surplus(x)+surplus(y) == x[0]**2+x[2]**2
    # Symbolic orbit formula with rational samples in place of alpha^k.
    for r in [Q(1, 4), Q(2, 3), Q(7, 5), Q(3)]:
        x = (r, -1-r, 1)
        y = tuple(x[i]*r**i for i in range(3))
        assert sum(y) == 0 and surplus(y) == surplus(x) == 0
    x, y = (1, -1, 0), (0, -1, 1)
    add = tuple(a+b for a, b in zip(x, y))
    sub = tuple(a-b for a, b in zip(x, y))
    assert surplus(add)+surplus(sub) == 2*(surplus(x)+surplus(y))
    # A second pair disproves quadraticity of the individual surplus.
    assert surplus((3, -4, 1))+surplus((1, -2, 1)) != (
        2*surplus((2, -3, 1))+2*surplus((1, -1, 0)))
    print("1331 image pairs checked, with strict contraction and a failed parallelogram identity.")


if __name__ == "__main__":
    check()
