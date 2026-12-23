"""Finite exact checks for the unrestricted tree comparison."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter


# Physical signed external momenta with n related to the singleton a by
# n = sqrt(3/2) a, and p_i = sqrt(3/2) b_i. Choose rational points by
# reflecting the degenerate final triple in a sum-zero direction.
def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y, scale=1):
    return tuple(a+scale*b for a, b in zip(x, y))


def square(x):
    return dot(x, x)


def channel(pair):
    if pair == (0, 1):
        return 'A', None
    if pair[0] >= 2:
        return 'L', 9-sum(pair)
    return ('D' if pair[0] == 0 else 'X'), pair[1]


pairs = list(combinations(range(5), 2))
types = Counter()
for i, j in combinations(pairs, 2):
    if set(i) & set(j):
        continue
    x, y = channel(i), channel(j)
    label = ''.join(sorted((x[0], y[0])))
    types[label] += 1
    if label in ('DL', 'LX'):
        assert x[1] == y[1]
    if label == 'DX':
        assert x[1] != y[1]
assert types == {'AL': 3, 'DL': 3, 'LX': 3, 'DX': 6}

for h in range(1, 6):
    a = (F(h), F(1), F(-2))
    u, v = (1, -2, h), (3, h, 2)
    axis = [u, v, tuple(-t for t in plus(u, v))]
    base = [a, tuple(-t/2 for t in a), tuple(-t/2 for t in a)]
    scale = -2*sum(dot(x, y) for x, y in zip(base, axis))/sum(map(square, axis))
    b = [plus(x, y, scale) for x, y in zip(base, axis)]
    k = [a, tuple(-t for t in a)] + [tuple(-t for t in x) for x in b]
    mass = [1, 2, -1, -1, -1]
    minus = [square(x)/(2*m) for x, m in zip(k, mass)]
    assert sum(minus) == 0
    for i, j in pairs:
        actual = square(plus(k[i], k[j]))-2*(mass[i]+mass[j])*(minus[i]+minus[j])
        name, idx = channel((i, j))
        if name == 'A':
            expected = -3*F(3, 2)*square(a)
        elif name == 'L':
            expected = -square(plus(k[i], k[j], -1))
        elif name == 'D':
            expected = square(plus(b[idx-2], a, -1))
        else:
            expected = 2*square(plus(b[idx-2], a, F(1, 2)))
        assert actual == expected


# Exponents of 2, 3 and (2 pi).  tau3, tau4, tau5 and the elastic c4.
def product(*args):
    return tuple(map(sum, zip(*args)))


t3 = (-F(9, 4)-2, 0, -5)
t4 = (-F(9, 2)-2, 0, -10)
t5 = (F(9, 4)-3, -F(9, 2), -15)
c4 = (F(9, 2)-3, -F(9, 2), -9)
assert product((1, 0, 0), (9, -F(9, 2), 0), t3, t4) == t5
assert product((1, 0, 0), t3, c4) == product((-1, 0, 1), t5)

# Rarita-Schwinger gauge. Expand T slash(l) T and check T T^-1.
dim = 11
u, v = -F(1, 2), -F(1, dim-2)
assert u+v+dim*u*v == 0
assert 2*u == -1
assert -2*u+(2-dim)*u*u == 1+F(2-dim, 4)
assert 2*v+(dim-2)*v*v == -F(1, 9)
assert (9*16-16)+44+84 == 256
print("All 15 edge pairs, propagator squares, sewing factors and spin inverse OK")
