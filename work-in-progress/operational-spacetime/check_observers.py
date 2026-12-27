"""Finite symmetry certificates, Lie closure and the separated examples."""
from fractions import Fraction as Q
from itertools import product

from check_detours import dot, mv
from check_networks import eye, matmul as mm, transpose


def plus(a, b, sign=1):
    return tuple(tuple(u+sign*v for u, v in zip(x, y)) for x, y in zip(a, b))


def bracket(a, b):
    return plus(mm(a, b), mm(b, a), -1)


def quad(d):
    return tuple(tuple(0 if i != j else (1 if i == 0 else -1)
                       for i in range(d+1)) for j in range(d+1))


def reflection(y):
    g = quad(len(y)-1)
    a = mv(g, y)
    return tuple(
        tuple(Q(2*s*t, dot(a, y))-int(i == j) for j, t in enumerate(a))
        for i, s in enumerate(y))


def boost(u, r):
    b, c = 2*r/(1-r*r), (1+r*r)/(1-r*r)
    return ((c,)+tuple(b*v for v in u),)+tuple(
        (b*v,)+tuple(int(i == j)+(c-1)*v*w for j, w in enumerate(u))
        for i, v in enumerate(u))


def axis(u):
    z = (0,)*len(u)
    return ((0,)+u,)+tuple((k,)+z for k in u)


def chart(u, r):
    d = len(u)
    g = quad(d)
    assert dot(u, u) == 1
    y = (1,)+tuple(r*v for v in u)
    j = reflection(y)
    b = boost(u, r)
    assert mv(j, y) == y and mm(j, j) == eye(d+1)
    assert mm(j, g) == b and mm(transpose(b), mm(g, b)) == g
    assert mm(b, boost(u, -r)) == eye(d+1)
    return b


def error(m):
    return max(sum(abs(t-int(i == j)) for j, t in enumerate(row))
               for i, row in enumerate(m))


def small():
    u = (1, 0, 0)
    for v in [(0, 1, 0), (Q(3, 5), Q(4, 5), 0), (Q(99, 101), 0, Q(20, 101))]:
        a, b = axis(u), axis(v)
        assert bracket(bracket(a, b), b) == axis(tuple(x-dot(u, v)*y for x, y in zip(u, v)))
        s = chart(u, Q(1, 100))
        d = chart(v, Q(1, 107))
        # Rational replay of seven nontrivial shrinking commutators.
        g = quad(3)
        for _ in range(7):
            e = mm(mm(s, d), mm(mm(g, mm(transpose(s), g)), mm(g, mm(transpose(d), g))))
            assert 0 < error(e) < error(d)/2
            d = e


def caps():
    # With orthogonal axes the cap x_i >= 4/5 is disjoint from the other caps.
    d = 3
    letters = {}
    for i, sign in product(range(d), [-1, 1]):
        u = tuple(sign*int(i == j) for j in range(d))
        b = chart(u, Q(19, 20))
        c, t = b[0][0], abs(b[0][i+1])
        assert (t-c*Q(4, 5))/(c-t*Q(4, 5)) > Q(4, 5)
        letters[(i, sign)] = b
    initial = (1, Q(2, 3), Q(2, 3), Q(1, 3))
    front = [(initial, None)]
    for _ in range(4):
        new = []
        for x, last in front:
            for (i, sign), b in letters.items():
                if last == (i, -sign):
                    continue
                z = mv(b, x)
                assert dot(z, mv(quad(d), z)) == 0
                assert sign*z[i+1] > Q(4, 5)*z[0]
                new.append((z, (i, sign)))
        front = new


if __name__ == "__main__":
    small()
    caps()
    print("reflection and bracket identities, contracting commutators and 936 cap words passed")
