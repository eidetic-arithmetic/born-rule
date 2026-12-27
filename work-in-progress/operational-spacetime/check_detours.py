"""Exact probability, angular moment and gauge tests. No external packages."""
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import product
from math import prod


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def mul(k, v):
    return tuple(k*x for x in v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def order(a, b):
    pos = lambda x: x[1] > 0 or (x[1] == 0 and x[0] > 0)
    return int(pos(b))-int(pos(a)) or -cross(a, b)


def inv(a):
    d = cross(*a)
    assert d > 0
    return ((a[1][1]/d, -a[0][1]/d), (-a[1][0]/d, a[0][0]/d))


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def polytope(p):
    """K is the intersection (p_i-p_j).x <= 2. Cone measure on a
    polygon side is proportional to the area swept out by that side."""
    normals = {sub(u, v) for u, v in product(p, repeat=2)}
    points = set()
    for a, b in product(normals, repeat=2):
        if (d := cross(a, b)):
            x = Q(2*(b[1]-a[1]), d), Q(2*(a[0]-b[0]), d)
            if all(dot(n, x) <= 2 for n in normals):
                points.add(x)
    vertices = sorted(points, key=cmp_to_key(order))
    assert len(vertices) >= 4
    return list(zip(vertices, vertices[1:]+vertices[:1]))


def test_body(p):
    sides = polytope(p)
    total = sum(cross(a, b) for a, b in sides)
    # Simpson's rule is exact to second degree along the side. At the
    # endpoints use the gradient on this side (one-sided limit).
    atoms = []
    for a, b in sides:
        m = mul(Q(1, 2), add(a, b))
        slope = max(p, key=lambda u: dot(u, m))
        for x, k in zip([a, m, b], [1, 4, 1]):
            assert dot(slope, x) == max(dot(u, x) for u in p)
            assert dot(slope, x)-min(dot(u, x) for u in p) == 2
            atoms.append((x, slope, k*cross(a, b)/(6*total)))

    def mean(f):
        return sum(w*f(x, b) for x, b, w in atoms)

    assert mean(lambda x, b: 1) == 1
    mu = tuple(mean(lambda x, b: b[i]) for i in range(2))

    def moment(f):
        return tuple(tuple(mean(lambda x, b: f(x, b, i, j)) for j in range(2))
                     for i in range(2))
    c = moment(lambda x, b, i, j: x[i]*x[j])
    g = tuple(mul(Q(1, 2), row) for row in inv(c))
    v = moment(lambda x, b, i, j: (b[i]-mu[i])*(b[j]-mu[j]))
    assert moment(lambda x, b, i, j: x[i]*b[j]) == ((Q(1, 2), 0), (0, Q(1, 2)))

    def residual(x, b):
        return sub(sub(b, mu), mv(g, x))
    m = moment(lambda x, b, i, j: prod(residual(x, b)[k] for k in (i, j)))
    assert all(v[i][j] == g[i][j]/2 + m[i][j] for i, j in product(range(2), repeat=2))

    one, two, swap, imbalance = 0, 0, 0, 0
    for (x, a, r), (w, b, t) in product(atoms, repeat=2):
        y = dot(sub(a, b), x)
        y_rev = dot(sub(b, a), w)
        assert 0 <= y <= 2
        one += r*t*y
        two += r*t*(y-1)**2
        swap += r*t*(y-1)*(y_rev-1)
        imbalance += r*t*(y-y_rev)**2/4
    assert swap == Q(1, 2) and 2*imbalance == two-swap
    assert one == 1 and two > Q(1, 2)
    assert two-Q(1, 2) == mean(lambda x, b: (dot(sub(b, mu), x)-1)**2
                               + dot(residual(x, b), mv(c, residual(x, b))))
    return two, c, v, mu


def test_bit():
    a = Q(3, 4)
    def probability(d):
        return (2+Q(1, d)-a**d)/3
    assert probability(3) == Q(367, 576)
    assert probability(4)-probability(3) == Q(17, 2304)
    assert min((probability(d), d) for d in range(1, 100) if d != 3)[1] == 4
    for h in range(1, 41):
        a = Q(h, h+1)
        beta = 3 if h == 1 else (1/(h*a**h) + 1/((h-1)*h*(1-a)*a**(h-1)))/2
        assert min((Q(1, d)-beta*a**d, d) for d in range(1, 180))[1] == h


if __name__ == "__main__":
    test_bit()
    square = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    assert test_body(square)[0] == Q(2, 3)
    for p in [[(3, 0), (0, 3), (-3, -3)],
              [(3, 0), (-3, 0), (2, 4), (0, -4)],
              [(5, 0), (1, 4), (-3, -1), (2, -6), (-3, 4)]]:
        z = (Q(1, 4), -Q(1, 3))
        a = test_body(p)
        b = test_body([add(x, z) for x in p])
        assert a[:3] == b[:3] and add(a[3], z) == b[3]
    print("detour moments on seven polygons, synchronization shifts and 40 dimension choices passed")
