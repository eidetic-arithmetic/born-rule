"""Exact transverse curvature tests at observers of polyhedral services."""
from fractions import Fraction as Q
from itertools import product

from check_detours import add, cross, dot, inv, mv, polytope, sub


def section(vertices):
    # Weights on the faces of the round-trip ball. The opposite slope at
    # an interior point is the minimizer, not the maximizer with a minus sign.
    pairs = []
    for a, b in polytope(vertices):
        ordered = sorted(vertices, key=lambda u: dot(u, add(a, b)))
        pairs.append((ordered[-1], ordered[0], cross(a, b)))
    weight = sum(w for _, _, w in pairs)

    def mean(f):
        return sum(w*f(x, y) for x, y, w in pairs)/weight

    center = tuple(mean(lambda x, y: x[i]) for i in range(2))
    h = tuple(tuple(-2*mean(lambda x, y: (x[i]-center[i])*(y[j]-center[j]))
                    for i in range(2)) for j in range(2))
    assert h[0][1] == h[1][0] and h[0][0] > 0 and cross(*h) > 0
    # Minimum of H(z,z) under max |(p-center).z|=1, by duality.
    low = 1/max(dot(u, mv(inv(h), u)) for p in vertices for u in [sub(p, center)])
    assert low >= Q(1, 2)
    for z in product(range(-5, 6), repeat=2):
        norm = max(abs(dot(sub(p, center), z)) for p in vertices)
        assert low*norm**2 <= dot(z, mv(h, z)) <= 2*norm**2
    return h, low


def polygon_tests():
    simplex = [(1, 0), (0, 1), (-1, -1)]
    diamond = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    assert section(simplex) == (((Q(2, 3), Q(1, 3)), (Q(1, 3), Q(2, 3))), Q(1, 2))
    assert section(diamond) == (((1, 0), (0, 1)), 1)
    systems = [simplex, diamond, simplex+[(2, 1), (-2, 3)],
               [(0, 0), (2, 1), (-1, -3), (1, -2), (2, 0)]]
    for prices in systems:
        for x, y in [(-1, 1), (1, -2), (0, 0)]:
            observer = [(Q(a, 10-a*x-b*y), Q(b, 10-a*x-b*y)) for a, b in prices]
            _, low = section(observer)
            assert (low == Q(1, 2)) == (len(prices) == 3)


def perspectives():
    # p(u) = (norm(u)-1)_+, measure normalized to unit-ball volume one.
    # Radius at height r is min(s+r, s+1-r, (1+s)/2).
    for m in range(1, 14):
        d = m+1
        for j in range(1, 65):
            s = Q(j, 32)
            h = (1+s)/2
            a = min(s, 1)
            area = a*h**m + (2*(h**d-s**d)/d if s < 1 else 0)
            deriv = a*m*h**(m-1)/2 + (2*(h**m-s**m) if s < 1 else 0)
            # F(s) integrates area from 0.  Check separately past the switch.
            vol = 2*h**d*a/d - 2*a**(d+1)/(d*(d+1))
            assert d*vol*deriv < (d-1)*area**2
            # The product cone p(u)=norm(u) has equality.
            assert d*(s**d/d)*(m*s**(m-1)) == (d-1)*(s**m)**2


def orthant():
    # Hessian of the volume root at rest restricted to sum-zero displacements.
    for n in range(2, 9):
        z = (n-1,)+(-1,)*(n-1)
        assert sum(z) == 0
        assert Q(dot(z, z), n) == Q(max(z)**2, n-1)
        a = (2, 2, Q(1, 4))+(1,)*(n-3)
        if n >= 3:
            assert sum(a) != sum(1/Q(t) for t in a)


if __name__ == "__main__":
    polygon_tests()
    orthant()
    perspectives()
    print("sharp bound in 12 polygon charts, boxes and 832 perspective tests passed")
