"""Independent checks of the expansion, the sharp example and the optimum."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def coefficients(n):
    # Spatial integration in a ball of radius min(t, 1-t).
    def moment(s, m):
        # Integral over t in [0,1] of t^s min(t,1-t)^m.
        return (Q(1, (s+m+1)*2**(s+m+1)) +
                sum(Q((-1)**j*comb(s, j), (m+j+1)*2**(m+j+1)) for j in range(s+1)))
    d = n-1
    mass = moment(0, d)
    assert mass == Q(1, n*2**d)
    t2 = moment(2, d)/mass
    r2 = Q(d, d+2)*moment(0, d+2)/mass
    p = (Q(1, 12)-(t2+r2/d)/6)/n
    scalar = -r2/(6*n*d)
    assert p == Q(1, 24*(n+1)) and scalar == -Q(1, 24*(n+1)*(n+2))
    assert p-n*scalar == Q(1, 12*(n+2))


def static_sphere():
    # In units of pi, integrate twice and multiply by eight.
    sine_squared = (Q(1), -Q(1, 3), Q(2, 45))
    vol = [a*Q(8, (j+1)*(j+2)*2**(j+2))
           for a, j in zip(sine_squared, (2, 4, 6))]
    assert vol[0] == Q(1, 24)
    a = vol[1]/vol[0]/4
    b = (vol[2]/vol[0]-6*a*a)/4
    assert a == -Q(1, 120) and b == Q(1, 22400)


def flat():
    # Future light-cone coordinates. Intervals are rectangles, volume xy.
    # Dynamic programming over all chains also includes steps of large tilt.
    u, v = 24, 12
    cells = list(product(range(1, u+1), range(1, v+1)))
    current = {(x, y): x*y for x, y in cells}
    for k in range(2, 7):
        current = {(x, y): max((min(current[(a, b)], (x-a)*(y-b))
                                for a in range(1, x) for b in range(1, y)), default=0)
                   for x, y in cells}
        assert current[(u, v)]*k*k <= u*v
        if u % k == v % k == 0:
            assert current[(u, v)]*k*k == u*v


if __name__ == "__main__":
    for n in range(2, 65):
        coefficients(n)
    static_sphere()
    flat()
    print("63 dimensions, both curvature corrections and six flat subdivision depths")
