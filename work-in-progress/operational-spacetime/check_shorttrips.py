"""Check ball ratios, cap eigenvalues, cube counts and ordered triangles."""
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, sin, sqrt


def integrals(t):
    a = [t, 1-cos(t)]
    for j in range(2, 51):
        a.append(((j-1)*a[j-2]-sin(t)**(j-1)*cos(t))/j)
    return a


def constants():
    a, b = integrals(pi/3), integrals(pi/2)
    p = [1.5*x/y for x, y in zip(a, b)]
    for j, x in enumerate([3/4, 1-3*sqrt(3)/(4*pi), 15/32,
                           1-9*sqrt(3)/(8*pi), 159/512], 1):
        assert abs(p[j]-x) < 1e-13
    assert all(p[d] > p[d+1] for d in range(1, 50))
    pooled = {j: (1+p[j]-2**(-j))/2 for j in range(1, 51)}
    assert sorted(pooled, key=pooled.get, reverse=True)[:2] == [3, 2]
    assert abs(pooled[3]-43/64) < 1e-14
    assert abs(pooled[3]-pooled[2]-(3*sqrt(3)/(8*pi)-13/64)) < 1e-14


def zonal(dimension, t):
    v = [1, t]
    for j in range(1, 80):
        v.append(((2*j+dimension-2)*t*v[-1]-j*v[-2])/(j+dimension-2))
    return v


def harmonics():
    for d in range(2, 21):
        v = zonal(d+2, Q(1, 2))
        assert v[1] == Q(1, 2)
        assert all(abs(x) < Q(1, 2) for x in v[3:])
        if d == 2:
            # Arc integral of cos(j t), divided by sqrt(3).
            assert all(x == Q([0, 1, 1, 0, -1, -1][j % 6], j)
                       for j, x in enumerate(v, 1))
        if d == 3:
            # Direct integration of Legendre polynomials from 1/2 to 1.
            z = zonal(3, Q(1, 2))
            assert all(v[j-1] == Q(8, 3)*(z[j-1]-z[j+1])/(2*j+1)
                       for j in range(1, 79))


def cube():
    for l in range(1, 9):
        s = range(-l, l+1)
        p = Q(sum(abs(x-y) <= l for x in s for y in s), len(s)**2)
        assert p == Q(3, 4)+Q(1, 4*(2*l+1)**2)
        assert sum(2*abs(x) <= l for x in s) == 2*(l//2)+1


def asymmetric():
    def price(z):
        x, y = z
        return 2*max(x, y, -x-y)
    def reverse(z):
        return price((-z[0], -z[1]))
    def r(z):
        return (price(z)+reverse(z))//2
    def tilt(z):
        return r(z)+z[0]
    l = 12
    points = [z for z in product(range(-l, l+1), repeat=2) if r(z) <= l]
    counts = []
    for service in (r, tilt, price, reverse):
        assert all(service(z)+service((-z[0], -z[1])) == 2*r(z) for z in points)
        count = 0
        for x, y in product(points, repeat=2):
            legs = (x, (y[0]-x[0], y[1]-x[1]), (-y[0], -y[1]))
            lengths = [r(z) for z in legs]
            forward = sum(map(service, legs))
            backward = sum(service((-z[0], -z[1])) for z in legs)
            assert 2*sum(lengths) == forward+backward
            if max(lengths)+abs(forward-sum(lengths)) <= l:
                count += 1
        counts.append(count)
    assert counts[0] == counts[1] > counts[2] == counts[3]
    print("same round trips at budget", l, "out of", len(points)**2,
          "pairs, triangle counts", counts)


if __name__ == "__main__":
    constants()
    harmonics()
    cube()
    asymmetric()
    print("ball coefficients through 50, 1,539 rational cap ratios and cube counts passed")
