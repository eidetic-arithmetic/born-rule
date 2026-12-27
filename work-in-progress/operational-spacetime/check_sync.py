"""Exact integer counterexample checks and numerical tests of anchored recovery."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, hypot, isqrt


def odd(x, y):
    return Q(x*(x*x-3*y*y), 16*(x*x+y*y)) if x or y else 0


def price(x, y, tilted):
    if not x and not y:
        return 0
    j = isqrt(x*x+y*y)
    return 3+j+(j*j < x*x+y*y)+(round(odd(x, y)) if tilted else 0)


def integer_example():
    for x, y in product(range(-40, 41), repeat=2):
        assert price(x, y, True) + price(-x, -y, True) == 2*price(x, y, False)
    r = range(-5, 6)
    for x, y, a, b in product(r, repeat=4):
        assert price(x+a, y+b, True) <= price(x, y, True)+price(a, b, True)
    assert sum(price(x, y, True) for x, y in [(64, 0), (0, 64), (-64, -64)]) != \
           sum(price(x, y, True) for x, y in [(-64, 0), (0, -64), (64, 64)])


def bisect(theta, j):
    # f = (cos 3 theta)/16. The supporting derivative at zero is (1/16,0).
    def f(t):
        return cos(3*t)/16
    value = 0
    for k in reversed(range(j)):
        t = theta/2**k
        diff = f(0)+f(t)-2*cos(t/2)*f(t/2)
        value = diff+2*cos(t/2)*value
    expected = f(theta) - cos(theta)/16
    assert abs(value-expected) <= theta**2/2**(j+1) + 1e-10


def examples():
    for j in range(1, 10):
        eps = 4**(-j)
        def planar(t):
            return eps*sin(t)*sum(cos(2**(i+1)*t) for i in range(j))
        for a in range(-90, 91):
            t = a*pi/90
            bisect(t, j)
            err = planar(t)-2*cos(t/2)*planar(t/2)
            assert abs(err-eps*sin(t)*(cos(2**j*t)-cos(t))) < 1e-12
            z, x = sin(t), cos(t)
            def transverse(v):
                return 2**(-j)*z**3/(z*z+eps*hypot(v, z)**2) if v or z else 0
            assert abs(transverse(x)-transverse(x+1)) <= 1.5*eps + 1e-12


if __name__ == "__main__":
    integer_example()
    examples()
    print("round-trip ambiguity, integer subadditivity, 1,629 anchor and stability tests passed")
