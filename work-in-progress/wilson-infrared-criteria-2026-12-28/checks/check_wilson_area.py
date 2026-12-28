"""Finite checks for Wilson-area. The discrete trace inequality is an input."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, log1p, pi


def check_transport():
    count = 0
    for x, t, u, D, gap in product((Q(5, 4), 2, 13, 87), (1, 3, 5, 19),
                                   (1, 2, 3), (-3, 0, 7), (0, Q(1, 4), 10)):
        if t < u:
            continue
        xp = 1 + (x - 1)*Q(u, t)
        assert (xp-1)*t == (x-1)*u
        for cost in (gap*Q(u, t), gap, gap*Q(t, u)):
            assert t*(D-gap) <= u*(D-cost)+(t-u)*D
            count += 1
    return count


def check_area_family():
    # Use inversion at small arguments. The first omitted tail is below 1e-80.
    c = pi/12

    def h(x):
        y = max(x, 1/x)
        return c*y + 2*sum(log1p(exp(-pi*k*y)) for k in range(1, 61, 2))

    def excess(t, L):
        return h(t/L**3) + 3*h(t*L)

    count = 0
    for L in (2, 4, 16, 128):
        for t in (1, 1.25, L/2, L):
            top = c*(1/L**3+3*L)
            pressure = c/t**2
            err = excess(t, L)-t*L**3*pressure
            assert 0 <= err <= 2*t*L
            W = excess(t, L)-t*top
            assert abs(W-t*L**3*pressure) <= 2*t*L
            psi = excess(t, L)-(2-t/L)*excess(L, L)+(1-t/L)*excess(2*L, L)
            assert psi >= -1e-9 and abs(psi-t*L**3*pressure) <= 4*L**2
            count += 1
    return count


def check_pressure_increments():
    # Tensor of the area example with a positive discrete trace in volume.
    # In infinite directions its pressure is bulk + c sum_j r_j^-2.
    c = Q(1, 5)
    count = 0
    for S in ((), (2,), (2, 7)):
        def p(*l):
            return -8 + sum(c/Q(r)**2 for r in l)
        for u, t in product((1, 2, 5), (2, 6, 9)):
            assert t**2*(p(*S, t)-p(*S)) == u**2*(p(*S, u)-p(*S)) == c
            count += 1
    for k in (2, 3):
        for r in (2, 4, 16, 512):
            assert k*c/r**2 <= 4**(-k)*k*c/(r/2)**2+(1-4**(-k))*(k-1)*c/(r/2)**2
    # Check the uniform bulk lower estimate on independent exponential sums.
    for x in (1, 2, 5):
        for levels in ((-7, -11), (1, 1, -4), (-10,), (1, 0, 0, 0)):
            def f(z):
                return log(sum(exp(z*v) for v in levels))
            assert f(x)+1e-12 >= 2*x*(f(1)-f(.5))
    return count


if __name__ == "__main__":
    print(check_transport(), "ordered comparisons,", check_area_family(),
          "slabs,", check_pressure_increments(), "slope equalities")
