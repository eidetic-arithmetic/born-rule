"""Finite tests of the interpolation in both directions on each orbit."""
from fractions import Fraction as Q
from itertools import product


def check_root(a, b, s, phase):
    # L = 1, H = 4 for the contact ratios in the six-counter family.
    assert b > 4*a and a <= s <= b
    if s == a:
        u, v = 1, 0
    elif s == b:
        u, v = 0, 1
    else:
        u, v = (b-s)/(s-a)/4, 1
    for slope in [Q(0), Q(1, 100), Q(1, 3), Q(1), Q(17), Q(111)]:
        A, B = (slope+2)**2, (slope+1)**2
        assert B <= A <= 4*B and A*a < B*b

        def form(j):
            return u*A*a**j + v*B*b**j

        def surplus(j):
            return form(j) - form(0)*s**j*phase[j % len(phase)]

        assert surplus(0) == 0
        for j in range(-15, 16):
            assert form(j) >= form(0)*s**j and surplus(j) >= 0
            # A negative root of 1+z/s, or a nonreal root of 1+(z/s)^2.
            step = len(phase)//2
            assert surplus(j)+surplus(j+step)/s**step == form(j)+form(j+step)/s**step


def cutoff():
    for beta, h, l in product([Q(1, 7), Q(1, 6)], range(1, 5), range(-8, 9)):
        a, b, s = beta**h, beta**(-h), beta**(-l)
        assert (a <= s <= b) == (-h <= l <= h)
        if a <= s <= b:
            for phase in [(1, -1), (1, 0, -1, 0)]:
                check_root(a, b, s, phase)


if __name__ == '__main__':
    cutoff()
    print('relative powers: contact width, annulus endpoints and two-sided complex phases passed')
