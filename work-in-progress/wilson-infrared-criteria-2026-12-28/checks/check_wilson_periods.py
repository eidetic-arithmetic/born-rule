"""Checks of the period transport bounds and the Jacobi trace obstruction."""
from math import ceil, log2, pi
from fractions import Fraction as Q

import numpy as np


def log_h(x):
    return pi*x/12 + 2*np.log1p(np.exp(-pi*x*np.arange(1, 4001, 2))).sum()


def log_z(sides):
    return sum(log_h(t*t/np.prod(sides)) for t in sides)


def check_trace():
    rng = np.random.default_rng(442)
    count = 0
    for sides in rng.uniform(.45, 2.9, size=(100, 4)):
        a = log_z(sides)
        for t, x, y, z in (np.roll(sides, i) for i in range(4)):
            rates = [1/(x*y*z), y*z/x, x*z/y, x*y/z]
            b = sum(log_h(t*v) for v in rates)
            assert abs(a-b) <= 1.e-10 * (1 + abs(a))
            count += 1
    return count


def check_halving():
    count = 0
    for k in range(1, 32):
        n = 2 + ceil(log2(2**(k+1)))
        x = Q(2**k)
        b = x/(4*n)
        q = (x-b)/(x/2-b)
        # With A*y*z=1, the bound (3) gives this scalar update.
        for v in (Q(-11), Q(-1, 5), Q(0), Q(7, 2), Q(12345)):
            h = q*v/2 + (x/2)*(q-1)/b
            assert h <= (1 + Q(1, n))*max(v, 0) + 4*n
            count += 1
    return count


def check_thermodynamics():
    # Perron-relative thermal trace of the area example.
    c = pi/12
    count = 0
    for l in (8, 12, 20, 32, 45):
        def w(t):
            return log_h(t/l**3)-c*t/l**3 + 3*(log_h(t*l)-c*t*l)
        # The small argument needs the reciprocal for numerical accuracy.
        def stable(t):
            return log_h(l**3/t)-c*t/l**3 + 3*(log_h(t*l)-c*t*l)
        assert abs(stable(l)-c*l*l+c/l**2) < 1.e-10
        if l <= 12:
            assert abs(stable(l)-w(l)) < 1.e-10
        for z in (-1, -.1, .1, 1):
            q = stable(l-z)-stable(l)-z*c*l
            assert abs(q - c*z*z/(1-z/l) - c*z/l**3) < 1.e-10
            count += 1
    return count


if __name__ == "__main__":
    print(check_trace(), "cuts,", check_halving(), "halvings,",
          check_thermodynamics(), "thermal tilts")
