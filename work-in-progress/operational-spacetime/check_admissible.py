"""Rational checks of a box obstruction, projection and a signed convolution."""
from fractions import Fraction as Q
from math import factorial


def exp_series(p):
    # n c_n = sum_{i=1}^n i p_i c_{n-i}.
    c = [Q(1)]
    for n in range(1, len(p)):
        c.append(sum(i*p[i]*c[n-i] for i in range(1, n+1))/n)
    return c


def first_test(t):
    # x,w with x^3=w^2=0.  P=x-x^2/2+w(2-2x+2x^2).
    low = (1, t, t*(t-1)/2)
    q = (2, -2, 2)
    row = tuple(t*sum(low[k-j]*q[j] for j in range(k+1)) for k in range(3))
    assert row == (2*t, 2*t*(t-1), t*(t-1)*(t-2))
    assert min(low+row) >= 0 if t == 1 or t >= 2 else min(low+row) < 0
    # Send x to z^5 and w to z^8. These six monomials are the only
    # ones in the box, and no other monomial maps to the failed degree.
    p = [Q()]*19
    p[5], p[10], p[8], p[13], p[18] = t, -t/2, 2*t, -2*t, 2*t
    c = exp_series(p)
    assert tuple(c[i] for i in (0, 5, 10, 8, 13, 18)) == low+row
    return c[18]


def two_clocks(u, v):
    # The admissible diagonal is a cone. The quadratic term here obstructs
    # a fractional offset without failing at any integer difference.
    c = exp_series([0, u, (v-u)/2])
    if (u-v).denominator == 1:
        assert min(c) >= 0
    if u == Q(1, 2) and v == Q(1, 8):
        assert c[2] < 0


def separate():
    # For the first test, add a Poisson seed and dilate the delays.
    # At location 18*L only exact multiples of 5 and 8 can leak from below.
    # Weight the stage by 2^(-time) and multiply back by 2^(18*L).
    t = Q(3, 2)
    c = exp_series([0, 0, 0, 0, 0, t, 0, 0, 2*t, 0, -t/2, 0, 0,
                    -2*t, 0, 0, 0, 0, 2*t])
    assert c[-1] == Q(-3, 8)
    for size in (12, 20, 40):
        seen = sum(w*(2*t)**n/factorial(n) for i, w in enumerate(c)
                   for n in [(18-i)*size])
        assert abs(seen-c[-1]) < Q(1, 100)


def complete():
    # Low degrees of (1+z)^t, then add the consecutive degrees 4 to 7
    # to the logarithm. Substitute 6z so factorial-scaled values are integral.
    for t in (1, Q(3, 2), 2, Q(5, 2), 3, 4, 8, 11):
        p = [0, 6*t, -18*t, 72*t] + [4*t*6**j for j in range(4, 8)]
        assert all(int(x) == x for x in p)
        values = [1]
        for n in range(1, 501):
            factor = 1
            value = 0
            for j in range(1, min(n, 7)+1):
                value += int(p[j])*j*factor*values[n-j]
                factor *= n-j
            values.append(value)
        assert values[3] == 216*t*(t-1)*(t-2)
        assert min(values[4:]) > 0


if __name__ == "__main__":
    for j in range(1, 161):
        first_test(Q(j, 16))
    for j in range(21):
        for k in range(21):
            two_clocks(Q(j, 8), Q(k, 8))
    separate()
    complete()
    print("160 box powers, 441 joint quadratic tests, three windows and 8 polynomial tails passed")
