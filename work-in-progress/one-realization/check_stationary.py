#!/usr/bin/env python3
"""Check the finite stationary-response obstruction by exact and ball arithmetic."""
from fractions import Fraction as Q
from math import factorial, prod
from flint import arb, ctx


def ball(x):
    return arb(x.numerator) / x.denominator


def sample(n, lo, hi, m, b_over_c):
    # x, m in units of mu^2. Normalize the first change by c/a^2.
    xs = [lo + i * (hi-lo) / n for i in range(n+1)]
    w = [x**(n-2)*(x+m)**2 / prod(x-y for y in xs if y != x) for x in xs]
    assert sum(w) == 1
    assert sum(v/(x+m) for v, x in zip(w, xs)) == 0
    assert sum(v/(x+m)**2 for v, x in zip(w, xs)) == 0
    for s in [Q(0), m/2, m, m*2, Q(1), Q(10**8)]:
        d = sum(v/(x+s) for v, x in zip(w, xs))
        assert d == s**(n-2)*(m-s)**2/prod(x+s for x in xs)
        assert d >= 0
    # Normalize the menu to unit l^1 norm for a direct lower bound on the error.
    delta = ball(b_over_c + sum(Q(1,j) for j in range(1,n+1))) + ball(lo).log()
    value = -sum(ball(v)*(ball(b_over_c)+ball(x+m).log()) for x,v in zip(xs,w))
    assert delta > 0 and value < -delta
    gap = -value / ball(sum(map(abs,w)))
    lower = delta * ball(factorial(n)*((hi-lo)/(2*n))**n/(hi**(n-2)*(hi+m)**2))
    assert gap >= lower and lower > 0
    print(f"{n+1} rational readings, m={m}, b/c={b_over_c}.")
    print("  Divided difference", value.str(14), "normalized gap", gap.str(14))
    print("  Certified uniform lower bound", lower.str(14))


def interpolation():
    for a,b,x in [(Q(2), Q(5), Q(3)),(Q(1,8),Q(1,7),Q(8))]:
        for m in (Q(0), Q(2,3)):
            for s in (Q(0),m,Q(3,4),Q(1000000)):
                def f(y):
                    return (y+m)**2/(y+s)
                line = f(a) + (x-a)*(f(b)-f(a))/(b-a)
                assert f(x)-line == (x-a)*(x-b)*(s-m)**2/((x+s)*(a+s)*(b+s))
    print("The interpolation identity holds also at the original spectral pole.")


if __name__ == "__main__":
    ctx.prec = 480
    interpolation()
    sample(2, Q(1), Q(3), Q(1), Q(0))
    sample(7, Q(1,8), Q(1,4), Q(1,100), Q(-1,2))
    sample(20, Q(1,32), Q(1,16), Q(1,1000), Q(0))
    sample(64, Q(1,100), Q(1,50), Q(1,10000), Q(0))
