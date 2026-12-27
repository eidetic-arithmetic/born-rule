"""Test the effect of distant sampling and the finite radial estimates."""
from fractions import Fraction as Q
from math import isqrt, log
from itertools import product


def price(n):
    if n <= 0:
        return -2*n
    # Exact supremum in the construction. After the first N>n, every
    # future residue equals n and its normalized cost only decreases.
    value = 0
    m = 256
    while m <= n:
        r = n % m
        value = max(value, min(Q(r, isqrt(m)), m-r))
        m **= 4
    value = max(value, min(Q(n, isqrt(m)), m-n), Q(n, m*m))
    return n - (-value.numerator//value.denominator)


def mean(a, b):
    if a == 0:
        return Q(0)
    extra = price(a)+price(b-a)-price(b)
    return Q(2*extra, price(a)+price(-a))-1


def test_cycle_prices():
    tests = [i for j in [0, 256, 256**4] for i in range(j-9, j+10)]
    for x, y in product(tests, repeat=2):
        assert price(x+y) <= price(x)+price(y)
    m = 256
    for j in range(1, 5):
        l, q = isqrt(isqrt(m)), m//2
        if j >= 3:
            for a, b in product([l//2, l//2+1, l-2, l-1], repeat=2):
                target = -1 if b % 2 else -Q(1, 3)
                assert abs(mean(a, q*b)-target) <= Q(50, isqrt(l))
                # At a macroscopically close but unspecial offset the price
                # slope near a positive destination is the correct one.
                assert abs(mean(a, q*b+q//2)+1) <= Q(50, isqrt(l))
        m **= 4


def test_overhead():
    for h in [1, 7]:
        for r in [20, 100, 1000]:
            l = r*h
            count = l-h
            hit = 2*sum((k/(k+h))**2 for k in range(1, count+1))/(2*count+1)
            rate = log(l/h)*h/l
            assert rate <= 1-hit <= 3*rate


def test_cell():
    # Both versions of the same point must have the prescribed marginal.
    for l in range(1, 10):
        for q in range(1, 17):
            fine = [q*a+z for a in range(-l, l) for z in range(q)]
            assert fine == list(range(-q*l, q*l))
            # On the real line the deficit in the squared sign mean comes
            # only from same-sign pairs with far distance < near distance.
            # Integrate exactly by summing cell contributions using affine
            # change of variables and Simpson's formula on each cell.
            def square(t):
                return (1-2*t)**2
            cond = sum((square(Q(i, l))+4*square(Q(2*i+1, 2*l))+square(Q(i+1, l)) for i in range(l)), Q(0))/(6*l)
            assert (1-cond)/(4*q) == Q(1, 6*q)


if __name__ == "__main__":
    test_cycle_prices()
    test_overhead()
    test_cell()
    print("residue-cycle counterexample, cell marginals, radial overhead and 1/(6q) deficit passed")
