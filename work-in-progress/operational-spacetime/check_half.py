"""One bit at a uniform meeting. Exact rational tails and sharp examples."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product


def base_tail(d, t):
    return t**(d+1)/(d+1)


def perturbed(d, h):
    # f(x)=max(l1(x),(1+h)x[1]). For time t<=1/2 start with
    # the l1 ball of radius t and cut off its two axial caps.
    a, b = h/(1+h), (2+h)/(1+h)

    def primitive(t):
        return ((1-a**d/2)*base_tail(d, t)
                - base_tail(d, max(Q(), b*t-1/(1+h)))/(2*b))

    tail = primitive(Q(1, 4))/primitive(Q(1, 2))
    r = a**(d+1)/(2*b)
    expected = Q(1, 2**(d+1))*r/(1-a**d/2-r)
    assert tail-Q(1, 2**(d+1)) == expected > 0
    ratio = expected/h**(d+1)
    assert Q(1, 2**(2*d+6)) <= ratio <= 1


def clipped(d, h):
    # Uniform coordinates before clipping. The top cap is a simplex
    # of random side c*(1-X_n). The lower cap is its reflection.
    c = d*h/(1+h)
    assert c < Q(1, 4)
    cap = c**d/factorial(d+1)
    loss = 1/(2*(1-2*cap))-Q(1, 2)
    assert cap <= loss <= 2*cap
    # Lattice analogue at denominator N with c=1/a. Counts include
    # the closed faces, and cannot remove a middle-half point.
    a, n = 5, 12
    if d <= 3:
        points = list(product(range(n+1), repeat=d+1))
        accepted = [x for x in points if 0 <= a*sum(x[:-1])-x[-1] <= (a*d-1)*n]
        top = sum(comb((k-1)//a+d, d) for k in range(1, n+1))
        assert len(points)-len(accepted) == 2*top
        assert sum(n <= 4*x[0] <= 3*n for x in accepted) == (n//2+1)*(n+1)**d


def chord_tail(d, u):
    # Upper tail on a chord, including saturation if u>1/2.
    def integral(b, c):
        # Integral with weight d(d+1)*r^(d-1)/2 of (b-cr)_+.
        t = min(1, b/c) if c else 1
        return ((d+1)*b*t**d-d*c*t**(d+1))/2
    # Length of the intersection above 1/2, clipped by 2*(1-r).
    cutoff = min(1, Q(3, 2)/(1+u)) if u != -1 else 1
    excess = ((1+u)*d*(1-cutoff**(d+1))-Q(3, 2)*(d+1)*(1-cutoff**d))/2
    return integral(Q(1, 2), 1-u)-excess


if __name__ == "__main__":
    for d in range(1, 13):
        old = Q()
        for j in range(33):
            u = Q(j, 32)
            new = chord_tail(d, u)+chord_tail(d, -u)
            if u <= Q(1, 2):
                assert new == Q(1, 2**(d+2))*((1+u)**(-d)+(1-u)**(-d))
            assert old < new <= 1
            old = new
        for k in (5, 10, 50, 1000):
            h = Q(1, k*d)
            perturbed(d, h)
            if d > 1:
                clipped(d, h)
    print("396 chord tails, 48 asymmetric prices and 44 cube cuts passed")
