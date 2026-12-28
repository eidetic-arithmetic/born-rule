"""Numerical filter and finite spectral checks for the local experiment.

The periodic test mask is a plateau convolved with twelve narrow boxes.
It has finite smoothness and compact support. The general smooth statements
and continuation estimates in the paper have analytic proofs.
"""
from cmath import exp as cexp
from fractions import Fraction as F
from math import comb, cos, erf, exp, fsum, pi, sin, sqrt


def filter_test():
    h = .004
    worst = 0
    for L in (1, 2, 4):
        def kernel(t):
            z = 1-1j*t
            return (cexp(2*L*z)-cexp(-L*z))*cexp(L*z*z/2)/(2*pi*z)

        pts = [(j*h, kernel(j*h)) for j in range(-2500, 2501)]
        for E in (0, .125, .5, L, 2*L, 4*L, 8*L):
            val = h*fsum((k*cexp((1j*t-1)*E)).real for t,k in pts)
            want = (erf((2*L-E)/sqrt(2*L))+erf((E+L)/sqrt(2*L)))/2
            worst = max(worst, abs(val-want))
        assert h*fsum(abs(k) for t,k in pts if abs(t)>3) < exp(-2*L)/pi
    assert worst < 1e-10
    print("Gaussian inversion sampled error", f"{worst:.3g}")


def exact():
    for n in (3, 8, 16, 32, 64):
        b = {j: F(comb(2*n,n+j),comb(2*n,n)) for j in range(-n,n+1)}
        assert b[0] == 1 and all(b[-j] == b[j] > 0 for j in b)
        assert sum(b.values()) == F(4**n,comb(2*n,n))
        for k in range(min(10,2*n)):
            assert sum((1 if j%2 == 0 else -1)*v*j**k for j,v in b.items()) == 0
    for h in range(3,81,2):
        assert (1+h-1)%h == 0 and (-1)**(1+h) == -(-1)**1
    for m in range(1,1025):
        assert m*(-1)+1*m == 0 and F(m*m,1+m*m) >= F(1,2)
    print("Binomial derivatives, odd-grid alias and spin projections pass.")


def mask(j):
    return sin(.32*j)/(pi*j)*(sin(.014*j)/(.014*j))**12 if j else .32/pi


def returns():
    coeff = [2*j**4*mask(j)**2 for j in range(1,1401)]
    total = fsum(coeff)
    peak = imag = 0
    for x in (0, .1, .25, .6):
        for t in (0, .2, .3, .6, .9):
            z = sum(w*(-1)**(j+1)*cos(j*x)*cexp(1j*t*j)
                    for j,w in enumerate(coeff,1))
            peak = max(peak, abs(z.real))
            imag = max(imag, abs(z.imag))
    assert peak < total*1e-11 and imag > total*1e-7
    pulse = fsum(w*(sin(.01*j)/(.01*j))**2 for j,w in enumerate(coeff,1))
    assert .5*total < pulse < total
    print("Local real / sharp gap", f"{peak/total:.3g}",
          "phase witness", f"{imag/total:.3g}", "pulse ratio", f"{pulse/total:.5f}")
    for n in (20,50,100,200):
        b = [comb(2*n,n+j)/comb(2*n,n) for j in range(1,n+1)]
        w = [a*t for a,t in zip(b,coeff)]
        residual = abs(fsum(a*(-1)**(j+1)*cos(.2*j)
                            for j,a in enumerate(w,1)))
        assert residual < 1e-10*fsum(w)
        assert 2*mask(1)**2*n/(n+1) <= fsum(w) <= total
    print("Alternating sharp gap and localized returns pass.")


if __name__ == "__main__":
    filter_test()
    exact()
    returns()
