"""Verify the four-, five- and six-power separations and phase interval design."""
from decimal import Decimal as D, getcontext
from math import ceil, cos, floor, pi

from check_inverse_loop import instrument

getcontext().prec = 110


def service(q, changed):
    d = 2 if q == 6 else 3
    jump = D("0.1") if changed else D(0)
    h = [D("1.5")]*d
    beta = [D(0)]*d
    if q == 6:
        h[0] *= 1+jump
        h[1] /= 1+jump
    if q == 5:
        beta[0] += jump
    if q == 4:
        h = [k+jump for k in h]
    vectors = [tuple(D(i == j)*h[j].sqrt() for j in range(d)) for i in range(d)]
    return instrument(vectors, beta), h, beta


def jet():
    for q in [4, 5, 6]:
        a, h, b = service(q, True)
        z, _, _ = service(q, False)
        d = len(h)
        errors = []
        for k in range(4, 11):
            r = D(10)**(-k)
            x, y = (r,)+(D(0),)*(d-1), (D(0), r)+(D(0),)*(d-2)
            m, n = a(x, y), z(x, y)
            expected = 1-2*r*b[0]+r*r*(3*b[0]**2+(h[0]+h[1])/2)
            assert abs((1-m)*4*d/(r**4*h[0]*h[1])-expected) < 50*r**3
            errors.append(abs(m-n)/r**q)
        assert min(errors) > D("0.00001")
        assert max(errors)/min(errors) < D("1.001")


def multiplier(left, width):
    if left <= 4*width:
        return ceil(1/(4*width))
    center = left+width/2
    # First multiple of pi/2 modulo pi above the possible lower end.
    j0 = ceil(1/(5*width))
    n = ceil((j0*center-pi/2)/pi)
    j = round((n*pi+pi/2)/center)
    assert j0 <= j <= floor(1/width)
    return j


def replay(target):
    a, b, price = 0, 0.05, 0
    for _ in range(20):
        w = b-a
        j = multiplier(a, w)
        price += j
        mid = (a+b)/2
        # Adjacent half intervals yield separated replies even at phase zero.
        pa, pm, pb = [cos(j*x) for x in (a, mid, b)]
        assert (pa-pm)*(pm-pb) > 0
        assert min(abs(pa-pm), abs(pm-pb)) >= 1-cos(1/8)-1e-10
        if (cos(j*target)-pm)*(pa-pm) >= 0:
            b = mid
        else:
            a = mid
        assert a-1e-14 <= target <= b+1e-14
    assert price*(b-a) <= 1.1


if __name__ == "__main__":
    jet()
    for j in range(1001):
        replay(j/20000)
    print("small-loop orders 4, 5, 6 and 20,020 frequency choices passed")
