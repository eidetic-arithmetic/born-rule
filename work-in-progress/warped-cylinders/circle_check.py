"""Numerical checks of A circle at every area, standard library only.

Integrate explicit curves and compare with the slice or the value of a
supporting affine function plus the cost of the two radial crossings.
The script uses quadrature, not a proof of any continuum assertion.
"""
from math import (asin, asinh, atan, atanh, cos, cosh, fsum, hypot, pi,
                  sin, sinh, sqrt, tan, tanh)
from random import Random

TAU = 2*pi


def rule(fun, a=0., b=TAU, n=4096):
    step = (b-a)/n
    values = [fun(a+step*(j+.5)) for j in range(n)]
    return tuple(fsum(items)*step for items in zip(*values))


def concentrated(fun, scale):
    # The width near cos(t)=0 can be of order 1/scale. Resolve that
    # region first, then double the distance to the peak on each panel.
    result = []
    a = 0.
    b = min(pi/2, 1/scale)
    while a < pi/2:
        vals = []
        n = 512
        for j in range(n+1):
            u = a+(b-a)*j/n
            weight = (1 if j in (0, n) else 4 if j % 2 else 2)*(b-a)/(3*n)
            vals.append(tuple(2*weight*(x+y) for x, y in
                              zip(fun(pi/2-u), fun(pi/2+u))))
        result.append(tuple(map(fsum, zip(*vals))))
        a, b = b, min(2*b, pi/2)
    return tuple(map(fsum, zip(*result)))


def warp(sign, alpha):
    # w is area divided by the angle in the optical coordinate s.
    if sign == 1:
        return (lambda s: tanh(alpha*s)/alpha, lambda s: 1/cosh(alpha*s))
    return (lambda s: tan(alpha*s)/alpha, lambda s: 1/cos(alpha*s))


def level_test(sign, alpha, left, right, fraction=.37):
    W, f = warp(sign, alpha)
    m, d = (left+right)/2, (right-left)/2
    slope = (f(right)-f(left))/(W(right)-W(left))
    H = lambda x: f(left)+slope*(x-W(left))
    # The extremal moves from right to left, then back again.
    R = sinh(alpha*d) if sign == 1 else sin(alpha*d)
    inv = asinh if sign == 1 else asin

    def moving(t):
        z = R*cos(t)
        s = m+inv(z)/alpha
        v = -R*sin(t)/sqrt(1+sign*z*z)
        return W(s)/alpha, f(s)*sqrt(1+sign*v*v)/alpha

    area, length = rule(moving) if R <= 10 else concentrated(moving, R)
    for s, q in ((left, fraction), (right, 1-fraction)):
        time = TAU*(1-1/alpha)*q
        area += time*W(s)
        length += time*f(s)

    # A second integral is in height, with a change to remove endpoint roots.
    def crossing(t):
        s = m+d*cos(t)
        g2 = sign*(f(s)**2-H(W(s))**2)
        assert g2 >= -1e-13
        return (d*sin(t)*sqrt(max(0., g2)),)

    cost, = rule(crossing, 0., pi)
    dual = TAU*H(area/TAU)+2*sign*cost
    assert abs(length-dual) < 3e-11*(1+length)
    gap = sign*(length/TAU-sqrt(1-sign*(alpha*area/TAU)**2))
    if alpha == 1:
        assert abs(gap) < 1e-11
    elif fraction == .5 and abs(m) < 1e-9:
        assert gap < 0
    return area/TAU, length/TAU, gap


def test_levels():
    worst = 0.
    for sign in (1, -1):
        for alpha in (1., 1.125, 2., 3.):
            for l, r in ((-.8, .8), (-1.1, .4), (.3, 1.2)):
                vals = level_test(sign, alpha, l/alpha, r/alpha, .5 if l == -r else .37)
                if alpha == 1:
                    worst = max(worst, abs(vals[-1]))
                if l == -r:
                    print("symmetric", sign, alpha, "length/2pi, signed excess",
                          *(round(z, 9) for z in vals[1:]))
    print("24 pairs of integrals, largest absolute critical excess", worst)


def changing_sign():
    # h(s)^2=1+g cos(s). Its second derivative divided by h
    # changes sign, and stays strictly between -1 and 1.
    g = .5
    a = sqrt(1-g*g)
    b = sqrt((1-g)/(1+g))
    W = lambda s: 2*atan(b*tan(s/2))/a
    f = lambda s: 1/sqrt(1+g*cos(s))
    rng = Random(2448)
    smallest = {1: 1e6, -1: 1e6}
    for i in range(64):
        center = rng.uniform(-2.3, 2.3)
        coeffs = [(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(4)]
        norm = sum(j*hypot(x, y) for j, (x, y) in enumerate(coeffs, 1))
        ratio = .78/norm

        def graph(t):
            s = center+ratio*sum(x*cos(j*t)+y*sin(j*t)
                                 for j, (x, y) in enumerate(coeffs, 1))
            v = ratio*sum(j*(y*cos(j*t)-x*sin(j*t))
                          for j, (x, y) in enumerate(coeffs, 1))
            return W(s), f(s)*hypot(1, v), f(s)*sqrt(1-v*v)

        area, length, time = rule(graph, n=1024)
        s0 = 2*atan(tan(.5*a*area/TAU)/b)
        assert abs(W(s0)-area/TAU) < 1e-12
        for sign, val in ((1, length), (-1, time)):
            gap = sign*(val/TAU-f(s0))
            assert gap > 0
            smallest[sign] = min(smallest[sign], gap)
    print("64 profiles checked both ways, smallest excesses", smallest)


def overhang():
    # The angle reverses four times in a simple essential loop.
    # The height w=2+4 cos(t) is monotone on each of the two halves.
    def arc(t):
        x = 2+4*cos(t)
        dx = -4*sin(t)
        speed = 1+2*cos(4*t)
        f = hypot(1, x)
        H = (1+2*x)/sqrt(5)
        return (x*speed, hypot(f*speed, dx/f), H*speed, max(0., H)*speed,
                sqrt(max(0., f*f-max(0., H)**2))*abs(dx)/(f*f))
    area, length, linear, clipped, crossing = rule(arc, n=16384)
    assert abs(area/TAU-2) < 1e-12 and abs(linear/TAU-sqrt(5)) < 1e-12
    assert length > clipped+crossing > clipped > linear
    print("loop with overhangs, bounds and length",
          *(round(x/TAU, 7) for x in (linear, clipped, clipped+crossing, length)))


def cones():
    # Approach the optimal affine function by interior chords.
    def approximate(alpha, z, eps):
        t = 1/alpha
        stop = max(0., abs(z)-1+t)
        # Move the transition mean a little toward the nearer pole.
        # The limiting slope itself would give a negative dwell time
        # after moving the endpoint into the open cylinder.
        u = stop/t+(eps if abs(z) >= 1-t else 0.)
        slope = u/sqrt(1-u*u)
        intercept = slope+eps
        # f(x)=sqrt(1-x^2), H(x)=intercept-slope*x.
        disc = sqrt(1+slope*slope-intercept**2)
        x, y = [(intercept*slope+d)/(1+slope*slope) for d in (-disc, disc)]
        assert x < abs(z) < y
        share = (abs(z)-t*u-(1-t)*x)/((1-t)*(y-x))
        assert 0 < share < 1
        m, val, _ = level_test(1, alpha, atanh(x)/alpha, atanh(y)/alpha, 1-share)
        assert abs(alpha*m-abs(z)) < 1e-9
        answer = sqrt(t*t-stop*stop)
        chord = -slope*abs(z)+(1-t)*intercept+t*hypot(1, slope)
        assert abs(val-chord) < 1e-9 and 0 < val-answer < eps
        return val, answer
    for z in (0., .25, .5, .73, .96):
        values = [approximate(2., z, e) for e in (1e-2, 1e-3, 1e-4)]
        print("cone", z, "lengths and limit", *(round(x[0], 7) for x in values),
              round(values[0][1], 7))


if __name__ == "__main__":
    test_levels()
    changing_sign()
    overhang()
    cones()
