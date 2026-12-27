"""Relative current and the pressure variation in The Compact Charged State.

Run python3 -B check_forced_current.py. All bounds use rational arithmetic.
"""
from fractions import Fraction as Q

from check_full_array import ALPHA, BETA, EPS, PI, PI_HI, VOLUME, fields
from check_vertical_shape import exp_upper


k, h = Q(".987"), Q("1.005")
e0, e1, e2 = (exp_upper(a*EPS/2) for a in (17, 15, 13))
w = exp_upper(3*EPS)/k
gamma = 1+9*EPS
p1, s, z = Q("5.84e-9"), Q("3.59e-7"), Q("5.4e-12")
y = Q("4.82e-8")
d = 7*EPS


def check_slots():
    for pi in (PI, PI_HI):
        _, x0 = fields(pi)
        assert Q("5.83e-9") < x0[0][2] < p1
    assert w-1 < Q(".014") and 1-1/(h*exp_upper(3*EPS)) < Q(".014")
    assert ALPHA**2+(BETA/2)**2 < Q(".002")**2
    assert 1/(h*e1)>Q(".994") and e1/k+d**2*e0/k**2 < Q("1.014")
    assert Q(".003366")-d == Q(".003359")
    err = Q("7.5")*EPS*(Q("1.008")*p1+z)+2*EPS*Q("6e-9")+Q(".501")*(Q("7.5")*EPS)**2*(s+z)
    assert err < Q("5.7e-14")
    common = (2*Q(".014")+abs(BETA))*(z+err)/k
    comm = 8*3*EPS*e1*(Q("1.008")*p1+z+err)/k
    assert common+comm < Q("3.2e-13")
    tK = d/k
    w1 = (exp_upper(3*EPS)-1)/k+d+(1-k)*Q(".00342")/k+Q(".014")*tK
    error = common + comm
    one = error + (4*w-2+2*ALPHA)*d*e0*y/k**2 + 2*p1*w1
    two = error + (4*w-2+8*gamma)*d*e0*y/k**2 + abs(BETA)*p1*tK
    assert one < Q("1.68e-12") and two < Q("3.81e-12")
    assert 2*Q("5.83e-9")*Q(".003359")-Q("1.68e-12")>Q("3.74e-11")
    assert -BETA*Q("5.83e-9")-Q("3.81e-12")>Q("1.74e-11")
    assert Q("3.74")**2+Q("1.74")**2>Q("1.014")*Q("4.09")**2
    for la, lb, lo, hi in ((2-2*ALPHA, 2-2*ALPHA, "1.95", "2.06"),
                           (2-8*gamma+2*ALPHA, 2-8*(1-9*EPS)+2*ALPHA, "-6.11", "-5.93")):
        err = (Q(".028")+abs(BETA))*e1/k+4*w*d**2*e0/k**2
        assert min(la/(h*e1),la*e1/k)-err > Q(lo)
        assert max(lb/(h*e1),lb*e1/k)+err < Q(hi)
    for r, linear, quad, price in (("1.4e-12","3.74e-11","2.06",".01133"),
                                   ("2.1e-12","1.74e-11","-5.93",".01117"),
                                   ("1e-11","1.74e-11","-5.93",".10597")):
        gain = VOLUME/4*(2*Q(linear)*Q(r)-Q(quad)*Q(r)**2)
        assert gain > Q(price)
        print("Current amplitude", r, "pressure gain above", float(gain))


def check_complement():
    """Cancellation of the large coefficients by closed pairings."""
    p, a, dy = Q("8.3e-9"), Q("3.574e-7"), Q("4.81e-8")
    b, bp = Q("11.5")*EPS, Q("9.7")*EPS
    ef = exp_upper(3*EPS)-1
    m = Q(".002")
    km = Q("1.006")
    assert h**2*e0 < km**2
    assert max((4*w-2)*e0/k**2,(Q(".028")+2*m+4*gamma*3*EPS)*e1/k,2*e2) < Q("2.112")
    assert Q("2.112")*z < Q("1.141e-11")
    # Complementary coframe computation.
    c0 = (((4*w-2)*(e0-1)+4*ef/k)*dy+(4*w-2)*e0*bp*s)/k**2
    c1 = ((Q(".028")+2*m)*(e1-1)+2*ef/k+4*gamma*3*EPS*e1)*s/k+(4/k-2)*b*dy/k**2
    c2 = (4/k-2)*b*b*dy/k**2+2*(1-k)/k**2*b*a
    assert c0**2+c1**2+c2**2 < Q("1.18e-11")**2
    # Pairings remaining in row one and two.
    tm = Q(".992")
    u = Q(".0034")
    cp = (2*(Q("2.2")+1/k)*d*p + 2*d*u/tm*p
          + 2*d*p1/k**2+2*Q("1.008")*Q(".00342")*Q("4.4e-11")/k**2)
    cs = 2*m*s*(d/(k*tm)+d/tm)+abs(BETA)*p1*u/k
    assert cp+cs < Q("8.64e-13")
    change = ((e1-1)/k+d*e0/k**2)*Q("4.51e-11")
    assert p1**2*((2*u)**2+BETA**2) < Q("4.51e-11")**2
    # One part depends on the twist.
    ep = 8*gamma*d*(e0*y/k**2+Q("7.25e-9"))
    assert change < Q("7e-16") and ep < Q("3.18e-12")
    total = km*(Q("1.141e-11")+Q("1.18e-11")+Q("8.64e-13")+Q("7e-16")+Q("3.18e-12"))
    assert total < Q("2.75e-11")
    l1 = 2*p1*u+Q("1.68e-12")
    l2 = abs(BETA)*p1+Q("3.81e-12")
    assert l1*l1+l2*l2 < Q(".994")*Q("4.854e-11")**2
    assert Q("4.854")**2+Q("2.75")**2 < Q("5.58")**2
    twist = 8*gamma*32*s*km
    assert twist < Q("9.25e-5")
    assert Q("9.25e-5")**2/(2*Q(".00035")) < Q(".000013")
    assert 8*gamma < Q("8.0001") and 8*e1< Q("8.0001")
    assert 4*w < Q("8.0001")
    cheap = Q("4.001")*32*s*z
    loss = VOLUME/2*cheap**2/(4*Q(".00035"))
    assert loss<Q("1e-8")
    assert Q("4.001")*sum(map(Q,(".001123",".000159",".000422",".000062")))+loss<Q(".0071")
    print("Remainder in the current apart from twist below", float(total))


def check_current_ball():
    for overlap, a, b in (("5.58e-11","8.23e-13","5.70e-12"),
                          ("2.75e-11","1.45e-12","7.69e-12"),("0","3.48e-12","1.058e-11")):
        for r, g in ((Q(a), Q(".01096")), (Q(b), Q(".10096"))):
            limit = VOLUME/4*(2*Q(overlap)*r+Q("8.001")*r*r)
            print("Current ball",overlap,float(r),float(limit),float(g))
            assert limit < g


if __name__ == "__main__":
    check_slots()
    check_complement()
    check_current_ball()
