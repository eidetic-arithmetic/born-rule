"""Rational interval checks for Two States of the Four-Cut Regulator.

Run python3 -B check_two_strips.py. All strict inequalities use fractions.
Imports the same fitted decimals as cut_ground.py. This verifies bounds,
not a sampled resonance or a decimal diagonalization of the warped metric.
"""
from fractions import Fraction as Fq
from itertools import product

from winding_pressure import X, Y, U, V, F, W, Z, SHEAR

q = Fq
pi_lo, pi_hi = q("3.14159265358979"), q("3.14159265358980")
rad = q(".02")
k_lo, k_hi = q(".01391"), q(".01397")
vx, vy = q(".01231"), q(".01232")
xx, xy = q(".00613"), q(".00614")
yx, yy = q(".000759"), q(".000760")
L = X/3286
theta = -q(5, 6)+SHEAR*W/F
p_lo, p_hi = 4*k_lo/3, 4*k_hi/3


def check_labels():
    # Bound the whole short-label list including parity, before the glides.
    assert 2*pi_lo/max(U, V, Z) > rad
    assert rad*F/(2*pi_lo) < 4
    assert rad*W/(2*pi_lo)+3*abs(theta) < 3
    short = set()
    for t, s in product(range(-3, 4), range(-2, 3)):
        if (t+s) % 2:
            continue
        a = (t/F)**2 + ((s-theta*t)/W)**2
        if (2*pi_lo)**2*a <= rad**2:
            assert (2*pi_hi)**2*a < rad**2
            short.add((t, s))
            if a:
                assert vx**2 < (2*pi_lo)**2*a < (2*pi_hi)**2*a < vy**2
    assert short == {(1, -1), (-1, 1), (0, 0)}
    assert xx < pi_lo/L < pi_hi/L < xy
    assert yx < 2*pi_lo/Y < 2*pi_hi/Y < yy
    for lo, hi, v0, v1 in ((k_lo, k_hi, vx, vy), (p_lo, p_hi, 0, 0)):
        assert hi**2+v1**2+xy**2+(5*yy)**2 < rad**2
        assert lo**2+v0**2+xx**2+(6*yx)**2 > rad**2
        assert lo**2+v0**2+(2*xx)**2 > rad**2
    for lo, hi, v0, v1 in ((q(".0139"), q(".0141"), vx, vy),
                           (q(".0139")*4/3, q(".0141")*4/3, 0, 0)):
        assert hi**2+v1**2+xy**2+yy**2 < rad**2
        assert lo**2+v0**2+xx**2+(6*yx)**2 > rad**2
        assert lo**2+v0**2+(2*xx)**2 > rad**2
    print("Three short labels. Both resonant groups have j=1 and y indices -5 through 5.")


def check_pressure():
    # Direct tube and trace inequalities as well as the scaled version in the proof.
    area4 = 8*pi_hi**2/3
    ev = 2*12/(L*Y*U*V*Z)
    frac = ev*16*area4*24**5/5
    assert frac < q(".012")*12/162
    assert q(".97")*(1-frac) > q(".96")
    assert q("1.03")*(1+9*frac) < q("1.04")
    cut = ev*16*area4*16**4*9*12*q("1.10")/q(".95")
    assert cut < q(".061")*12/162 < q(".00452")
    rho = (vx**2-q(".08")*rad*vx)/(q("1.04")*rad**2)
    assert rho > q(".316")
    h0 = 1+q(".296")/q("1.005")*(4-q(".004"))
    hv = 1+q(".296")/q(".987")*(4-q(".316")+q(".004"))+q(".00452")
    assert h0 > q("2.176") and hv < q("2.111") and h0-hv > q(".065")
    print("Tube fraction, both Gram intervals, normal cut weights and pressure gap > .065.")


def check_resonance():
    lo, hi = q(".96"), q("1.04")
    t = k_lo**2+vx**2+xx**2
    v0 = (p_lo**2-q(".08")*rad*p_lo)/(hi*rad**2)
    v1 = (k_hi**2+q(".08")*rad*k_hi)/(lo*(1-q(".04")**2)*t)
    assert v0 > q(".75") and v1 < q(".60")
    assert (lo/hi)**2*(p_lo**2+xx**2)/rad**2 > q(".90")**2
    assert (hi/lo)**2*rad**2/t < q("1.11")**2
    assert q(".90")*q(".15")*(k_hi-k_lo)/k_hi > q(1, 2000)
    assert lo/hi*min(p_lo**2+xx**2, t) > q(".0185")**2
    assert 1+2*pi_hi/q(".0185") < 350
    angle = 11*pi_lo/115
    assert angle-angle**3/6 > 1/q("3.39")
    print("Speed separation > .15, ratio gain > 1/2000, duration < 350, inverse sine < 3.39.")


if __name__ == "__main__":
    check_labels()
    check_pressure()
    check_resonance()
