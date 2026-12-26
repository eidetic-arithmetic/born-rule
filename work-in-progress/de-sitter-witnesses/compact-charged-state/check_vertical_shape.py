"""Rational enclosures for the two-circle shape estimates in II §§281–291.

Run python3 -B check_vertical_shape.py from this folder.  Inputs include
the field and displacement bounds already proved for the printed band.
"""
from fractions import Fraction as Q
from math import prod

from winding_pressure import PI, U, V, W, X, Y, Z


def exp_upper(x):
    """Upper bound the tail from degree two by a geometric series."""
    assert 0 <= x < 1
    return 1 + x + x*x/2/(1-x/3)


def check_sixth():
    # Coefficients in b of 3125(b-5)(1+b)^5-1296(b^6-5^6).
    from math import comb
    coefficients = [0]*7
    for i in range(6):
        coefficients[i] -= 5*3125*comb(5, i)
        coefficients[i+1] += 3125*comb(5, i)
    coefficients[6] -= 1296
    coefficients[0] += 1296*5**6
    factored = [0]*7
    for i, c in enumerate((809375, 320750, 90300, 18290, 1829)):
        for j, p in enumerate((25, -10, 1)):
            factored[i+j] += c*p
    assert coefficients == factored
    change = Q("1.062")*(exp_upper(Q(".010001"))-1)
    assert change < Q(".01068")
    assert Q(".062")+change < Q(".073")
    error0 = Q("1.025")*(Q(".022")+Q(".00001"))*Q("8.3e-9")
    assert error0 < Q("2.1e-10")
    error = Q("2.1e-10")+Q(".01068")*Q("3.9e-7")
    assert error < Q("4.38e-9")
    correction = 9*error/(1-9*Q(".073"))
    assert correction < Q("1.2e-7")
    print("Uniform magnetic correction below", float(correction))


def check_inverse():
    T = X/25
    assert 67290 < T < 67300
    bounds = [8277, 186, 123, 99]
    assert all(length < bound for length, bound in zip((Y, U, V, Z/2), bounds))
    sob5 = Q(8, 3)*prod(2/PI + Q(8, 3)*bound/67290 for bound in bounds)
    assert sob5 < Q(".93")**5
    assert Q(".93")**2 < Q(".94")**2*Q(".99999")
    assert PI**2 * Q(".99999")/4 > Q("2.46")
    b = 5*Q(".94")**2/4
    assert b**5 < Q("1.09")**6
    assert b**5 < Q("1.14")**4
    assert 6*Q("1.09")+Q("1.14")/Q("2.46") < Q("7.1")
    print("Sobolev coefficient below 0.94, inverse coefficient below 7.1")


def check_shape():
    assert exp_upper(Q(".010003")) < Q("1.016")
    assert Q("1.005")**5*exp_upper(Q("2e-6")) < Q("1.014")**2
    frozen = Q("2.59e-17")*exp_upper(Q(".055"))/(1-Q("7e-6"))**11
    assert frozen < Q("2.8e-17")
    curv = Q("1.016")*Q("3.574e-7")**2
    mag = Q("1.073")*Q("5.1e-7")**2
    wind = Q("1.014")*Q("2.8e-17")
    assert (curv+mag+22*wind)**2 < 8*Q("1.5e-13")**2
    loss = (mag+143*wind)/4 * (Q(".94")*67300)**2
    assert loss < Q(".001")
    excursion = Q("7.1")*67300**2*Q("3e-13")
    assert excursion < Q(".0097")
    assert Q(".0097")**2 < 2*Q(".01")**2
    print("Gradient loss below", float(loss), "log distance below", float(excursion))


def check_coupled():
    from winding_pressure import F, SHEAR, VOLUME
    Tmin, Tmax = Q(67290), Q(67300)
    assert Z/2/Tmin < Q(".002")
    assert Q(32, 90)+Q(".002")**2/9 < Q(".61")**2
    h = 2/PI
    assert (h*h+4*h)*(h*h+Q(".004")*h) < Q("1.1")**4
    assert (5-h)**2 > 4*(4+Q(".002")**2)
    assert Q(".062")+Q("1.062")*(exp_upper(Q("5e-6"))-1) < Q(".06201")
    assert Q("1.062")*exp_upper(Q("5e-6")) < Q("1.063")
    assert Q("5.4")/(1-Q("5.4")*Q(".06201")) < Q("8.2")
    assert Q("8.2")*Q("1.063")*Q("4e-7") < Q("3.6e-6")
    assert Q("6e-16")+Q("3.6e-6")*Q("6e-6") < Q("2.2e-11")
    twist, field, field_lip = Q("3.574e-7"), Q("3.71e-7"), Q("3.7e-6")
    for pi in (PI, PI+Q("1e-29")):
        ell = 8*(2*pi)**3/(U*V*F*Z)
        assert abs(4*F/(X*Y)-ell) < Q("1.93e-10")
        assert abs(ell*SHEAR) < Q("2.16e-10")
    assert Q("1.93")**2+Q("2.16")**2 < Q("2.9")**2
    p0 = Q("8.3e-9")
    lp = twist*Q("2.9e-10")+Q(".008")*p0**2
    kmin = 1-Q(".00501")
    assert (2*Q("1.008")*lp+(Q("1.008")*p0)**2)/kmin < Q("3e-16")
    d0, den = Q("2.59e-17"), 1-Q(".0053")
    a = Q("1.02")
    assert 22*a*a*d0/den**7 < Q("6.3e-16")
    assert 22*a*(2*a+Q("6.5")*a*a)*d0/den**8 < Q("6e-15")
    assert Q("2.1")*(twist**2+field**2)+2*a*field*field_lip+Q("6e-15") < Q("4e-12")
    d = Q("1e-5")
    assert exp_upper(Q("1.1e-5"))-1 < Q("1.2e-5")
    shape_lip = 15*Q("4.5e-5")+Q(".61")*(Q("4.21e-5")+Q("4e-12")*Tmax**2)
    assert shape_lip < Q(".012")
    assert Q(".61")*Tmax**2*Q("1e-15") < Q("2.77e-6")
    assert (31105+15501)*(1+Q("6.5")*a/den)/(kmin**5*den**7*(1-Q("1e-6"))) < 600000
    common = ((Q("2.1")*d*d+4*a*d)/(4*Tmin**2)
              + Q("2.1")*twist**2 + 1200000/(kmin*VOLUME))
    for j, b, limit in ((1, Q("6.1e-9"), Q("4e-13")), (2, field, Q("4e-12"))):
        price = common + Q(j, 2)*(Q("4.2")*b*b+2*a*b*field_lip)
        assert price < limit
        print("Horizontal source Lipschitz bound", j, float(price))
    pair_lip = Q(".006")+Q("3.84")*Tmax**2*Q("4.8e-12")
    assert pair_lip < Q(".091")
    assert Q("2.77e-6")+shape_lip*Q("6e-6") < Q("2.9e-6")
    assert Q("2e-8")+pair_lip*Q("6e-6") < Q("6e-7")
    print("Combined contraction factor below", float(pair_lip+shape_lip))


def check_area():
    """The one-period vertical trace comparison of II §§288–290."""
    from winding_pressure import F, SHEAR, VOLUME
    from check_wrapped_pressure import DX, DY
    k, delta = Q("1.005"), Q(".00501")
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        a, ell = 4*F/(X*Y), 8*q/(U*V*F*Z)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        s3 = q*79966/(X*Y*F*Z)-ell*DX*DY
        par = VOLUME*(s1*s1+(ell*DX)**2+s3*s3)/2
        tang = VOLUME*((ell*DY)**2+s2*s2)/2
        perp = VOLUME*ell**2*(1+SHEAR**2)/2+tang
        assert Q("7656.653") < par < Q("7656.654")
        assert Q("5.84e-9")**2 > 2*par/VOLUME
        field = perp+par*(1+delta)**2
        twist = VOLUME*((a+delta*abs(a-ell))**2+(delta*ell*SHEAR)**2)/2+tang*delta**2
        assert field < 28792000 and 2*field/VOLUME < Q("3.59e-7")**2
        assert twist < 28753000 and tang*delta**2 < 1
    dmin, dmax, dh = Q("23290.78"), Q("23290.80"), Q("15552.0470")
    jp = Q("-11662.98")
    start = 2*(dh+Q("7656.653"))-6*Q("11627.8047")-2*jp
    assert start > -Q("23.47")
    assert Q("7656.653")+dh-dmax >= -Q("82.1")
    assert Q("9177.66")+18079*delta+187138*delta**2/2+1110475*delta**3/6+265000000*delta**4/24 < 9300
    assert (2*dmax+4*(1+delta)*83)*Q("8e-8") < Q(".004")
    slope = 2*dmin-4*k*Q("82.1")-6*11628+10*(11662-9300*Q(".005"))-2*k*k*9300
    assert slope > 73850
    assert -Q("23.47")-Q(".004")+73850*Q(".0034") > Q("227.5")
    assert 6*k*11628+2*(-11662+9300*Q(".005")) < 47000
    den, ep = Q(".99"), Q("1e-5")
    assert 1/(k*exp_upper(Q(".000092"))) > den
    assert 2/exp_upper(Q(".0001")) > den
    mismatch = ((exp_upper(Q(".000092"))-1)*Q("3.59e-7")
                + Q("1e-88")+Q("8e-8")*Q("5.84e-9"))
    assert mismatch < Q("3.4e-11")
    shift = Q("7e-6")
    loss = VOLUME/(2*den)*(Q("3.4e-11")**2+(shift*Q("3.59e-7"))**2)
    assert loss < Q(".27")
    assert 28753000*(exp_upper(3*ep)-1-3*ep) < Q(".014")
    assert Q("227.5")-Q(".014")-Q(".27")/den > 226
    assert 11*k*11628*100*shift**2 < Q(".001")
    assert (47000+Q(".001"))*exp_upper(Q("7.5")*Q("2.1e-6"))-47000 < Q(".75")
    price = Q("3.9e-6")*28792000+Q("3.3e-6")*28753000
    assert price < Q("207.18") and 226-price-Q(".75") > 18
    size = Q("3.111e-6")
    assert Q("2.79e-6")/(1-Q(".103")) < size
    assert Q("2e-8")+Q(".091")*size < Q("3.04e-7")
    assert Q("2.77e-6")+Q(".012")*size < Q("2.81e-6")
    assert Q("2.81")**2 < 8
    paid = Q("2.608e-6")*28792000+Q("2e-6")*28753000+Q("3.04e-7")+Q(".75")
    assert 226-paid > 92
    assert Q("4.3")*Q("3.04e-7")+Q("1e-86") < Q("1.4e-6")
    assert (1-shift)**2/exp_upper(Q("2e-6")) > Q(".99998")
    assert k*(1+shift)**2*exp_upper(Q("2e-6")) < Q("1.00503")
    print("Vertical residual slope above", float(slope), "dual cost below", float(loss))
    print("Vertical trace gap above", float(226-paid))


def check_direction():
    """The second vertical direction uses no longitudinal magnetic period."""
    from winding_pressure import VOLUME
    t = Q(67300)
    assert Q(2, 15)*t**4*Q("1e-30") < Q("1.654e-6")**2
    avg = (Q("1.654e-6")+Q(".012")*Q("3.111e-6"))*Q("1.001")/Q(".99")
    assert avg**2 < 2*Q("1.21e-6")**2
    assert (Q("1.818e-6")*28792000+Q("1.21e-6")*28753000
            + Q("3.04e-7")+Q(".75") < 88)
    assert 2*7813/VOLUME < Q("6e-9")**2
    assert 2*Q(".432")*Q("1.00501")**2/VOLUME < Q("4.5e-11")**2
    assert Q("6e-16")+Q("3.6e-6")*Q("3.111e-6") < Q("1.13e-11")
    assert exp_upper(3*Q("3.04e-7")+Q("2e-6"))-1+Q("1e-88") < Q("4e-6")
    err = (Q("1.01")*(Q("4.5e-11")+Q("1.025")*Q("1.13e-11"))
           + Q("11e-6")*Q("6e-9"))
    assert err < Q("6e-11")
    loss = VOLUME*Q("6e-11")**2/2/Q(".99")**2
    assert loss < 1
    print("Price for all further second-row relaxation below", float(loss))


if __name__ == "__main__":
    check_sixth()
    check_inverse()
    check_shape()
    check_coupled()
    check_area()
    check_direction()
