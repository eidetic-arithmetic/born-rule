"""Rational enclosures for the two-circle shape estimates in II §§281–315.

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


def check_area_map():
    """Coupled map with variable area, weighted volume fixed."""
    from winding_pressure import VOLUME
    T, t, L = Q(67300), Q(67290), Z/2
    kmin = 1-Q(".00501")
    u, a, s = map(Q, ("1e-6", "4e-6", "2.5e-7"))
    dist = u+a+s
    assert dist == Q("5.25e-6")
    assert Q(".062")+Q("1.062")*(exp_upper(a+4*s/3)-1) < Q(".06201")
    assert Q("1.063")*4/3 < Q("1.42")
    assert Q("8.2")*Q("1.42")*Q("4e-7") < Q("4.7e-6")
    assert Q("4.7e-6")*dist+Q("6e-16") < Q("2.5e-11")
    assert Q("4.7e-6")*Q("1.025") < Q("4.85e-6")
    dw = Q("1.1e-6")
    assert u+s/3 < dw
    assert 1/kmin/(1-dw) < Q("1.0051")
    gauge, b = Q("4.3"), Q("5.5e-6")
    D = Q("1.00501")+b
    assert 4*max(Q("1.01"),Q("1.006")*D)/(1-4*Q(".0051")) < gauge
    assert gauge*(u+s/3)+Q("1e-86") < b
    w = D**2+2*b*b/(1-dw)
    lp = 2*D*gauge+(4*b*gauge+2*b*b)/(1-dw)
    wall = (2*T*T/L+L/2)*L*Q("8.66e-18")/kmin/(1-dw)*(w+lp)
    assert wall < Q("9e-7")
    cr = Q("3.2")*(10**6*T**2/VOLUME+wall+2*u)
    base = 2*cr+Q("3.2")*(120000000*T**2/VOLUME+wall+2*u+Q(".0006")+Q("8.2e-6"))+Q("1e-68")
    assert base < Q(".007")
    F, B, Blip = map(Q, ("3.574e-7", "3.71e-7", "4.85e-6"))
    shape = Q("2.1")*(F*F+B*B)+Q("2.04")*B*Blip+Q("1e-14")
    area = (Q("2.1")*F**2+Q("4.1")*(B**2+B*Blip))/2+Q("1e-14")+25/VOLUME
    assert max(shape,area) < Q("5e-12")
    assert 6*(Q("11627.8042")-Q(".005")*Q("11662.99"))-2*Q("1.005")**2*Q("11662.99") > 45000
    assert 2*Q("23290.78")-2*Q("1.00501")**2*Q("82.1") > 46000
    assert 2*Q("23290.80")*Q("1.00501") < 47000
    assert Q("2.05")*B*Q("1.025")*Q("6e-16") < Q("1e-21")
    assert Q(2026)/VOLUME+Q("1e-21") < Q("5e-18")
    assert Q("1.01")*2*s+2*(exp_upper(u)-1) < Q("4e-6")
    assert 15*Q("4.5e-5")+Q(".61")*(Q("4.21e-5")+Q("5e-12")*T*T) < Q(".015")
    assert 15*Q("4e-6")+Q(".61")*Q("5e-12")*T*T < Q(".014")
    assert Q(".61")*T*T*Q("5e-18") < Q("1.4e-8")
    for j, v, bound in ((2,B,Q("5e-12")),(1,Q("6.1e-9"),Q("5e-13"))):
        x = (Q("3e-5")/t**2+Q("2.1")*F*F+2*10**6/VOLUME
             +Q(j,2)*(Q("4.2")*v*v+Q("2.04")*v*Blip))
        assert x < bound
    assert Q(".007")+Q("3.84")*T*T*Q("6e-12") < Q(".113")
    rate = sum(map(Q, (".113", ".015", ".014")))
    at_zero = sum(map(Q, ("2e-8", "2.77e-6", "1.4e-8")))
    for d0, lip, box in (("2e-8",".113",u),("2.77e-6",".015",a),("1.4e-8",".014",s)):
        assert Q(d0)+Q(lip)*dist < box
    radius = at_zero/(1-rate)
    assert radius < Q("3.27e-6")
    assert Q("2e-8")+Q(".113")*radius < Q("3.9e-7")
    assert Q("2.77e-6")+Q(".015")*radius < Q("2.82e-6")
    assert Q("1.4e-8")+Q(".014")*radius < Q("6e-8")
    assert Q("6e-16")+Q("4.7e-6")*radius < Q("1.54e-11")
    assert Q("2.82")**2 < 2*(Q("2.06")-Q(".06"))**2
    assert (47000+Q(".001"))*exp_upper(Q("6e-8")+Q("7.5")*Q("2.06e-6"))-47000 < Q(".75")
    assert Q("2.88e-6")*28792000+Q("2.06e-6")*28753000+Q("3.9e-7")+Q(".75") < 143
    assert Q("1.005")*exp_upper(Q("2.06e-6"))*(1+Q("7e-6"))**2 < Q("1.00503")
    assert (1-Q("7e-6"))**2/exp_upper(Q("2.06e-6")) > Q(".99998")
    print("Five-equation self-map contraction below", float(rate), "sum norm below", float(radius))


def check_rise():
    """Localized area forcing and the nonconstant section modes."""
    from winding_pressure import VOLUME
    T, L = X/25, Z/2
    assert (VOLUME*Q("5.84e-9")*Q("1.025")*Q("1.54e-11"))**2 < 12*Q("12.1")**2
    assert 1-Q("3.9e-7") > Q(".994")*Q("1.005")
    assert (VOLUME*Q("3.91e-7")*Q("1.2e-7")/T**2)**2 < Q(".11")**2*(1-Q(".999")**2)
    assert Q(".994")/2*(Q("227.5")-Q(".014")-143)-Q(".27")-Q("12.1")-Q(".11") > 29
    assert Q("5e-18")+Q("5e-12")*Q("3.27e-6") < Q("2.14e-17")
    assert L/T < Q(".0015") and 2*PI*T/Y > 51
    a = 4*Q(".0015")**3/PI**3
    row = max(a, (Q(1,51**3)+a)/Q("2.71")**2)
    assert row*(T*T*Q("2.14e-17"))**2 < Q("9.83e-11")**2
    flux = 30*Q("3.91e-7")*Q("1.2e-7")
    assert flux < Q("1.41e-12")
    assert Q("9.83e-11")+flux < Q("1.01e-10")
    assert T*T/VOLUME > Q("1e-11")
    low = Q(29*3,4)*T*T/VOLUME-Q("1.01e-10")
    assert low > Q("1e-10")
    print("Minimum central log area increase above", float(low))


def check_external():
    """Absolute energy test at the solved five-equation metric."""
    from winding_pressure import VOLUME
    assert 2*28792000+VOLUME*Q("9e-9")**2 < 58000000
    assert 58000000*(exp_upper(Q("2.41e-6"))-1) < 141
    assert 2*((1+Q("8e-8"))*Q("23290.80")+Q("1.0050002")*Q("7656.654")) < 62000
    assert Q("11627.8042")-Q(".005")*Q("11662.99") > 11569
    power = Q("4.5e-7")+Q("5.5")*Q("2.06e-6")
    assert 11569 > 11567*exp_upper(power)*(1+Q("7e-6"))**11
    assert 72*Q("1.005")*exp_upper(Q("3.9e-7")) < Q("72.4")
    upper = Q("72.4")-Q(2,3)*Q(".994")*83+141+62000-6*11567
    assert upper < -7200
    print("Six times integrated external residual below", float(upper))


def check_scale():
    """Absolute equation and magnetic complements in II §§298–300."""
    from winding_pressure import VOLUME
    T, t, L, H = Q(67300), Q(67290), Z/2, Q("8.66e-18")
    m, n, h = Q(".9949"), Q(".9947"), Q("7e-6")
    assert 4*Q("1.2") < Q("2.2")**2
    assert (1-Q("8e-8"))*(Q("23290.78")+Q("7656.653")) > 30940
    assert 11569/(1+h)**11 > 11560 and 11628/(1-h)**11 < 11632
    assert 30940-3*11632 > -3960
    assert 36*Q("1.005")+31000-3*11560 < -3600
    assert VOLUME*Q("1.063")*Q("4e-7")*Q("6e-16") < 1
    assert 3901*Q("1.005") < 3921
    assert 3921-3600+2 < 330 and VOLUME*Q("5e-18")/3 < 760
    assert Q("1.02")**4 < 5
    assert Q(".61")*T*T*1200/VOLUME+15*T*L*H < Q("9e-9")
    assert Q("2e-8")+Q("6.4")*Q("9e-9") < Q("8e-8")
    assert Q("1.00501")*exp_upper(Q("4e-7")) < Q("1.00502")
    assert Q(".062")+Q("1.062")*(exp_upper(Q("7e-6"))-1) < Q(".06201")
    R = Q("6.05e-6")
    assert Q("6e-16")+Q("4.7e-6")*R < Q("2.85e-11")
    assert Q("4.3")*(Q("1e-6")+Q("2.5e-7")/3+Q("4e-7"))+Q("1e-86") < Q("6.5e-6")
    assert Q("1.01")*(Q("1.02")+9) < 12
    a = Q("1.02")
    assert 22*Q("2.59e-17")*(Q("1.3")*a+a*a+Q("6.5")*a**3/n)/n**7 < Q("1e-14")
    lipE = (Q("1.42")*Q("4e-7")**2+2*Q("1.063")*Q("4e-7")*Q("4.7e-6"))/2+Q("1e-14")+Q("5e-12")/3
    assert lipE < Q("4e-12")
    assert (2*T*T/L+L/2)*12*L*H < Q("1.1e-6")
    assert Q("1.01")*(Q(".00030")+Q("4e-7"))+(exp_upper(Q("1e-6"))-1)/2+12*T*L*H < Q(".000305")
    assert Q(".61")*(T*T*Q("4e-12")+Q("1.1e-6"))+15*Q(".000305") < Q(".016")
    assert (Q("5e-12")+Q("5e-18")+Q("5e-12")*R)*exp_upper(Q("1e-6"))*2/3 < Q("3.35e-12")
    B = Q("8.5e-9")
    assert Q("1.006")*Q("8.3e-9")+Q("1e-80")+Q("1.025")*Q("2.85e-11") < B
    assert Q("2.1")*B*B+Q("2.04")*B*Q("4.85e-6") < Q("9e-14")
    k = (2+Q("6.5")*a/n)/(m**5*n**7*(1-Q("2e-6")))
    assert (31105+15501)*k < 600000 and 6*11628*k < 1000000
    both = Q("9e-14")+Q("1e-18")+3000000/VOLUME+Q("4e-5")/t**2
    assert both < Q("1.5e-13") and both+Q("3.35e-12") < Q("3.6e-12")
    assert Q("3.2")*(3*Q("3.1")+2*Q("4.1"))*Q("1e-6")+Q("3.84")*T*T*Q("3.9e-12") < Q(".070")
    lips = list(map(Q, (".07",".015",".014",".016")))
    init = list(map(Q, ("8e-8","2.77e-6","1.4e-8","9e-9")))
    rate = sum(lips)+3*lips[-1]
    assert rate == Q(".163")
    radius = (sum(init)+3*init[-1])/(1-rate)
    assert radius < Q("3.465e-6")
    for cost, y, boundary, size in zip(lips, init, ("1e-6","4e-6","2.5e-7","2e-7"),
                                         ("3.23e-7","2.823e-6","6.3e-8","6.5e-8")):
        assert y+cost*R < Q(boundary)
        assert y+cost*radius < Q(size)
    assert Q("6e-16")+Q("4.7e-6")*radius < Q("1.63e-11")
    print("Six-equation contraction below", float(rate), "weighted size below", float(radius))


def check_keep_scale():
    from winding_pressure import VOLUME
    T = X/25
    assert Q("2.823")**2 < 2*(Q("2.06")-Q(".063"))**2
    assert (47000+Q(".001"))*exp_upper(Q("2.58e-7")+Q("7.5")*Q("2.06e-6"))-47000 < Q(".75")
    price = (28792000*Q("2.748e-6")+28753000*Q("2.06e-6")+Q("3.23e-7")
             +4*Q("6.5e-8")*47000+Q(".75"))
    assert price < 140
    assert (VOLUME*Q("5.84e-9")*Q("1.025")*Q("1.63e-11"))**2 < 12*Q("12.8")**2
    assert (VOLUME*Q("3.24e-7")*Q("1.26e-7")/T**2)**2 < Q(".11")**2*(1-Q(".999")**2)
    assert Q(".994")/2*(Q("227.5")-Q(".014")-140)-Q(".27")-Q("12.8")-Q(".11") > 30
    assert Q("5e-18")+Q("5e-12")*Q("3.465e-6") < Q("2.24e-17")
    osc = Q("9.83e-11")*Q("2.24")/Q("2.14")+30*Q("3.24e-7")*Q("1.26e-7")
    assert osc < Q("1.06e-10") and Q(90,4)*T**2/VOLUME-osc > Q("1e-10")
    assert Q("1.0034")/exp_upper(Q("4.53e-7")) > Q("1.00339")
    assert Q("1.005")*exp_upper(Q("4.53e-7")) < Q("1.00501")
    assert (2+Q("1e-10")-Q("3.05")-Q(".46")/2) < -Q("1.27")
    print("Six-equation strain price below", float(price), "oscillation below", float(osc))


def check_base_price():
    """Second base direction in the reduced Ricci equation."""
    from winding_pressure import F, SHEAR, VOLUME
    from check_wrapped_pressure import DX, DY
    h, delta = Q("7e-6"), Q(".00501")
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        a, ell = 4*F/(X*Y), 8*q/(U*V*F*Z)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        s3 = q*79966/(X*Y*F*Z)-ell*DX*DY
        assert VOLUME*(a-delta*abs(a-ell))**2/2 > 28743820
        assert VOLUME*ell**2*(1+SHEAR**2)/2 < 28774935
        m3 = VOLUME*((ell*DY)**2+s2*s2)/2
        assert 7802 < m3 and m3*delta**2 < Q(".21")
        assert VOLUME*((ell*DX)**2+s1*s1)/2 < Q(".432")
        assert VOLUME*s3**2/2 > 7656
    cost = (2*(28743820-28774935)-Q(".21")+7802+Q("1.00339")**2*(7656-2*Q(".432")))/3
    assert cost > -15574
    assert 11628*(Q(11,3)*200+180)*h**2/2 < Q(".001")
    lower = (-15574/Q("1.0034")+11569+Q(2,3)*11615-16*Q("1.005")-Q(".001")-Q("1e-60"))
    assert lower > 3770
    z = Q("1.025e-9")
    loss = VOLUME*((Q("6e-16")+h*Q("3.59e-7"))*z+z*z/2)
    assert loss < 240
    assert max(Q("2.5")+abs(2*j-4)+2+(4-j)+3*j for j in range(3)) <= Q("12.5")
    assert Q("1.062")*(exp_upper(Q("1.25e-5"))-1) < Q("1.34e-5")
    assert Q("5.4")/(1-Q("5.4")*(Q(".062")+Q("1.34e-5"))) < Q("8.2")
    assert Q("6e-16")+Q("8.2")*Q("1.34e-5")*Q("4e-7") < Q("5e-11")
    print("Second base reference above", float(lower), "magnetic price below", float(loss))


def check_harmonic():
    """From the fixed second base vector to its harmonic period."""
    from winding_pressure import VOLUME
    eps = Q("1e-6")
    F, B = 28753000, 30000000
    assert Q(2*F,3)*(exp_upper(Q("9.5e-6"))-1) < 190
    assert B*(exp_upper(Q("12.5e-6"))-1) < 380
    assert Q("3.59e-7")**2+Q("9e-9")**2 < Q("3.6e-7")**2
    assert VOLUME*(Q("3.6e-7")+Q("1.025e-9"))**2/2 < B
    r = exp_upper(27*eps)
    assert (exp_upper(eps/2)-1)*exp_upper(eps/2) < Q("6e-7")
    error = 11632*(3*(r-1)+r*(Q(11,3)*(exp_upper(6*eps)-1)+11*Q("6e-7")**2))
    assert error+17*(exp_upper(Q("4.5e-6"))-1) < 2
    delta = exp_upper(Q("2.5e-6"))-1
    for cost, upper in ((1,Q("3.02e-6")),(3,Q("8.1e-6"))):
        assert exp_upper(eps/2)/(1-cost*delta)-1 < upper
    norm = (Q(2*F,3)*exp_upper(Q("9.5e-6"))+B*exp_upper(Q("12.5e-6"))
            +14*11632*r+17)
    assert norm < 5*10**7 and 5*10**7*(2*Q("3.02e-6")+Q("8.1e-6")**2) < 310
    assert 3770-240-190-380-2 > 2900
    assert 3770-240-190-380-2-310 > 2600
    print("Displacement change below", float(error), "base form norm below", float(norm))


def check_charged_band():
    """One joint pairing, two wall pairings and an arbitrary scalar test."""
    from winding_pressure import F, VOLUME
    eps, ten = Q("1e-6"), Q(10)
    p, norm = Q("8.3e-9"), Q("4e-7")
    kmin, kmax = Q("1.0034"), Q("1.005")
    a = 4*F/(X*Y)
    assert a*X/25 < Q(".025")
    assert Q("1.025")**3 < Q("1.1")  # at most two vertical slots
    assert Q("1.005")*Q("4.2e-10")/(1-Q("4.2e-10")) + ten**(-88) < Q("5.5e-10")
    assert 2*X/(25*PI) < 43000 and 43000+Z/2 < 43100 and 43000+2*X/25 < 178000
    assert 1/(exp_upper(7*eps)*kmax) > Q(".98")
    assert exp_upper(7*eps)/kmin < Q("1.02")
    assert Q("1.02")*Q("1.00501")**2 < Q(".98")*4
    assert 1/exp_upper(Q("8.5")*eps) > Q(".98")
    zcost = VOLUME*(p*7*eps)**2/(4*Q(".49"))
    assert zcost < Q(".00001")
    assert Q("23290.78") - Q("15552.0471") > Q("7738.73")
    loss = VOLUME*p*norm*(exp_upper(Q("5.5")*eps)-1)
    flux = (2*Q("7738.73")*(kmin-Q("1.6e-7")-kmax*(exp_upper(Q("7.5")*eps)-1))
            -loss-zcost)
    assert flux > 15521 and VOLUME*p*norm+loss < 1500000
    wall = Q("7801.57")*(kmin-Q("1.1e-9")-kmax*(exp_upper(5*eps)-1))
    assert wall > 7828 and 4*Q("7801.58") < 32000
    assert -Q("11662.98")+9300*Q(".005") < -11615
    frozen = (2*(Q("11627.8047")-11615*(kmin-1))*exp_upper(27*eps)/(1-7*eps)**11
              +24*kmax*exp_upper(Q("4.5")*eps))
    assert frozen < 23204
    cross = (1500000*43000+32000*43100)**2/(4*VOLUME)
    assert cross < Q("2.41") and 15521+7828-23204-cross > 142
    assert (23204+142)*43000**2 < eps*VOLUME
    assert 3/exp_upper(Q("3.5")*eps)-1-eps > Q("1.9")
    assert 140*Q("1.01") < 142 and 140*101*178000**2 < Q("1.9")*VOLUME
    print("Band flux above", float(flux), "wall above", float(wall),
          "frozen cost below", float(frozen), "cross below", float(cross))


def check_full_magnetic():
    """Through the regulated cores, on the full translation cover."""
    eps = Q("1e-6")
    lam = Q("1.2770e-13")
    assert (lam*X*X)**2 < 11520*Q(".0034")**2
    assert Y**2*Q("2.31e-15") < (2*PI*Q("6.34e-5"))**2
    assert Q("6.34e-5")+lam*X**2/(8*PI**2*13000)+Q("1.2e-18")*X**2/48 < Q("6.5e-5")
    assert 99**2*Q("2.31e-15") < Q(".00001")**2
    assert lam*Z**2/12 < Q("4.2e-10")
    a = exp_upper(Q("12.5")*eps)
    err = Q("8.3e-9")*(Q("6.5e-5")/Q(".987")+10*eps)
    err += (a-1)*Q("3.63e-7")/Q(".987")**2
    err *= Q("1.005")**2*a
    assert err < Q("5.5e-12")
    print("Full magnetic correction below", float(err))


def check_full_squares():
    """Charged square and second mixed vertical energy at one geometry."""
    from winding_pressure import VOLUME
    eps, V0 = Q("1e-6"), VOLUME
    k, hi, v, w, delta = map(Q, (".987", "1.005", ".00342", ".0034", "6.5e-5"))
    p, pl, a, z = map(Q, ("8.3e-9", "5.84e-9", "3.574e-7", "5.5e-12"))
    b, c = Q("12.5")*eps, Q("5.5")*eps
    assert 1/(2*(1-b/3)) < Q(".501")
    assert V0*p*p*delta*v/k < Q(".0071")
    assert 1+Q("1.008")/k < Q("2.03")
    assert v/k+delta/k**2 < Q(".0036")
    assert Q("1.008")/k**2 < Q("1.04")
    assert (V0/2*p*p*b*Q("2.03")*delta/k
            +V0*p*c*(Q(".0036")*a+Q("1.04")*w*p)) < Q(".0272")
    assert Q(".501")*V0*(p*p/2*(Q("1.008")/k)**2*b*b+p*Q("1.04")*a*c*c) < Q(".00004")
    assert (Q("1.008")+hi)/(k*k*Q(".992")) < Q("2.2")
    assert Q(7)/Q(".992") < Q("7.2")
    cross = V0*z*((Q("2.2")*delta+Q("7.2")*eps)*p+Q(".0036")*pl)
    assert cross < Q(".0553") and Q(".0071") + Q(".0272")+Q(".00004")+Q(".0553") < Q(".09")
    wall = Q("7801.58")*(1-1/(exp_upper(8*eps)*(1+Q("8.4e-10")+Q(".00343")**2)))
    assert wall < Q(".155")
    r, s, l = Q("5.9e-9"), Q("3.59e-7"), Q("4.4e-11")
    assert Q(".432") < V0*l**2/2
    assert Q("7812.503")+Q(".432")*Q("1.008")**2 < V0*r*r/2
    assert 2*7813*v*delta/k < Q(".0036")
    assert 1/(Q(".992")*k) < Q("1.04")
    assert V0*r*z*(Q("1.04")*delta+Q("7.2")*eps) < Q(".0011")
    assert exp_upper(Q("8.5")*eps)<1/k and V0*z*z/(2*k)<Q(".007")
    assert V0*Q(".501")*b*b/(2*k)*((r+z)*(s+z)+Q(".008")*r*a)<Q(".00004")
    hs, hp = w*l, w*pl
    assert v/k < Q(".0035")
    linear = V0/2*(b*(Q(".0035")*r*r+(2*r+z)*(hs+z)/k)
                   +3*eps*(Q(".0035")*r*s+((hs+z)*(s+z)+r*(hp+z))/k)
                   +(b*(Q(".008")*r)**2+3*eps*w*r*a)/k)
    assert linear < Q(".012")
    assert sum(map(Q, (".0036", ".0011", ".007", ".00004", ".012"))) < Q(".025")
    print("Full flux cross below", float(cross), "wall cost below", float(wall),
          "second linear error below", float(linear))


def check_full_conflict():
    """Taylor signs and all error budgets in the two whole-array readings."""
    from winding_pressure import F, SHEAR, VOLUME
    from check_wrapped_pressure import DX, DY
    eps, k, K = Q("1e-6"), Q(".987"), Q("1.005")
    # Endpoints include rounding of pi. Bound the two differences separately.
    q0, q1 = (2*PI)**3, (2*(PI+Q("1e-29")))**3
    a, ell = 4*F/(X*Y), 8*q0/(U*V*F*Z)
    s1 = 2*q0/(3*X*V*W*Z)-ell*SHEAR*DX
    s2 = 2*q0/(3*Y*U*W*Z)+ell*SHEAR*DY
    s3 = q0*79966/(X*Y*F*Z)-ell*DX*DY
    assert 0 < q0 < q1 and 0 < a < ell and min(s1,s2,s3) > 0
    h = VOLUME*((ell-a)**2+ell**2*(SHEAR**2+DX**2+DY**2)+s1*s1+s2*s2+s3*s3)/4
    wall = VOLUME*2*q0/(3*Z*X**2*U**2)
    assert h+wall > Q("11639.531")
    assert 11628**2*K**5 < 13000**2*k**11 and 7825**2*K**5 < 8700**2*k**13
    assert (Q("18077.91")-Q(187137,3)*Q(".005")
            -Q("2.65e8")/60*Q(".013")**3) > 17750
    assert 21542//2-8700*max(120*Q(".005"),75*Q(".013"))/(6*k**3)>9250
    assert 27*6+Q(11*6,4) == Q("178.5") and 33*6+27*11+66 == 561
    assert 8700*11*13000 < 35300**2
    drift6 = (4*Q("178.5")+Q(561,4))*eps*13000*Q(".00342")/k
    drift2 = ((4*30+Q("9.75"))*8700+12*35300)*eps*Q(".00342")/k
    assert 27**2+Q(11*9,2)<779 and Q("1.001")*(9+18+18+9)<55
    assert Q("11.1")*779+2*27*11*Q("6.1")+11*55 < 15000
    assert exp_upper(6*eps)**2 < k*Q("1.02")**2 and 2*exp_upper(6*eps) < k*Q("2.1")
    r1, r2 = Q("1.02"), Q("2.1")
    assert Q("2.001")*r1 < Q("2.05")
    assert r2+2*r1*r1+Q("1.001")*(2*r1*r1+r2)<Q("8.5")
    assert Q(11,2)*r1<=Q("5.61") and Q(11*13,4)*r1*r1+Q(11,2)*r2<49
    assert Q("11.1")*49+2*Q("5.61")*11*Q("2.05")+11*Q("8.5") < 1000
    assert 13000*exp_upper(27*eps+Q("5.61")*7*eps)<13100
    tay = 6550*(15000*eps**2+1000*(7*eps)**2)
    assert tay < Q(".00042") and drift6+tay<Q(".040") and drift2+tay<Q(".007")
    vk = Q(".0033")**2
    low6 = 2*(Q("11639.531")-Q("11662.99"))+17750*vk-Q(".090")-Q(".155")-Q(".040")
    high2 = Q("7812.934")-Q("7824.660")-9250*vk+Q(".025")+Q(".007")
    assert low6 > -Q("47.010") and high2 < -Q("11.7947")
    gap = 4*Q("11.7947")/exp_upper(8*eps)-Q("47.010")
    hi = Q("47.010")*exp_upper(Q("3.5")*eps)/4
    lo = Q("11.7947")/exp_upper(Q("4.5")*eps)
    assert gap > Q(".168") and hi < Q("11.753") and lo > Q("11.794")
    print("Full curvature upper", float(hi), "lower", float(lo), "gap above", float(gap))


if __name__ == "__main__":
    check_sixth()
    check_inverse()
    check_shape()
    check_coupled()
    check_area()
    check_direction()
    check_area_map()
    check_rise()
    check_external()
    check_scale()
    check_keep_scale()
    check_base_price()
    check_harmonic()
    check_charged_band()
    check_full_magnetic()
    check_full_squares()
    check_full_conflict()
