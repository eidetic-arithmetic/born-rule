"""Rational enclosures for II §§169, 172, 173, 175, 177, 179–180 and 182, using the printed lengths."""

from fractions import Fraction as Q
from winding_pressure import F, W, X, Y, U, V, Z, SHEAR

R = 16
PI_UP = Q(22, 7)
PI_LOW = Q("3.14159265")


def sphere_trace():
    """Minimize each Cartesian degree, then remove rotations."""
    for ratio, lower in ((Q(5, 3), "3.67"), (Q(61, 34), "3.91"), (Q(61, 32), "4.06")):
        def d(j):
            power = ratio ** (2*j+3)
            return (j+3)*(power-1)/(power+Q(j+3, j))

        assert d(1) > Q("2.81") and d(3) > Q("5.82")
        assert d(1) < Q("3.32")
        bound = (5*d(1)+2*d(3))/7
        assert bound > Q(lower) > Q(7, 2)
        print("L/R", ratio, "combined lower bound", float(bound))


def fitted_price():
    """Check (714) using the inward radial cut normal and upper K derivative."""
    low, high = Q(".987"), Q("1.005")
    dk = Q(".00015")
    a, b = Q(".064"), Q(".253")
    assert (Q(1, R)+dk/(2*low))**2 < low*a**2
    assert (Q(4, R)+dk/(2*low))**2 < low*b**2
    assert Q("1.003")**2 > high
    first = Q("3.6e-7")
    assert 4*F/(X*Y) < first
    correction = Q("6.7e-11")
    assert Q(".008")**2 * Q("7e-17") < correction**2
    pot, pot2 = Q("3e-6"), Q("1.2e-9")
    curv, curv2 = Q("4e-7"), Q("7.1e-11")
    assert (first+correction) < low*curv and correction < low*curv2
    assert R*correction < Q("1.1e-9")
    assert (R*first/2+Q("1.1e-9"))**2 < low*pot**2
    assert Q("1.1e-9")**2 < low*pot2**2

    # Bounds on y_1 and x as affine functions of z.
    slope_y = 200
    angular = Q("5.1")
    assert max(F, W) < 2*PI_LOW*slope_y
    assert R**2 * high < 10*angular**2
    slope, offset = Q("5.2"), 2*pot2
    assert angular+2*pot*slope_y < slope
    quadratic = 1/b-a*slope**2-curv*slope*slope_y
    linear = 2*a*slope*offset+curv*offset*slope_y+curv2*slope
    constant = a*offset**2+curv2*offset
    assert quadratic > Q("2.22") and linear < Q("1.97e-9")
    assert constant < Q("5.4e-19")
    assert Q("5.4e-19")+Q("1.97e-9")**2/(4*Q("2.22")) < Q("1e-18")

    sphere = 8*PI_UP**2/3
    area = 2*Q("1.003")*sphere*R**4*F*W
    assert area < Q("4.1e11")
    loss = area*(constant+linear**2/(4*quadratic))
    assert loss < Q("5e-7")
    fraction = 32*sphere*R**5/(5*X*Y*U*V*Z)
    assert fraction < Q("2.85e-9") and low*(1-fraction) > Q(".986")
    assert Q("11.72")*Q(".986")-Q("5e-7") > Q("11.55")
    print("area upper", float(area), "loss upper", float(loss))


def signed_boundary():
    """Verify the strict boundary estimates in II §173."""
    b = Q(".27")
    first = 1/b-Q(".064")*Q("5.2")**2-Q("4e-7")*200*Q("5.2")
    assert first > Q("1.9")
    lam = Q("1.2768e-13")
    assert 32*(2*PI_LOW)**3/(X*Y*U*V*Z) > lam
    phase = 4*PI_UP*R/X
    center = lam*X**2/(16*PI_UP**2)*(2-phase**2-2*(PI_UP**2/6-1))
    assert center > Q(".0016")
    assert R*Q("4e-7") < center*Q(".01")
    assert Q(".995")*Q("1.005") < 1 and Q("1.014")*Q(".987") > 1
    assert R*Q(".00015") < 2*Q(".987")*Q(".0013")
    assert Q(".99")**2*Q("1.005") < 1 < Q("1.01")**2*Q(".987")
    assert Q("1.003")*R**2/10 < Q("5.1")**2
    c, t, e = Q("1.014"), Q(".0013"), Q(".01")
    # Coefficients of m², g² and mg before the divergence square.
    assert Q(".995")-c*(e**2+t*(1+e)**2+2*e*(1+e)) > Q(".95")
    assert c*(1+t) < Q("1.02")
    assert c*(4*e+2*t*(1+e)) < Q(".05")
    strength = R/(b*Q("5.1")**2)
    assert strength*Q(".99")**2 > Q("2.22")
    assert strength*2*Q(".99")*Q(".03") < Q(".14")
    mixed = Q(".05")+Q(".14")
    assert min(Q(".95"), Q("2.22")-Q("1.02"))-mixed/2 > Q(".8")
    print("central magnitude lower", float(center), "nonconstant gain", float(first))


def return_length():
    """Keep the long coordinates fixed and detour on the short three-balls."""
    length2 = ((U/2)**2+(V/2)**2+(Z/2)**2+(W/2)**2+(F/12+SHEAR*W/2)**2)
    assert length2 < 187**2
    assert PI_UP*187 < 600
    assert 600**2 * Q("9e-5") < 18*PI_LOW**2/5
    print("straight length squared", float(length2), "return length upper", 600)


def stretch_price():
    """Bound both stretch errors without fixing the normal derivatives."""
    r, a, d, c = map(Q, ("1.2e-9", ".07", "1e-4", "1e-5"))
    slope, vertical = Q("5.2"), 200
    gain = 1/Q(".27")-a*slope**2-d*slope*vertical-c*vertical**2
    assert gain > Q("1.30")
    leading = Q("11.72")*Q(".986")
    area = Q("4.1e11")
    for m, errors, prices in (
        (Q("1e-6"), (".339", ".364"), ("11.21", "11.19")),
        (Q(0), (".025", ".050"), ("11.53", "11.50")),
    ):
        linear = 2*m+r*(2*a*slope+d*vertical)
        for j, (error, price) in enumerate(zip(errors, prices), 1):
            loss = (j*d*r/2+a*r*r+linear**2/(4*gain))*area
            assert loss < Q(error) and leading-Q(error) > Q(price)
            print("momentum", float(m), "stretch", j, "loss upper", float(loss))
    assert Q("11.19")/area > Q("2.72e-11")


def magnetic_work():
    """Sign and loss of the magnetic pairing and field bounds in II §§179–180."""
    assert Q(R**2, 9)*Q(3, 5) < Q("4.14")**2
    pert = (Q("4.14")*Q(".05")+8*Q(".025")*Q("1.05"))/2
    assert pert < Q(".21") and Q(R, 10)-pert > Q("1.38")
    r, a, d = map(Q, (".07", ".07", ".0001"))
    loss = 2*r+a*r*r+(Q("1.70")+r*(Q("10.4")*a+200*d))**2/Q("5.20")
    assert loss < Q(".74") and Q("1.003")*loss < Q(".75")
    assert Q("1.38")-Q(".75") == Q(".63")
    # Vertical frequencies with |j| = 0, 1 or 2, and >= 3.
    lower = Q(1, 6)/W-2*abs(SHEAR)/F
    assert lower > 0
    freq2 = min(1/W**2, 1/F**2+lower**2, 9/F**2)
    assert (2*PI_LOW)**2*freq2*84**2 > 1
    assert 4*84**2 > R**2*Q("1.005")
    assert 84**2*(Q("1.005")*Q("1.1e-4")+Q("9e-6")) < Q(".85")
    low, high = Q(".987"), Q("1.005")
    assert Q(".064")**2 < low*r*r and Q(".008")/(2*low) < 2
    assert 1/low-1 < Q(".014") and 1-1/high < Q(".014")
    assert 1/low**2 < Q("1.027")
    assert Q("1.008")**2 < Q("1.03")**2*low**3
    grad, field = Q("1.51e-4"), Q("3.6e-7")
    assert Q(".00015")**2+Q("7e-7")**2 < grad**2
    assert Q("1.005")**4 > high/low
    total = Q("1.005")*(grad+field)/low**2
    assert total < Q("1.6e-4")
    A1 = Q("3e-6")
    err = (Q(".014")+Q("1.014")*(Q(".008")+A1*Q("1.008"))
           +Q(".064")*(Q("1.014")*field+Q("1.027")*(1+A1)*grad))
    assert err < Q(".023")
    assert (1+A1)**2 < Q("1.01")**2*low
    assert total+Q("1.01e-8") < Q("2e-4")
    assert Q("1.008")**2/low**3 < Q("1.1")**2
    assert 0 < abs(SHEAR)*W*39/F < Q(1, 6)
    assert R**2*high/10 < 26 and (F/(2*PI_LOW*40))**2 < 26
    assert 26*high*Q("1.1e-4") < Q(".00288")
    matched = 2*r+a*r*r+(Q(".00576")+r*(Q("10.4")*a+200*d))**2/Q("5.20")
    assert matched*Q("1.003") < Q(".15")
    assert Q("1.38")-Q(".15") == Q("1.23")
    print("magnetic loss per squared amplitude", float(loss), "field error", float(err))


def bulk_flux():
    """One relative form and the full line cost in II §182."""
    from winding_pressure import VOLUME, PI
    dy = Q("9.9463090367994391e-06")
    p = Q("5.8855e-9")
    lo, hi = Q("5.88552e-9"), Q("5.88554e-9")
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        s = 2*q/(3*Y*U*W*Z)+ell*SHEAR*dy
        gamma = -Q(5, 6)+W*SHEAR/F
        b = Q(1, 2)-Y*dy/V
        assert s == q*(4+4*gamma-b*(Q(20, 3)+8*gamma))/(W*Y*U*Z)
        assert lo < s < hi
    ratio = Q(27, 8)
    fraction = 32*8*PI_UP**2*24**5/(15*X*Y*U*V*Z)
    assert fraction < Q("2.2e-8")
    assert lo-fraction*(hi+ratio*Q("1.008")*Q("8.4e-9")) > p
    assert 2*fraction*(ratio**2-1)+(ratio*Q("9.5e-6"))**2 < Q("1e-6")
    assert VOLUME*(Q(".008")*Q("8.4e-9"))**2/(2*Q(".987")) < Q("1.04")
    strength = Q("7801.9")
    assert VOLUME*p*p/2 > strength
    assert strength/Q("1.000001")-Q("1.04") > 7800
    assert strength/Q("1.005001")-Q("1.04") > 7760
    assert strength*Q(".9")**2/2-1000 > 2150
    assert Q("4.1e11")*Q("1e-4")*Q("1.2e-9")/2 < Q(".025")
    print("flux per reference volume above", float(p), "numerator above", float(strength))


if __name__ == "__main__":
    sphere_trace()
    fitted_price()
    signed_boundary()
    return_length()
    stretch_price()
    magnetic_work()
    bulk_flux()
