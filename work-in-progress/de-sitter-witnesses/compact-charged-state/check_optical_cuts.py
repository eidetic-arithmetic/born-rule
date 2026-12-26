"""Rational enclosures for II §§169, 172 and 173, using the printed lengths."""

from fractions import Fraction as Q
from winding_pressure import F, W, X, Y, U, V, Z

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


if __name__ == "__main__":
    sphere_trace()
    fitted_price()
    signed_boundary()
