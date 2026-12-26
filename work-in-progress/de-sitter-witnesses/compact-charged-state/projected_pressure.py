"""Sharp projected momentum sums in the flat comparison of II, Sections 65–66."""

from itertools import product
from mpmath import iv as mp

from winding_pressure import X, Y, U, V, F, W, Z, SHEAR


mp.dps = 40


def interval(value):
    return mp.mpf(value.numerator) / value.denominator


x_len, y_len, u_len, v_len, f_len, w_len, z_len, shear = map(
    interval, (X, Y, U, V, F, W, Z, SHEAR)
)
pi = mp.pi
cut = mp.mpf(".05")
phase = -mp.mpf(5) / 6 + shear * w_len / f_len
factor = 8 * pi**2 / 3 / (2*pi)**5 * x_len * y_len / 16 * (2*pi)**8 / 2


def integrals(p2):
    """Integrals of q^4 times the energy and its reciprocal on the retained band."""
    q = mp.sqrt(cut**2 - p2)
    if p2 == 0:
        return q**6 / 6, q**4 / 4
    j = mp.log((cut + q) / mp.sqrt(p2))
    for k in (2, 4):
        j = (q**(k-1) * cut - (k-1) * p2 * j) / k
    return (q**5 * cut + p2 * j) / 6, j


def projected(parity):
    assert u_len*cut/(2*pi) < 2 and v_len*cut/(2*pi) < 1
    assert f_len*cut/(2*pi) < 10 and z_len*cut/(2*pi) < 2
    assert w_len*cut/(2*pi) + 9*abs(phase) < 10
    totals, fixed = [0, 0, 0], [0, 0, 0]
    count, count_fixed = 0, 0
    for u, t, s, z in product(range(-1, 2), range(-9, 10), range(-9, 10), range(-1, 2)):
        if (u + t + s + z) % 2 != parity:
            continue
        vert = (2*pi)**2 * ((t/f_len)**2 + ((s-phase*t)/w_len)**2)
        p2 = vert + (2*pi)**2 * ((u/u_len)**2 + (z/z_len)**2)
        if p2 > cut**2:
            continue
        assert p2 < cut**2
        energy, inverse = integrals(p2)
        for i, entry in enumerate((energy, vert*inverse, inverse)):
            totals[i] += entry
            if z == 0:
                fixed[i] += entry
        count += 1
        count_fixed += z == 0
    assert (count, count_fixed) == ((53, 21), (38, 24))[parity]
    print(f"Parity {parity} with {count} labels and {count_fixed} fixed by reflection")
    return totals, fixed


def interacting():
    """Shell and source constants in the two-sided pressure estimate."""
    m = mp.mpf
    b0, u = m("1.45e-11"), cut/81
    assert 4*m("1.616e9")/m("4.50e20") < b0
    assert 4*m("2.989e6")/m("4.50e20") < m("2.7e-14")
    assert mp.sqrt(6*m(64)/15*m(".369")**2*b0/84) < m("7.8e-7")
    threshold = m(".95")*7/8*m(".006")*m(".005")/m("7.8e-7")
    price = 3*1700*m("1.22e6")*m("4.51e20")*10**6*4*5**120
    assert price*mp.exp(-threshold**2/2) < m("1e-70")
    assert m("1.018")*(m(".036")+mp.sqrt(m(".018")*m("1.28e-13"))/u)+m("3.65e-7")/u < m(".039")
    assert factor*56*u**6/6*(1+8*m(".369")) < m("8e-6")
    assert m(".006")/m(".988")**2 < m(".0062")
    theta = m(".5")+mp.sqrt(m(".25")+12*m(".0062"))
    assert theta+4*m(".0062") < m("1.095")
    assert 1+m(".0372")+m(".0124")+mp.sqrt(m(".0372")) < m("1.244")
    for row in ((".27", ".136", ".035", ".0023", ".048"),
                (".296", ".109", ".038", ".0034", ".075"),
                (".369", ".032", ".047", ".0174", "1")):
        a, alpha, beta, loss, window = map(m, row)
        b, c, l = 2*a, mp.sqrt(8*a/3), mp.sqrt(m(64)/15)*a
        p = l+m("1.071")*c*mp.sqrt(b)
        h0, h1 = l*mp.sqrt(m("1.12e9")), p/u
        assert mp.sqrt(b0/84*c*c*b*m("1.12e7")) < m(".002")
        linear = 2*(l*mp.sqrt(m("1.5e-13")*m("3.24e9"))+mp.sqrt(m("2.7e-14"))*h0+m(".002"))
        slope = 2*(m(".039")*p+mp.sqrt(m("2.7e-14"))*h1+m(".040"))
        lo = (1+3*a)/2-m("1.095")*b-slope
        hi = max((1+4*a)/2+m("1.306")*b, (1+8*a)/2)+c*mp.sqrt(m("1.244")*b)/2+slope
        assert linear+m("1e-18") < beta and min(lo, m(".5")-slope) > alpha and hi < m("2.90")
        assert beta**2/(4*alpha)+m("1e-5") < loss
        t = 2*pi/10**6
        assert alpha > t*h1
        assert (beta+t*(h0+m("1e-21")))**2/(4*(alpha-t*h1))+m("1e-5") < window
        print("Weight", row[0], "stationary quadratic coefficients", lo, hi)


def main():
    interacting()
    totals, fixed = projected(0)
    fermions, _ = projected(1)
    assert factor * 84 * totals[0] < 2.989e6
    assert factor * 84 * totals[2] < 1.616e9
    assert factor * (84*totals[2] - 28*fixed[2]) < 1.119e9
    assert factor * (84*totals[0] - 28*fixed[0]) < 2.089e6
    print("Unreflected form energy", factor * 84 * totals[0])
    print("Unreflected position trace", factor * 84 * totals[2])
    for weight in ("0", ".27", ".296", ".369"):
        a = mp.mpf(weight)

        def measure(values):
            return factor * ((1 + 4*a) * values[0] - a * values[1])

        form = 84*measure(totals) - 28*measure(fixed)
        total = 128*(measure(totals) - measure(fermions))
        print("Weight", weight, "form", form, "full", total)
        if weight == ".27":
            assert mp.mpf("4231927.540") < form < mp.mpf("4231927.542")
            assert mp.mpf("-2383855.622") < total < mp.mpf("-2383855.621")


if __name__ == "__main__":
    main()
