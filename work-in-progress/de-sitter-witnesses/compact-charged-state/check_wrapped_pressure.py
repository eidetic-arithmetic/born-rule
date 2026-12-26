"""The homogeneous stretch and its local variation in II §§183–220."""

from fractions import Fraction as Q
from math import ceil, isqrt, prod

from winding_pressure import (
    X, Y, U, V, F, W, Z, SHEAR, VOLUME, PI, RADIUS, SCALE, CUTOFF, UNIT,
    axis, floor, linear, show,
)

DX = Q("8.8304705264207309e-08")
DY = Q("9.9463090367994391e-06")
V4 = Q("7.0187996348646e-35")


def direction_moments(horizontal=False, *, third=False):
    """Eleven times the s, u or v projection weighted by powers of the full fibre fraction."""
    assert (RADIUS + 1)*(1+abs(SHEAR))*12/F < 80
    sums = [0]*3
    count = 0
    axes = [axis(length, 1) for length in (U, V, Z)]
    for n in range(1, 2*ceil((RADIUS+1)/W)+2, 2):
        short = floor(SCALE * (W*n/2)**2)
        for m in range(-80, 81):
            if (m-n) % 12:
                continue
            ts = floor(SCALE * ((F*m/12 + SHEAR*W*n/2)**2+(W*n/2)**2))
            if ts >= CUTOFF:
                continue
            for u, _ in axes[0]:
                if ts+u >= CUTOFF:
                    break
                for v, _ in axes[1]:
                    t = ts+u+v
                    if t >= CUTOFF:
                        break
                    for z, _ in axes[2]:
                        p = t+z
                        if p >= CUTOFF:
                            break
                        # Independent signs on u,v,z and one simultaneous fibre reversal.
                        count += 16
                        w = UNIT*SCALE**6*(u if third else v if horizontal else short)//(p**6*isqrt(SCALE*p))
                        for k in range(3):
                            sums[k] += 16*w
                            w = w*ts//p
    factor = 11*483840*PI**3*VOLUME
    tail = Q(11, 6*RADIUS**6)*prod(Q(1, RADIUS)+2/length for length in (U, V, F, W, Z))
    tol = Q(1, 10**10)
    return [(factor*Q(total, UNIT)*(1-tol),
             factor*(Q(total+3*count, UNIT)+tail)*(1+tol)) for total in sums]


def wind():
    vals = direction_moments()
    poly = [Q(1)]
    for i, limits in enumerate((("7824.660", "7824.666"), ("-12616.55", "-12616.48"),
                                ("21542", "21544"))):
        pair = linear(vals, poly)
        show(f"J_s derivative {i}", pair)
        assert Q(limits[0]) < pair[0] <= pair[1] < Q(limits[1])
        new = [Q(0)]*(i+2)
        for j, c in enumerate(poly):
            new[j] -= (4+i+j)*c
            new[j+1] += (Q(13, 2)+j)*c
        poly = new
    assert poly == [-120, 585, Q(-1755, 2), Q(3315, 8)]
    assert Q("1.005")**3*7825 < 8000
    assert Q("21544")/2+Q(".005")*120*8000/6 < 12000


def magnetic():
    # Machin plus alternating remainders encloses the shared pi literal.
    def atan(x, n):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    assert PI < 16*atan(Q(1, 5), 24)-4*atan(Q(1, 239), 9)
    assert 16*atan(Q(1, 5), 25)-4*atan(Q(1, 239), 8) < PI+Q("1e-29")
    # M_2 scales as pi^6 and the curvature comparison as pi^(-8).
    # Check the sum by crossed endpoints, without assuming stationarity.
    vals = []
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        perpendicular = VOLUME*(s2*s2+ell**2*SHEAR**2)/2
        parallel = VOLUME*s1*s1/2
        whole = perpendicular+parallel
        curvature = VOLUME**2*V4/((2*pi)**8/2)
        assert Q("7812.502") < perpendicular < Q("7812.503")
        assert Q("7812.933") < whole < Q("7812.934")
        assert Q("11.7269") < curvature < Q("11.7270")
        vals.append((whole, curvature))
    assert Q("7824.66039") < vals[0][0]+vals[1][1]
    assert vals[1][0]+vals[0][1] < Q("7824.66041")
    print("whole, perpendicular, curvature", *(float(v) for v in (whole, perpendicular, curvature)))


def band():
    a = Q(".2499")
    radius = Q(".04")
    assert X**2*(Q("1.2768e-13")-Q("1.2e-18")) > Q(".3613")
    assert X**2*(Q("1.2770e-13")+Q("1.2e-18")) < Q(".362")
    k0 = 4*a**3*Q(".3613")/6-(1-4*a)*Q(".018")
    assert k0 > Q(".00375")
    assert Q(".00375")-Q(".181")*radius**2-Q("9e-6") > Q(".0034")
    shift = Q("7e-6")
    assert 11*12000*200*shift**2/2 < Q(".001")
    assert 12000*Q("9e-6")**2 < Q(".000001")
    eps = Q("1e-5")
    assert 7813*Q(".008")**2*(1+eps)**3 < Q(".501")

    def margin(t, e):
        return (Q("7812.5")/((1+t+Q("1e-10"))*(1+e))-Q(".501")
                -(Q("7824.666")-Q("12616.48")*t+12000*t*t+Q(".003"))/(1-e)**10)

    for e, start in ((eps, Q("4.4")), (Q(0), Q("5.2"))):
        assert margin(Q(".00375"), e) > (Q("4.42") if e else start)
        assert -Q("7812.5")+Q("12616.48")-24000*Q(".005") > 0
        upper = Q("12616.48")/(1-e)**10-Q("7812.5")/((Q("1.005")+Q("1e-10"))**2*(1+e))
        assert upper*Q(".181") < 900
        assert start-900*radius**2 > (Q("2.9") if e else Q("3.7"))
        print("minimum paid on central slice", float(margin(Q(".00375"), e)))
    bend = X**2/VOLUME*(Q("4.4")*radius**2/2-900*radius**4/12)
    assert bend > Q("2e-11")
    print("midpoint excess lower", float(bend))


def bend():
    c = X**2*Q(".04")**2/(2*VOLUME)
    assert c < Q("5.1e-12") and 40*c < Q("2.1e-10")
    assert 40*c**2*10**5 < Q("1.1e-16")
    eta = Q("1e-5")
    assert Q("7812.503")+Q(".432")*Q("1.008")**2 < 7813
    cap = (12*Q("1.005")*(1+eta)+7813/(Q("1.0034")*(1-eta))
           -(Q("7824.660")-Q("12616.55")*Q(".005")-Q(".001"))/(1+eta)**10)
    assert cap < 40
    assert Q("4.42")-900*Q(".04")**2-Q(".045") > Q("2.9")
    assert (13+7814+2+10*7900)/(1-eta) < 10**5
    print("single-equation response below", float(40*c))


def log_lower(x):
    """Positive terms for twice atanh((x-1)/(x+1)) at x > 1."""
    z = (x-1)/(x+1)
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(40))


def check_drift():
    assert Q(".2399")*2*PI*Q(".99")*X/Y > 300
    # e > 2.71 and successive shell bounds shrink by at least a half.
    assert Q("2.1")*Q(".013")*81*2 < Q("1e-125")*Q("2.71")**300
    a = Q(".004")
    tiny = a*Q("1e-64")
    assert Q("5e-125") < Q("1e-20")*X*tiny
    g = Q("9e-10")
    assert Q(".362")*a/X+Q("5e-125") < g
    assert Q("2.41e-18")+g**2 < Q(".00003")*Q("1.28e-13")
    assert Q("1.277e-13")+Q("1.21e-18")+g**2 < Q("1.28e-13")
    for period, c in ((log_lower(Q(4))+3*log_lower(Q(10)), Q(".245")),
                      (64*log_lower(Q(10)), Q(".0138"))):
        assert 2/period+Q(".00003") < c


def joint_trace():
    a = 4*F/(X*Y)
    ell = 8*(2*PI)**3/(U*V*F*Z)
    assert a*(ell-a) > Q("6.86e-17")
    assert 11628**2*Q("1.005")**5 < 11800**2*(1-Q("1.01")*Q("7e-6"))**11
    t = Q(".0034")
    assert Q("7824.666")-Q("12616.48")*t+12000*t*t+Q(".001") < 7783
    assert 2*7813*Q(".008")**2*Q("1.004")**3 < Q("1.1")
    for bound, price, target in (("1e-5", "2.01", 2700), (".00025", ".245", 1400),
                                  (".004", ".0138", 450)):
        e, c = Q(bound), Q(price)
        geom = (VOLUME*(1-e)/(2*Q("1.005"))
                *(Q(".992")*(Q("6.86e-17")-Q(".008")*Q("6.88e-17"))
                  -3*e*(Q(".008")*Q("8.4e-9"))**2))
        mag = 2*Q("7812.5")/((1+e)*(Q("1.005")+Q("1e-10")))
        work = (11800+2*7783)/(1-e)**10
        drift = VOLUME*Q("1.28e-13")*e*c/2
        result = geom+mag-work-drift-Q("1.1")
        assert result > target
        print("trace, amplitude", bound, "defect above", float(result))


def horizontal():
    intervals = direction_moments(horizontal=True)
    j, dj = intervals[0], linear(intervals, [-2, Q(13, 2)])
    show("horizontal J_v", j)
    show("horizontal derivative", dj)
    assert Q("15500.01") < j[0] < j[1] < 15501 and 3600 < dj[0] < dj[1] < 3673
    assert Q("1.005")**9*15501**2 < 16000**2
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        a = 4*F/(X*Y)
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        # A0-A1 after cancelling dx components in the orthonormal frame.
        base = VOLUME*ell*(ell-a)/2
        assert base > Q("15478.28")
        assert VOLUME*ell**2/2 < 28775000
        assert VOLUME*(ell*SHEAR)**2/2 < 11
        assert Q("15488.77") < base+VOLUME*(ell*SHEAR)**2/2 < Q("15488.781")
        assert 23290 < base+VOLUME*(ell**2*(DY**2+SHEAR**2)+s2**2)/2 < 23291
        assert VOLUME*ell**2*(1+SHEAR**2)/2 < 28775000
    a, d = Q(".04"), Q(".0001")
    neg = -2*sum(Q((-1)**j, j*j) for j in range(1, 101))
    up = Q(22, 7)
    lower = (Q("1.2768e-13")*X**2/(16*up**2)
             *(neg-100*(64*up/X)**2-Q(2, 100))-Q("4e-7")*X*d)
    assert lower > Q(".0036")
    assert Q(".362")*d/X+Q("5e-125") < Q("2.2e-11")
    assert VOLUME*(2*Q("25e-125")+Q("5e-125")/(2*X*d))*Q("1.001") < Q(".001")
    assert Q(".181")*d == Q("1.81e-5") and 770000*Q("1.81e-5") < 14
    for e, minimum in ((Q("1e-5"), 46), (Q("1e-4"), 14)):
        assert Q("7812.5")/((1+e)*Q("1.0050000001"))-Q(".51")-7783/(1-e)**10 > -20
        drift = (Q(".001")+VOLUME*(1+e)*Q("2.2e-11")**2/2
                 +Q(".181")*VOLUME*d/X**2*(2*e/(a-d)+X**2/VOLUME*40*a))
        wind = (15501+3673*Q(".005")+128000*Q(".005")**2+Q(".002"))/(1-e)**12
        gap = ((Q("15488.77")+23290*Q(".0036"))*(1-e)
               -(28775000*e**2+22*e)/(1-e)-wind-drift)
        assert gap > minimum
        print("horizontal gap above", float(gap))
    assert Q(".04525")*d == Q("4.525e-6") and 6500000*Q("4.525e-6") < Q("29.45")
    for e, minimum in (("1e-5", "47.91"), ("1e-4", "29.45"), ("2e-4", "8.36")):
        e = Q(e)
        assert Q("7812.5")/((1+e)*Q("1.0050000001"))-Q(".51")-7783/(1-e)**10 > -30
        drift = Q(".001")+VOLUME*(1+e)*Q("2.2e-11")**2/2+Q(".04525")*d*60*d
        wind = (15501+3673*Q(".005")+128000*Q(".005")**2+Q(".002"))/(1-e)**12
        gap = ((Q("15488.77")+23290*Q(".0036"))*(1-e)
               -(28775000*e**2+22*e)/(1-e)-wind-drift)
        assert gap > Q(minimum)
        print("local horizontal gap above", float(gap))



def density():
    small, large = Q("1e-68"), Q(".0001")
    slope, diff = Q("2.2e-11"), Q("5e-125")
    assert Q("1.2768e-13")-Q("1.2e-18") > diff/(X*small)
    assert VOLUME*(Q("25e-125")+(slope**2+2*diff**2)/2+diff/(2*X*small)) < Q(".13")
    lower = Q("15488.77")+23290*Q(".0036")-23291*Q("4e-7")*X*large-Q(".13")
    assert lower > Q("15570.9")
    assert 15570 > 28775000*Q(".00054")
    assert 15570-15526 > 28775000*Q("1.5e-6")
    # exp(t) <= 1/(1-t) for all the small nonnegative exponents here.
    assert ((Q(".00007")**2+Q(".0001")**2)/(2*(1-Q(".0001")))) < Q("8e-9")
    wind = (15501+3673*Q(".005")+128000*Q(".005")**2+Q(".002"))/(1-Q(".000145"))
    assert wind < 15525
    assert 15570-15525-28775000*Q("8e-9") > Q("44.7") > 28775000*Q("1.5e-6")
    for decades, scale in ((2, Q(".09")), (21, 1)):
        assert Q(".00007")*scale < Q("1.5e-6")*decades*log_lower(Q(10))
    print("density constant above, moving frozen reading below", float(lower), float(wind))


def longitudinal():
    sigma, d = Q("1e-12"), Q(".0001")
    weight, slope = Q("9.1e-10"), Q("2.2e-11")
    assert Q(".181")*d*d/2 < weight
    assert Q(".3613")*Q("1e-68")/X*sigma/2 > Q("5e-125")
    loss = VOLUME*((Q(3, 4)+Q("1.5")*weight)*slope**2+sigma*Q("1.28e-13")/2+Q("1e-122"))
    assert loss < Q(".17")
    bound = Q("15572.44")
    assert Q("15488.77")+23290*Q(".0036")-Q(".17") > bound > 28775000*Q(".000541")
    def remainder(a, b):
        c, j = 2*(a+b), a+2*b/3
        return (c*c+(c+j)**2)/(2*(1-c-j))
    assert remainder(Q(".0003"), Q(".0003")) < Q("2.17e-6")
    assert bound-28775000*Q(".00050217") > 1122
    assert remainder(Q("2e-5"), Q("1.5e-5")) < Q("8e-9")
    threshold = (bound-15525)/28775000-Q("8e-9")
    assert threshold > Q("1.64e-6") > Q("1e-6")+2*Q("9e-7")/3
    print("paired derivative loss, required strain above", float(loss), float(threshold))


def opposite():
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell, a = 8*q/(U*V*F*Z), 4*F/(X*Y)
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        s3 = 79966*q/(X*Y*F*Z)-ell*DX*DY
        assert Q("5.83028e-9") < s3 < Q("5.83029e-9")
        assert Q("7656.22") < VOLUME*s3**2/2 < Q("7656.23")
        assert VOLUME*s2**2/2 > 7802
        assert VOLUME*a*(ell-a)/2 < Q("15469.96")
        assert 0 < VOLUME*(ell**2*(1+SHEAR**2)-a*a)/2 < 30960
        assert (a-ell)**2+(ell*SHEAR)**2 < (Q(".0012")*a)**2
    M, alpha = 28775000, Q("2e-5")
    assert Q(".00375")-Q(".181")*Q(".0001")**2-Q("1e-125") > Q(".00374")
    assert Q(".00007")/(1-Q(".00007")) < Q("7.1e-5")
    assert 2*M*Q(".008")*Q(".0012")*alpha < Q(".012")
    assert M*alpha*Q("7.1e-5") < Q(".041")
    assert 30960*alpha < Q(".62")
    assert 2*abs(SHEAR)*M*alpha < Q(".70")
    assert Q("8e-9")*M < Q(".231")
    assert 1/(1-Q(".0001")) < Q("1.000101")
    assert 1/(1-Q(".00011"))+2*Q("7e-6")**2 < Q("1.000111")
    assert 2*Q("7656.23")*Q("1.00374")**2 < 15428
    gap = (Q("15488.77")-Q("15469.96")+2*(23290-Q("15469.96"))*Q(".0036")
           -Q(".34")+7802*(1-Q(".000101"))
           +Q("7656.22")*Q("1.00374")**2*(1-Q(".000111"))-15525)
    assert gap > Q("63.72")
    gap -= sum(map(Q, (".012", ".041", ".62", ".70", ".231")))
    assert gap > Q("62.1") > max(Q(2, 3)*M*Q("3.23e-6"), 15428*Q(".004"))
    print("combined warp and momentum gap above", float(gap))


def transport():
    lo, hi, b = Q(".987"), Q("1.005"), Q("2.5e-5")
    assert (1-b)/hi**2 > Q(".98") and 1/((1-b)*lo**2) < Q("1.04")
    assert b/((1-b)*lo**2) < Q(".000027")
    assert Q("3.59e-7")**2+Q("2.31e-15") < Q("3.63e-7")**2
    assert Q(".021")/lo < Q(".022")
    assert Q(".02201")*Q("8.3e-9")+Q(".000027")*Q("3.63e-7") < Q("2e-10")
    assert Q("2.31e-15") < Q("4.81e-8")**2
    assert max(U, V, Z)*Q("4.81e-8")/(2*PI) < Q("1.51e-6")
    assert b/(1-b) < Q("2.51e-5") and Q("7e-6")/((1-b)*lo) < Q("7.2e-6")
    assert (Q("2.51e-5")**2+Q("7.2e-6")**2+Q("7e-6")**2
            < (Q(".000029")-Q("1.05")*Q("1.51e-6"))**2)
    s3 = Q("5.83028e-9")
    projection = (Q(".022")*Q("1.51e-6")+Q(".021")*Q("2.85e-9")
                  +hi/lo*b/(1-b)*Q("1.008")+hi*Q("7e-6")*Q(".000027")*Q("4.81e-8")/s3)
    assert projection < Q(".000028")
    tau = Q("2.2e-8")
    assert tau*(Q("1.00001")*hi*2)**2 < Q(".000300")**2
    assert tau*(Q("1.00001")*Q("2.5"))**2 < Q(".000372")**2
    assert Q(".000029")+Q(".000372")+Q(".000300")*Q("1.04") < Q(".00072")
    assert Q(".000028")+Q(".000300")*Q("2e-10")/s3 < Q(".00004")
    assert Q(".00004")+Q(".00072")*Q("3e-8")/s3 < Q(".00375")
    assert 8*Q("4.1e11")/VOLUME < Q("7.3e-9")
    for limit, trace, t, eps, slope in (
            (0, 0, "2.05e-10", ".000066", "3.18e-6"),
            (Q("1e-18"), Q("1e-5"), "1.13e-9", ".000180", "3.09e-6"),
            (Q("2.8e-8")**2, Q(".00032"), "2.85e-8", ".00356", "3.7e-7")):
        t, eps = Q(t), Q(eps)
        assert Q("7.3e-9")*trace**2 <= limit < Q(".98")*t*t-Q("2e-10")*t
        assert Q(".00004")+Q(".00072")*t/s3 < eps
        gap = Q("62.1")-15428*eps
        assert gap > Q(2, 3)*28775000*Q(slope)
        print("work at most", float(limit), "forces mean warp decrease above", float(3*gap/(2*28775000)))


def short_difference():
    assert Q(".1199")*2*PI*Q(".99")*X/Y > 150
    assert Q("2.1")*Q(".013")*81*2*5 < Q("1e-60")*Q("2.71")**150
    assert Q(".00375")-Q(".181")*Q(".12")**2-Q("9e-6") > 0
    assert 4*F/(X*Y)+Q(".008")*Q("8.3e-9") < Q("3.574e-7")
    assert 11*Q("2827.64") > 31104 and 11*Q("1409.18") < 15501
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        assert Q("7802.00") < VOLUME*(s2**2+(ell*DY)**2)/2 < Q("7802.02")
        assert Q("7801.57") < 4*q*VOLUME/(3*Z*X**2*U**2) < Q("7801.58")

    weight = Q(".16")+2*Q(".04")/3
    assert weight == Q(14, 75)
    grad = 2*VOLUME/(Q(".04")*X*X*weight)
    def up(x):
        assert 0 <= x < 1
        return 1/(1-x)

    for a, b, t, target in (("2e-5", "1.5e-5", "2.05e-10", 6200),
                            ("2e-5", "1.5e-5", "1.13e-9", 4700),
                            (".0001", ".01", "1e-9", 1600),
                            ("2e-5", ".1", "1e-9", 2300)):
        a, b, t = map(Q, (a, b, t))
        h = Q("7e-6")
        k = Q("1.005")
        assert VOLUME*up(a)*Q("3.574e-7")**2/2 < 29000000
        assert (VOLUME*up((a+b)/9)*(3*k*Q("1e-60")**2
                +up(a)*(Q(".008")*Q("8.3e-9"))**2/2) < Q("1.2"))
        assert 11*11628*k**3*up(b+11*a/2)/(1-h)**11 < 150000
        j = (31104/k**4*(1-13*a/2)/(1+h)**13
             -15501*k**3*up(13*a/2)/(1-h)**13)*(1-b-(a+b)/9)
        m = up(b+19*a/9)*(Q("7802.02")+VOLUME/2*(t+Q("1e-60"))**2/weight)
        r = up(2*a)-1
        price = up(10*(a+b)/9)*up(a+b)/2*(r*29150000+r*r*grad)
        gap = j-m-price-Q("1.2")
        assert gap > target
        if target == 6200:
            assert j > 14744 and m < 7854 and price < 618
        if target == 2300:
            assert j > 13106 and m < 10011 and price < 772
        print("short directions: translation, flux, shape, gap", *(float(x) for x in (j, m, price, gap)))


def wall_solution():
    third = direction_moments(third=True)
    fourth = direction_moments(horizontal=True)
    diff = [(u[0]-v[1], u[1]-v[0]) for u, v in zip(third, fourth)]
    assert Q("15603.15") < diff[0][0] < diff[0][1] < Q("15603.17")
    dj = linear(diff, [-2, Q("6.5")])
    ddj = linear(diff, [6, -39, Q("48.75")])
    assert Q("7777.36") < dj[0] < dj[1] < Q("7777.46")
    assert max(map(abs, ddj)) < 30000
    show("wall difference", diff[0])
    show("wall derivative", dj)
    k = Q("1.005")
    h = Q(".005")
    eps = Q("1e-7")
    assert k**5*(third[0][1]+fourth[0][1]) < 48000
    assert 15000*h*h+63*48000*h**3/6 < Q(".44")
    assert (48000+Q(".004"))/(1-eps)**12 < 49000
    assert (12*49000+8000)/(1-eps) < 10**6
    assert (Q(".04")+25*h+Q(".44")+Q(".004")+Q(".007")+1+Q(".1")) < 2
    assert VOLUME*(Q(".008")*Q("8.3e-9"))**2/2 < 1
    assert Q(".432")*(Q("1.008")**2-1) < Q(".007")
    scale = X**2*Q(".04")**2/(2*VOLUME)
    length = Z/2
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        m3 = VOLUME*(s2**2+(ell*DY)**2)/2
        m4 = VOLUME*(s1**2+(ell*DX)**2)/2
        H = 2*q/(3*Z*X**2*U**2)
        wall = 2*VOLUME*H
        assert Q(".431") < m4 < Q(".432")
        assert max(abs(m3-m4-j+wall) for j in diff[0]) < Q(".04")
        assert max(abs(j-wall) for j in dj) < 25
        assert Q("1.0034")*(1-Q("1e-60"))**2/(1+Q("4.2e-10"))**2/(1+eps) > Q("1.00339")
        assert k*(1+Q("1e-60"))**2/(1-Q("4.2e-10"))**2/(1-eps) < Q("1.00501")
        assert wall*Q("1.00501")/(1-eps) < 8000
        assert wall*Q(".00339")-2 > 24 and wall*Q(".00501")+2 < 42
        assert length**2*H*Q("1.00501")/4 < Q("2.2e-14")
    assert scale*24-Q("2.2e-14") > Q("1.2e-10")
    assert scale*42+Q("2.2e-14") < Q("2.2e-10")
    assert scale*1008000+8000*length**2/(8*VOLUME) < Q("5.2e-6")
    assert Q("5.2e-6")*Q("2.2e-10") < Q("1.2e-15")
    assert VOLUME*Q("2.2e-11")**2/2/(1-eps) < Q(".11")
    for e, threshold in ((eps, 43), (Q("2.2e-10"), 49)):
        gap = (Q("15488.77")+23290*Q(".0036")-2*28775000*e-Q(".12")
               -(15501+3673*h+128000*h*h+Q(".002"))/(1-e)**12)
        assert gap > threshold
        print("after wall response, fourth deficit above", float(gap))


def coupled():
    T, L = Q(".04")*X, Z/2
    A = T*T/VOLUME
    assert A < Q("1.006e-11") and 2*PI*T/max(U, V) > 2000
    assert Q(".10")*X/(4*(PI+Q("1e-29"))) > 13000
    assert Q("1.28e-13")*X**2/(8*PI**2*13000)+Q("1.2e-18")*X**2/48 < Q("5e-7")
    assert Q(".362")*Q(".04")**2 < Q(".00058")
    assert 2*PI*Q(".99")*Q(".2099")*X/Y > 265
    assert 2*100*81*10**15/Q("2.71")**257 < Q("1e-90")
    assert Q(".00058")/T < Q("9e-9")
    assert 40 < (Q("15488.77")+23290*Q(".00339")-15523)/Q("1.005")
    assert Q("15488.781")+23291*Q(".00501")+1+12*Q("1.005")**2-15500 < 130
    assert 15501+3673*Q(".005")+128000*Q(".005")**2+Q(".002") < 15523
    assert 3600-128000*Q(".005") > 0

    d, a, e, h = map(Q, ("1e-6", ".00501", ".0052", "7e-6"))
    assert (1+a)/(1-d)-1+2*h+h*h < e
    assert (31105+15501)/((1-a)**5*(1-e)**7*(1-d)) < 50000
    den = Q("6.5")*Q("1.006")/(1-e)
    assert 50000*(1+den) < 500000 and 50000*(Q("4.5")/(1-a)+den) < 10**6
    assert VOLUME*Q("9e-9")**2*2/(1-a)**2/(1-2*d) < 10**5
    assert (4*28775000/(1-2*d)+8000+500000)/(1-a)+10**5 < 120000000
    assert (8000+500000)/(1-a)+10**5 < 10**6
    C = Q("8.1e-8")
    assert (2*T*T/L+L/2)*L*Q("8.66e-18")*(1+a)**2/(1-a)/(1-d) < C
    assert (4*d+d*d)/(1-d) < Q("4.1e-6")
    cr = Q("3.2")*(10**6*A+C+2*d)
    c = 2*cr+Q("3.2")*(120000000*A+C+2*d+2*Q(".00030")+2*Q("4.1e-6"))+Q("1e-68")
    assert cr < Q(".00004") and c < Q(".006")

    P, F0 = A/2, Q("2.2e-14")
    assert Q("5.026e-12") < P < Q("5.027e-12")
    assert 7804*A+C < Q("1.6e-7") and 260*A < Q("2.62e-9")
    for x, B, bound in ((42*P+F0, Q("1.6e-7"), Q("6.2e-9")),
                        (260*P, Q("2.62e-9"), Q("3.5e-9"))):
        assert bound > x and (bound-x)**2 > x*B+x*x/2
    first, err, er = map(Q, ("1.6e-8", "1e-10", "6.5e-13"))
    assert 2*Q("6.2e-9")+Q("3.5e-9")+Q("1e-55") < first < (1-c)*d
    assert Q("1e-55")+Q(".006")*first/(1-Q(".006")) < err
    assert Q("1e-55")+Q(".00004")*first/(1-Q(".006")) < er
    assert 40*P-err/2 > Q("1.5e-10") and 64*P-F0-err/2 > Q("2.7e-10")
    assert 24*P-F0-er > Q("1.19e-10") and 172*P+F0+err/2 < Q("1e-9")
    print("ratio and pair contraction bounds", float(cr), float(c))


def projected_gauge():
    T, L = X/25, Z/2
    A = T*T/VOLUME
    P, e = A/2, Q("2.2e-14")+Q("7e-13")
    inner = 24*P*(1-Q(2, 40)**2)-e
    outer = 42*P*(1-Q(39, 40)**2)+e
    assert inner > Q("1.19e-10") and outer < Q("1.13e-11")
    gap = ((Q("1.19e-10")-Q("1.13e-11"))*(1-Q("1e-9"))-Q("2e-88"))/(1+Q("4.2e-10"))
    assert gap > Q("1.06e-10") > 2*Q("1.01")*Q("5.2e-11")
    d, a, B, Dt = map(Q, ("1e-6", ".00501", "4.4e-6", "4.3"))
    D = 1+a+B
    assert 1/(1-a)/(1-d)-1 < Q(".0051")
    assert 4*max(Q("1.01"), Q("1.006")*D)/(1-4*Q(".0051")) < Dt
    assert Dt*(42*P+e)+Q("1e-86") < Q("1e-9")
    square = D**2+2*B**2/(1-d)
    lip = 2*D*Dt+(4*B*Dt+2*B**2)/(1-d)
    C = Q("8.2e-7")
    assert (2*T*T/L+L/2)*L*Q("8.66e-18")/(1-a)/(1-d)*(square+lip) < C
    cr = Q("3.2")*(10**6*A+C+2*d)
    c = 2*cr+Q("3.2")*(120000000*A+C+2*d+2*Q(".00030")+2*Q("4.1e-6"))+Q("1e-68")
    assert cr < Q(".000042") and c < Q(".006")
    assert Q("1e-55")+Q(".000042")*Q("1.6e-8")/(1-Q(".006")) < Q("7e-13")
    print("wall current gap and new contraction bounds", float(gap), float(cr), float(c))


def absolute_normal():
    T, k, f = X/25, Q("1.005"), Q(".00501")
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell, a = 8*q/(U*V*F*Z), 4*F/(X*Y)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        s3 = q*79966/(X*Y*F*Z)-ell*DX*DY
        mv = VOLUME*ell**2*(1+SHEAR**2)/2
        m3, m4, m5 = [VOLUME*x/2 for x in
                       (s2*s2+(ell*DY)**2, s1*s1+(ell*DX)**2, s3*s3)]
        d = mv+m3-VOLUME*a*ell/2
        h = (mv+m3+m4+m5+VOLUME*(a*a-2*a*ell)/2)/2
        assert Q("23290.78") < d < Q("23290.80")
        assert Q("15552.0470") < d-h < Q("15552.0471")
        assert Q("3900.78893") < VOLUME*2*q/(3*Z*X**2*U**2) < 3901
        assert 28774000 < mv < 28775000 and 0 < m3*f**2+m4*(1+f)**2 < 1
        assert 28750000 < VOLUME*(a-f*abs(a-ell))**2/2+(1-f)**2*m5
        assert VOLUME*((a+f*abs(a-ell))**2+(f*ell*SHEAR)**2)/2+(1+f)**2*m5 < 28753000
        assert 0 < d-2*h*(1+f) < d-2*h*(1-f) < 7900
    assert Q("11627.8047")+Q("11662.99")-Q("23290.78") < Q(".02")
    b = Q(".005")
    assert Q("9177.61")-18079*b-187138*b**2/2-1110475*b**3/6-265000000*b**4/24 > 9000
    assert Q("15552.0471")-Q("3900.78893")-Q("11627.8042") < Q("23.454")
    assert Q(".02")-9000*Q(".0034") < -30*k*k
    assert Q("23.454")+Q(".02")*Q(".0034")-4500*Q(".0034")**2/k**2 < Q("23.403")
    assert 1-(2*Q(22, 7)*Q(".0401"))**2/2 > Q(".95")
    assert (Q("1.28e-13")*X**2/(8*PI**2*Q(".95")*13000**2)
            +Q("1.2e-18")*X**2/48 < Q("7.1e-8"))

    p, r, e = map(Q, ("2e-9", "2.2e-10", "6e-9"))
    assert 40000*p+4000*r+3*10**7*e**2/(1-e) < Q(".00009")
    assert 7900*Q("7.1e-8") < Q(".00057")
    assert 60*12000*Q("7e-6")**2/2 < Q(".00003")
    b = p+Q("5.5")*(p+r)
    assert k*(Q(".00003")+12001*b/(1-b)) < Q(".00025")
    assert 3901*k*k*((r+2*p+Q("3.1e-9"))/(1-Q("1e-8"))+Q("1e-17")) < Q(".00004")
    assert VOLUME*Q("8.1e-9")*Q("9e-9")**2/(4*(1-p)) < Q(".00009")
    assert 20*VOLUME*Q("1.62e-8")**2/T**2*k/(1-e)/4 < Q(".00014")
    assert 24*p/(1-p) < Q("1e-7")
    assert sum(map(Q, (".00009", ".00057", ".00025", ".00004", ".00009", ".00014",
                       "1e-60", "1e-7"))) < Q(".0016")
    assert Q(".18065")*(Q(".038")**2-Q(".006")**2) > Q(".000254")
    assert 30*Q(".000254")-2*Q(".0016") > Q(".0044")
    assert 44 < (Q("15488.77")+23290*Q(".00339")-15523)/k
    assert Q("15488.781")+23291*f+1+12*k**2-15500 < 119
    P = T*T/(2*VOLUME)
    err = Q("2.2e-14")+Q("1e-10")
    assert 280*P+err < p and 42*P+Q("2.2e-14")+Q("7e-13") < r
    assert Q("1.6e-8")/(1-Q(".006")) < Q("1.62e-8")
    inner = (112*P*(1-Q(6, 40)**2)-err)/k**2
    outer = 280*P*(1-Q(40**3-38**3, 3*2*40**2))+err
    assert inner > Q("4.458e-10") and outer < Q("1.693e-10")
    gap = Q(".0044")+28760000*(Q("4.458e-10")-Q("1.693e-10"))
    assert gap > Q(".0123") > 28760000*Q("4e-10")
    assert (Q("23.403")+Q(".0016")-28760000*Q("4.458e-10"))/2 < Q("11.696")
    print("central and outer weighted product, joint curvature gap above",
          float(inner), float(outer), float(gap))


def transported_normal():
    T = X/25
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        assert min(2*q/(3*X*V*W*Z)-ell*SHEAR*DX,
                   q*79966/(X*Y*F*Z)-ell*DX*DY) > Q("4e-11")
    assert 3*10**10*Q("7e-6")*Q("1e-90")/T/Q("4e-11") < Q("1e-65")
    P = T**2/(2*VOLUME)
    lo, hi = Q("3.412e-10"), Q("1.298e-10")
    assert 88*P*(1-Q(2, 40)**2)-Q("1e-10") > lo
    assert 238*P*(1-Q(395, 400)**2)+Q("1e-10") < hi
    for tol, target in ((Q("1e-65"), Q("2.1e-10")), (Q("1.01e-10"), 0)):
        assert (1+lo)*(1-tol)-(1+tol)/(1-hi) > target
    assert Q("1.28e-13")*X**2/(8*PI**2*Q(".95")*13000**2) < Q("2.86e-11")
    assert 23290*X**2/VOLUME*Q(".00339")*(Q(".038")**2-Q(".006")**2) > Q("6.984e-10")
    assert Q(".181")*Q(".04")**2 < Q(".00029")
    price = (Q("6.984e-10")/Q("1.005")-Q("7.1e-8")*Q(".00029")
             -2*Q("2.86e-11")-Q("2e-14"))
    assert price > Q("6.16e-10")
    assert (Q("6.16e-10")-Q("2e-16"))/Q("1.005")**2-2*Q(".00029")*Q("4e-9") > Q("6.05e-10")
    assert Q("1.2770e-13")*X**2/96+Q("7.1e-8") < Q(".0038")
    b = Q(".0038")
    assert Q("9177.66")+18079*b+187138*b**2/2+1110475*b**3/6+265000000*b**4/24 < 9300
    assert Q("23290.80")-Q("11627.8042")-Q("11662.98") < Q(".02")
    assert Q(".02")+9300*(1+b)*b < 36
    gap = 28760000*Q("6.05e-10")-36*Q(".00029")-2*Q(".0016")
    assert gap > Q(".0037") > 28760000*Q("1.28e-10")
    print("transported ratio, curvature gap above", float(price), float(gap))


def relative_field():
    T, L = X/25, Z/2
    a = 4*F/(X*Y)
    h = Q("7e-6")
    assert a*T < Q(".02404") and (1+a*T+h)*(1+h) < Q("1.025")
    assert Q("1.025")**2/(1-Q(".00501"))**2/(1-Q("1e-6")) < Q("1.062")
    assert Q("5.4")/(1-Q("5.4")*Q(".062")) < Q("8.2")
    assert (Q("3.59e-7")+Q("9e-9"))*Q("1.025") < Q("3.9e-7")
    assert Q("8.2")*Q("1.062")*Q("4e-7") < Q("3.6e-6")
    f = Q(".00381")
    osc = 23291*X*X/VOLUME*f*Q(".04")**2+2*Q("2.86e-11")+Q("7.1e-8")*Q(".00029")
    assert osc < Q("1.1e-9")
    for pi in (PI, PI+Q("1e-29")):
        q = (2*pi)**3
        ell = 8*q/(U*V*F*Z)
        s1 = 2*q/(3*X*V*W*Z)-ell*SHEAR*DX
        s2 = 2*q/(3*Y*U*W*Z)+ell*SHEAR*DY
        s3 = q*79966/(X*Y*F*Z)-ell*DX*DY
        assert s1**2+s3**2+(ell*DX)**2 < Q("5.84e-9")**2
        assert (1+Q("7.1e-8"))*T*f*(ell*DY*s1+abs(ell*SHEAR)*s3+s2*ell*DX) < Q("3.24e-16")
    assert Q("1.1e-9")*Q("5.84e-9")+Q("1e-90") < Q("7e-18")
    sig = Q("3.24e-16")
    init = sig+Q("8.2")*(Q("7e-18")+Q(".062")*sig)
    assert init < Q("6e-16")
    assert 2*Q("1.00501")*Q("8.66e-18")*L**2/3 < Q("6e-14")
    assert 322*T*T/(2*VOLUME)+Q("4.4e-14") < Q("1.8e-9")
    assert (1+f)*Q("5.84e-9")*Q("1.81e-9")*Q("1.025") < Q("1.2e-17")
    first = init+Q("8.2")*Q("1.2e-17")+Q("3.6e-6")*Q("1.2e-13")
    assert first < Q("6.6e-16")
    print("full relative Maxwell error costs", float(init), float(first))


def joint_field():
    T, d = X/25, Q("1e-6")
    A = T*T/VOLUME
    assert 1/(1-Q(".00501"))**2/(1-2*d) < Q("1.011")
    assert Q("1.025")*(Q("6e-16")+Q("3.6e-6")*d) < Q("4e-12")
    assert 2*(Q("7802.02")+(1+Q(".00381"))**2*Q(".432"))/VOLUME < Q("6e-9")**2
    am, ap, G = Q("8e-9"), Q("8e-7"), Q("3.84")*T*T
    for j, b, price in ((1, Q("6e-9"), am), (2, Q("3.7e-7"), ap)):
        assert Q("1.011")*Q("1.025")*j*(b+Q("4e-12")) < price
    assert Q("3.6e-6")+2*Q("4e-12") < Q("3.61e-6")
    cr = Q(".000042")+G*am*Q("3.61e-6")
    c = Q(".006")+G*(2*am+ap)*Q("3.61e-6")
    assert cr < Q(".00055") and c < Q(".058")
    b, a, C = Q("1.6e-8"), Q("1.8e-9"), Q("8.2e-7")
    er = Q("1e-55")+Q("3.2")*((10**6*A+C)*a+b*b)
    e = 2*er+Q("3.2")*((120000000*A+C)*a+(b+Q(".00060")+2*Q("4.1e-6"))*b)+Q("1e-68")
    assert er < Q("6.4e-14") and e < Q("3.83e-11")
    rdef = Q("6.4e-14")+G*am*Q("6.6e-16")
    defect = Q("3.83e-11")+G*(2*am+ap)*Q("6.6e-16")
    assert rdef < Q("1.56e-13") and defect < Q("4.77e-11")
    assert b+defect+c*(d+b) < d
    err = Q("5.2e-11")
    assert Q("4.77e-11")/(1-Q(".058")) < err
    assert Q("1.56e-13")+Q(".00055")*err < Q("2e-13")
    assert Q("6.6e-16")+Q("3.6e-6")*err < Q("9e-16")
    print("joint-field contraction, pair and ratio defects", float(c), float(defect), float(rdef))


def relaxed_normal():
    assert Q("1.062")*Q("4e-9")/(1-Q("4e-9")) < Q("4.4e-9")
    assert ((Q("1.063")*Q("2.1e-9")+Q("4.4e-9"))*Q("3.9e-7")
            +Q("1e-60") < Q("4e-15"))
    assert (Q("1e-7")*Q("5.84e-9")+Q("1.004")*(Q("7e-6")*Q("5.84e-9")
            +Q(".02404")*Q("3.6e-7")*DX)+Q("1e-60") < Q("5.5e-14"))
    assert Q("4e-15")+Q("1.063")*Q("5.5e-14") < Q("6.5e-14")
    assert Q("1.1e-9")+Q("1.001")*Q("4e-9")/(1-Q("4e-9")) < Q("5.3e-9")
    assert VOLUME*Q("5.3e-9")*Q("5.84e-9")**2/2 < Q(".000042")
    assert Q("4.4e-9")/(1-Q(".063"))*(Q("3.9e-7")+Q("6e-16"))+Q("6e-16") < Q("2.5e-15")
    assert Q("4.48")**2 > 20
    for b, price in ((Q("5e-13"), Q(".00075")), (Q("2.5e-15"), Q(".00005"))):
        loss = Q(".000042")+VOLUME/2*Q("6.5e-14")*Q("4.48")*b+VOLUME/4*22*b*b
        assert loss < price
        print("relaxed magnetic price below", float(loss), "for rms", float(b))


def ward_moments(order=2):
    """Flat half-class moments aligned with the wall normal in II."""
    sums = [0]*(1+order)
    count = 0
    axes = [axis(length, 1) for length in (U, V, Z)]
    for n in range(1, 2*ceil((RADIUS+1)/W)+2, 2):
        for m in range(-80, 81):
            if (m-n) % 12:
                continue
            ts = floor(SCALE * ((F*m/12 + SHEAR*W*n/2)**2+(W*n/2)**2))
            if ts >= CUTOFF:
                continue
            for u, _ in axes[0]:
                if ts+u >= CUTOFF:
                    break
                for v, _ in axes[1]:
                    t = ts+u+v
                    if t >= CUTOFF:
                        break
                    for z, _ in axes[2]:
                        p = t+z
                        if p >= CUTOFF:
                            break
                        count += 16
                        w = UNIT*SCALE**6*z//(p**6*isqrt(SCALE*p))
                        sums[0] += 16*(w*u//p)
                        for i in range(1, order+1):
                            sums[i] += 16*w
                            w = w*z//p
    tail = Q(11, 6*RADIUS**6)*prod(Q(1, RADIUS)+2/length for length in (U, V, F, W, Z))
    tol = Q(1, 10**10)
    factor = 483840*PI**3*VOLUME
    return [(factor*Q(t, UNIT)*(1-tol),
             factor*(Q(t+order*count, UNIT)+tail)*(1+tol)) for t in sums]


def normal_ward():
    values = ward_moments(26)
    normal_jets(values)
    r3, r5 = [(13*a/values[1][1], 13*b/values[1][0]) for a,b in (values[0], values[2])]
    assert Q("3.16497") < r3[0] < r3[1] < Q("3.16499")
    assert Q("3.59777") < r5[0] < r5[1] < Q("3.59779")
    show("normal mixed moment", r3)
    show("normal self moment", r5)
    for pair, lower, upper in ((linear(values, [143, -22]), 40610, 40612),
                               (linear(values[1:], [-33, 143]), 20838, 20839)):
        show("separated Hessian", pair)
        assert lower < pair[0] <= pair[1] < upper
    h = Q("7e-6")
    assert 1-2*h > Q(".99998") and Q("1.005")*Q("1.000003")+2*h+h*h < Q("1.00503")
    for bounds, lo, hi in ((r3, "3.05", "3.30"), (r5, "3.46", "3.75")):
        assert bounds[0]*Q("1.00339")*Q(".99998")**7/Q("1.00503")**8 > Q(lo)
        assert bounds[1]*Q("1.00501")*Q("1.00503")**7/Q(".99998")**8 < Q(hi)
    assert (Q("3.05")-2-Q(".19"))/Q(".75") > Q("1.14")
    assert (Q("3.30")-2+Q(".19"))/Q(".46") < Q("3.24")


def normal_jets(values):
    """A(1-R²) = F''(R)/R, with M_1 through M_26."""
    from math import comb
    m = values[1:]
    N = len(m)-1
    assert N == 25
    a = []
    c = Q(1)
    for k in range(N):
        c *= Q(11+2*k, 2*(k+1))
        a.append(linear([linear(m[k:k+2], [-4*k-6, 4*k+26])], [(k+1)*c]))
    c *= Q(11+2*N, 2*(N+1))
    def tail(d, j):
        ratio = d*Q(2*N+13, 2*(N+1-j))*Q(4*N+30, 4*N+26)
        assert 0 <= ratio < 1
        return ((N+1)*c*(4*N+26)*m[-1][1]*prod(range(N-j+1, N+1))
                *d**(N-j)/(1-ratio))

    def jet(r, i):
        s = 1-r*r
        def dj(j):
            t = tail(abs(s), j)
            lo, hi = linear(a[j:], [s**(k-j)*prod(range(k-j+1, k+1))
                                     for k in range(j, N)])
            return lo-t, hi+t
        if i == 2:
            return linear([dj(0)], [r])
        if i == 3:
            return linear([dj(0), dj(1)], [1, -2*r*r])
        assert i == 4
        return linear([dj(1), dj(2)], [-6*r, 4*r**3])

    for r, i, lo, hi in (("1", 3, 116448, 116450), ("1", 4, -766422, -766394),
                         (".874958", 2, -1, 0), (".874962", 2, 0, 1),
                         (".875", 2, "8.44", "9.03"), (".875", 3, 217168, 217180),
                         (".875", 4, -775624, -775372), ("1.2", 3, 1577, 1904),
                         (".86", 2, -3336, -3334)):
        bounds = jet(Q(r), i)
        show(f"normal order {i} at {r}", bounds)
        assert Q(lo) < bounds[0] <= bounds[1] < Q(hi)
    for v, w, z, price in ((Q(20839), 116448, 766394, Q(".00163")),
                            (Q("9.03"), 217168, 775372, 32000000)):
        assert (w*w/v+z)/(2*v*v) > price
    H = [linear(a[k+1:k+3], [-(4*k+6)*(k+1), 4*(k+1)*(k+2)]) for k in range(N-1)]
    n = len(H)-1
    for h, end in ((Q("-.44"), Q("1.2")), (Q(".36"), Q(".8"))):
        t = 6*tail(abs(h), 1)+4*(1+abs(h))*tail(abs(h), 2)
        # Upper Bernstein coefficients for H(ht) including the omitted series.
        upper = [linear(H[:i+1], [h**j*Q(comb(i, j), comb(n, j))
                                  for j in range(i+1)])[1]+t for i in range(n+1)]
        assert max(upper) < (-300000 if h < 0 else -608000)
        # Multiply by the lower chord of sqrt(1-ht).
        chord = [Q(n+1-i, n+1)*x+Q(i, n+1)*end*y
                 for i, (x, y) in enumerate(zip(upper+[0], [0]+upper))]
        print("fourth derivative below", float(max(chord)))
        assert max(chord) < -360000
    assert 360000*Q(".1")**4/16 == Q("2.25")
    assert 3334*Q(".03")**2/4 > Q(".75")


if __name__ == "__main__":
    magnetic()
    wind()
    band()
    bend()
    check_drift()
    joint_trace()
    horizontal()
    density()
    longitudinal()
    opposite()
    transport()
    short_difference()
    wall_solution()
    coupled()
    projected_gauge()
    absolute_normal()
    transported_normal()
    relative_field()
    joint_field()
    relaxed_normal()
    normal_ward()
