"""Compact translated scalar trace in The Compact Charged State, II.

Run python3 -B check_scalar_image.py.  Exact bounds except printed summaries.
Use after check_full_array.py, which encloses the two full displacement moments.
"""
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, isqrt, prod

from check_full_array import EPS, PI_HI
from check_vertical_shape import exp_upper
from winding_pressure import F, PI, U, V, VOLUME, SHEAR, W, X, Y, Z


def root(n, up=True):
    """Round a positive square root at 18 decimal places."""
    n = Q(n)
    return Q(isqrt(n.numerator*10**36//n.denominator)+int(up), 10**18)


def gamma_ratio(n):
    """Upper bound Gamma((11-n)/2)/Gamma(11/2) for -2 <= n <= 7."""
    assert -2 <= n <= 7
    twice = 11-n
    if twice % 2:
        return Q(prod(range(1,twice,2)),945)*Q(2)**(n//2)
    return Q(prod(range(1,twice//2))*32,945)/root(PI,False)


def check_matrix():
    e = EPS
    k, h = Q(".987"), Q("1.005")
    g = exp_upper(5*e)
    alpha, beta = Q(".985"), Q("1.015")
    assert k/g > alpha and h*g < beta
    assert alpha**3*Q("1.05") > 1 and 1/alpha<Q("1.016")
    assert beta*alpha<1
    assert 1/beta>Q(".985")
    assert Q(".167") > exp_upper(e)/6
    assert exp_upper(4*e)*(2+8*h*exp_upper(e))*Q("1.016") < Q("10.3")
    assert Q("1.016")*Q("10.3")<Q("10.5")
    assert 2*(exp_upper(e)-1+h*9*e+Q(".013")+h*(1+9*e)*(exp_upper(2*e)-1)) < Q(".028")
    assert (Q(".028")*4+(4+8*h*(1+9*e))*g)*Q("1.016") < 13
    # Vertical B = 2I + 2K S plus a pointwise error.
    vert = 2*(exp_upper(4*e)-1)+8*h*(g-1)
    assert vert < 49*e
    assert (4+8*k*(1-9*e)-2*vert)/beta-4*Q(".028")/alpha > 11
    a1 = h*(exp_upper(2*e)-1+root(2)*exp_upper(2*e)*(exp_upper(3*e)-1))
    b1 = 2*(exp_upper(e)-1+h*(1+9*e)*(exp_upper(2*e)-1))+root(2)*vert
    assert a1<Q("6.4")*e and b1<75*e
    assert Q("2.718")<sum(Q(1,prod(range(1,i+1))) for i in range(9))
    small = Q("20.6")+Q("82.4")*Q("1.2")+Q("2.8")*Q("6.86")
    large = Q("31.6")+Q("39.8")*2/Q("2.718")+Q("41.2")*16/Q("2.718")**2
    assert max(small,large)*Q("1.05")*Q("1.016")<165
    print("Variation errors in ppm", float(a1/e), float(b1/e))


def check_kinetic():
    # Coefficients of the second and third derivative polynomials.
    h = Q("1.016")
    p2 = [Q(12), 8*h, h*h]
    p3 = [Q("6.5")*c for c in p2]+[Q(0)]
    for i,c in enumerate(p2):
        p3[i+1] += Q("10.5")*c
    # 2(3+hx)(3+2hx) + (6+6hx)
    for i,c in enumerate((24,24*h,4*h*h)):
        p3[i] += Q("10.3")*c

    def evaluate(poly, offset):
        k = Q(".985")
        assert Q("1.008")**2*k>1
        return sum(Q("1.05")*Q("1.008")*c
                   *(Q(2,9) if i+offset==-1 else prod(Q(11,2)+l for l in range(i+offset)))
                   /k**(5+i+offset) for i,c in enumerate(poly))

    assert evaluate(p2,0)<109 and evaluate(p2,-1)<19
    assert evaluate(p3,0)<12250 and evaluate(p3,-1)<1890

    def bound(m0,m1,a,b):
        weight = m0*11630
        variance = weight*(Q("1.51")*EPS)**2+m1*Q(426000000,4)*Q(".167")*Q("2.31e-15")
        return h*(a*EPS*root(weight)+b*root(variance))

    u = bound(12250,1890,Q("6.4"),1)
    v = bound(109,19,Q("6.4"),1)
    w = bound(109,19,75,8)
    loss = u*u/2+v*w
    assert loss < Q(".0058")
    print("Averaging the scalar potential below", float(loss))


def check_holonomy():
    R = 1600
    unit = 10**46
    lengths = U,V,Z
    axes = [[(d*i/2)**2 for i in range(1, ceil(2*R/d)+1, 2)] for d in lengths]
    numbers = {n:0 for n in range(4,12)}
    for a,b,c in product(*axes):
        d = a+b+c
        if d>=R**2:
            continue
        lo = root(d,False)
        for n in numbers:
            value = 8*unit/lo**n
            numbers[n] += ceil(value)
    fac = 483840*PI_HI**3*VOLUME
    tail = prod(Q(1,R)+2/d for d in lengths)
    moments = {n:fac*(Q(total,unit)+Q(n,n-3)*Q(R)**(3-n)*tail)
               for n,total in numbers.items()}
    for n,ceiling in zip(range(7,12),(36821000000000,240871000000,1597160000,10665100,71494)):
        assert moments[n]<ceiling
    print("Base periods", [float(u) for u in moments.values()])

    c = root(8*PI_HI/Q(".98"))
    factors = (1,c*(1/F+1/W),c*c/(F*W))
    # J(p,f) for t^p |h|^(2f), with unscaled h in the Gaussian.
    def J(p,f):
        return sum(m*gamma_ratio(2*p+i)*Q(2)**(-2*p-i)*moments[11-2*p-i-2*f]
                   for i,m in enumerate(factors))
    area, single, drift = J(1,0), J(0,0), J(-1,1)
    assert area<323000000 and single<234000 and drift<4782000
    twist=4*F/(X*Y)
    assert twist < Q("3.573e-7")
    # density exp(2.5 e), Brownian and drift factors exp(2e),
    # exponent on the lower horizontal length at most 6.5e
    cost = Q(165,8)*exp_upper(11*EPS)*(Q("3.573e-7")**2*323000000/3
                                    +(7*EPS)**2*(2*234000+4782000))
    assert cost < Q(".0056")
    assert Q(".0165")-Q(".0056")-Q(".0058")==Q(".0051")
    print("Holonomy moments",float(area),float(single),float(drift),"price",float(cost))
    return moments


def check_long():
    # Horizontal short labels and the two vertical labels at arbitrary shifts.
    assert X > Y
    assert Q("1.05")*max(Q("6.5"),2*Q("10.3")/Q("2.718")) < 9
    small = root(4*PI_HI*exp_upper(EPS))
    large = root(8*PI_HI/Q(".98"))
    poly = [Q(1)]
    for n in (small/U,small/V,small/Z,large/F,large/W):
        poly = [a+n*b for a,b in zip(poly+[0],[0]+poly)]
    tail = sum(c*gamma_ratio(i)*Q(2)**(-i)*Y**(i-11)*8*(1+Q(1,9-i))
               for i,c in enumerate(poly))
    loss = 9*483840*PI_HI**3*VOLUME*exp_upper(8*EPS)*tail
    assert loss<Q(".000006")
    assert Q(".0051")-Q(".000006")==Q(".005094")
    print("All long images below", float(loss))


def check_contours(moments=None):
    """Polarized trace estimates for every horizontal principal matrix in the box."""
    assert 2+8*Q("1.005")+49*EPS < Q("10.1")

    def contour(r, w=0, u=0, long=False, cosine=None):
        sig = 1/exp_upper(Q(5,2)*r)
        if cosine is not None:
            rho = Q(5,2)*r
            sig = (1-rho*rho/2)/exp_upper(rho*cosine)
        a = sig/(1+u)
        b = Q(".985")*sig
        c = b - w*w*(1+1/u)/sig if u else b
        assert c>0 and (u or not w)
        coeff = Q("6.03") if moments and not long else Q("10.1")
        multiplier = root(sig**-7)/b**2/c*(coeff/c+Q(".056")/b)
        sides = [root(4*PI_HI*c)/d for d in (F,W)]
        if long:
            sides.extend(root(4*PI_HI/a)/d for d in (U,V,Z))
        poly = [Q(1)]
        for n in sides:
            poly = [x+n*y for x,y in zip(poly+[0],[0]+poly)]
        if moments and not long:
            poly = helix_poly(c)
        def term(i):
            if long:
                mass = 483840*PI_HI**3*VOLUME*Y**(i-11)*8*(1+Q(1,9-i))
            elif moments:
                mass = moments[11-i]
            else:
                mass = (71494,10665100,1597160000)[i]
            return gamma_ratio(i)*Q(2)**(-i)*mass*root(a**(i-11))
        return multiplier*sum(d*term(i) for i,d in enumerate(poly))

    z,w = Q(".06"),Q(".116")
    second = contour(z)*(EPS/z)**2/(1-EPS/z)
    mixed = contour(z/2,w,Q(".1"))*EPS/(z/2-EPS)*(7*EPS)/(w-7*EPS)
    tail = contour(EPS,long=True)
    print("Base, mixed, long prices",float(second),float(mixed),float(tail))
    assert second<Q(".00346") and mixed<Q(".02243") and tail<Q(".000006")

    def circular(r,w=0,u=0):
        # Upper Taylor bound for cosine at the lower endpoint of each arc.
        grid = [PI*i/32 for i in range(16)]
        upper = [1-x*x/2+x**4/24 for x in grid]
        return sum(contour(r,w,u,cosine=v) for v in upper)/16

    second = circular(z)*(EPS/z)**2/(1-EPS/z)
    z1, w1 = Q(".034"), Q(".135")
    disk = 7*EPS*PI_HI/4/w1
    mixed = circular(z1,w1,Q(".1"))*EPS/(z1-EPS)*disk/(1-disk)
    assert second<Q(".002446") and mixed<Q(".013223")
    assert second+mixed<Q(".01567")
    if moments:
        assert second+mixed < Q(".004317")
    print("Sector and strip estimates",float(second),float(mixed),float(second+mixed))


def check_insertion(moments,helix=False):
    """Lipschitz-free comparison at a strain insertion, II §§340-341."""
    rate, mid, rad = Q(".985"), Q(".996"), Q(".01")
    assert Q(".987")/exp_upper(5*EPS) > mid-rad > rate
    assert Q("1.005")*exp_upper(5*EPS) < mid+rad
    assert 2*Q("1.005")*(exp_upper(5*EPS)-1)+Q("3.02")*EPS < 14*EPS
    assert 2*49+8*Q("3.02") < 123
    assert Q("3.4e-8")**2 > Q("2.31e-15")/2
    assert moments[6]<5800000000000000
    c = root(4*PI_HI*rate)
    poly = (1,c*(1/F+1/W),c*c/(F*W))

    if helix:
        poly = helix_poly(rate)

    def integral(j):
        # The extra factor is t^(j/2).
        return sum(d*gamma_ratio(i+j)*Q(2)**(-i-j)*moments[11-i-j]
                   for i,d in enumerate(poly))/rate**3

    def p_moment(j):
        if j<2:
            return rate**-j
        q = Q(2,j+1)
        return q**-2*((j-1)/(Q("2.718")*(1-q)))**(j-1)/rate**j

    def moment(n,m,has_w=False):
        # D^n * Q^m, optionally times B = .028*t|k|^2+10.1*Q.
        def mon(i,j):
            return prod(range(1,i+2))*p_moment(j)/rate**i
        if has_w:
            coeff = Q("6.03") if helix else Q("10.1")
            return Q(".028")*moment(n+1,m)+(coeff-Q(".028"))*moment(n,m+1)
        return sum(comb(n,i)*mon(i,n-i+m) for i in range(n+1))

    omega = Q("3.4e-8")
    twist = Q("3.573e-7")**2
    def a(m):
        return 14*EPS*integral(2*m)+omega*integral(2*m+1)
    def b(m):
        return 123*EPS*integral(2*m)+8*omega*integral(2*m+1)

    outside = a(0)*moment(1,0,True)
    mass = Q("1.015")*(b(0)*moment(2,0)+a(0)*moment(2,0,True))
    def gradient(m):
        return 9*PI_HI*(b(m)*(moment(1,m)+rad*moment(2,m))
                        +a(m)*(2*moment(1,m,True)+rad*moment(2,m,True)))
    prefactor = Q(5,2)*EPS
    loss = prefactor*(outside+mass+gradient(0)+twist*gradient(1))
    mag = EPS*twist*integral(2)*moment(0,1,True)*Q(10,6)
    assert prefactor*outside < Q(".0003362") and prefactor*mass < Q(".0027166")
    assert prefactor*gradient(0) < Q(".0251529") and prefactor*twist*gradient(1) < Q("1.3e-11")
    assert loss < Q(".02821") and mag < Q(".000000002")
    # Keep the local zero-connection response in the signed comparison.
    remainder = Q(".832")*Q(".00342")+Q(".00191")+Q(".0005")
    assert remainder < Q(".0053")
    assert Q("5.01")*13100*15000*EPS**2/2 < Q(".0005")
    direct = Q(".1053")+Q(".0069")-Q(".0053")
    total = sum(map(Q,(".000006",".02589",".02821",".000000002",".0005",".0058",".0056")))
    assert direct-total > Q(".0408")
    if not helix:
        print("Variable base total price",float(total),"gap above",float(direct-total))
    print("Strain insertion pieces", [float(prefactor*x) for x in
                                      (outside,mass,gradient(0),twist*gradient(1))])
    print("Freezing loss",float(loss),"uniform magnetic price",float(mag))

    def joint(m):
        # Integrated coefficient pi*(4.5+3.5*n) after weighting the end fractions.
        x,y = Q("4.5"),Q("3.5")
        return PI_HI*(b(m)*(x*moment(1,m)+y*rad*moment(2,m))
                     +a(m)*((x+y)*moment(1,m,True)+y*rad*moment(2,m,True)))
    improved = prefactor*(outside+mass+joint(0)+twist*joint(1))
    if helix:
        assert improved < Q(".004062")
        print("Helix strain insertion",float(improved))
        return
    assert improved<Q(".01449")
    total = sum(map(Q,(".000006",".01567",".01449",".000000002",".0005",".0058",".0056")))
    assert total<Q(".04207") and Q(".0478")-total>Q(".0057")
    print("With the mean flux alone",float(total),"gap above",float(Q(".0478")-total))
    print("Full segment comparison",float(improved))


def check_round():
    """Finite round external response of the scalar trace, II §§346-348."""
    assert exp_upper(Q(9,4)/64)**64 < Q("9.5")
    errs = (Q(5,8),Q(14,8),Q(44,8))
    mid1,mid3,mid5 = errs
    small0 = Q("8.5")+19*(mid3+Q(1,4)*(Q(1,2)+mid1))
    small1 = 17+19*(mid5+Q(5,2)*(Q(1,2)+mid3)+Q(9,16)*(Q(1,2)+mid1))
    assert small0+2<50 and small1+4<250

    upper = Q("1e-7")
    s,c = Q(".98"),Q(".97")
    assert 1/exp_upper(Q("2.5")*EPS)>s
    assert Q(".985")/exp_upper(Q("2.5")*EPS)>s
    assert Q(".028")*exp_upper(Q("2.5")*EPS)<Q(".03")
    assert Q("10.1")*exp_upper(Q("2.5")*EPS)<Q("10.2")
    assert F>W and 2*PI/F>Q(".005")
    assert upper/Q(".005")**2 <= (s-c)/s
    assert Q(".987")/exp_upper(3*EPS)>Q(".98")
    zero = 4*(2*PI_HI)**8*3/(8*PI**2)*4/(3*s)
    assert zero < 10**6
    norms = (1597160000,240871000000,36821000000000)
    poly = [Q(1)]
    for length in (F,W,U,V,Z):
        side = root(4*PI_HI*(c if length in (F,W) else 1/s))/length
        poly = [x+side*y for x,y in zip(poly+[0],[0]+poly)]
        if length==W:
            base = poly
    def monomial(i):
        return Q(2)**(-2-i)*gamma_ratio(i+2)*root(s**(i-9))
    short = sum(d*monomial(i)*norms[i] for i,d in enumerate(base))
    long = 483840*PI_HI**3*VOLUME*sum(
        d*monomial(i)*Y**(i-9)*8*(1+Q(1,7-i)) for i,d in enumerate(poly))
    factor = root(s**-5)/c*(short+long)
    internal = factor*(50*Q("10.2")/s/c+250*Q(".03")/s**2)+zero*upper
    radial = factor*125/s
    print("Finite sphere",float(short),float(long),float(internal),float(radial))
    assert short<265000000 and long<4
    assert internal<157000000000 and radial<38000000000
    assert 157000000000*4/VOLUME<Q("1.4e-9")
    assert 38000000000*4/VOLUME<Q("3.4e-10")
    assert Q(".0057")-157000000000*Q("3e-14")>=Q(".00099")


def check_helix(moments):
    """II §385. Physical vertical period, reciprocal identity and phase loss."""
    assert moments[5] < 984000000000000000
    area = F*W
    w2 = (F/6+SHEAR*W)**2+W**2
    lo, high = Q("1.39"), Q("6.9")
    assert PI*w2/area > lo and PI*area/w2 > high and w2 < area

    def negexp(x):
        return 1/sum(x**i/prod(range(1,i+1)) for i in range(21))

    def rows(x):
        a = negexp(x)
        return 1+2*a/(1-a**3)

    assert rows(lo)*rows(high) < Q("1.52")
    assert Q(".52")*4/lo**2*negexp(2-lo) < Q(".59")
    assert 4*Q(".48")*Q(".59") > 1
    assert 2+49*EPS+4*Q("1.005")*(1+9*EPS) < Q("6.03")

    def J(p,f):
        return sum(m*gamma_ratio(2*p+i)*Q(2)**(-2*p-i)*moments[11-2*p-i-2*f]
                   for i,m in enumerate(helix_poly(Q(".985"))) if m)

    c = Q(".985")
    coeff = (Q(".056")+Q("10.1")*27/(4*Q("2.718")))/(4*c**5)
    j1, j0, jm = J(1,0), J(0,0), J(-1,1)
    shift = coeff*exp_upper(11*EPS)*(Q("3.573e-7")**2*j1/3+(7*EPS)**2*(2*j0+jm))
    assert j1<91357000 and j0<72476 and jm<1586610
    assert coeff<Q("6.779") and shift<Q(".000602")
    total = sum(map(Q,(".0058",".000602",".000006",".004317",".004062",".000000002",".0005")))
    assert total < Q(".015288")
    sphere_gap = Q(".0478")-total-Q("1.4e-9")
    assert sphere_gap-Q("8e-34")>Q(".03251")
    short_gap = sphere_gap-Q("8e-34")-Q("7.5e-8")-Q(".000092")
    assert short_gap>Q(".03241")
    print("Helix scalar price",float(total),"short form budget",float(short_gap))
    print("Helix shift", [float(x) for x in (j1,j0,jm,coeff,shift)])


def helix_poly(c):
    return (Q(1),0,0,0,Q(".59")*(4*PI_HI*c/(F*W))**2)


def main():
    check_matrix()
    check_kinetic()
    moments = check_holonomy()
    check_long()
    check_contours()
    check_insertion(moments)
    check_round()
    check_helix(moments)
    check_contours(moments)
    check_insertion(moments,helix=True)


if __name__ == "__main__":
    main()
