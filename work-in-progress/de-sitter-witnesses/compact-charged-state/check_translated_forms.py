"""Gauge form tower at a free return, The Compact Charged State II.

Run python3 -B check_translated_forms.py. Bounds use exact rationals.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, comb, prod

from check_full_array import EPS, PI_HI
from check_scalar_image import gamma_ratio, root
from check_vertical_shape import exp_upper
from winding_pressure import F, PI, U, V, VOLUME, W, X, Y, Z


def choose(n, i):
    return 0 if i < 0 or i > n else comb(n, i)


def check_ghost():
    for n in range(2, 15):
        for p in range(n):
            coeff = [(-1)**(p-j)*(p+1-j) for j in range(p+1)] + [0]
            for j in range(p+1):
                assert coeff[j]+coeff[j+1]==(-1)**(p-j)
            assert sum(coeff[j]*comb(n,j) for j in range(p+1))==choose(n-2,p)
    # For the compact translation cover, cup product with E12 has rank C(4,j).
    betti = [choose(6,j)-choose(4,j-2)+choose(6,j-1)-choose(4,j-1)
             for j in range(8)]
    assert betti == [1,6,16,25,25,16,6,1]
    assert sum((-1)**(3-i)*betti[i] for i in range(4))==14
    assert sum(betti[:4])+84==132
    assert comb(10,3)==120 and comb(9,2)==36 and comb(9,3)==84
    assert comb(10,3)-comb(9,2)==84
    assert 36-Q(120-84,2)==18
    flat = sum((-1)**(3-j)*(Q(comb(11,j),2)-choose(10,j-1)) for j in range(4))-42
    assert flat==-18
    print("Betti numbers and alternating lower sum",betti,14)


def check_harmonic():
    q = Q(".987")/exp_upper(3*EPS)
    hi = 1+9*EPS
    assert q>Q(".98") and 2*hi+2/(3*q)<9 and 4/(3*q)<9
    assert 2/(3*q)+8*exp_upper(3*EPS)<9
    assert Q(11,2)*9<50
    coeff = 4*(2*PI_HI)**8/256*3/(8*PI**2)
    harmonic = coeff*132*50
    print("Harmonic constant",float(harmonic),"printed gap cost",float(harmonic*(4/VOLUME)**2))
    assert harmonic < 10**7 and harmonic*(4/VOLUME)**2 < Q("8e-34")


def check_window():
    """Hodge counts per external volume and the two tails of the wave filter."""
    u = Q(".013")/Q(".987")+3*EPS
    assert u<Q(".01318")
    assert 2*u/3+EPS+14*EPS<Q(".009")
    assert u/3+4*EPS+14*EPS<Q(".009")
    assert exp_upper(Q(".099")) < Q("1.11")
    shortest = (U**2+V**2+Z**2)/4
    assert X>Y and Y**2>shortest and shortest>147**2*exp_upper(Q(".009"))
    assert Q(".99")**2>Q(".98") and 25*Q(".99")+99<125
    coeff = 4*(2*PI_HI)**8/256
    assert (4*F/X/Y) < Q("3.573e-7")
    k = 4/VOLUME

    def count(r):
        t = 5/(r*r)
        p = 4*PI*t
        shift = 125*Q("3.573e-7")**2
        price = exp_upper((Q("5.55")+t*shift)/128)**128
        sphere = 1+50*k*t+50*(k*t)**2
        z = root(4*PI_HI*Q(".98")*t)
        internal = prod(1+z/l for l in (X,Y,U,V,Z,F,W))
        return (50*249*coeff*16*VOLUME*price*sphere*internal
                *root(Q(".98")**-7)/(p**5*root(p,False)))

    for lo,hi,small,big in ((".0004",".5",".000107",".000008"),
                            (".0001",".56","8e-8","4e-9")):
        r,R = Q(lo),Q(hi)
        bottom = count(r)
        upper = count(R)*24*(Q(12,21)/R)**12
        # Truncate the positive exponential series, then invert.
        base = 125*R/1024
        upper /= (1+base+base**2/2+base**3/6)**1024
        print("Window",lo,hi,"tails",float(bottom),float(upper))
        assert bottom<Q(small) and upper<Q(big)


def check_hessian():
    """Direct exterior matrix checks, including the exceptional pair."""
    h = [[((3*i*j+2*(i+j)+4*i*i+4*j*j+1) % 17)-8
          for j in range(11)] for i in range(11)]
    trace = sum(h[i][i] for i in range(11))

    def bracket(start):
        ind = range(start,11)
        return sum(h[i][j]**2 for i in ind for j in ind)-sum(h[i][i] for i in ind)**2

    # Twice the symmetric metric action on each exterior degree, integral.
    def exterior(degree):
        out = {}
        for source in combinations(range(11),degree):
            out[source,source] = trace-2*sum(h[i][i] for i in source)
            for a,i in enumerate(source):
                rest = source[:a]+source[a+1:]
                for j in range(11):
                    if j not in source:
                        b = sum(m<j for m in rest)
                        target = rest[:b]+(j,)+rest[b:]
                        out[target,source] = -2*(-1)**(a+b)*h[i][j]
        return out

    # Difference of line projections for vectors (1,0) and (3/5,4/5),
    # multiplied by 25. Keep only terms with a single occupied plane slot.
    def difference(j):
        plane = ((16,-12),(-12,-16))
        return sum(plane[I[0]][K[0]]*z*plane[J[0]][L[0]]*j.get((L,K),0)
                   for (I,J),z in j.items()
                   if sum(i<2 for i in I)==sum(i<2 for i in J)==1
                   for K in [(u,)+I[1:] for u in (0,1)]
                   for L in [(v,)+J[1:] for v in (0,1)])

    def endpoint(j):
        return sum(z*z for (I,J),z in j.items() if 0 in I and 0 in J)

    def harmonic(j):
        return sum((1-2*(0 in I))*z*z for (I,J),z in j.items())

    entries = list(map(exterior,range(5)))
    c = difference(entries[4])-84*difference(entries[1])
    assert c == 4*25**2*Q(16,25)*42*bracket(2) != 0
    exceptional = (endpoint(entries[4])-84*endpoint(entries[1])
                   +sum((-1)**(3-i)*harmonic(entries[i]) for i in range(4))
                   -84*harmonic(entries[0]))
    assert exceptional == 4*42*bracket(1) != 0
    print("Flat Hessian factors",Q(c,4*25*16*bracket(2)),Q(exceptional,4*bracket(1)))


def check_flat_price():
    """Moment and pressure bounds for the complete flat quadratic term."""
    a,b = Q(".000745"),Q("-.00364")/2
    assert a*(4*(1-9*EPS)-a)>b*b
    assert (4-a)*(a-36*EPS)>b*b
    assert max(a+abs(b),abs(b)+a+36*EPS)<Q(".003")
    poly = [Q(1)]
    for r in (U,V,Z,F,W):
        s = root(4*PI_HI)/r
        poly = [x+y*s for x,y in zip(poly+[0],[0]+poly)]
    for q,bound in [(0,Q("4e-7")),(2,60)]:
        factor = 18 if q else 1
        price = 483840*PI_HI**3*VOLUME*factor*sum(
            c*gamma_ratio(i+q)*Q(2)**(-i-q)*Y**(i+q-11)*8*(1+Q(1,9-i-q))
            for i,c in enumerate(poly))
        assert price < bound
    short = Q("11627.8047")
    assert short+Q("4e-7") < 11630 and 425400000+60<426000000
    r = (6*short-Q("23325.965"))/11
    ell = Q("1.003")*r+4*Q("7824.666")/11+5*Q("4e-7")
    assert ell<7200
    assert 2+2*root(5)+3*root(2)+7<18
    assert 5*9+4*4+2*25+2*49==209
    assert 36*Q(26,9)+2*35**2==2554
    p,dp = 209+Q(7,9)*18**2,2554+Q(7,9)*41**2
    w = root(Q(426000000,18)*Q(33,9)*Q("2.31e-15"))/Q(".987")
    a = 2*EPS*root(11630*p)+w
    b = 2*EPS*root(11630*dp)+2*w
    al = 2*EPS*root(7200*p)+root(5)*w
    fl = EPS*root(8*7200*p)+root(5)*w
    cost = Q(21,512)*(Q("10.5")*(6*a*a+9*al*al)+11*root(5)*a*al+21*a*b+21*fl*fl)
    print("Vertical weight",float(ell),"flat quadratic cost",float(cost))
    assert cost<Q(".00028")


def check_reflections():
    r = Q(2,5)
    assert (1+r)/(1-r)==Q(7,3)
    assert Q(720*16,2**11)*Q(8,5*7*9)==Q(1,7)

    def H(a):
        # Integrate (1-u^2)/(1-ru)^a with y = 1-ru.
        return Q(3,2)/r**3*sum(
            c*(1-(1-r)**(i-a+1))/(i-a+1)
            for i,c in enumerate((r*r-1,2,-1)))

    assert H(6)<Q("3.65") and H(11)<Q("3.65")*Q("1.36")**5
    c = root(4*PI_HI)
    poly = [Q(1)]
    for b in (U,V,Z):
        poly = [x+c*y/b for x,y in zip(poly+[0],[0]+poly)]
    norm = 0
    for i,(mass,tail) in enumerate(zip((71494,10665100,1597160000),
                                      (Q("1e-9"),Q("1e-5"),Q(".05")))):
        # Lower bound on Gamma((11-i)/2) / Gamma(11/2).
        low = (1,Q(24*32,945)/root(PI_HI),Q(2,9))[i]
        long = 483840*PI_HI**3*VOLUME*sum(
            m*gamma_ratio(j+i)/low*Q(2)**(-j)*Y**(j+i-11)*8*(1+Q(1,9-i-j))
            for j,m in enumerate(poly))
        assert long<tail
        d = (1,c*(1/F+1/W),c*c/(F*W))[i]
        norm += (mass+tail)*d*(r/2)**i*(1,Q(4,3)/root(PI,False),Q(2,3))[i]
    print("Cell integrals",float(H(6)),float(H(11)),"base mass",float(norm))
    assert norm<141700
    assert Q(".013")/Q(".987")+3*EPS<Q(".01318")
    assert Q(".987")**-2<Q("1.027") and Q("1.005")**2<Q("1.027")
    assert Q("1.027")/Q("2.027")<Q(".507")
    assert 8+4*Q(13,987)+8*9*EPS<Q("8.06")
    assert 10+2*Q(13,987)+8*9*EPS<Q("10.03")


def reflection_tail(j, fixed, n):
    """Evaluate the coefficient majorant from degree n inclusive."""
    t0 = (Q(".0132") if j==4 else Q(".0066")) if fixed else Q(0)
    c,w = (Q(".507"),Q("1.027")) if fixed else (Q(1,2),Q(1))
    b = (Q("24.5") if j==4 else Q("21.5"))*EPS
    if not fixed:
        b += (2 if j==4 else 1)*Q(".01318")
    e = 3*EPS if fixed else Q(".01318")
    a = Q("8.06") if j==4 else Q("10.03")
    m = Q(7,3)
    const = Q(168*141700,256*7)/Q(2,5)**5*Q("3.65")*2*c*c*w*a
    # T = (t0 + v z)/(1-u z), 1-m T = d(1-f z)/(1-u z).
    u = b*(1+c*w)
    v = 2*c*c*w*b-t0*u
    d = 1-m*t0
    f = (u+m*v)/d
    assert u<1 and (t0+v)/(1-u)<Q(".015") and d>0 and f<1 and e<1
    answer = Q(0)
    for l in range(1,7):
        factor = const*comb(5,l-1)*2**l*Q("1.36")**(l-1)/d**(l+1)
        # (1-b z)(t0+v z)^(l-1) / ((1-e z)(1-f z)^(l+1)).
        at_one = (1-b)*(t0+v)**(l-1)/((1-e)*(1-f)**(l+1))
        numer = [comb(l-1,i)*t0**(l-1-i)*v**i for i in range(l)]
        numer = [x-b*y for x,y in zip(numer+[0],[0]+numer)]
        denom = [sum(e**(i-k)*comb(l+k,k)*f**k for k in range(i+1)) for i in range(n)]
        retained = sum(x*sum(denom[:max(0,n-i)]) for i,x in enumerate(numer))
        answer += factor*(at_one-retained)
    return answer


def check_nonlinear():
    for fixed,n,b4,b1 in ((True,3,".000463",".000335"),(False,15,"1.072e-6","4.7e-11")):
        c4,c1 = (reflection_tail(j,fixed,n) for j in (4,1))
        print("Nonlinear tails",n,float(c4),float(c1))
        assert 0<c4<Q(b4) and 0<c1<Q(b1)
    assert Q(".00028")+Q("1.1e-6")<Q(".000282")


def check_parallel_warp():
    """Low momentum estimate and the first exact gradient trace."""
    first = square = rank = Q(0)
    for r in range(4):
        left,right = Q(1-r,2),Q(r-2,2)
        assert left+right==Q(-1,2) and left+Q(r+1-2,2)==0
        n = comb(5,r)*comb(4,3-r)
        b,c = Q(r-3,2),Q(r-1,2)
        rank += n
        first += n*(-c+(c+b)*Q(r,5))
        square += n*(c*c+(b*b-c*c)*Q(r,5))
    assert (rank,first,square)==(84,-28,21)
    poly = [Q(1)]
    for l in (U,V,Z):
        s = root(4*PI_HI)/l
        poly = [x+s*y for x,y in zip(poly+[0],[0]+poly)]
    upper = root(PI_HI)
    # Gamma((k-i)/2) / Gamma(k/2) rounded up, for i=0..3.
    ratio = {6:[1,3*upper/8,Q(1,2),upper/4],
             7:[1,Q(16,15)/root(PI,False),Q(2,5),Q(8,15)/root(PI,False)],
             8:[1,5*upper/16,Q(1,3),upper/8],
             9:[1,Q(32,35)/root(PI,False),Q(2,7),Q(32,105)/root(PI,False)]}

    def long(k):
        return 483840*PI_HI**3*VOLUME*sum(a*Q(2)**(-i)*ratio[k][i]*Y**(i-k)*
            8*(1+Q(1,k-2-i)) for i,a in enumerate(poly))

    assert long(6)<Q("1.1e11")
    assert Q("5.794e15")+long(6)<Q("5.8e15")
    t = Q(".015")
    quote = Q("1.027")*Q(".0000245")/(1-Q(".0000245"))
    assert Q(".0132")+2*Q(".507")**2*quote/(1-Q(".507")*quote)<t
    for a,d in (("8.06","4.3"),("10.03","5.4")):
        assert 2*Q(".507")**2*Q("1.027")*Q(a)/(
            (1-Q(".0000245"))*(1-3*EPS)*(1-Q(".507")*quote)**2)<Q(d)
    base = 4*(2*PI_HI)**8/256*16/(F*W)*Q(720,64)/PI**2
    small = (base*Q("5.8e15")/(483840*PI**3)*Q("1e-15")/(24*PI**2)
             *168*Q("9.7")*2*(1+t)**5/(1-t)**7)
    assert small<Q(".00004")
    c = Q(".987")
    assert 4/c<Q("4.06") and 8*Q("1.005")+2<Q("10.1")
    assert 21*Q("4.06")<86
    assert 21*Q("10.1")+28*(Q("10.1")+Q("1.005")*Q("4.06"))<611
    assert 28*Q("1.005")*Q("10.1")<286
    z = root(4*PI_HI*c)
    moments = (1597160000,240871000000,36821000000000)
    mass = sum(d*Q(2)**(-2-i)*gamma_ratio(i+2)*(moments[i]+long(9-i))
               for i,d in enumerate((1,z*(1/F+1/W),z*z/(F*W))))/c**3
    assert mass<255000000
    cost = Q("2.31e-15")/c**2*255000000/256*(86+611*3/c+286*13/c**2)
    assert cost<Q(".000014")
    print("Low parallel momenta",float(small),"first trace",float(mass),float(cost))


def check_anchor():
    """Two anchored insertions with one differentiated resolvent."""
    s2 = root(2)
    u = Q(".038")
    p = Q(".987")
    assert Q("1.277e-13")+Q("1.2e-18")<Q("1.28e-13")
    assert Q(".036")/p<Q(".037")
    assert root(Q(".018")*Q("1.28e-13"))/p<Q("5e-8")
    assert Q(".037")**2+2*(Q("5e-8")/Q("1e-5"))**2<u*u
    assert 2*s2*u+u*u<Q(".109")
    assert 2/p*(2*s2*u+2*u*u)<Q(".225")
    assert 1/(1-2*(Q(".109")+Q(".026")))<Q("1.37")
    assert Q("2.74")*(Q(".225")+Q(".208"))<Q("1.19")
    assert 4+root(Q("2.5"))*max(4,8/root(3,False),4*root(PI_HI/3))<Q("11.4")
    price = 1/(1-4*Q(".013"))
    assert price<Q("1.055") and price**2*4*Q(".013")<Q(".058")
    assert Q(".013")*Q("11.4")*price<Q(".157")
    assert Q(".013")*Q("11.4")*(price+Q(".058"))<Q(".166")
    b = (s2+u)*Q(".058")+Q(".166")
    assert b<Q(".251")
    w = Q("3.57")
    assert (s2+u)*Q("1.055")+Q(".157")+root(Q("3.5"))<w
    assert 2/p*(w+u*Q("1.055"))+8*b<Q("9.34")
    assert Q("2.74")*(w*w*Q("1.19")+2*w*Q("9.34"))<225
    assert Q("2.74")*(w*w*Q("2.37")+2*w*Q(".251"))<88
    assert sum(n*k**2 for n,k in zip((4,30,40,10),(Q(1,2),1,Q(1,2),1)))==51


def shifted_masses(j, degree):
    """J_(j,m), m through degree, and corresponding horizontal moments."""
    assert j in (0,1,2) and 0<=degree<=3
    step = Q(1,64)
    scale = 10**27
    decay = 1/(1+step+step**2/2+step**3/6)
    weight = Q(1)
    sums = [[Q(0)]*3 for _ in range(degree+1)]
    for n in range(32*64):
        left = n*step
        right = left+step
        c = (1+left)/2
        for i in range(3):
            a = 9-i-j
            numerator = right**(a//2)*(root(right) if a%2 else 1)
            factor = numerator*(1,root(c),c)[i]*step*weight/c**3
            for m in range(degree+1):
                sums[m][i] += Q(ceil(factor*scale),scale)
                factor /= c
        weight = Q(ceil(weight*decay*scale),scale)
    # For v>=32 use 2^(3+m) v^2 exp(-v), or the sharper original tail.
    tail = 16*33 if j==2 and degree<=1 else 2**(3+degree)*(32**2+2*32+2)
    c = root(4*PI_HI)
    d = (1,c*(1/F+1/W),c*c/(F*W))
    poly = [Q(1)]
    for l in (U,V,Z):
        poly = [x+c*y/l for x,y in zip(poly+[0],[0]+poly)]
    norms = [71494,10665100,1597160000,240871000000,36821000000000][j:j+3]
    for i in range(3):
        # Lower bounds on Gamma((11-j-i)/2) / Gamma(11/2).
        low = (1,Q(24*32,945)/root(PI_HI),Q(2,9),Q(6*32,945)/root(PI_HI),Q(4,63))[i+j]
        norms[i] += 483840*PI_HI**3*VOLUME*sum(
            a*gamma_ratio(i+l+j)/low*Q(2)**(-l)*Y**(i+l+j-11)*8*(1+Q(1,9-i-j-l))
            for l,a in enumerate(poly))
    vals = [exp_upper(Q(1,32))**32/root(PI,False)*sum(
        d[i]*Q(2)**(-j-i)*gamma_ratio(i+j-1)*(row[i]+tail*weight)*norms[i]
        for i in range(3)) for row in sums]
    return vals,norms


def check_pure_price():
    vals,_ = shifted_masses(2,1)
    assert vals[0]<975000000 and vals[1]<670000000
    bound = 51*Q("2.31e-15")/Q(".987")**2/256*(225*975000000+88*Q("10.001")*670000000)
    print("Anchored masses",*(float(v) for v in vals),"remainder",float(bound))
    assert bound<Q(".00039")
    assert Q(".0057")-Q(".001244")==Q(".004456")


def check_strain():
    c = Q(".987")
    h = Q("1.005")
    a = Q("4.81e-8")
    assert a*a>Q("2.31e-15") and a/c<Q("4.88e-8")
    assert 8/c<Q("8.11") and 1/c+4<Q("5.02")
    counts = [comb(5,r)*comb(6,3-r) for r in range(4)]
    assert counts==[20,75,60,10]
    assert sum(n*k**2 for n,k in zip(counts,(Q(1,2),1,Q(1,2),1)))==105
    assert sum(n*Q(5-r,5)*Q(r-1,2)**2 for r,n in enumerate(counts))==18
    assert sum(n*Q(r,5)*Q(r-3,2)**2 for r,n in enumerate(counts))+18==39
    assert h*2==Q("2.01")
    assert Q("10.5")+root(2)*7/root(c,False)<21
    assert 12/c+root(2)*7*Q("5.02")/root(c,False)<64
    assert 45+16+50+98/c<211 and 36/c**2*Q(26,9)+98*Q("5.02")**2/c<2610
    assert 211*84<134**2 and 2610*84<470**2
    assert 2*h*Q("1.055")**2<Q("2.5") and root(Q("3.5"))+Q(".157")<Q("2.03")
    for u,v,price in ((8,Q("5.02"),"8.28"),(1,0,".186")):
        assert root((Q(".166")*u)**2+2*h*(v*Q("1.055")+Q(".058")*u)**2)<Q(price)
    assert (1-Q(".0066"))**2<c and (1+Q(".0066"))**2>h
    assert root(3)+Q(".0066")*root(2)+Q(".038")<Q("1.78")
    w = root(39)*(root(2)+Q(".038"))*Q("1.055")+root(105)*(root(Q("3.5"))+Q(".157"))
    dw = root(39)*(root(2)+Q(".038"))*Q(".058")+root(105)*Q(".166")
    z = Q("1.78")*Q("2.74")
    assert root(18)*Q("1.055")+z*w<153
    assert root(18)*Q(".058")+z*(Q("1.37")*w+dw)<215
    wd = 2/c*(w+root(39)*Q(".038")*Q("1.055"))+8*dw
    zd = (root(18)*(2/c*Q("1.055")+8*Q(".058"))
          +(Q("5.02")*root(2*h)+Q(".078"))*Q("2.74")*w+z*(Q("1.19")*w+wd))
    assert zd<1177
    vals,norms = shifted_masses(1,2)
    assert all(x<b for x,b in zip(vals,(40600000,24900000,17600000)))
    p = root(4*PI_HI*c)
    d = [1,p*(1/F+1/W),p*p/(F*W)]
    mass = sum(d[i]*gamma_ratio(i+1)*Q(2)**(-1-i)*norms[i] for i in range(3))/c**3
    assert mass<6700000
    scalar = 18*EPS/256*(6700000*Q("5.4")*a*(153*3/c+91*13/c**2)+
                         255000000*a*a*(153*13/c**2+91*66/c**3))
    assert scalar<Q(".00021")
    assert 2*(470*Q("2.03")*153+134*(Q("8.28")*153+Q("2.03")*1177))<1272000
    assert 2*134*((Q(".186")+Q("2.03"))*153+Q("2.03")*215)<208000
    assert 64*153**2+42*153*1177<9100000
    assert 21*(153**2+2*153*215)<1880000
    assert root(40600000*(40600000+Q("1.5")*24900000))<56400000
    x = Q("10.001")*24900000
    assert root(x*(x+Q("22.51")*17600000))<403000000
    t = Q("4.88e-8")
    cost = EPS/256*(t*(56400000*1272000+403000000*208000)
                    +t*t*(975000000*9100000+6710000000*1880000))
    print("First strain",*(float(v) for v in vals),float(scalar),float(cost))
    assert cost<Q(".0297")



def check_frozen():
    c = Q(".987")
    assert 2+2*root(5)+3*root(2)+7/root(c,False)<18
    assert 6/c+Q("5.02")*7/root(c,False)<42
    assert 211+Q(7,9)*18**2==463 and 2610+Q(7,9)*42**2==3982
    rho = Q(".04")
    a = 1/(1-rho)
    b = 1+rho
    m,j = 11630,7200
    u1,u2 = Q("5.5")*b,Q("35.75")*b*b
    price = (m*(5+a*u1)*(6*a+2*root(Q(3982,463)))+2*a*a*j*(5*u1+a*u2)
             +2*a*u1*root(m*j*a*(4+a)))
    price *= Q(21,512)*4*463*EPS**2*a**3*b**5*root(b)/(1-Q(".013")/rho)
    assert price<Q(".000454")
    assert 2*Q(".05")/Q(".95")+Q("8.001")*Q(".0051")<Q(".147")
    assert Q(".005")/(1-Q(".01")*(1+9*EPS)) < Q(".0051")
    assert 3*(1+Q(".01")/Q(".977"))<Q("3.04")
    u = Q("3.04")
    b0 = 7*exp_upper(4*Q(".0051"))/root(Q(".977"),False)
    assert 5*(2*u/3+1)**2+4*((u+3)/3)**2+2*(3+(u+3)/3)**2+2*b0*b0<16**2
    total = Q(".147")+2000*(root(11)/2+4)*16*EPS
    assert exp_upper(total)-1<Q(".4")
    t = Q(".25")
    low = (Q("9.75e-9")*336*t*2*(1+t)**5/(1-t)**7
           /(2*1000**2*Q(".005")*(1-Q(".013")/rho)))
    assert low<Q("1e-8")
    print("Frozen quadratic",float(price),"low part",float(low))


class Price:
    """Norm and constant and B coefficients of a differentiated norm bound."""

    def __init__(self, c, d=0, e=0):
        self.c, self.d, self.e = Q(c), Q(d), Q(e)

    def __add__(self, z):
        z = z if isinstance(z, Price) else Price(z)
        return Price(self.c+z.c, self.d+z.d, self.e+z.e)

    __radd__ = __add__

    def __mul__(self, z):
        z = z if isinstance(z, Price) else Price(z)
        return Price(self.c*z.c, self.c*z.d+self.d*z.c, self.c*z.e+self.e*z.c)

    __rmul__ = __mul__

    def __pow__(self, n):
        return prod([self]*n, start=Price(1))

    def series(self):
        a = self.c
        assert 0 <= a < 1
        return Price(1/(1-a), self.d/(1-a)**2, self.e/(1-a)**2)

    def __le__(self, z):
        return self.c <= z.c and self.d <= z.d and self.e <= z.e

    def heat_cost(self, order):
        y = (1950000+Q("1.5")*1080000, 56400000, 975000000)[order]
        by = (Q("10.001")*1080000+Q("22.51")*680000, 403000000, 6710000000)[order]
        return (y*self.d+by*(self.c+self.e))*EPS**2*Q("4.88e-8")**order/256


def check_quadratic_error():
    c = Q(".987")
    rt = root(2)
    mu = Q("4.88e-8")
    assert mu*rt*10**5<Q(".007")
    assert Q("2.31e-15")/c**2 < mu**2
    assert Q("7.5")+7/root(c,False)<15 and 6/c+Q("5.02")*7/root(c,False)<43
    assert 211+Q("1.75")*9**2<19**2 and 2610+Q("1.75")*(8/c)**2<53**2
    l = 49/c+8*7/root(c,False)
    dl = 12/c+2*Q("5.02")*49/c+(6/c+8*Q("5.02"))*7/root(c,False)
    assert l<107 and dl<842
    assert Price(21,64)**2+Q("5.5")*Price(l,dl)<=Price(1100,7500)
    t, t1 = Price(2,0,2), Price(11,0,11)
    h0, h1, h2 = [Price(v,0,v) for v in (27,25,220)]
    m, m1 = Price("1.42","7.14"), Price(".72","3.7")
    assert root(Q("2.01"))*Price(1,"5.02")<=m
    assert rt/(2*root(c,False))*Price(1,"5.02")<=m1
    n, n1 = Price(".026",".208"), Price(2,16)
    u = Price("1.055",".464",".058")
    assert (t*n).series()<=u
    du = u**2*t*n1
    f = Price(2,"8.5",".12")
    df = Price(11,180,15)
    d0 = Price(root(Q("3.5")),"7.14")
    assert d0*u<=f and m1*u+d0*du<=df
    p = n1*u+n*du
    da = u*h0*p
    dw = h1*p+(t1*n+m)*da
    d = Price("1.742","7.14")
    e = Price("1.78","7.22")
    a, b = Price(1,"2.03"), Price(".038",".078")
    g, j = Price("2.11",".93","2.23"), Price("2.74","3.27","3.76")
    assert (t*n).series()*t<=g
    assert Q("2.74")*Price(1,"1.19","1.37")<=j
    assert root(3)+Q(".0066")*rt<d.c and d+b<=e
    euler = exp_upper(Q("1e-1"))**10
    assert euler**2<Q("7.4") and 2*euler<Q("5.44") and root(3*PI_HI)<Q("5.44")
    i, k, v = Q("7.4"), Q("3.85"), Q("5.44")
    assert 2*i<k*k and 2+root(Q("2.5"))*v<11
    assert 2*i+root(10)*k<27 and 10+2*i<25
    assert 3*root(14)<Q("11.3") and 2*root(10)+14*root(14)/4<Q("19.5")
    assert 50+2*i+Q("11.3")*k+Q("19.5")*v<220
    assert (Q(".018")**2/2+Q(".018")*Q("1.28e-13")*2*10**10)/c**2<Q(".015")**2
    vals,_ = shifted_masses(0,2)
    assert all(x<b for x,b in zip(vals,(1950000,1080000,680000)))
    qa = qb = qc = 0
    for size, mult, s, hs in ((165,1,Price(21,64),Price(134,470)),
                               (1,84,Price(15,43),Price(19,53))):
        z = Price(153,1177,215) if size==165 else Price(0)
        w = root(size)*dw+z
        outer = mult*(Price(550,3750)+s**2*e**2*j)
        qa += (2*root(size)*f*w*outer).heat_cost(1)+(w**2*outer).heat_cost(2)
        if size==165:
            l = a*u*(t1+t*m)+b*g*a
            h = rt*g*e
            q1 = (rt+b)*l + b*rt*g*a
            h4 = Price(226,0,226) + t1*m+t1*n*u*(t1+t*m)
            q0 = b*rt*g*d
            b_terms = (Price(0), j*Q(".015")*a**2*h4**2+2*a*g*d+2*h*l+2*j*q0*q1, a**2*g+l**2+j*q1**2)
            qb = sum((hs**2*f**2*x).heat_cost(i) for i,x in enumerate(b_terms))
        # Formal derivatives of the path length majorant.
        t_edge = t1+m*t
        h_edge = h1+m*h0
        paths = (h2+2*m*h1+m**2*h0
                 +2*h_edge*t_edge*n*u+t_edge**2*n**2*h0*u**2)
        paths_m = (2*h1+2*m*h0+2*(h0*t_edge+h_edge*t)*n*u
                   +2*t*t_edge*n**2*h0*u**2)
        paths_n = 2*h_edge*t_edge*u**2+2*t_edge**2*h0*n*u**3
        qc += (mult*hs**2*f*(df*paths+f*(m1*paths_m+n1*paths_n))).heat_cost(1)
    print("Quadratic errors",*(float(v) for v in (qa,qb,qc,qa+qb+qc)))
    assert qa<Q(".00039") and qb<Q(".00012") and qc<Q(".00076")
    assert sum(map(Q,(".00039",".00012",".00076",".00046")))==Q(".00173")
    assert sum(map(Q,(".000444",".0008",".030",".00173")))<Q(".033")


def check_mixed_reference():
    rho = Q(".04")
    a = 1/(1-rho)
    b = 1+rho
    m, j = 11630, 7200
    u1, u2 = Q("5.5")*b, Q("35.75")*b*b
    h = 2*EPS*root(463*m)
    w = a*root(Q(33,9)*Q("2.31e-15")*426000000/18)
    mixed = ((5+a*u1)*(8*a+root(Q(3982,463)))
             +2*a**2*root(Q(5*j,m))*(5*u1+a*u2)
             +2*a*u1*root(a*(4+a)*Q(j,m)))
    mixed *= Q(42,512)*h*w*a**3*b**5*root(b)/(1-Q(".013")/rho)
    t = Q(".21")
    assert max(abs(Q(j+2,3)-r) for j in (1,4) for r in range(j+1))==2
    q1 = 4*Q(".013")/Q(".95")
    assert exp_upper(Q(".147")+q1+(root(11)/2+4)*16*EPS*1000) < Q("1.34")
    assert Q(".34")/Q("1.66") < t
    low = (Q("9.75e-9")*336*t*2*(1+t)**5/(1-t)**7
           /(2*1000*Q(".005")*(1-Q(".013")/rho)))
    print("Mixed reference",float(mixed),float(low))
    assert mixed<Q(".000151") and low<Q(".000003")
    assert 1+(2*root(Q("4.5"))+root(Q("2.5")))*(root(Q("4.5"))+root(10)) < 32
    c = Q(".987")
    scalar = 18*EPS/256*Q("2.31e-15")*255000000*32*(153*13/c**2+91*66/c**3)
    print("Change of scalar pair",float(scalar))
    assert scalar<Q(".00000002")


def one_gradient(price, power=2):
    x, y = 56400000, 403000000
    u, v = 975000000, 6710000000
    mu = Q("4.88e-8")
    if power==2:
        a, b = mu**2*u, mu**2*v
    else:
        assert power==Q(3,2)
        a, b = mu*root(mu*x*u), mu*root(mu*y*v)
    return EPS/256*(a*price.d+b*(price.c+price.e))


def check_first_remainder():
    rt = root(2)
    t, t1 = Price(2,0,2), Price(11,0,11)
    h0, h1, h2 = [Price(v,0,v) for v in (27,25,220)]
    m, m1 = Price("1.42","7.14"), Price(".72","3.7")
    n, n1 = Price(".026",".208"), Price(2,16)
    u = Price("1.055",".464",".058")
    du = u**2*t*n1
    f = Price(2,"8.5",".12")
    df = Price(11,180,15)
    p = n1*u+n*du
    da = u*h0*p
    dh = h1*p+t1*n*da
    dw = dh+m*da
    d = Price("1.742","7.14")
    e = Price("1.78","7.22")
    a, b = Price(1,"2.03"), Price(".038",".078")
    g, j = Price("2.11",".93","2.23"), Price("2.74","3.27","3.76")
    s, hs = Price(21,64), Price(134,470)
    z = Price(153,1177,215)
    w = root(39)*(rt+b)*a*u+root(105)*a*Price("2.03","1.328",".166")
    hh, ff = root(Q("3.5")), hs*f
    c1 = one_gradient(s*z**2+2*hs*dw*z)
    l = a*u*(t1+t*m)+b*g*a
    q1 = (rt+b)*l + b*rt*g*a
    point = Q("3.58")
    assert point**2>Q("12.75") and 2*point>=7
    assert (Q("5.4")+point*(rt*Q("5.44")+2)+rt*Q("3.85")/3+Q("7.4")/2)<46
    h4 = Price(46,0,46) + t1*m+t1*n*u*(t1+t*m)
    price32 = root(Q(".015"))*a*h4
    c2 = (one_gradient(2*ff*(a*g*w+q1*j*w+l*root(39)*a*u))
          +one_gradient(2*ff*price32*j*w,Q(3,2)))
    # high term with delta u, using fourth norms on the singular output
    udelta = 2*t*n*u
    u4 = Price(*(root(x*y) for x,y in zip((da.c,da.d,da.e),(udelta.c,udelta.d,udelta.e))))
    c3 = (one_gradient(2*ff*(root(18)*a*da+root(105)*a*u*(t1+t*m)*dh))
          +one_gradient(2*ff*root(39)*a*u4*h4,Q(3,2)))
    # change test g inside scalar middle, and its derivative
    v0 = t1+m*t
    dv0 = h1+m*h0
    gl = dv0*u+v0*u**2*n*h0
    gm = h0*u+t*u**2*n*h0
    gn = dv0*u**2+v0*2*u**3*n*h0+v0*u**2*h0
    hl = h2+m*h1+h1*n*u*v0+t1*n*gl
    hm = h1+h1*n*u*t+t1*n*gm
    hn = h1*u**2*v0+t1*gl+t1*n*gn
    verror = df*gl+f*(m1*gm+n1*gn)
    herror = df*hl+f*(m1*hm+n1*hn)
    c4 = one_gradient(2*hs*a*(root(39)*u*herror+root(105)*hh*u*verror))
    print("First terms",*(float(z) for z in (c1,c2,c3,c4,c1+c2+c3+c4)))
    assert c1<Q(".000004") and c2<Q(".000145") and c3<Q(".000251") and c4<Q(".000014")
    assert sum(map(Q,(".000004",".000145",".000251",".000014",".000154",".00000002")))<Q(".00057")
    assert sum(map(Q,(".000444",".0008",".00057",".00173")))<Q(".00355")


def check_external_forms():
    # Coexact levels, indexed by n>=1 in the four external dimensions.
    def scalar(n):
        return (n+1)*(n+2)*(2*n+3)//6

    for n in range(1,101):
        l = n*(n+3)
        d = 5*scalar(n)-scalar(n+1)-scalar(n-1)
        assert 2*d==n*(n+3)*(2*n+3) and d*(l+2)==3*l*scalar(n)
    x = Q(1,4)
    ex = exp_upper(Q(9,64))**4
    assert ex<Q("1.76")
    first = Q("3.04")+2*ex*(Q(14,8)+(Q(1,2)+x*Q(5,8))/4)
    second = 2*Q("3.04")+2*ex*(Q(44,8)+Q(5,2)*(Q(1,2)+x*Q(14,8))
                                  +Q(9,16)*(x/2+x*x*Q(5,8)))
    assert first<10 and second<35
    y = exp_upper(Q(1,16))
    assert (y-1)*4+2*y*(Q(14,8)+Q(9,4)*(Q(1,2)+x*Q(5,8)))+2*x<10
    assert (1/x**2+10/x)*x<15
    assert first+6*x<15 and (2/x**3+35/x**2)*Q(1,4)/Q("2.7")<65
    assert 65+4<70
    # Internal operator bounds, including the differentiated trace.
    c = Q(".987")/exp_upper(3*EPS)
    assert Q(".013")/(3*c)+2*EPS<Q(".0045")
    assert Q("3.5")*Q(".0135")+Q("4.5")*Q(".0045")==Q(".0675")
    assert exp_upper(Q(".135"))*Q(".87")<1
    assert exp_upper(Q(".0135"))*Q(9,8)<Q("1.141")
    assert Q(7,8)*Q(".87")*Q(".98")>Q(".74")
    assert 4/(3*c)+4/(3*c)+8*(1+9*EPS)<11
    assert 4/(3*c)+2/(3*c)+8*exp_upper(3*EPS)<11
    assert 4*2*(1+9*EPS)<11
    assert 8*(exp_upper(3*EPS)-1)<Q(".6")
    assert Q(".6")<2/(3*Q("1.005")*exp_upper(3*EPS))
    t = 10**8
    assert exp_upper(t*125*Q("3.573e-7")**2)<Q("1.01")
    rank = comb(11,4)+84*11
    rank_d = comb(10,3)+84
    assert rank==1254 and rank_d==204
    k = 4/VOLUME
    assert 15+6*k*t<16
    coeff = 4*(2*PI_HI)**8/256
    den = 4*PI*Q(".74")
    z = root(4*PI_HI*Q(".74"))
    gamma = Q(945,32)*root(PI,False)
    va = 4*(2*PI)**8*16*VOLUME*gamma/(PI_HI**5*root(PI_HI))
    _, norms = shifted_masses(2,1)
    bounds = (Q("2.364e-19"), Q("3.565e-17"), Q("5.449e-15"))
    assert all(norms[i]<va*bounds[i] for i in range(3))
    d = (1,z*(1/F+1/W),z*z/(F*W))
    u = 4*Q("1.141")
    mass = Q(945,32)*root(PI_HI)*sum(
        d[i]*gamma_ratio(2+i)*u**((9-i)//2)*(root(u) if i!=1 else 1)
        *bounds[i] for i in range(3))
    factor = 11*coeff*64*Q("1.01")/(16*PI**2*den**3*root(den,False))
    small = factor*mass*(rank*16*8+rank_d*70)
    count = prod(1+z*root(t)/l for l in (X,Y,U,V,Z,F,W))
    large = factor*count/(t**3*root(t,False))*((rank*15+rank_d*70)/t+rank*6*k)
    print("External form change",float(mass),float(small),float(large))
    assert mass<Q("6.11e-15") and small<Q("7.45e-8") and large<Q("6e-19")
    assert small+large<Q("7.5e-8")


def check_bundle_cuts():
    coeff = 4*(2*PI_HI)**8/256
    t, b, c = 10**8, Q("1.141"), Q(".74")
    d = 4*PI*c
    z = root(4*PI_HI*c)
    v = 16*VOLUME
    y = Y/X
    zeta = 1+Q(1,2)**6+Q(1,3)**6+Q(1,4)**6+1/Q(5*4**5)
    assert y<Q(".005")
    assert 2*zeta*(1+y**6)+2*Q("1.2")*Q("1.25")*y**5<Q("2.05")
    ranks = 1254-(1+84*4)
    assert ranks==917
    n, m = 8*ranks,204
    poly=[Q(1)]
    for length in (U,V,Z,F,W):
        scale = z if length in (F,W) else root(4*PI_HI*b)
        poly=[s+scale*r/length for s,r in zip(poly+[0],[0]+poly)]
    gamma = Q(945,32)*root(PI_HI)
    scale = 4*b
    bulk = 11*coeff*v*Q("1.01")/(d**3*root(d,False)*(4*PI)**2)
    long_sum = sum(poly[i]*gamma*gamma_ratio(i)*scale**((11-i)//2)
                   *(root(scale) if i%2==0 else 1)*Y**(i-11)*Q("2.05") for i in range(6))
    long_cost = bulk*(n+2*m)*long_sum
    count = prod(1+z*root(t)/l for l in (X,Y,U,V,Z,F,W))
    large = bulk*count/(t**5*root(t,False))*(ranks+m)
    cutoff = Q(".0001")
    assert 2*PI/max(F,W)>cutoff
    low = (11*coeff*v/(F*W)*Q("1.01")/(d*d*root(d,False))
           *cutoff**4/(32*PI**2)*(n+m)*gamma*gamma_ratio(4)
           *scale**3*root(scale)*Q("5.449e-15"))
    print("Bundle long, late, low",float(long_cost),float(large),float(low))
    assert long_cost<Q(".000091") and large<Q("2.3e-8") and low<Q("9e-7")
    assert long_cost+2*large<Q(".000091") and low+large<Q("1e-6")


def check_magnetic_first():
    weights = [comb(3,3-i) for i in range(4)]
    assert sum(n*comb(6,i) for i,n in enumerate(weights))==84
    assert sum(n*(choose(3,i-1)+choose(3,i-2)) for i,n in enumerate(weights))==21
    for i in range(4):
        assert weights[i]+(weights[i+1] if i<3 else 0)==comb(4,3-i)
    kappa = Q("3.573e-7")
    c = Q(".987")
    mu = Q("4.88e-8")
    mass = Q(255000000,256)
    assert 2*(Q(".000745")+1/c)<Q("2.03")
    square = 21*kappa**2/c*mass*(Q("2.03")+Q("10.1")*3/c)
    commute = (56*kappa*mu*Q(16,3)*Q(".018")*mass
               *(Q("10.03")*root(3*13/c**3)+Q("10.1")*root(13*66/c**5)))
    print("Curvature square and commutator",float(square),float(commute))
    assert square<Q(".000089") and commute<Q(".000035")
    assert sum(map(Q,(".000014",".000089",".000035")))==Q(".000138")


def magnetic_masses(j, degree, quadratic=True):
    """Short images after the common heat shift with II §385."""
    assert j in (0,1,2) and 0<=degree<=4
    step = Q(1,64)
    scale = 10**27
    decay = 1/(1+step+step**2/2+step**3/6)
    weight = Q(1)
    k = 4 if quadratic else 2
    sums = [[Q(0),Q(0)] for _ in range(degree+1)]
    for n in range(32*64):
        left = n*step
        right = left+step
        c = (1+left)/2
        a = 9-j
        numerator = right**(a//2)*(root(right) if a%2 else 1)
        for i,delta in enumerate((0,k//2)):
            factor = numerator*step*weight/c**3*(c/right)**delta
            for m in range(degree+1):
                sums[m][i] += Q(ceil(factor*scale),scale)
                factor /= c
        weight = Q(ceil(weight*decay*scale),scale)
    tail = 2**(3+degree)*(32**2+2*32+2)
    u = 4*PI_HI/(F*W)
    d = Q("0.59")*u*u if quadratic else u
    norms = [71494,10665100,1597160000,240871000000,36821000000000,
             5800000000000000,984000000000000000]
    return [exp_upper(Q(1,32))**32/root(PI,False)*sum(
        z*Q(2)**(-j-i)*gamma_ratio(i+j-1)*(r+tail*weight)*norms[i+j]
        for i,z,r in ((0,1,row[0]), (k,d,row[1]))) for row in sums]


def check_magnetic_middle():
    """Continuation and cell-unfolded heat columns on the magnetic plane."""
    k, c, P = Q("3.573e-7"),Q(".987"),Q("1e-4")
    b = Q(".00715")
    assert 2*k/P<b
    d = Q("1.42")
    assert 2+b/(1-b)<d*d
    assert 2*(k/P)**2/c < Q(".0051")**2
    assert 1/c+root(Q(".000745")**2+Q(".00182")**2)<Q("1.03")
    w = Q(".0431")
    dw = Q(".038")*2/c+Q(".0051")*Q("1.03")
    v = b+2*d*w+w*w
    vd = 2*(d+w)*dw
    print("Form norm",float(v),float(vd))
    assert v < Q(".132") and vd < Q(".242")
    inv = 1/(1-2*(Q(".132")+Q(".026")))
    assert inv<Q("1.463") and 2*inv<Q("2.925")
    assert Q("2.925")*(Q(".242")+Q(".208"))<Q("1.32")
    assert 4+root(Q("5.5"))*max(4,8/root(3,False),4*root(PI_HI/3))<Q("14.84")
    assert Q(".013")*Q("14.84")*Q("1.055")<Q(".206")
    assert Q(".013")*Q("14.84")*(Q("1.055")+Q(".058"))<Q(".218")
    assert 2*Q(".000018")+2+4*(1+9*EPS)<Q("6.001")


def magnetic_outer(n):
    """Bounds for Lambda^-1 V times a scalar thermal input at either shift."""
    assert n in (9,11)
    c = Q(".987")
    u, du, g, dg = map(Q,("1.055",".058",".206",".218"))
    k, mu = Q("3.573e-7"),Q("4.88e-8")
    slope = Q("1.03")
    rho, rel = k/root(c,False),Q(".0051")
    size = comb(n,3)
    rotation = 2*comb(n-2,2)
    a2,b2 = (21,51) if n==9 else (39,105)
    counts = [comb(5,r)*comb(n-5,3-r) for r in range(4)]
    assert sum(t*k**2 for t,k in zip(counts,(Q(1,2),1,Q(1,2),1)))==b2
    assert sum(t*((5-r)*(r-1)**2+r*(r-3)**2) for r,t in enumerate(counts))==20*a2
    grad = mu*(root(a2)*Q("1.458")*u+root(b2)*(root(Q("4.5"))+g))
    grad_wave = mu*(root(a2)*Q("1.458")*du+root(b2)*dg)
    grad_d = 2/c*(grad+mu*root(a2)*Q(".038")*u)
    rot = root(rotation)*rho*(root(2)+root(2*(u-1)**2+g**2))
    rot_wave = root(rotation)*rho*root(2*du**2+dg**2)
    rot_d = root(rotation)*rho*slope*(root(2)+g)
    h = root(size)*rel*(3*mu+rho)
    h_d = (slope+2/c)*h
    base = grad+rot+h*u
    wave = grad_wave+rot_wave+h*du
    dot = grad_d+rot_d+h_d*u+8*wave
    print("Outer",n,*[float(v/k) for v in (grad,rot,h*u,base,dot,wave)])
    return base,dot,wave


def check_magnetic_pure():
    k = Q("3.573e-7")
    for n,ceilings in ((9,(14,33,Q("1.8"))),(11,(19,43,Q("2.4")))):
        assert all(a<k*b for a,b in zip(magnetic_outer(n),ceilings))
    m = (406000000,272000000)
    vals = magnetic_masses(2,1)
    assert all(a<b for a,b in zip(vals,m))
    a = Q("2.925")*(14**2*Q("1.32")+28*33)
    b = Q("2.925")*(14**2*Q("2.463")+28*Q("1.8"))
    price = (a*m[0]+b*m[1]*Q("6.001"))*k*k/256
    print("Pure nonlinear",float(a),float(b),float(price))

    assert a < 3460 and b < 1560
    assert (3460*m[0]+1560*m[1]*Q("6.001"))*k*k/256<Q(".001971")
    assert Q(".001971")+Q(".000138")<Q(".00211")
    assert Q(".03241")-Q(".00211")==Q(".03030")


def magnetic_real_mass(j):
    c = Q(".951")
    d = (1,Q(".59")*(4*PI_HI*c/(F*W))**2)
    norms = ((10665100,5800000000000000),(1597160000,984000000000000000))[j-1]
    return sum(a*Q(2)**(-j-i)*gamma_ratio(j+i)*m
               for i,a,m in zip((0,4),d,norms))/c**3


def check_current_rotation():
    c = Q(".951")
    k,mu = Q("3.573e-7"),Q("4.88e-8")
    assert mu < Q(".137")*k
    assert root(2*comb(9,2))*134 < 1138
    assert root(comb(8,2))*134*Q("1.01") < 717
    assert (Q("8.2")-Q("3.5"))**4 > 16*30
    assert Q(140) < Q("3.5")**4
    assert Q(".987")-Q(".036")==c

    def average(poly):
        moments = [Q(1),3/c,13/c**2,66/c**3]

        def ym(n):
            i = n//2
            return moments[i] if n%2==0 else root(moments[i]*moments[i+1])
        return sum(u*(42*ym(i)+Q("10.1")*ym(i+2)) for i,u in enumerate(poly) if u)

    def times(*args):
        out = [Q(1)]
        for poly in args:
            z = [Q(0)]*(len(out)+len(poly)-1)
            for i,a in enumerate(out):
                for j,b in enumerate(poly):
                    z[i+j] += a*b
            out = z
        return average(out)

    d = Q("8.2")
    e = Q("1.01")
    op = [0,2*d,Q(".137")]
    end = [d,e]
    rot = [d*e,1]
    comm = [Q(".137")*d*e/2,2*e]
    y = [0,1]
    m1,m2 = magnetic_real_mass(1), magnetic_real_mass(2)
    grad = 162*PI_HI*times(y,y,[d])*mu*m1
    scalar = 324*PI_HI*(times(y,y)+2*times(y,op,[d]))
    direct = 717*PI_HI*times(op)
    skew = 1138*PI_HI*(times(comm,end)+times(rot,y)+4*times(op,rot,end))
    common = EPS/256
    print("Magnetic scalar, leading rotations",float(m1),float(m2),
          float(common*grad),float(common*m2*k*k*(scalar+direct+skew)))

    assert m1<2900000 and m2<107000000
    assert common*grad<Q(".000640")
    assert common*m2*k*k*(scalar+direct+skew)<Q(".000194")
    assert common*(grad+m2*k*k*(scalar+direct+skew))<Q(".000834")


def magnetic_signed_cost(z,j):
    """Additional power of lambda for j=0,1,2 is 2-j. Factor 1/256."""
    rows = ((894000,483000,300000),(17800000,10700000,7360000),
            (406000000,272000000,209000000))
    x,y,w = rows[j]
    v = Q("6.001")*y
    if j==0:
        x += Q("1.5")*y
        v += Q("13.51")*w
    elif j==1:
        x = root(x*(x+Q("1.5")*y))
        v = root(v*(v+Q("13.51")*w))
    return (x*z.d+v*(z.c+z.e))/256


def check_magnetic_one():
    k,mu = Q("3.573e-7"),Q("4.88e-8")
    c,rt = Q(".987"),root(2)
    assert 2*Q(".000018")+2+4*(1+9*EPS)<Q("6.001")
    assert 16*Q(".000018")+Q("6.001")*Q("4.5")<Q("27.02")
    for j,bounds in enumerate(((894000,483000,300000),(17800000,10700000,7360000),
                                  (406000000,272000000,209000000))):
        assert all(a<b for a,b in zip(magnetic_masses(j,2),bounds))
    u = Price("1.055",".464",".058")
    f = Price("2.33","8.4",".234")
    s = Price(134,470)
    so = Price(21,64)
    d = Price("1.745","7.14")
    assert root(Q("3.00715"))+Q(".0066")*rt < d.c
    assert Q("5.02")*root(Q("2.01")) < d.d
    assert root(Q("4.5"))+Q(".206") < f.c
    assert 2*Q("1.005")*u.c*u.c < Q("3.5")
    assert root((Q(".218")*8)**2+Q("2.01")*(Q("5.02")*u.c+u.d)**2)<f.d
    assert root(Q(".218")**2+Q("2.01")*u.e**2)<f.e
    e = Price("1.79","7.23")
    assert d+Price(".038",".078")+Q(".0051")*Price(1,"1.03")<=e
    j = Q("2.925")*Price(1,"1.32","1.463")
    t = Price(2,0,2)
    n = Price(".026",".208")
    g = Price("2.11",".93","2.23")
    assert (t*n).series()*t<=g
    assert 2+root(Q("5.5"))*max(rt*(2+Q("1.72")*2/3), 2*root(3),root(3*PI_HI))<Q("12.5")
    g1 = Price("12.5",0,"12.5")*(1+n*g)
    rho = Price("1.01",Q("1.01")*Q("1.03"))
    a = Price(1,"2.03")
    # Leading V_a, rotations and H_0
    z = Price(root(Q("4.5"))+Q(".206"),8*Q(".218"),".218")
    va = root(39)*(Q("1.42")+Q(".038")*a)*a*u+root(105)*a*z
    w0 = root(2)+root(2*Q(".055")**2+Q(".206")**2)
    w2 = root(2*Q(".058")**2+Q(".218")**2)
    w = root(72)*Q("1.01")*Price(w0,Q("1.03")*(root(2)+Q(".206"))+8*w2,w2)
    h0 = root(165)*rho*(3*Q(".137")*a+rho)*u
    wl = root(72)*rho*Q(".137")*a*u*Q(1,2)
    # Prices on v, in units of k^2/lambda
    ca = (Q(".137")*a+rho)*g
    dav = Q(".137")*a*((Q("1.42")+Q(".038")*a)*g+rt*g1)
    rw = (rt+2*Q("1.42")*rho+2*Q(".038")*a*rho+Q(".0051")*rho*Price(1,"1.03"))*g
    first = root(18)*a*u+e*j*va
    second = e*j*h0+(ca+e*j*(dav+rw))*w+d*g*wl
    full = (root(18)*Q(".137")*a+root(28)*rho)*u+e*j*Price(19,43,"2.4")
    assert first<=Price(180,1424,271)
    assert second<=Price(1032,9030,2577)
    assert full<=Price(106,769,159)
    one = magnetic_signed_cost(2*s*f*first,1)*mu*EPS
    two = magnetic_signed_cost(2*s*f*second+so*full**2,2)*k*k*EPS
    print("First strain, indirect",float(one),float(two),float(one+two+Q(".000834")))
    assert one<Q(".013612") and two<Q(".000006")
    assert Q(".000834")+Q(".013612")+Q(".000006")<Q(".01446")
    assert Q(".03030")-Q(".01446")==Q(".01584")


def check_magnetic_weight():
    """Relative to the uniform warp in the moving pressure frame."""
    c = Q(".987")
    e = EPS
    assert 2*(-1+1/c) < Q(".0264")
    assert c**-2-1<Q(".0266") and Q("1.005")**2-1<Q(".0266")
    assert 4*Q(".013")/c**3<Q(".055")
    for a,s in ((21,64),(15,43)):
        assert c**-2*(s+4*Q(".013")*a/c)<68
        assert c**-2*a< Q("21.6")
    x = Q("24.5")
    r = exp_upper(x*e)
    assert 1/c**2*x**2*r/2<310
    # A shear derivative in either of two factors, plus the diagonal dot.
    tdot = (70*x*r+4*Q(".013")/c*x*x*r/2+12/c*(x+3)*exp_upper((x+3)*e))
    assert c**-2*tdot<2350
    assert Q("21.6")+310*e<22
    assert c**-2*(64+4*Q(".013")*21/c)+2350*e<68
    assert Q(".0266")+22*e<Q(".0267") and Q(".055")+68*e<Q(".056")


def check_magnetic_cutoff():
    """Common cutoff and lifted comparison before multiplication by weights."""
    rt = root(2)
    density = Q("1.004")
    assert Q("1.00715")<density**2
    assert Q("3.573e-7")*rt*10000<Q(".0051")
    assert Q(".00715")+Q(".0051")+Q(".0051")**2 < Q(".0124")
    assert Q("1.01")*(Q(".0051")+2*Q(".0051")**2)<Q(".0053")
    assert rt+1+Q(".0051")<Q("2.43")
    assert Q("1.01")*(1+2*Q(".0051"))<Q("1.03")
    assert Q("5.001")*rt+Q(".0051")*Q("1.01")<Q("7.12")
    assert root(Q("3.00715"))+Q(".0051")<Q("1.74")
    assert density**2*2<Q("2.02")
    assert Q("6.4")*Q(".0267")<Q(".18")
    y = density**2*Price(".0124",".0053")
    t = Price(2,0,2)
    psi = Price("1.74","7.12")**2*(t*y).series()*t
    assert psi <= Price("6.4",53,"6.6")


def check_centred_heat():
    rt = root(2)
    chi = Q("1.004")
    # One differentiated heat interval and the three coordinate commutators
    g = max(rt*(2+Q("1.72")*2/3), 2*root(3), root(3*PI_HI))
    assert chi*(2+g/root(2*Q("2.718"),False))<Q("4.1")
    assert 4+2*rt<Q("6.83") and 4+4*rt<Q("9.66")
    assert 2*rt+4/Q("2.718")+4<Q("8.31")
    assert (Q("6.83")+Q("4.1")*Q("9.66")+2*chi*Q("8.31"))/root(2,False)<46
    assert (2+2*chi+Q("4.1")*2*(1+chi))/root(2,False)<15
    # Squared norm in one column of the difference of normalized heat inputs
    a,b,c = Q(5,2), Q(35,4), Q(315,8)
    assert 1+a+b/4+9*a+3*b+c/4<2*8**2
    assert root(Q("4.5"))+Q(".0051")<Q("2.13")
    h = root(Q("4.5"))
    d = Price("2.006","7.12")
    y = Price(".0124",".0053")
    r = Price("2.43","1.03")
    t = Price("2.02",0,"2.02")
    z = d*t*(y*t).series()*h
    direct = Price("2.13","7.12")+z*y
    assert direct<=Price("2.25","8.5",".2")
    assert h*Price(1,"1.01")+z*r<=Price(25,150,25)
    assert d*8<=Price(17,57,0)


class Transport:
    """Common norm, flat commutator, and difference on f and Zf."""
    def __init__(self, a, r=0, p=0, q=0):
        self.a,self.r,self.p,self.q = (
            u if isinstance(u,Price) else Price(u) for u in (a,r,p,q))

    def __add__(self, x):
        return Transport(self.a+x.a,self.r+x.r,self.p+x.p,self.q+x.q)

    def __mul__(self, x):
        return Transport(self.a*x.a, self.r*x.a+self.a*x.r,
                         self.p*x.a+self.q*x.r+self.a*x.p,
                         self.q*x.a+self.a*x.q)

    def series(self):
        inv = self.a.series()
        return Transport(inv, inv**2*self.r, inv**2*(self.p+self.q*inv*self.r),
                         inv**2*self.q)


def check_transport():
    assert magnetic_masses(1,3)[3]<5770000
    assert Q(".000018")*(24+12+5)+Q("6.001")*(6+10+9)<166
    s=Transport(Price("2.02",0,"2.02"),Price("9.7",0,"9.7"),Price(46,0,46),Price(15,0,15))
    r=Transport(Price("2.006","7.12"),0,Price(1,"1.01"))
    y=Transport(Price(".0124",".0053"),0,Price("2.43","1.03"))
    w0=Transport(Price(".0266",".055"))
    w1=Transport(Price(".0267",".056"))
    u=Transport(Price(22,68))
    v=Transport(Price(310,2350))
    ps=r*(s*y).series()*s*r
    ps.a=Price("6.4",53,"6.6")
    middle=(ps*w1).series()*ps
    ret=(w0*ps).series()*(v+u*middle*u)*(ps*w0).series()

    f=Price("2.25","8.5",".2")
    z=Price("2.13","7.12")
    df1=Price(17,57)
    df0=Price(25,150,25)
    def mu(w,t):
        x,y,z,k=17800000,10700000,7360000,5770000
        if w:
            return (Q("6.001")*y,Q("6.001")*y+Q("13.51")*z,Q("6.001")*y+Q("27.02")*z+Q(166,4)*k)[t]
        return (x,x+Q("1.5")*y,x+3*y+Q(13,4)*z)[t]
    def m(w,h):
        return (mu(w,h//2) if h%2==0 else root(mu(w,h//2)*mu(w,(h+1)//2)))
    def val(z,h):
        return Q("3.573e-7")*EPS**2*249/256*(m(0,h)*z.d+m(1,h)*(z.c+z.e))
    vals=[val(f*f*ret.p+2*df0*f*ret.a,1),val(f*z*ret.q,2),val(2*df1*f*ret.a,3)]
    assert all(x<b for x,b in zip(vals,map(Q,(".001770",".000237",".000333"))))
    assert sum(vals)<Q(".00234")
    print("Nonlinear strain transfer",*[float(x) for x in vals],float(sum(vals)))


def check_full_gauge():
    """Degrees >=2 in the short flat comparison and the full gauge replacement."""
    t = Q(".25")
    delta = Q("1e-4")
    v5 = 16*VOLUME/(F*W)
    m6 = Q("5.8e15")/(483840*PI**3*VOLUME)
    coeff = 4*(2*PI_HI)**8/256
    low = coeff*v5*Q(720,64)/PI**2*m6*delta**3/(24*PI**2)
    assert low<Q("9.75e-6") and low/1000<Q("9.75e-9")
    bound = Q("9.75e-6")*336*t*2*(1+t)**5/(1-t)**7
    small = bound/(2*1000**2*Q(".005")*(1-Q(".013")/Q(".04")))
    print("Low Hessian",float(low),float(small))
    assert small < Q(".00001")
    flat = sum(map(Q,(".000454",".00001",".00039",".00012",".00076",".0008")))
    assert flat<Q(".00254")
    n = Q(".00254")+Q(".00234")
    b = Q(".00211")+Q(".01446")+n
    all_form = b+Q(".000091")+Q(".000001")+Q("7.5e-8")
    assert n==Q(".00488") and b==Q(".02145")
    assert all_form+Q("8e-34")<Q(".021543")
    assert Q(".03251")-Q(".021543")>Q(".01096")
    assert Q(".01584")-n==Q(".01096")
    print("Short flat nonlinear, curved gauge and remainder",
          float(flat),float(all_form),float(Q(".03251")-all_form))


def main():
    check_ghost()
    check_harmonic()
    check_window()
    check_hessian()
    check_flat_price()
    check_reflections()
    check_nonlinear()
    check_parallel_warp()
    check_anchor()
    check_pure_price()
    check_strain()
    check_frozen()
    check_quadratic_error()
    check_mixed_reference()
    check_first_remainder()
    check_external_forms()
    check_bundle_cuts()
    check_magnetic_first()
    check_magnetic_middle()
    check_magnetic_pure()
    check_current_rotation()
    check_magnetic_one()
    check_magnetic_weight()
    check_magnetic_cutoff()
    check_centred_heat()
    check_transport()
    check_full_gauge()


if __name__ == "__main__":
    main()
