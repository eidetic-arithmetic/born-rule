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
    low = (Q("1.22e-9")*336*t*2*(1+t)**5/(1-t)**7
           /(2*1000**2*Q(".005")*(1-Q(".013")/rho)))
    assert low<Q("1e-8")
    print("Frozen quadratic",float(price),"low part",float(low))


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


if __name__ == "__main__":
    main()
