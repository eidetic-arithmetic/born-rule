"""Full-array mean strains and localized winding comparison in II.

Run python3 -B check_full_array.py from this folder. Only summaries use floats.
The seven lengths, shears, pi bounds and displacement normalization are the
same as in winding_pressure.py and check_wrapped_pressure.py.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, isqrt, lcm, prod

from check_vertical_shape import exp_upper
from check_wrapped_pressure import DX, DY
from winding_pressure import F, PI, SHEAR, U, V, VOLUME, W, X, Y, Z

EPS = Q("1e-6")
ALPHA, BETA = Q(".000745"), -Q(".00364")
PI_HI = PI + Q("1e-29")
RADIUS = 3600
DEN = 1 << 88
UNIT = 10**55
SLOTS = list(combinations(range(5), 3))


def angular_moments():
    """Degree <= 2 in the six labels, also multiplied by r, plus s r^3."""
    halves = U/2, V/2, Z/2, F/12, SHEAR*W/2, W/2
    scale = lcm(*(v.denominator for v in halves))
    assert 10**24 < scale
    u0, v0, z0, t0, shear, w0 = (int(v*scale) for v in halves)
    total = [0]*7
    pairs = list(combinations_with_replacement(range(1, 7), 2))
    second = [0]*len(pairs)
    mixed = [0]*len(pairs)
    sr3 = ninth_upper = 0
    radius, count = scale*RADIUS, 0
    axes = [[(d*i)**2 for i in range(1, ceil(Q(radius,d))+1, 2)] for d in (u0,v0,z0)]
    bound = ceil(RADIUS*(1+abs(SHEAR))*12/F)
    numerator = 16*UNIT*scale**11
    for n in range(1, ceil(Q(radius,w0))+1, 2):
        w = w0*n
        for m in range(-bound,bound+1):
            if (m-n)%12:
                continue
            t = t0*m + shear*n
            a,b,c = t*t,w*w,t*w
            for u in axes[0]:
                if a+b+u >= radius*radius:
                    break
                for v in axes[1]:
                    p = u+v+a+b
                    if p >= radius*radius:
                        break
                    for z in axes[2]:
                        d = p+z
                        if d>=radius*radius:
                            break
                        count += 1
                        # Common sign reversal of t,w and three independent signs.
                        weight = numerator//(d**5*isqrt(d))
                        ninth_upper += (weight+1)*d
                        vals = [DEN] + [DEN*x//d for x in (u,v,z,a,b,c)]
                        for i in range(7):
                            total[i] += weight*vals[i]
                        r = vals[4]+vals[5]
                        for index,(i,j) in enumerate(pairs):
                            value = weight*vals[i]*vals[j]
                            second[index] += value
                            mixed[index] += value*r
                        sr3 += weight*vals[5]*r*r*r

    fac = 483840*PI**3*VOLUME
    tail = (483840*PI_HI**3*VOLUME*Q(11,6*RADIUS**6)
            *prod(Q(1,RADIUS)+2/d for d in (U,V,Z,F,W)))
    assert tail<Q(".000448")
    fac_hi = 483840*PI_HI**3*VOLUME
    tail9 = fac_hi*Q(9,4*RADIUS**4)*prod(Q(1,RADIUS)+2/d for d in (U,V,Z,F,W))
    mass9 = fac_hi*Q(ninth_upper, UNIT*scale**2)+tail9
    assert mass9 < 425400000
    print("Ninth moment below", float(mass9))
    mass = fac*Q(total[0],UNIT*DEN)
    trunc = Q("1e-12")
    assert count==384147 and mass<12000
    assert (12000*(Q(100,DEN)+Q(4,scale)+Q("1e-26"))
            +count*fac/UNIT*2)<trunc
    first = [fac*Q(s,UNIT*DEN) for s in total]
    matrix = [[Q(0) for i in range(7)] for j in range(7)]
    for i in range(7):
        matrix[0][i] = matrix[i][0] = first[i]
    for (i,j),q in zip(pairs,second):
        matrix[i][j] = matrix[j][i] = fac*Q(q,UNIT*DEN**2)
    mr = [[Q(0) for _ in range(7)] for _ in range(7)]
    for i in range(7):
        mr[0][i] = mr[i][0] = matrix[4][i]+matrix[5][i]
    for (i,j),q in zip(pairs,mixed):
        mr[i][j] = mr[j][i] = fac*Q(q,UNIT*DEN**3)
    ms = [first[5], matrix[5][4]+matrix[5][5],
          mr[5][4]+mr[5][5],fac*Q(sr3,UNIT*DEN**4)]
    poly = [-120,585,-Q(1755,2),Q(3315,8)]
    third = 11*sum(x*y for x,y in zip(ms,poly))
    third_error = 11*(2*trunc*sum(map(abs,poly))+120*tail)
    print(count, "displacement groups, weight", float(mass), "tail below", float(tail))
    print("J_s'''(1)", float(third), "+/-", float(third_error))
    return first,matrix,third,third_error,mr


def matrix(n):
    return [[Q(0) for j in range(n)] for i in range(n)]


def exterior(M):
    """Action by the sum on three slots."""
    out = matrix(len(SLOTS))
    for i,I in enumerate(SLOTS):
        for j,J in enumerate(SLOTS):
            for a,b in product(range(3),repeat=2):
                if I[:a]+I[a+1:]==J[:b]+J[b+1:]:
                    out[i][j] += (-1)**(a+b)*M[I[a]][J[b]]
    return out


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def product_derivative(M,H,c,first,second):
    """Displacement coefficients at zero strain from degree-two moments."""
    d = sum(M[i][i] for i in range(5))/2
    sig = (H[0][0]+H[1][1])/2
    x = [Q(0)]+[2*c+M[i][i] for i in range(2,5)]+[H[0][0],H[1][1],2*H[0][1]]
    mean = dot(x,first)
    br = dot(x,second[4])+dot(x,second[5])
    vv = dot(x[4:],first[4:])
    r = first[4]+first[5]
    j6 = ((d+3*c+4*sig/3)*(11*r-6*first[0])-Q(11,2)*(11*br-6*mean)
          +11*(vv-br))
    coeff = [[4,6],[6,5]]
    j = matrix(2)
    for i,k in product(range(2),repeat=2):
        m = coeff[i][k]
        j[i][k] = 11*((d+5*c+sig)*first[m]-Q(13,2)*dot(x,second[m])
                      +sum(first[coeff[i][l]]*H[k][l] for l in range(2)))
    return j6,j


def fields(pi):
    q0 = (2*pi)**3
    ell = 8*q0/(U*V*F*Z)
    a = 4*F/(X*Y)
    s1 = 2*q0/(3*X*V*W*Z)-ell*SHEAR*DX
    s2 = 2*q0/(3*Y*U*W*Z)+ell*SHEAR*DY
    s3 = q0*79966/(X*Y*F*Z)-ell*DX*DY
    size = len(SLOTS)
    L,X0 = [[[Q(0)]*size for row in range(2)] for i in range(2)]
    i345,i235,i145,i125 = [SLOTS.index(slot) for slot in
                            ((2,3,4),(1,2,4),(0,3,4),(0,1,4))]
    L[0][i345] = a
    X0[0][i345],X0[1][i345] = -ell,ell*SHEAR
    X0[0][i235],X0[1][i235] = -ell*DY,s2
    X0[0][i145],X0[1][i145] = ell*DX,s1
    X0[0][i125] = s3
    return L,X0


def magnetic_jet(M,H,c,L,X0):
    d = sum(M[i][i] for i in range(5))/2
    sig = (H[0][0]+H[1][1])/2
    D = exterior(M)
    def add(A,B):
        return [[x+y for x,y in zip(row,line)] for row,line in zip(A,B)]
    def op(T,k,m,h):
        return [[k*t+m*dot(D[j],row)+h*sum(H[i][l]*T[l][j] for l in range(2))
                 for j,t in enumerate(row)] for i,row in enumerate(T)]
    P = add(L,X0)
    C = op(P,d-4*c+sig,-1,-1)
    Z6 = op(L,-sig/3-d,1,1)
    BX = op(X0,d-2*c+2*sig/3,-1,-1)
    BF = op(L,-d-2*c,1,1)
    az = VOLUME*sum(dot(p,z) for p,z in zip(P,Z6))
    a6 = VOLUME/2*sum(dot(p,t) for p,t in zip(P,C))+az
    a = [[VOLUME/2*(dot(BX[i],X0[k])-dot(L[i],BF[k])) for k in range(2)]
         for i in range(2)]
    return a6,a,az


def test_axes(first,second):
    def basis():
        for n,width in ((5,EPS),(2,3*EPS)):
            for i,j in combinations_with_replacement(range(n),2):
                M,H = matrix(5),matrix(2)
                D = M if n==5 else H
                D[i][j]=D[j][i]=width
                yield M,H,Q(0)
        yield matrix(5),matrix(2),EPS

    P = fields(PI)
    rows = []
    for M,H,c in basis():
        j6,j = product_derivative(M,H,c,first,second)
        a6,a,az = magnetic_jet(M,H,c,*P)
        b = [[a[i][k]-j[i][k] for k in range(2)] for i in range(2)]
        diag = b[0][0]-b[1][1]
        shear = (b[0][1]+b[1][0])/2
        mix = 4*b[1][1]-(a6+j6)+ALPHA*diag+BETA*shear
        rows.append((mix,az,b[1][1]))
    # Tail bounds at the level of the integrand. Truncated angular coefficients
    # are bounded by the absolute polynomial norm in six labels.
    assert Q("178.5")+(4+2*ALPHA+abs(BETA))*363 < 1640
    poly6 = (11+Q(11,2)*21)*(11*2+6)+11*(12+2*21)
    poly2 = 11*(11+Q(13,2)*21+6)
    assert EPS*(poly6+(4+2*ALPHA+abs(BETA))*poly2)<1
    assert 1640*EPS*Q(".000448")+2*Q("1e-12")<Q("1e-6")
    assert len(rows)==19
    for col,x,y in zip(zip(*rows),(".26830",".27497",".18094"),(".269",".276",".182")):
        bound = sum(map(abs,col))
        assert bound < Q(x) and Q(x)+19*EPS < Q(y)
        print("Coefficient sum",float(bound),"enclosed by",y)


def check_homogeneous(first,third,third_error):
    assert -Q("26492.92") < third < -Q("26492.91")
    assert third_error < Q(".6") and -26494 < third-third_error < third+third_error < -26491
    L,X0 = fields(PI)
    for i,j,m in ((0,0,4),(0,1,6),(1,1,5)):
        mag = VOLUME/2*(dot(X0[i],X0[j])-dot(L[i],L[j]))
        wind = 11*first[m]
        err = mag-wind+Q("11.727")*(i==j)
        assert abs(err)<Q(".0002")
        assert Q(".0002")+11*(Q(".000448")+Q("1e-12"))+Q("1e-12")<Q(".01")
        if i==j:
            assert wind+Q(".005") < (38617 if i==0 else 7825)
        print("Vertical entry",i+1,j+1,"truncated residual",float(err))


def check_modes():
    lam_hi,lam_lo = Q("1.2770e-13"),Q("1.2768e-13")
    tail = lam_hi*X**2/(8*PI**2*13000)+Q("1.2e-18")*X**2/48
    assert tail < Q("4.4e-7")
    for power,cap in ((4,Q("1.083")),(3,Q("1.203"))):
        assert sum(Q(1,n**power) for n in range(1,21))+Q(1,(power-1)*20**(power-1))<cap
    ycost = ((lam_hi*Y**2/(4*PI**2))**2
             *2*(Q("1.083")+Q("1.203")*PI_HI*X/(2*Y)))
    delta = 7*EPS
    assert tail**2+ycost+Q("1.51e-6")**2 < delta**2
    partial = sum((1-(4*PI_HI*n*Q(".0001"))**2/2)**2/(2*n**4) for n in range(1,7))
    assert (lam_lo*X**2/(8*PI_HI**2))**2*partial > (Q(".00336")+tail)**2
    k, v, w = Q(".987"),Q(".00342"),Q(".0034")
    p,pl,r,s = Q("8.3e-9"),Q("5.84e-9"),Q("5.9e-9"),Q("3.59e-7")
    b, z = Q("12.5")*EPS,Q("4.9e-12")
    eg = exp_upper(b)
    err = (p*(delta/k+10*EPS)+(eg-1)*Q("3.63e-7")/k**2)*Q("1.005")**2*eg
    assert err < z
    assert 7*120+Q(585,4)<1000
    cubic = 21542//2-Q(26494,6)*Q(".005")-1000*8700*Q(".013")**2/(24*k**4)
    assert cubic>10675
    assert VOLUME*p**2*delta*v/k<Q(".0008")
    assert VOLUME*z*((Q("2.2")*delta+Q("7.2")*EPS)*p+Q(".0036")*pl)<Q(".047")
    assert (VOLUME/2*p*p*b*Q("2.03")*delta/k+Q(".0036")*Q(".276")
            +VOLUME*p*p*Q("5.5")*EPS*Q("1.04")*w)<Q(".0017")
    assert sum(map(Q,(".0008",".047",".0017",".00004"))) < Q(".050")
    assert 2*7813*v*delta/k<Q(".00038")
    assert VOLUME*r*z*(Q("1.04")*delta+Q("7.2")*EPS)<Q(".00019")
    assert VOLUME*z*z/(2*k)<Q(".0055")
    L,X0 = fields(PI)
    assert VOLUME/2*max(abs(dot(X0[0],X0[1])),abs(dot(L[0],X0[1])))<17999
    h1,h2 = w*Q("4.4e-11"), w*pl
    assert VOLUME/2*b*(Q(".0035")*r*r+((2*r+z)*(h1+z)+(w*r)**2)/k)<Q(".00052")
    off = 3*EPS*(Q(".0035")*18000+VOLUME/2*((h1+z)*(s+z)+r*(h2+z))/k
                 +(w*18000+w*w*VOLUME*p*r/2)/k)
    assert off < Q(".0018")
    assert sum(map(Q,(".00038",".00019",".0055",".00004",".00052",".0018")))<Q(".009")
    print("New field cost below",float(err),"second quadratic coefficient above",float(cubic))


def check_other_entries():
    k, v, w, delta = Q(".987"),Q(".00342"),Q(".0034"),7*EPS
    p,pl,a,s,z = map(Q,("8.3e-9","5.84e-9","3.574e-7","3.59e-7","4.9e-12"))
    b = Q("12.5")*EPS
    assert VOLUME*p*p/2<16000
    assert (40000*v+16000*w)*delta/k<Q(".0014")
    assert VOLUME*s*z*(Q("1.04")*delta+Q("7.2")*EPS)<Q(".012")
    assert VOLUME*z*pl*Q("1.008")/(2*k)<Q("6.59")
    linear = VOLUME/2*b*(Q(".0035")*(s*s+a*a)+((2*s+z)*(w*pl+z)+2*a*w*p)/k)
    assert linear < Q("2.64")
    assert Q(".501")*VOLUME*b*b/(2*k)*((s+z)**2+a*a)<Q(".005")
    assert sum(map(Q,(".0014",".012",".0055","2.64",".005"))) < Q("2.68")
    assert Q("2.68")+Q("6.59") < Q("9.28")
    for ref,cap,cost in ((38617,43000,"5.2"),(7825,8700,"1.05"),(17400,19500,"2.35")):
        assert ref**2*Q("1.005")**5<cap**2*k**13
        assert cap*10*v**2/k**2<Q(cost)
    assert 38617*7825<17400**2
    assert (4*30+Q("9.75")+12)*11*13000*EPS*v/k+Q(".00042")<Q(".071")
    assert 2*(Q("2.68")+Q(".071")+Q(".01"))+Q("5.2")+Q("1.05")<12
    assert Q("9.28")+Q(".071")+Q(".01")+Q("2.35")<12
    assert 12*(ALPHA+abs(BETA))<Q(".053")
    vk = Q(".00336")**2
    c6 = 2*Q("11639.531")-Q("23325.973")+17750*vk-Q(".050")-Q(".155")-Q(".040")
    c2 = Q("7824.660")-Q("7812.934")+10675*vk-Q(".009")-Q(".007")
    g = exp_upper(8*EPS)
    gap = c6+4*c2/g-Q(".053")-Q(".269")-4*(g-1)*Q(".182")
    assert c2>0 and gap>Q(".044")
    print("Curvature-free lower bound above",float(gap))


def check_stationary_wall():
    k, h = Q(".987"), Q("1.005")
    assert Q("4.81e-8")**2 > Q("2.31e-15")
    assert 7*EPS+99*Q("4.81e-8") < 12*EPS
    g = exp_upper(5*EPS)
    change = h*g*(12*EPS*g/k+g-1)
    assert change < 19*EPS
    err = Q("8.4e-10")+2*31*EPS*Q(".00343")/k+(31*EPS/k)**2
    assert err < Q("2.18e-7")
    cost = Q("7801.58")*(exp_upper(8*EPS)*(1+Q("2.18e-7"))-1)
    assert cost < Q(".065")
    print("Stationary wall price below", float(cost))


def check_moving_field():
    k, h = Q(".987"), Q("1.005")
    p, r, s, y = map(Q, ("8.3e-9", "5.9e-9", "3.59e-7", "4.81e-8"))
    p1, z = Q("5.84e-9"), Q("5.4e-12")
    b, bp = Q("11.5")*EPS, Q("9.7")*EPS
    delta = 7*EPS
    # Order 125, 145, 235, 345 of the nonzero magnetic entries.
    for pi in (PI, PI_HI):
        L, X0 = fields(pi)
        assert sum((a+b0)**2 for row, line in zip(L, X0)
                   for a, b0 in zip(row[6:], line[6:])) < r**2
        assert sum(row[5]**2 for row in X0) < Q("4.4e-11")**2
        assert all(Q("1.008")*abs(row[5])+abs(row[7]) < Q("6e-9") for row in X0)
    assert 750*r < Q("4.5")*EPS and X/(4*PI)*Q(".0034")*r < Q("2.7")*EPS
    g0, g1 = exp_upper(Q("8.5")*EPS), exp_upper(Q("7.5")*EPS)
    d1 = (g1-1)*s/k+delta*p/k+b*y/k**2
    d02 = (g0*bp*(s+r)/k**2+(g0-1)*y/k**2
           +Q("4.5")*EPS*p+b**2*y/k**2+b*delta*p/k)
    assert d1 < Q("3.36e-12") and d02 < Q("4.10e-12")
    assert (Q("3.36e-12")**2+Q("4.10e-12")**2)*(h**2*g0)**2 < z**2
    assert y+bp*s+z < Q("4.82e-8")
    term = (Q("7.5")*EPS*(Q("1.008")*p1+z)+EPS*Q("6e-9")
            +Q(".501")*(Q("7.5")*EPS)**2*(s+z))
    assert 7*EPS*g0*Q("4.82e-8")/k**2+term/k < Q("4e-13")
    assert Q(".0034")*(Q("4e-13")+p1*delta/k) < Q("1.51e-15")
    assert Q("1.008")*Q("4e-13") < Q("4.04e-13")
    assert (1+h)/k**2 < Q("2.2")
    cross = VOLUME*(z*((Q("2.2")*delta+Q("7.2")*EPS)*p+Q(".0036")*Q("4.4e-11"))
                    +p1*Q("1.51e-15"))
    assert cross < Q(".005")
    assert VOLUME/2*p1*Q("4.04e-13") < Q(".54")
    print("Moving frame errors", float(d1), float(d02), "cross price below", float(cross))


def check_free_twist():
    """The two-slot dual for unbounded derivatives of the connections."""
    k, h, t = Q(".987"), Q("1.005"), Q(".992")
    p, a, r, z = map(Q, ("8.3e-9", "3.574e-7", "5.9e-9", "5.4e-12"))
    R, R1, R2 = map(Q, ("3.532e-9", "-7.36e-11", "3.531e-9"))
    assert R1**2+R2**2 < R**2
    b, c, j = Q("7.5")*EPS, Q("12.5")*EPS, Q("5.5")*EPS
    d, w, f = 7*EPS, Q(".0034"), Q(".008")
    assert exp_upper(8*EPS)-1 < 9*EPS
    for pi, g in product((PI, PI_HI), (1-9*EPS, 1+9*EPS)):
        L, X0 = fields(pi)
        S = [[ALPHA, BETA/2], [BETA/2, 4*g-ALPHA]]
        assert (ALPHA-Q(".00074"))*(S[1][1]-Q(".00074")) > (BETA/2)**2
        assert S[1][1]+abs(BETA/2) < Q("4.002")
        assert (4-ALPHA)*(4-S[1][1]) > (BETA/2)**2
        l = [L[0][9], Q(0)]
        assert sum(dot(row,l)**2 for row in S)<Q("7.1e-10")**2
        diff, err = 0, 0
        for i, v in ((7, [0,R2]), (9, [R1,0])):
            x = [row[i] for row in X0]
            m = [row[i]+q for row,q in zip(L,x)]
            diff += sum((v0-m0)**2 for v0,m0 in zip(v,m))
            err += sum((dot(row,[x0-v0 for x0,v0 in zip(x,v)])-m0-v0)**2
                       for row,m0,v0 in zip(S,m,v))
        assert diff<Q("2.4e-9")**2 and err < Q("3.1e-12")**2
    assert 4*(exp_upper(b)-1)<Q(".000031")
    assert 4*exp_upper(b)<Q("4.001")
    assert Q("7.1e-10")+4*f*Q("2.4e-9") < Q("8e-10")
    assert p/t+Q("7.1e-10") < Q("9.1e-9")
    # Remove only the row-two 345 component of S B_L L0/2.
    assert 2*3*EPS*a/k < Q("2.18e-12")
    e_col = Q(".0023")
    assert (e_col-ALPHA)*e_col > (BETA/2)**2
    remainder = (e_col*b*a+4*Q(".501")*b**2*a+Q(".000031")*f*Q("2.4e-9"))
    assert exp_upper(j)*remainder/k+(exp_upper(j)-1)*Q("2.18e-12") < Q("7e-15")
    rest = (Q("2.2")*d*p+Q("1.04")*d*Q("8e-10")+w/t*Q("3.1e-12")
            +(exp_upper(j)-1)*(Q("8e-10")/k+Q("9.1e-9"))+Q("7e-15"))
    assert rest < Q("2.5e-13")
    u = w*R/t
    joint = Q("1.231e-11")
    assert u**2+Q("2.18e-12")**2 < joint**2
    square = VOLUME/2*(h**2*exp_upper(c)*(joint+Q("2.5e-13"))**2
                      +Q("4.001")*(w*R)**2/k)
    assert square < Q(".168")
    price_y = z+(exp_upper(j)-1)*a+(exp_upper(c)-1)*Q("1.008")*p
    assert price_y<Q("7.48e-12")
    pairing = VOLUME*(Q("2.43e-12")*Q("7.48e-12")+u*d*z
                      +u*((exp_upper(c)-1)*Q("1.008")*p
                         +(exp_upper(j)-1)*f*r+Q(".501")*j*j*a)
                      +w/t*abs(R1)*j*a)
    assert pairing < Q(".0091")
    print("Free twist loss", float(square), "+", float(pairing),
          "dual remainder", float(rest))


def check_free_array():
    k, v, w, d = Q(".987"), Q(".00342"), Q(".0034"), 7*EPS
    p, pl, r, s = map(Q, ("8.3e-9", "5.84e-9", "5.9e-9", "3.59e-7"))
    b, z, a = Q("7.5")*EPS, Q("5.4e-12"), Q("3.574e-7")
    assert sum(map(Q, (".0008", ".0017", ".00004", ".005"))) < Q(".008")
    h1, h2 = w*Q("4.4e-11"), w*pl
    quadratic = VOLUME*z*z/(2*k)
    assert quadratic < Q(".00666")
    diag = VOLUME/2*b*(Q(".0035")*r*r+((2*r+z)*(h1+z)+(w*r)**2)/k)
    off = 3*EPS*(Q(".0035")*18000+VOLUME/2*((h1+z)*(s+z)+r*(h2+z))/k
                 +(w*18000+w*w*VOLUME*p*r/2)/k)
    assert VOLUME*r*z*(Q("1.04")*d+Q("7.2")*EPS) < Q(".00021")
    assert diag < Q(".00032") and off < Q(".00185")
    assert sum(map(Q, (".00038", ".00021", ".00666", ".00032", ".00185", ".00004"))) < Q(".0095")
    assert VOLUME*s*z*(Q("1.04")*d+Q("7.2")*EPS) < Q(".013")
    linear = VOLUME/2*b*(Q(".0035")*(s*s+a*a)+((2*s+z)*(w*pl+z)+2*a*w*p)/k)
    assert linear < Q("1.583")
    assert sum(map(Q, (".0014", ".013", ".00666", "1.583", ".005"))) < Q("1.61")
    assert 2*(Q("1.61")+Q(".071")+Q(".01"))+Q("6.25") < Q("9.64")
    assert Q("1.61")+Q(".54")+Q(".071")+Q(".01")+Q("2.35") < Q("4.59")
    assert ALPHA*Q("9.64")+abs(BETA)*Q("4.59") < Q(".024")
    vk = Q(".00336")**2
    c6 = 2*Q("11639.531")-Q("23325.973")+17750*vk-Q(".008")-Q(".065")-Q(".040")
    c2 = Q("7824.660")-Q("7812.934")+10675*vk-Q(".0095")-Q(".007")
    g = exp_upper(8*EPS)
    gap = c6+4*c2/g-Q(".024")-Q(".269")-4*(g-1)*Q(".182")-Q(".178")
    assert c2>0 and gap>Q(".025")
    print("Moving connections, stationary walls, gap above", float(gap))


def check_signed_jets(first, second, mr):
    def diff_matrix(c0):
        out = matrix(7)
        for i,j in product(range(7), repeat=2):
            v = int(i>3)+int(j>3)
            degree = int(i>0)+int(j>0)
            out[i][j] = ((c0-v)*second[i][j] + (Q(11,2)+degree)*mr[i][j])
        return out
    d6,d2 = diff_matrix(-4),diff_matrix(-3)
    bounds = []
    for g in (1-9*EPS, 1+9*EPS):
        values = []
        for n,w in ((5,EPS),(2,3*EPS),(1,EPS)):
            for i,j in combinations_with_replacement(range(n),2):
                M,H,c = matrix(5),matrix(2),Q(0)
                if n>1:
                    D=M if n==5 else H
                    D[i][j]=D[j][i]=w
                else:
                    c=w
                a = product_derivative(M,H,c,d6[0],d6)[0]
                b = product_derivative(M,H,c,d2[0],d2)[1]
                total = (a+4*g*b[1][1]+ALPHA*(b[0][0]-b[1][1])
                         +BETA*(b[0][1]+b[1][0])/2)
                values.append(abs(total))
        assert len(values)==19
        bounds.append(sum(values))
    assert max(bounds) < Q(".831")
    assert 4*Q("178.5")+Q(561,4)+Q("4.006")*11*(4*30+Q("9.75")+12) < 7200
    assert Q(".831")+19*(7200*EPS*Q(".000448")+30*Q("1e-12"))<Q(".832")

    def dd(i):
        return 11*(20*first[i]-65*mr[0][i]+Q("48.75")*(mr[4][i]+mr[5][i]))
    curv = ALPHA*(dd(4)-dd(5))+BETA*dd(6)
    assert -Q("111.06") < curv < -Q("111.05")
    assert (2*ALPHA+abs(BETA))*11*(20*Q(".000448")+1000*Q("1e-12")) < Q(".001")
    k = Q(".987")
    third = (ALPHA*(43000+8700)+abs(BETA)*19500)*120*Q(".013")/(6*k**3)
    assert third < 30
    # Uniform second K derivative of the combined strain jet.
    abs6 = 42*(Q("9.5")*17+33*3+Q("71.5")*3+33)*13000
    assert 8700*(43000+8700)<21300**2
    abs2 = 30*(30*8700+3*21300)
    extra = (2*ALPHA+abs(BETA))*30*33*11*13000
    v = Q(".00342")
    second_err = (abs6+Q("4.001")*abs2+extra)*v**2*EPS/(2*k**2)
    assert second_err<Q(".00191")
    assert Q(".832")*v+Q(".00191")+Q("5.01")*Q(".00042") < Q(".0069")
    print("Signed K-strain support", float(max(bounds)), "shape curvature", float(curv))
    print("Second derivative cost", float(second_err))

    # Simultaneously price the homogeneous terms. Only the signed tail matters.
    L, X0 = fields(PI)
    p2 = sum((x+l)**2 for row,line in zip(X0,L) for x,l in zip(row,line))
    two_wall = VOLUME*4*(2*PI)**3/(3*Z*X**2*U**2)
    j6 = 11*(first[4]+first[5])-6*first[0]
    m2 = VOLUME/2*dot(X0[1],X0[1])
    base = VOLUME*p2/2+two_wall+j6+4*(11*first[5]-m2)
    print("Signed homogeneous terms before tails", float(base))
    assert -Q(".000190") < base < -Q(".000189")
    assert Q(".00019")+6*Q(".000448")+100*Q("1e-12") < Q(".0029")
    vlow = Q(".003366")
    partial = sum((1-(4*PI_HI*n*Q(".0001"))**2/2)**2/(2*n**4) for n in range(1,13))
    assert (Q("1.2768e-13")*X**2/(8*PI_HI**2))**2*partial>(vlow+Q("4.4e-7"))**2
    assert ALPHA*2*Q("1.62")+abs(BETA)*Q("2.16") < Q(".0103")
    gap = (-Q(".0029")+(17750+4*(1-9*EPS)*10675-86)*vlow**2-Q(".269")
           -4*(9*EPS)*(12+Q(".182"))-Q(".0069")-Q(".0103")
           -Q(".008")-Q("4.001")*Q(".0095")-Q(".178")-Q(".155"))
    assert gap>Q(".0153")
    print("Both connections and arbitrary wall redistribution, gap above", float(gap))


def check_harmonic_response():
    """Uniform price of using a global marked period matrix in the length."""
    a = Q("2.5")*EPS
    g = exp_upper(a)
    close = g*(g*(g-1)**2+2*Q(".501")*a*a+EPS*(g-1))
    assert close < Q("15.1")*EPS**2
    t = Q("1.001")*EPS
    assert EPS+30*EPS**2 < t
    assert t**2/(2*(1-t))<Q(".51")*EPS**2
    shear = 4*(ALPHA*(43000+8700)+abs(BETA)*19500)
    assert 2*Q("9177.61")-Q("4.001")*Q("12616.55")-shear > -33000
    assert 2*Q("9177.66")-Q("3.999")*Q("12616.48")+shear < 0
    mean = 30*EPS**2*((Q("5.5")*6+Q(11,4))*13000
                      +Q("6.5")*Q("4.006")*11*13000)
    assert mean < Q(".00013")
    strain = Q("5.01")/2*13100*15000*t**2
    assert strain < Q(".0005")
    total = ((Q(".832")+Q("2.5")*EPS*33000)*Q(".00342")
             +Q("1.001")*Q(".00191")+Q(".00013")+Q(".0005"))
    assert total < Q(".0057")
    assert Q(".0153")+Q(".0069")-Q(".0057") >= Q(".0165")
    print("Period matrix error in squared strain units", float(close/EPS**2),
          "combined cost", float(total))


def check_transport_geometry():
    """Optical inverse and its response along the fixed-gravity direction."""
    k = Q(".987")
    e = EPS
    eta, g = 7*e, 1+9*e
    one = exp_upper(3*e)
    amax = one/k
    assert amax*(1+eta)**2 < Q("1.015")
    assert k/one/(1+eta)**2 > Q(".985")
    assert 1/Q(".985") < Q("1.016") and Q(".985")**7*Q("1.055")**2>1
    assert amax-(1-9*e)<Q(".014") and g-1/(Q("1.005")*one)<Q(".014")
    aerr = (one-1)/k
    assert 5*((exp_upper(2*e)-1)/k)**2 < (Q("4.6")*e)**2
    assert 2*(one-1)**2 < (Q("4.3")*e)**2
    a_lip = 1/k**2
    h0 = 2*Q(".014")*amax
    berr = 2*(Q(".014")*aerr+(one-1)/k**2)
    b_lip = 2*(2/k-(1-9*e))/k**2
    assert 5*aerr**2<(Q("6.9")*e)**2 and 5*a_lip**2 < Q("2.31")**2
    assert 5*berr**2<(16*e)**2 and 5*b_lip**2 < Q("4.9")**2
    assert (2*(amax*eta)**2+2*(one-1+eta**2*amax)**2) < (11*e)**2
    assert (2*(h0*eta)**2+2*((2*g+8)*(one-1)+eta**2*h0)**2)<(44*e)**2
    assert (2*g+8)*one*(1+eta)**2*Q("1.016") < Q("10.2")
    # Nuclear norm estimate, using ||SC||_* <= tr(S) ||C||.
    assert (5*h0+12*g*one)*(1+eta)**2*Q("1.016") < 13
    assert (Q(7,4)<Q("1.33")**2 and Q("1.016")*Q("10.2")<Q("10.4"))
    factor = exp_upper(Q("2.5")*e+Q("5.5")*Q("1.001")*e)
    assert factor*Q("11627.805") < 11630
    assert factor*425400000 < 426000000


def check_transport_moments():
    """Integrate the directional second derivative before summing over periods."""
    def mul(a, b):
        out = [Q(0)]*(len(a)+len(b)-1)
        for i,j in product(range(len(a)),range(len(b))):
            out[i+j] += a[i]*b[j]
        return out

    def add(*parts):
        return [sum(x[i] for x in parts if i<len(x)) for i in range(max(map(len,parts)))]

    def scale(n, a):
        return [x*n for x in a]

    g1 = [Q("1.33"),Q("1.016")]
    g2 = [Q(".5"),Q("2.032")]
    g3 = [Q(1),Q("6.096")]
    p2 = add(mul(g1,g1),g2)
    p3 = add(mul([Q("6.5"),Q("10.4")],p2),
             scale(Q("10.2"),add(scale(2,mul([Q("1.33"),Q("2.032")],g1)),g3)))
    a, k = Q(11,2), Q(".985")
    assert Q("1.008")**2*k>1

    def moment(polynomial, offset):
        def gamma(n):
            return 1/(a-1) if n==-1 else prod(a+i for i in range(n))
        return Q("1.055")*Q("1.008")*sum(
            c*gamma(i+offset)/k**(5+i+offset) for i,c in enumerate(polynomial))

    moments = [moment(g,j) for g in (p3,p2) for j in (0,-1)]
    assert all(x<b for x,b in zip(moments,(9000,1340,78,13)))
    print("Gaussian pressure moment bounds", [float(s) for s in moments])
    # h^2+d_* t envelopes for E Var K. The first row allows a short translation.
    def root(n):
        scale = 10**30
        return Q(isqrt(n.numerator*scale**2//n.denominator)+1,scale)

    # bounds for marked/absolute operators and short bridges
    for h,d,hor,rest,limit in (("1.51",Q(1,6),"6.9",11,".01353"),
                               ("0",Q(".34"),"6.9",11,".01187"),
                               ("0",Q(".34"),"4.6",Q("4.3"),".00403"),
                               ("0",Q(5),"4.6",Q("4.3"),".01204")):
        def price(m0,m1,err,lip,other):
            weight = Q(m0)*11630*EPS**2
            spread = weight*Q(h)**2+Q(m1)*Q(426000000,4)*d*Q("2.31e-15")
            return Q("1.016")*root((Q(err)*root(weight)+Q(lip)*root(spread))**2
                                    +other**2*weight)

        value = price(9000,1340,hor,"2.31",rest)**2/2
        value += price(78,13,hor,"2.31",rest)*price(78,13,"16","4.9",44)
        assert value<Q(limit)
        print("Transport price", h, float(d), "below", float(value))
    assert exp_upper(5*EPS)*exp_upper(EPS)*exp_upper(2*EPS)/(3*Q(".987"))<Q(".34")


def check_speed_change():
    """Stationary estimate, bias from the start, and rate of the process."""
    k, h = Q(".987"), Q("1.005")
    g = exp_upper(3*EPS)
    assert 1+9*EPS-1/(h*g)<Q(".014")
    assert g/k-1+9*EPS<Q(".014")
    assert h*exp_upper(4*EPS)/k<Q("1.02")
    assert exp_upper(8*EPS)/k*Q("2.31e-15") < Q("2.35e-15")
    assert Q("2.35")/(3*Q("2.31")) < Q(".34")
    assert (g-1)/k < Q("3.25")*EPS
    assert h*exp_upper(2*EPS)*(exp_upper(2*EPS)-1)/k < Q("3.25")*EPS
    assert h*exp_upper(2*EPS)/k**2 < Q("1.05")
    assert 2**2*(16**2+44**2) < (16*Q("6.5"))**2
    assert Q("4.9")<16*Q("1.05") and 7<Q("2.65")**2
    assert Q("1.016")*(13*Q("2.65")+16)/2<26
    assert 2*Q("1.02")+Q(".028")*3<Q("2.13")
    assert Q(".028")*3*Q("1.02")<Q(".086")

    def root(n):
        return Q(isqrt(n.numerator*10**60//n.denominator)+1,10**30)

    def price(p,q):
        return (Q("6.5")*EPS*root(11630*p)
                +Q("1.05")*root(Q(426000000,4)*q*Q("4.7e-15")))**2

    bias = 26*price(Q(78),Q(13))
    assert bias < Q(".00205")
    u, v = Q(9), Q("4.5")
    emin = Q(".985")
    price1 = price(u/emin**10,(u-1)/(v*emin**9))
    price2 = price(u*(u+1)/emin**11,(u-1)*u/(v*emin**10))
    law = (Q("2.13")*price1+Q(".086")*price2)/2
    assert law < Q(".000017")
    assert Q("1.02")*Q(".0041")+Q(".00205")+Q(".000017")<Q(".0063")
    print("Optical generator, bias",float(bias),"speed cost",float(law))


def check_closed_row():
    """Projection onto the unadjusted closed circle and the short-fiber remainder."""
    k, h, w = map(Q, (".987","1.005",".0034"))
    p,r,s,a,z = map(Q, ("8.3e-9","5.9e-9","3.59e-7","3.574e-7","5.4e-12"))
    b, eta = Q("7.5")*EPS, 7*EPS
    L,X0 = fields(PI_HI)
    assert max(U,V,Z)/(2*PI)<32
    assert sum(t*t for t in X0[0][:-1])*Q("1.008")**2<Q("5.9e-9")**2
    assert abs(X0[0][-1]) < s
    ref = VOLUME/2*r*z*(Q("1.04")*eta+Q("7.2")*EPS+(exp_upper(b)-1)/k)
    horizontal = VOLUME/2*eta*z*exp_upper(Q("8.5")*EPS)*Q("4.82e-8")/k**2
    deviation = Q(".0035")*s+(Q("5.9e-9")+z+(exp_upper(b)-1)*(s+z))/k
    vertical = VOLUME/2*eta*z*deviation
    # Pay for all derivatives out of the reserved curvature square.
    coeff = Q("4.001")*32*s*z
    quadratic = Q(".0007")
    assert (Q(".00074")-Q(".000031"))/h>quadratic
    price = VOLUME/2*coeff**2/(4*quadratic)

    h1,h2 = w*Q("4.4e-11"),w*Q("5.84e-9")
    diag = VOLUME/2*b*(Q(".0035")*r*r+(2*r*h1+(w*r)**2)/k)
    off = 3*EPS*(Q(".0035")*18000+VOLUME/2*(h1*s+r*h2)/k
                 +(w*18000+w*w*VOLUME*p*r/2)/k)
    constant = Q(".00038")+diag+off+Q(".00004")
    print("Closed row", *(float(x) for x in (ref,horizontal,deviation,vertical,price,diag,off,constant)))
    print("Closed row net price",float((ref+horizontal+vertical+constant)*Q("4.001")+price))
    assert ref<Q(".000159") and horizontal<Q(".000422")
    assert deviation<Q("7.25e-9") and vertical<Q(".000062")
    assert price<Q(".000000005")
    assert diag<Q(".000210") and off<Q(".000493") and constant<Q(".001123")
    assert Q("4.001")*sum(map(Q,(".001123",".000159",".000422",".000062")))+price<Q(".0071")
    assert Q(".0153")+Q("4.001")*Q(".0095")-Q(".0071")>Q(".0462")
    assert Q(".0462")+Q(".0069")-Q(".0053")>=Q(".0478")


def main():
    first,second,third,third_error,mr = angular_moments()
    test_axes(first,second)
    check_homogeneous(first,third,third_error)
    check_modes()
    check_other_entries()
    check_stationary_wall()
    check_moving_field()
    check_free_twist()
    check_free_array()
    check_signed_jets(first,second,mr)
    check_harmonic_response()
    check_transport_geometry()
    check_transport_moments()
    check_speed_change()
    check_closed_row()


if __name__ == "__main__":
    main()
