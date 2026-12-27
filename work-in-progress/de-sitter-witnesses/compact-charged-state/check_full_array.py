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
    """All degree <= 2 moments in the six labels, plus s r^3 and s r^2."""
    halves = U/2, V/2, Z/2, F/12, SHEAR*W/2, W/2
    scale = lcm(*(v.denominator for v in halves))
    assert 10**24 < scale
    u0, v0, z0, t0, shear, w0 = (int(v*scale) for v in halves)
    total = [0]*7
    pairs = list(combinations_with_replacement(range(1, 7), 2))
    second = [0]*len(pairs)
    sr2 = sr3 = 0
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
                        vals = [DEN] + [DEN*x//d for x in (u,v,z,a,b,c)]
                        for i in range(7):
                            total[i] += weight*vals[i]
                        for index,(i,j) in enumerate(pairs):
                            second[index] += weight*vals[i]*vals[j]
                        r = vals[4]+vals[5]
                        sr2 += weight*vals[5]*r*r
                        sr3 += weight*vals[5]*r*r*r

    fac = 483840*PI**3*VOLUME
    tail = (483840*PI_HI**3*VOLUME*Q(11,6*RADIUS**6)
            *prod(Q(1,RADIUS)+2/d for d in (U,V,Z,F,W)))
    assert tail<Q(".000448")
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
    ms = [first[5], matrix[5][4]+matrix[5][5],
          fac*Q(sr2,UNIT*DEN**3),fac*Q(sr3,UNIT*DEN**4)]
    poly = [-120,585,-Q(1755,2),Q(3315,8)]
    third = 11*sum(x*y for x,y in zip(ms,poly))
    third_error = 11*(2*trunc*sum(map(abs,poly))+120*tail)
    print(count, "displacement groups, weight", float(mass), "tail below", float(tail))
    print("J_s'''(1)", float(third), "+/-", float(third_error))
    return first,matrix,third,third_error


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


def main():
    first,second,third,third_error = angular_moments()
    test_axes(first,second)
    check_homogeneous(first,third,third_error)
    check_modes()
    check_other_entries()


if __name__ == "__main__":
    main()
