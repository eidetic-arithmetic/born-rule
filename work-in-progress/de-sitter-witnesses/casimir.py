"""Enclose D of De Luca--Silverstein--Torroba (4.16), d_w=0, ell_11=1.

Input five positive rational lengths. Return D, gradient, Hessian w.r.t.
log lengths, each entry a pair of fractions.Fraction endpoints.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt

P = 1 << 112                 # integer units
r = Q(17, 16)                # t_j = (r**j / scale)**2
lo, hi = -140, 54
alias = Q(1, 10**15)
I = range(5)
pairs = list(combinations_with_replacement(I, 2))
indices = [()] + [(i,) for i in I] + pairs


def ceildiv(n, d):
    return -(-n // d)


def expminus(n, d):
    """Integer bounds for P exp(-x), x=n/d >= 0."""
    if n >= 128*d:
        return 0, 1
    # (1-x/k)^k <= exp(-x) <= (1+x/k)^(-k), k=2**96.
    # Repeated squares in units 1/P**2.
    k = d << 96
    L = (k-n)*P**2 // k
    H = ceildiv(k*P**2, k+n)
    for _ in range(96):
        L, H = L*L >> 224, ceildiv(H*H, P**2)
    return L >> 112, ceildiv(H, P)


def theta(B, d, m):
    """P times sum of x**a exp(-x) for a=0,1,2, x=B*(d+m*k)**2, k in Z."""
    n, q = B.numerator, B.denominator
    qL, qH = expminus(2*m*m*n, q)
    L0 = L2 = L4 = H0 = H2 = H4 = 0
    tail = 0
    end = ceildiv(192*q, n)
    for a in ((d,) if m == 2*d else (d, m-d)):
        l, h = expminus(a*a*n, q)
        u, v = expminus((2*a+m)*m*n, q)
        while a*a < end:
            z = a*a
            L0 += l
            H0 += h
            L2 += l*z
            H2 += h*z
            L4 += l*z*z
            H4 += h*z*z
            # u,v bound exp(-Delta x) with ratio exp(-2*m*m*B).
            l, h = l*u >> 112, ceildiv(h*v, P)
            u, v = u*qL >> 112, ceildiv(v*qH, P)
            a += m
        # x**k exp(-x/2) <= 3 (k=0,1,2); 3 exp(-96)<2**(-128).
        # Delta x >= D/q below, so geometric factor <= 1+2*q/D.
        D = (2*a+m)*m*n
        tail += ceildiv(P*(D+2*q), D << 128)
    if m == 2*d:
        L0, L2, L4, H0, H2, H4, tail = (x*2 for x in (L0, L2, L4, H0, H2, H4, tail))
    return [(L0, H0+tail), (L2*n//q, ceildiv(H2*n, q)+tail),
            (L4*n*n//(q*q), ceildiv(H4*n*n, q*q)+tail)]


def atan_inv(q):
    t = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(32))
    return t, t+Q(1, 65*q**65)


def pi_bounds():
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    return 16*a-4*d, 16*b-4*c


def factor(scale):
    a, b = pi_bounds()
    # h=2 log r=4 atanh(1/33).
    c = sum(Q(4, (2*j+1)*33**(2*j+1)) for j in range(12))
    d = c + Q(5, 33**25)
    # 128*kappa**2 / pi**(11/2) = 16384*pi**(5/2).
    l = isqrt(P*P*a.numerator//a.denominator)
    u = isqrt(P*P*b.numerator//b.denominator)+1
    t = 16384/(P*scale**11)
    return t*a*a*l*c, t*b*b*u*d


def casimir(lengths):
    U, V, F, W, Z = map(Q, lengths)
    # Hold scale fixed when taking derivatives. Each nonzero scaled length
    # component is >=1/2 and every one-dimensional spacing is >=1.
    scale = min(U, V, F/6, W, Z)
    assert scale > 0
    coeffs = [(x/scale)**2 for x in (U/2, V/2, F/12, W/2, Z/2)]
    L = [0]*len(indices)
    H = [0]*len(indices)
    for j in range(lo, hi+1):
        s = r**j
        B = [c*s*s for c in coeffs]
        wt = 2*s**11  # classes d and -d have equal contributions
        p, q = wt.numerator, wt.denominator*P**4
        T = [theta(B[i], 1, 2) if i in (0, 1, 4) else None for i in I]
        for d in (1, 3, 5):
            # 2j_s=d mod 12 implies 12j_t-10j_s=d mod 12.
            T[2] = theta(B[2], d, 12)
            T[3] = theta(B[3], d, 12)
            for k, idx in enumerate(indices):
                a = b = p
                for i in I:
                    x, y = T[i][idx.count(i)]
                    a *= x
                    b *= y
                L[k] += a//q
                H[k] += ceildiv(b, q)

    # Every product of at most two x_i factors times exp(-sum x_i/2)
    # is <=3. Each of the six theta products has 5 components.
    # For s<=1, each sum exp(-x_i/2) <= 2+sqrt(2*pi)/s <= 5/s.
    small = 18*5**5*r**(6*lo)/(r**6-1)
    # For s>=1, sum exp(-x_i/4) <= 2+2*sqrt(pi)/s <= 6.
    # sum x_i >= 5*s**2/4, so the large tail is bounded by
    # 18*6**5 sum s**11 exp(-s**2/4). Consecutive ratio < 1/2.
    s = r**(hi+1)
    assert s >= 24 and 2*r**11 < 1+(r**2-1)*s*s/4
    big = 36*6**5*s**11 / (1 << int(s*s/4))
    # In u=log(t), each monomial summand is const*exp(alpha*u-B*exp(u))
    # with alpha=11/2,13/2,15/2. Shift Fourier integrals by +/- i*pi/4.
    # Relative trapezoid error <=2*2**4/(exp(pi**2/(2*h))-1)<alias.
    # This applies to each positive monomial BEFORE diagonal subtraction.
    A, C = factor(scale)
    M = {idx: (A*Q(l, P)/(1+alias), C*(Q(h, P)+small+big)/(1-alias))
         for idx, l, h in zip(indices, L, H)}
    g = [(-2*M[i,][1], -2*M[i,][0]) for i in I]
    Hess = [[None]*5 for i in I]
    for i, j in pairs:
        a, b = M[i, j]
        if i == j:
            a, b = a-M[i,][1], b-M[i,][0]
        Hess[i][j] = Hess[j][i] = (4*a, 4*b)
    # Compact outward rounding for subsequent rational linear algebra.
    unit = M[()][0]
    K = (unit.denominator << 72) // unit.numerator + 1

    def pack(interval):
        a, b = interval
        return Q((K*a)//1, K), Q(-((-K*b)//1), K)

    return pack(M[()]), list(map(pack, g)), [list(map(pack, row)) for row in Hess]


if __name__ == "__main__":
    import sys
    lengths = sys.argv[1:] or ['187.651414076579','123.697372824537',
        '1253.39670101304','94.7186688748974','198.454008968510']
    D, g, H = casimir(lengths)
    print("Approximate lower endpoints (derivatives divided by D)")
    print(float(D[0]))
    for row in [g]+H:
        print(*[float(a/D[0]) for a, b in row])
    width = max(b-a for row in [[D], g]+H for a, b in row)
    print("Maximum interval width divided by D", float(width/D[0]))
    assert D[0] > 0 and width*10**11 < D[0]
    # Euler's identity and its first derivative.
    assert sum(a for a,b in g) <= -11*D[0] and sum(b for a,b in g) >= -11*D[1]
    for i in I:
        assert sum(a for a,b in H[i]) <= -11*g[i][0]
        assert sum(b for a,b in H[i]) >= -11*g[i][1]
