"""Exact checks for the tangent shift and interval return in II §§224–225, 229, 232."""

from fractions import Fraction as Q
from math import factorial, isqrt

from winding_pressure import U, V, F, W, Z, SHEAR, VOLUME, PI, floor, show

PI_HI = PI + Q(1, 10**30)


def shape_slope():
    t = -5*F/6 + SHEAR*W
    a = (F+t)**2 + W**2
    assert 51623 < a < 51624 and max(U**2, V**2) < a < min(6*W**2, F**2/5)
    assert Q(1, 2) < -t/F < Q(3, 2)
    c = a/(PI_HI*Z)**2, a/(PI*Z)**2
    show("optimal slope bound", c)
    assert Q(".13547") < c[0] <= c[1] < Q(".13548")
    for energy, limit in [(10, 13), (20, 54)]:
        assert floor(energy**2*c[0]) == floor(energy**2*c[1]) == limit
    lower = 2*VOLUME*483840*PI**3*(2/Z)**11
    assert lower > 1642059 > 141*Q("11627.8047")
    print("two unshifted terms exceed", 1642059)


# Fixed point denominators for squared thresholds, weights and endpoints.
S = 10**30
M = 10**50
LIMIT = 60
STOP = LIMIT**2*S
FACTOR = 2*256*PI**5*VOLUME/(U*V*F*W*(Z/2)**7)


def thresholds(h=0):
    """Map rounded-down squared thresholds to weights (unsigned, signed)."""
    unit = (PI*Z)**2
    ratio = Q(5, 6)-SHEAR*W/F
    assert 0 < ratio < 1 and PI*Z/F > Q(".49")
    assert min(PI*Z/length for length in (U, V, W)) > 3
    assert (PI_HI/PI)**2 - 1 < Q(1, 10**29)
    assert S*(PI*Z/F)**2 > Q(".24")*S+1

    def axis(length):
        return [floor(S*unit*i*i/length**2)
                for i in range(2+floor((LIMIT+1)*length/(PI*Z)))]

    zero = sum(S//r**7 for r in range(1, 2000, 2))
    weights = {0: (zero, zero)}
    count = 0
    u_axis, v_axis, t_axis = map(axis, (U, V, F))
    for mt, t in enumerate(t_axis):
        if t >= STOP:
            break
        center = floor(-ratio*mt)
        width = 2+floor((LIMIT+1)*W/(PI*Z))
        for ms in range(center-width, center+width+1):
            if mt == 0 and ms < 0:
                continue
            ts = t+floor(S*unit*(ms+ratio*mt)**2/W**2)
            if ts >= STOP:
                continue
            for mu, u in enumerate(u_axis):
                if ts+u >= STOP:
                    break
                for mv, v in enumerate(v_axis):
                    p = ts+u+v
                    if p >= STOP:
                        break
                    if not p:
                        continue
                    assert p*125**2 > STOP
                    copies = 2**(bool(mt or ms)+bool(mu)+bool(mv))
                    sign = 1-2*((mt+ms+mu+mv) % 2)
                    for r in range(1, 125, 2):
                        start = (p+h*S*(mu*mu+mv*mv+(mt+ms)**2))*r*r
                        if start >= STOP:
                            break
                        a, b = weights.get(start, (0, 0))
                        w = copies*(S//r**7)
                        weights[start] = (a+w, b+sign*w)
                        count += copies
    print("thresholds, nonzero multiplicity", len(weights), count)
    assert count+2000 < 10**8
    return weights


def primitive(x):
    """The three upper incomplete gamma values at sqrt(x/S), scaled by M**6."""
    u = isqrt(x*(M**2//S))
    power = approx = M
    for i in range(1, 42):
        power = power*u//(128*M*i)
        approx += -power if i % 2 else power
    for _ in range(7):
        approx = approx*approx//M
    g2 = M+u
    g4 = u**2*(u+3*M)+6*g2*M**2
    g6 = u**4*(u+5*M)+20*g4*M**2
    return (approx*g6*S**2, approx*g4*M**2*S, approx*g2*M**4)


def absolute_pieces(a, b, c, l, r, left, right):
    """Accumulate absolute integral and numerator of unresolved area bound."""
    low = 2*((a*l+b)*l+c)
    high = 2*((a*r+b)*r+c)
    mid = 2*a*l*r+b*(l+r)+2*c
    if min(low, high, mid) >= 0 or max(low, high, mid) <= 0:
        return abs(integral(a, b, c, left, right)), 0, 1
    if r-l == 1:
        return 0, max(abs(low), abs(high), abs(mid)), 1
    p = (l+r)//2
    center = primitive(p)
    i, u, n = absolute_pieces(a, b, c, l, p, left, center)
    j, v, m = absolute_pieces(a, b, c, p, r, center, right)
    return i+j, u+v, n+m


def integral(a, b, c, left, right):
    return (a*(left[0]-right[0])+b*(left[1]-right[1])+c*(left[2]-right[2]))


def return_masses(h=0):
    weights = thresholds(h)
    a = b = c = d = e = f = 0
    l = 0
    left = primitive(0)
    absolute = unresolved = pieces = common = shifted = 0
    for r in sorted(weights)[1:]+[STOP]:
        w, v = weights[l]
        a, b, c = a+v, b-2*v*l, c+v*l*l
        d, e, f = d+w, e-2*w*l, f+w*l*l
        right = primitive(r)
        shifted += integral(a, b, c, left, right)
        common += integral(d, e, f, left, right)
        i, u, n = absolute_pieces(a, b, c, l, r, left, right)
        absolute += i
        unresolved += u
        pieces += n
        left, l = right, r
    print("pieces and unresolved bound", pieces, float(FACTOR*unresolved/(4*S**4)))
    assert pieces < 10**8 and FACTOR*unresolved/(4*S**4) < Q("1e-12")
    error = roundoff()
    # F0(1/6) <= 6**10 F0(1). The full F0(1) is bounded by absorption.
    tail_ratio = 6**10 / sum(Q(50**k, factorial(k)) for k in range(151))
    baseline = FACTOR*common/(M**6*S**3)
    tail = (baseline+error)*tail_ratio/(1-tail_ratio)
    assert 0 < tail < Q("2e-8")
    if h:
        x = FACTOR*shifted/(M**6*S**3)
        show(f"signed at shape {h}", (x-error-tail, x+error+tail))
        lo, hi = {5: ("31390.12620", "31390.12622"), 20: ("94810.06224", "94810.06226"),
                  40: ("146828.13088", "146828.13090")}[h]
        assert Q(lo) < x-error-tail < x+error+tail < Q(hi)
        return
    for name, numerator, lo, hi in (
            ("signed", shifted, "11627.804237", "11627.804239"),
            ("absolute", absolute, "46366.967745", "46366.967747"),
            ("common", common, "1662283.111612", "1662283.111614")):
        value = FACTOR*numerator/(M**6*S**3)
        bounds = value-error-tail, value+error+tail
        assert Q(lo) < bounds[0] < bounds[1] < Q(hi)
        show(name, bounds)
    assert Q("1662283.111612")/Q("46366.967747") > Q("35.85")
    assert Q("1662283.111614")/Q("46366.967745") < Q("35.86")
    assert (Q("46366.967745")-Q("11627.804239"))/2 > Q("17369.58")
    assert (Q("1662283.111612")-Q("11627.804239"))/2 > Q("825327.65")


def roundoff():
    """Uniform integrated error for any of the three readings below LIMIT."""
    count = 10**8
    pref = 304
    assert FACTOR*(PI_HI/PI)**5 < pref
    dist = Q(4*125**2, S)+LIMIT**2*((PI_HI/PI)**2-1)
    assert dist < Q("1e-24")
    snap = 12*count*dist
    weight = 120*(Q(count, S)+Q(1, 6*1999**6))
    constant = 120*count*((PI_HI/PI)**5-1)
    # Taylor terms at u/128; all successive amplification factors are <= 1.
    err = Q(42**2, M)+Q(1, factorial(42))
    for _ in range(7):
        err = (2+err)*err+Q(1, M)
    assert err < Q("1e-44")
    p2 = LIMIT+1
    p4 = LIMIT**2*(LIMIT+3)+6*p2
    p6 = LIMIT**4*(LIMIT+5)+20*p4
    assert p6+2*LIMIT**2*p4+LIMIT**4*p2 < 10**11
    assert LIMIT**5 < 10**9
    endpoints = 2*count**2*(err*10**11+Q(10**9, M))
    loss = pref*(snap+weight+constant+endpoints)+Q("1e-12")
    assert loss < Q("1e-10")
    return loss


def finite_cost():
    a, b, c = Q("11627.804237"), Q("94810.06226"), Q("146828.13088")
    assert 2*Q("31390.12620")-Q("11627.804239") > Q("51152.44")
    assert a-3*b+2*c > 6*3000 and c-b > 2*3000 and 2*c-b > 3*3000
    assert a+8*(c-b) > Q("427772.353")
    assert Q("11627.804239")+8*(Q("146828.13090")-Q("94810.06224")) < Q("427772.354")


def resonance():
    from collections import Counter
    from math import lcm, prod
    t = -5*F/6+SHEAR*W
    scale = lcm(*(x.denominator for x in [U, V, F, W, t]))
    u, v, f, w, g = (int(x*scale) for x in [U, V, F, W, t])
    bound = 2*700*scale
    counts = Counter()
    for a in range(bound//u+1):
        for b in range(bound//v+1):
            for d in range(bound//w+1):
                for j in range(((-d*g-bound)//f), (-d*g+bound)//f+1):
                    if d == 0 and j < 0:
                        continue
                    mask = (a % 2, b % 2, j % 2, d % 2)
                    sq = (u*a)**2+(v*b)**2+(f*j+g*d)**2+(w*d)**2
                    if not any(mask) or sq > bound**2:
                        continue
                    counts[mask, sq] += 2**(bool(a)+bool(b)+bool(j or d))

    def envelope(r):
        return 2*prod(1+2*r/L for L in (U, V, W))

    for key, length2, mult, upper in [((1,1,1,1), u*u+v*v+(f+g)**2+w*w,8,159),
                                      ((0,1,0,0), v*v,2,62)]:
        shells = [(m, s, n) for (m, s), n in counts.items() if mult == 2 or m == key]
        assert min(s for m, s, n in shells) == length2 < (2*scale*upper)**2
        assert counts[key, length2] == mult
        assert all((5*n)**4*length2**9 < mult**4*s**9
                   for m,s,n in shells if (m,s) != (key,length2))
        assert (5*envelope(700))**4*upper**18 < (3*mult)**4*700**18
        assert (1+Q(6, 11))**2*700**2 < 3**13
        assert envelope(upper)/700 < Q(mult, 50)

        def exact_count(r):
            target = r*r*length2
            radius = isqrt(target)
            count = 0
            for d in range(key[3], radius//w+1, 2):
                last = target-(w*d)**2
                for a in range(key[0], isqrt(last)//u+1, 2):
                    last2 = last-(u*a)**2
                    for b in range(key[1], isqrt(last2)//v+1, 2):
                        rem = last2-(v*b)**2
                        root = isqrt(rem)
                        if root*root != rem:
                            continue
                        for x in ({root,-root} if root else {0}):
                            j, r0 = divmod(x-g*d, f)
                            if r0 or j%2 != key[2] or (not d and j < 0):
                                continue
                            count += 2**(bool(a)+bool(b)+bool(d or j))
            return count
        q = 31
        ns = [exact_count(r) for r in range(1,q+1,2)]
        assert ns == [mult]*len(ns)
        a2 = Q(length2,4*scale**2)
        low = sum(Q(n,r**11) for r,n in zip(range(1,q+1,2), ns))
        high = low+envelope(upper)/(7*q**7)
        def cosine(z,k):
            return sum((-1)**j*z**(2*j)/factorial(2*j) for j in range(k+1))
        def fourth(p, c, y):
            return 4*(483840*p**3*VOLUME*y/32)**4*c**26/((Z/2)**26*a2**9)
        y, z, lower, higher = map(Q, (("1.61737477", "1.61737479", "31806.1302", "31806.1303")
                                    if mult == 8 else
                                    (".62403266", ".62403268", "577651.4545", "577651.4547")))
        assert y**2 < 4*a2/Z**2 < z**2
        assert lower**4 < fourth(PI, cosine(PI_HI/26, 7), low)
        assert fourth(PI_HI, cosine(PI/26, 8), high) < higher**4
        show("winning rate constant", [lower, higher])


if __name__ == "__main__":
    shape_slope()
    finite_cost()
    resonance()
    for h in (0, 5, 20, 40):
        return_masses(h)
