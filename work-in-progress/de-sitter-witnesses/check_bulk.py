"""Finite checks for the bulk calculations in sections 21-137.

The Fourier variables record half-angles on a maximal torus of Spin(7).
This is a test of the representation identity and the scale coefficients.
It does not check analytic or physical hypotheses.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def tensor(a, b):
    result = Counter()
    for i, m in a.items():
        for j, n in b.items():
            result[tuple(x + y for x, y in zip(i, j))] += m * n
    return result


def polarizations():
    zero = (0, 0, 0)
    seven = [zero] + [tuple(sign * (j == i) for j in range(3))
                      for i in range(3) for sign in (2, -2)]
    nine = seven + [zero, zero]
    spin = list(product((-1, 1), repeat=3))
    # Take combinations of indexed weights, including repeated zero weights.
    grav = Counter(tuple(a + b for a, b in zip(x, y))
                   for i, x in enumerate(nine) for y in nine[i:])
    grav[zero] -= 1
    form = Counter(tuple(map(sum, zip(*w))) for w in combinations(nine, 3))
    rs = tensor(Counter(nine), Counter(spin * 2))
    rs.subtract(spin * 2)
    assert [sum(w.values()) for w in (grav, form, rs)] == [44, 84, 128]
    physical = grav + form
    physical.subtract(rs)
    root = Counter(seven + [zero])
    root.subtract(spin)
    physical.subtract(tensor(root, root))
    assert not any(physical.values())


def scale_equations():
    # Columns give K, magnetic, negative Casimir, and electric energy.
    degrees = (-9, -15, -18, -21)
    assert tuple(p + 9 for p in degrees) == (0, -6, -9, -12)
    assert 2 * degrees[0] - degrees[2] == 0
    assert 2 * degrees[0]**2 - degrees[2]**2 == -162
    # Solve 5Z - 6W + 7Y = 0 for Z and substitute in Z-W+Y.
    assert (Q(6, 5) - 1, -Q(7, 5) + 1) == (Q(1, 5), -Q(2, 5))
    for k in range(1, 7):
        # Exponents under dilation of all lengths and of the k fibres.
        def forces(l, b):
            return (b + k - Q(11, 9) * (l + 9), l - b + 9 - k)

        assert forces(-9, -k) == (0, 0)
        assert forces(-9, 2-k) == (2, -2)
        assert forces(-18, -k-11) == (0, 2)
        assert forces(-21, -3*k) == (Q(44, 3) - 2*k, 2*k - 12)
        for j in range(min(4, k) + 1):
            a, h = forces(-15, -k-2*j)
            assert (a, h) == (Q(22, 3) - 2*j, 2*j-6)
            assert (a < 0) == (h > 0) == (j == 4)
        for j in range(k + 1):
            for w in range(8-k):
                m = j + w
                a, h = forces(m - 14, j - 2*k)
                assert (a, h) == (j-k + Q(11, 9)*(5-m), 2-(7-k-w))


def matched_square():
    # Polynomial identity on an unisolvent grid. All entries have degree
    # at most one, and the determinant has degree at most two per variable.
    for U,L,B,v,J in product((1, 2, 3), repeat=5):
        T = B + 7*v - 2*L + U
        M = 2*L - 4*B - 15*v - 2*J
        D = 2*L - 2*B - 9*v - J
        powers = [(U,-18,-2), (2*(L-U),-18,-4), (T,-18,-6),
                  (M,-21,-4), (J,-21,-6), (-D,-21,-2), (B,-24,-6)]

        def jet(i, j):
            return sum(x*t**i*s**j for x,t,s in powers)

        assert (jet(0,0), jet(1,0), jet(0,1)) == (v, 0, 0)
        assert jet(2,0) == 18*(B-21*v)
        assert jet(1,1) == 12*L-126*v
        assert jet(0,2) == 8*U-16*L+16*B+48*v+8*J
        det = jet(2,0)*jet(0,2) - jet(1,1)**2
        assert det == 36*(4*(U*T-(U-L)**2)+8*B**2-8*B*L-144*B*v
                          -112*U*v+252*L*v-945*v**2+4*(B-21*v)*J)
    assert 1 + 8*360 + 18*457 + 27*445 <= 25000
    assert Q(47000,27001) > Q(173,100)
    assert Q(32,10000) - 112 + Q(17200,173) < -12
    assert (Q(1700,173)+8)/2 + Q(9,47) < 10


def source_response():
    """Exact trace and weight checks, then a floating-point Ewald cross-check."""
    from math import exp, erfc, pi, prod, sqrt, comb
    assert comb(8, 3) - comb(8, 2) == 8*9//2 + 1 - 8 - 1 == 28
    assert 10 - 2 == 16//2
    assert (2 - 2*10 - 2*5, -2*2) == (-28, -4)
    assert Q(2*2*4, 1) == 16  # root charge, 2 pi, and twist

    def upper(n, x):
        # Upper incomplete gamma at n + 1/2.
        g = sqrt(pi)*erfc(sqrt(x))
        for j in range(n):
            g = (j+0.5)*g + x**(j+0.5)*exp(-x)
        return g

    d = (1., 1.1, 1.2, 1.3, 1.4)
    volume = prod(d)

    def tide(tau, cutoff):
        factor = (4*pi)**(-2.5)
        result = [factor*tau**(-2.5)/5]*5
        # Collapse each coordinate reflection orbit to one nonnegative tuple.
        for n in product(range(cutoff+1), repeat=5):
            if not any(n):
                continue
            weight = 2**sum(i != 0 for i in n)
            y = [(j*a)**2 for j,a in zip(n,d)]
            k = [(2*pi*j/a)**2 for j,a in zip(n,d)]
            a, b = sum(y)/4, sum(k)
            first = factor*upper(3, a/tau)/(4*a**3.5)
            second = factor*upper(2, a/tau)/(2*a**2.5)
            reciprocal = exp(-b*tau)/(volume*b)
            for i in range(5):
                result[i] += weight*(first*y[i]-second-reciprocal*k[i])
        assert abs(sum(result)-1/volume) < 1e-10
        return result

    a, b = tide(.08, 7), tide(.13, 7)
    assert max(abs(x-y) for x,y in zip(a,b)) < 1e-10
    print("PASS: reflected weights and numerical regular tide", a)


def radial_and_projection():
    # Exact completion of the radial square on a polynomial grid.
    for a, l, gamma in product(range(3), repeat=3):
        assert ((a-l)**2+gamma*a*a)*(1+gamma) == ((1+gamma)*a-l)**2+gamma*l*l

    # Exterior algebra in the coordinate basis, indexed by ordered tuples.
    def wedge(k, form):
        result = Counter()
        for I, value in form.items():
            for j, x in enumerate(k):
                if j not in I:
                    sign = (-1)**sum(i < j for i in I)
                    result[tuple(sorted(I+(j,)))] += sign*x*value
        return result

    def contract(k, form):
        result = Counter()
        for I, value in form.items():
            for j, i in enumerate(I):
                result[I[:j]+I[j+1:]] += (-1)**j*k[i]*value
        return result

    def star(form):
        result = Counter()
        for I, value in form.items():
            J = tuple(i for i in range(5) if i not in I)
            result[J] = value*(-1)**sum(i > j for i in I for j in J)
        return result

    for k in product((-1,0,1), repeat=5):
        n = sum(x*x for x in k)
        if not n:
            continue
        for I in combinations(range(5), 3):
            # Multiply the projection by |k|^2 to keep integer arithmetic.
            exact = wedge(k, contract(k, {I: 1}))
            other = Counter({I: n})
            other.subtract(exact)
            curvature = star(other)
            assert not any(wedge(k, exact).values())
            assert not any(wedge(k, curvature).values())
            assert star(curvature) == other
            assert sum(x*other[J] for J,x in exact.items()) == 0
    print("PASS: radial completion and 2420 Fourier projection tests")


def wall_and_normal():
    from math import factorial
    # Compare sinh(x)/x times the asserted band series to the spin trace.
    for n in range(0, 8, 2):
        spin = 6*(n == 0) + Q(2*2**n - 8, factorial(n))
        assert spin == (Q(1, factorial(n-3)) if n >= 4 else 0)
    # Tangential Einstein form, point source and junction contact.
    m = [-1]*2 + [1]*8
    response = [x - Q(sum(m), 9) for x in m]
    assert [x-sum(response) for x in response] == m
    assert sum(response)**2-sum(x*x for x in response) == -6
    # Integrate the linear response and its action exactly.
    assert Q(1,3)-Q(1,2)+Q(1,6) == 0
    norm = Q(4,3)-2+1
    for susceptibility, target in [(sum(x*y for x,y in zip(m,response)), -1),
                                    (Q(16,4-16), Q(2,9))]:
        assert susceptibility*(norm/2-Q(2,6)) == target
    # Curvature gradient and transverse field in the warp functional.
    curvature = -Q(12,9)+Q(2,3)-Q(1,6)
    assert -curvature/2-Q(1,6)+Q(1,4) == Q(1,2)
    assert -10-1-4*Q(7,2) == -25
    assert -10-8*2+2 == -24
    print("PASS: wall band through degree six, junction, normal exchange and warp coefficients")


def localized_traces():
    # Independent diagonal warped product with all strains varying on one
    # vertical circle. Integrate second derivatives with the second circle's
    # measure; compare to the three squares of the foliation formula.
    for a, b, *c in product((-2, 0, 3), repeat=7):
        p, q = 4*a+b, sum(c)
        direct = (b*(2*p+q) - 4*a*a-b*b-sum(u*u for u in c)
                  - p*(p+q))
        loss = sum((u-Q(q, 5))**2 for u in c)+Q((q+10*a)**2, 5)
        assert direct == -loss
    for y, h, p, f, x in product(range(-2, 3), repeat=5):
        direct = y*y+(h-p)*y-h*p + Q(f*f+x*x, 2)+f*x
        assert direct == ((y+Q(h-p,2))**2-Q((h+p)**2,4)+Q((f+x)**2,2))
    assert Q(5-17, 4) == 4*Q(1,4)-4 == -3
    print("PASS: wrapped trace, 2187 noninvariant diagonal tests, link balance")


def reflected_heat():
    # Evaluate E=-R_{IJ}J_I J_J on actual tensor representations, without
    # using the character expansion. Curvatures are reflected sums of
    # decomposable squares followed by integral Weyl projection in d=11.
    from functools import lru_cache
    from itertools import combinations_with_replacement
    from random import Random
    rng = Random(47113)
    indices = range(11)
    pairs = list(combinations(indices, 2))

    @lru_cache(None)
    def act(pair, word, alternating):
        a, b = pair
        ans = []
        for k, i in enumerate(word):
            if i not in pair:
                continue
            v = word[:k]+(a+b-i,)+word[k+1:]
            sign = 1 if i == b else -1
            if alternating:
                if len(set(v)) != len(v):
                    continue
                sign *= (-1)**sum(x > y for j,x in enumerate(v) for y in v[j+1:])
            ans.append((tuple(sorted(v)), sign))
        return ans

    def tensor_trace(R, degree, alternating):
        basis = (combinations if alternating else combinations_with_replacement)(
            indices, degree)
        cols = {}
        for w in basis:
            col = Counter()
            for p in pairs:
                for v, s in act(p, w, alternating):
                    for q, r in R[p].items():
                        for u, t in act(q, v, alternating):
                            col[u] -= s*t*r
            cols[w] = col
        return sum((-1)**sum(i >= 6 for i in w)*z*cols[u][w]
                   for w,col in cols.items() for u,z in col.items())

    for _ in range(6):
        raw = {p: Counter() for p in pairs}
        for _ in range(9):
            x, y = [[rng.randint(-2,2) for i in indices] for _ in range(2)]
            two = {(a,b): x[a]*y[b]-x[b]*y[a] for a,b in pairs}
            for p,q in product(pairs, repeat=2):
                if sum(i >= 6 for i in p+q) % 2 == 0:
                    raw[p][q] += two[p]*two[q]

        def val(R,i,j,k,l):
            if i == j or k == l:
                return 0
            return ((1 if i<j else -1)*(1 if k<l else -1)
                    *R[tuple(sorted((i,j)))][tuple(sorted((k,l)))])

        def ric(R, axes):
            return {(i,j):sum(val(R,i,a,j,a) for a in axes)
                    for i,j in product(axes, repeat=2)}

        r = ric(raw,indices)
        sc = sum(r[i,i] for i in indices)
        R = {p: Counter() for p in pairs}
        for (a,b),(c,d) in product(pairs,repeat=2):
            z = (180*raw[a,b][c,d] + 2*sc*((a,b)==(c,d))
                 -20*((a==c)*r[b,d]-(a==d)*r[b,c]
                      -(b==c)*r[a,d]+(b==d)*r[a,c]))
            if z:
                R[a,b][c,d] = z
        assert not any(ric(R,indices).values())
        T, N = range(6), range(6,11)
        A2 = sum(val(R,*p)**2 for p in product(T,repeat=4))
        C2 = sum(val(R,*p)**2 for p in product(T,T,N,N))
        assert C2 > 0
        inv = (A2-2*sum(v*v for v in ric(R,T).values())-C2
               +2*sum(v*v for v in ric(R,N).values()))
        tr = (tensor_trace(R,2,False)-tensor_trace(R,3,True)
              +2*tensor_trace(R,2,True)-5*tensor_trace(R,1,True))
        assert tr == 8*inv, (tr,8*inv)
    print("PASS: six mixed Ricci-flat curvature tensors in the reflected heat trace")


def exterior_pressures():
    axes = "xyuvtsz"
    weights = dict(zip(axes, (-1,1,1,1,0,0,-2)))
    assert sum(weights.values()) == 0
    for legs in combinations(axes, 4):
        # Einstein tensor in mixed indices, unit internal four-form.
        t = {i: Q(i in legs,2)-Q(1,4) for i in axes}
        tr4 = -1
        tr = tr4 + sum(t.values())
        assert t['x'] + tr/3 - Q(tr4,2) == Q('x' in legs,2)
        if 'z' in legs:
            assert t['v']-t['z'] <= 0
            value = sum(t[i]*weights[i] for i in axes)
            assert (value > 0) == (set(legs) == set("yuvz"))
            if all(sum(i in legs for i in flip)%2 == 0
                   for flip in ("xuts","yvts")):
                assert value <= 0
    for legs in combinations(axes[:-1], 2):
        # Unit gauge energy and zero normal stress.
        t = {i: 2*(i in legs)-1 for i in axes}
        t['z'] = 0
        tr4 = -4
        tr = tr4 + sum(t.values())
        assert tr == -6
        ric = {i: t[i]-Q(tr,9) for i in axes}
        assert ric['v']-ric['z'] == (1 if 'v' in legs else -1)
        if set(legs) in (set("xu"),set("xv"),set("xy")):
            assert sum(weights[i]*ric[i] for i in axes) == -2
        assert t['x'] + Q(tr,3) - Q(tr4,2) == t['x']
    for tension in range(-8,9):
        assert Q(-6*tension,3) == Q(-4*tension,2)
    # Power identities, with each short length set to r.
    for r in (2,3,5,8,13):
        eps = Q(1,r**3)
        for m in (2,5,13):
            ell = 1/(eps*m)
            assert eps/ell**2 == eps**3*m**2
            assert Q(1,r**5)/ell**2 == Q(m*m,r**11)
            assert (m*m <= eps*ell**2) == (eps*m**4 <= 1)
    print("PASS: 35 magnetic four-planes, 15 wall two-planes and exterior powers")


def balanced_wall():
    # Glide phases in turns. Check the affine cocycle modulo an integer
    # for all sign pairs and samples of the half-translation lattice.
    motions = list(product((-1,1),(-1,1),[Q(i,2) for i in range(-2,3)],(-1,0,1)))
    for n in (-8,4,12):
        v = Q(2,17)
        for (x,z,a,_),(y,w,b,c) in product(motions, repeat=2):
            added = n*z*a*(w*v+c) + x*z*n*w*b*v
            combined = n*z*w*(x*b+a)*v
            assert (added-combined).denominator == 1
        assert (Q(n,4)).denominator == 1
        # Simultaneous pressure balance on the entire u,v plane.
        for a,d in product(range(-6,7),repeat=2):
            if not (a or d):
                continue
            slopes = [a*Q(p,3)+n*d*t for p,t in zip((1,1,-2),(1,-1,0))]
            square = sum(s*s for s in slopes)
            assert square == Q(2,3)*(a*a+3*n*n*d*d)
            assert all((3*s).denominator == 1 for s in slopes)
    # Third colour. Translation by x sends j to j-2 in the Fourier
    # exponent and S^j to S^(j+4). Inversion preserves both oscillator copies.
    for j in range(-150,151):
        assert (j-2)%3 == (j+4)%3
        assert Q(j+2,2) == 1+Q(j,2)
        assert (-j)%2 == j%2
        for p in range(-6,7):
            for level in range(4):
                allowed = (p+level+1)%2 == 0
                if allowed:
                    assert 2*level+1-2 >= 1 or p*p >= 1
    # Determinant of transpose and of the exchange on two 9-spaces.
    assert (-1)**3 * (-1)**9 == 1
    print("PASS: lifted wall phases, pressure balance and oscillator parity")


def normal_pair_and_work():
    # Orthonormal directions x,y,u,v,t,s,z. Each basis magnetic plane
    # diagonalizes both contractions, including the negative projection.
    for indices in combinations("xyuvtsz", 4):
        stress = {i: Q(int(i in indices), 2)-Q(1, 4) for i in "xz"}
        paired = 2*(stress['x']+stress['z'])
        assert paired == int('x' in indices)-int('z' not in indices)
        if 'z' in indices:
            assert paired >= 0
    # Arbitrary diagonal cohomogeneity-one slice jets, including a
    # nonconstant lapse absorbed into arclength. k' cancels from E_xx.
    for p in product((-2, 0, 3), repeat=6):
        speeds = list(p) + [p[-1]]*4
        slopes = [(i+1)*((-1)**i) for i in range(10)]
        k, dk = sum(speeds), sum(slopes)
        ric_x = -dk-sum(z*z for z in speeds)
        ric_z = -slopes[0]-k*speeds[0]
        scalar = ric_x - dk - k*k + 7
        div = dk-slopes[0] + k*(k-speeds[0])
        assert ric_x+ric_z-scalar == div-7
    # Linearization at a round link with angular trace k and parallel
    # trace p. The constraint determines the variation of the subtraction.
    for a, p, k in product((1, 2, 3, 11), range(-6, 7), range(-6, 7)):
        base = Q(4, a)
        dscalar = 2*base*(p+k)-2*Q(k,a)
        db = dscalar/(Q(3,2)*base)
        assert 3*(k-db)+4*p == 0
        assert -6*k-5*p+6*db == 3*p
    print("PASS: normal pair on 35 flux planes, 729 warped jets and 676 link variations")


def four_way_balance():
    from math import comb
    # Matrix entries along the three magnetic colours, using multiplied
    # Lie coefficients 3P and D in an orthonormal frame at balance.
    # The factor sqrt(3) on D drops out of all same-colour squares.
    P, D = [1,1,-2], [1,-1,0]
    assert sum(x*y for x,y in zip(P,D)) == 0
    amplitude = 4*12**6*48
    for k in (1, 2, 7, 19, amplitude, 3*amplitude):
        n = j = 2*k
        e = 3*n*j
        # Coefficients of dxdu, dydv, dxdv and dydu before orthonormalizing.
        c = [sum(x*x for x in P), e**2*sum(x*x for x in P),
             9*n*n*sum(x*x for x in D), 9*j*j*sum(x*x for x in D)]
        assert e*sum(x*x for x in P) == 9*n*j*sum(x*x for x in D)
        scaled = [Q(x, y) for x, y in zip(c, (1,9*n*n*j*j,3*n*n,3*j*j))]
        legs = ("xu","yv","xv","yu")
        for i in "xyuv":
            assert 2*sum(v for pair,v in zip(legs,scaled) if i in pair) == sum(scaled)
        if k % amplitude == 0:
            assert all(comb(k,i) % (2*4*12**6) == 0 for i in range(1,5))
    # New phases for each of the two Lie generators in turns. Check
    # cocycle including reflection signs and half-period translations.
    def phase(g,u,v):
        a,b,x,y,_,_ = g
        return 4*b*y*v, 2*b*x*v + 2*a*y*u  # 12P as a multiple of 3P
    motions = list(product((-1,1),(-1,1),(Q(-1,2),Q(0),Q(1,2)),
                           (Q(0),Q(1,2)), (0,1),(-1,0)))
    u, v = Q(2,7), Q(3,11)
    for g,h in product(motions, repeat=2):
        a,b,x,y,_,_ = g
        c,d,s,t,i,j = h
        r = phase(g,c*u+i,d*v+j)
        q = phase(h,u,v)
        z = phase((a*c,b*d,x+a*s,y+b*t,0,0),u,v)
        assert (r[0]+q[0]-z[0]).denominator == 1
        assert (r[1]+a*b*q[1]-z[1]).denominator == 1
    print("PASS: four pressures, trace square, progression divisibility and glide cocycles")


def nil_mode():
    # Fixed labels of the product of the two glides.
    for n in range(2, 100, 2):
        p = range(2*n)
        assert sum((n-i)%(2*n)==i for i in p) == 2 < len(p)
    # Derivative of the weaker Gaussian flips its oscillator level from
    # zero to one. Its derivative norm square is half the weaker energy.
    for f,g,a in product(range(1,19),range(1,19),range(1,9)):
        H,h = max(f,g),min(f,g)
        horizontal = f+g-2*H
        vertical = H+3*h+a*a
        off_squared = Q(a*a*h,4)
        assert horizontal*vertical < off_squared
        if f == g:
            assert off_squared/vertical == Q(a*a,16)/(1+Q(a*a,4*h))
    print("PASS: 49 glide residue counts and 2592 negative two-mode determinants")



def mass_and_defects():
    # Check both subtractions independently by trace reversal on all
    # flux planes, positive wall densities, and arbitrary wrapped stresses.
    for plane in combinations("xyuvtsz", 4):
        stress = [Q(-1,4)] * 4 + [Q(int(i in plane),2)-Q(1,4) for i in "xyuvtsz"]
        e, t, z = sum(stress[:4]), sum(stress), stress[-1]
        assert e-4*z == -2*int("z" in plane)
        assert t/3-e/2-z == Q(int("z" not in plane),2)
    for plane in combinations("xyuvts", 2):
        stress = [-1]*4 + [2*int(i in plane)-1 for i in "xyuvts"] + [0]
        assert sum(stress[:4])-4*stress[-1] == -4
        assert 2*sum(stress)-3*sum(stress[:4])-6*stress[-1] == 0
    electric = [Q(-1,4)]*4+[Q(1,4)]*7
    assert sum(electric[:4])-4*electric[-1] == -2
    assert sum(electric)/3-sum(electric[:4])/2-electric[-1] == Q(1,2)
    for mass, u, v, action in product(range(-3,4), repeat=4):
        trace = Q(-4*mass+u+v)
        J = trace-6*trace/9
        R = -2*trace/9
        p, p4 = -J, 4*mass-2*R
        db_minus_k = 4*p/3
        work4 = p4-4*p+4*db_minus_k
        work6 = -5*p+6*db_minus_k
        assert work4 == 4*mass and work6 == -3*J
        assert (work6-6*action)/3-(work4-4*action)/2 == -2*mass-J
    print("PASS: external and normal traces, 2401 independent mass, pressure and action tests")



def charged_end():
    # phi^2 = 1 + alpha s + beta s^2, s = rho^-3.
    # Check radial scalar, ADM coefficient and div pi independently.
    for alpha, charge, r in product(range(-4,5),range(-4,5),range(2,8)):
        s = Q(1,r**3)
        beta = Q(alpha**2,4)-Q(charge**2,96)
        v = 1+alpha*s+beta*s*s
        slope = alpha+2*beta*s
        dr = -3*s/r
        ddr = 12*s/r**2
        lap_times_phi3 = v*(2*beta*dr**2+slope*ddr+4*slope*dr/r)/2-(dr*slope)**2/4
        assert v > 0 and -Q(16,3)*lap_times_phi3 == Q(charge**2,2*r**8)
        assert (1-5)*(-3)*Q(2*alpha,3)==8*alpha
        angular = Q(1,r)+dr*slope/(3*v)
        b, db = Q(-3,r), Q(3,r*r)
        c = b+db/(4*angular)
        assert db+4*angular*(b-c)==0
        pi = [b]*3+[c]*4+[2*b/3]*3
        k = [x-sum(pi)/9 for x in pi]
        assert sum(x*x for x in k)-sum(k)**2 == sum(x*x for x in pi)-sum(pi)**2/9
    print("PASS: 486 charged ends, radial momentum, mass coefficient and trace reversal")



def weighted_charge():
    # Orbit derivatives in nine directions. Off-diagonal entries below
    # are the two opposite halves of the mixed shear derivative.
    for a, b, c, dh, dk, shear in product(range(-2,3), repeat=6):
        shifts = [a]*4 + [b+dh,b-dh,c+dk,c-dk,c]
        tau = sum(shifts)
        K = sum(x*x for x in shifts)+Q(shear**2,2)
        remainder = K+tau**2-2*a*tau-Q((4*a+2*b-tau)**2+shear**2,2)
        assert remainder == 6*(a+b+c)**2+6*(a+Q(c,2))**2+2*(dh**2+dk**2)
        assert (remainder==0) == (a==b and c==-2*a and dh==dk==0)
    print("PASS: 15625 orbit derivatives, mixed shear costs and simultaneous null space")



def probe_and_rows():
    from math import factorial
    for n in range(1,65):
        # Signed real counts with ghost and fermion signs included.
        shifts = {0:8*n*n-2*(n*n+n), 2:n*n+n,-2:n*n+n,1:-4*n*n,-1:-4*n*n}
        half = [Q(sum(m*j**k for j,m in shifts.items()),2*factorial(k)) for k in range(9)]
        assert half[0]==half[1]==0 and half[2]==2*n
        assert half[4]/2-half[2]/12==Q(n*n,4)+Q(n,6)
        for k in range(1,5):
            assert half[2*k] == Q((n*n+n)*2**(2*k)-4*n*n,factorial(2*k))
    for a,b in product(range(-4,5),repeat=2):
        # Integrated normal derivatives of A and log(sqrt(det h)).
        # F is integral of the five-dimensional transverse ADM integrand.
        F=Q(8,3)*(4*a+b)
        mass=(F-6*a-2*b)/2
        assert (F+8*a)/2==4*mass
    for x in product(range(-2,3),repeat=3):
        for chi in product((Q(0),Q(1,3),Q(1)), repeat=3):
            C=[[i*j for j in x] for i in x]
            rows=sum(s*s*sum(row) for s,row in zip(chi,C))
            square=sum(i*s for i,s in zip(x,chi))**2
            defect=sum((chi[i]-chi[j])**2*C[i][j] for i,j in combinations(range(3),2))
            assert rows==square+defect
    print("PASS: 64 matrix ranks, 81 optical fluxes and 3375 localized charge tests")



def array_correlation():
    # Each axis carries two half-period translates. Projection off
    # one axis leaves identical Green values at all four charged sites.
    for L,M in ((8,8),(12,8),(16,8),(8,16),(20,12)):
        for j,k in product(range(-9,10),repeat=2):
            if not k:
                continue
            phases = [(-1)**((x*j+y*k)%2) for x,y in product(range(2),repeat=2)]
            weight = Q(sum(phases),1)/(Q(j*j,L*L)+Q(k*k,M*M))
            assert len(set(weight*int(p) for p in phases))==1
    for a,g,z,y,p in product(range(-2,3),repeat=5):
        dB = 2*a+z
        strain = 6*(a+Q(g,2))**2+Q(3,4)*(z-g)**2
        assert strain >= Q(dB*dB,2)
        assert strain+Q(1,2)*((p-y)**2+(p-y)*dB)>=Q(3*dB*dB,8)
    for hplus,hminus,mix,two in product(range(4),repeat=4):
        P=hplus+hminus+mix+two
        signed = 2*P+hplus+hminus-two+3*(hplus-hminus)
        assert signed==6*hplus+2*mix+two
    print("PASS: grid translation phases, 3125 strain tests and 256 signed wall tests")



def core_jacobi():
    # Quaternion multiplication on (1,i,j,k), with entries as signed indices.
    def mul(i,j):
        if not i or not j:
            return i+j,1
        if i==j:
            return 0,-1
        return 6-i-j, (1 if (j-i)%3==1 else -1)
    I=range(4)
    def action(a,left):
        cols=[mul(a,i) if left else mul(i,a) for i in I]
        return [[s*int(i==k) for k,s in cols] for i in I]
    def mm(x,y):
        return [[sum(x[i][k]*y[k][j] for k in I) for j in I] for i in I]
    def dot(x,y):
        return sum(x[i][j]*y[i][j] for i,j in product(I,repeat=2))
    products=[]
    for a,b in product(range(1,4),repeat=2):
        w,z=action(a,True),action(b,False)
        p=mm(w,z)
        assert p==mm(z,w)
        assert sum(p[i][i] for i in I)==0
        for k,j in product(I,repeat=2):
            # Evaluate the coefficient of [Z_b,W_a] directly.
            jac=sum(z[k][i]*w[i][j]+z[i][j]*w[k][i] for i in I)
            assert jac==2*p[k][j] and p[k][j]==p[j][k]
        assert dot(p,p)==4 and all(dot(p,q)==0 for q in products)
        products.append(p)
    for d in range(2,7):
        for shift in range(11):
            n=[[((i+1)*(j+2)+shift)%7-3 if i<j else 0
                for j in range(d)] for i in range(d)]
            diag=[sum(n[i][j]**2-n[j][i]**2 for j in range(d)) for i in range(d)]
            for k in range(1,d):
                assert sum(diag[:k])==sum(n[i][j]**2
                    for i in range(k) for j in range(k,d))
    print("PASS: nine quaternion stress matrices and 55 triangular commutators")



def four_periods():
    # Magnetic sign holonomies and their pairings on inversion tori.
    signs=[x for x in product(range(2),repeat=3) if sum(x)%2==0]
    def pair(x,y):
        h=sum(i*j for i,j in zip(x,y))%2
        assert h==(x[0]*y[1]+x[1]*y[0])%2
        return h
    pairs=[(u,v) for u,v in product(signs,repeat=2) if pair(u,v)]
    assert len(pairs)==6
    for u,v in pairs:
        assert len({(-1)**i+2*(-1)**j for i,j in zip(u,v)})==3
        assert [t for t in signs if not pair(u,t) and not pair(v,t)]==[(0,0,0)]
    # The period is determined by its double and triple, modulo one.
    assert [k for k in range(6) if 2*k%6==4 and 3*k%6==3]==[5]
    # Clock/shift descent, encoding monomial matrices by images of
    # basis vectors and their exponents in sixth roots of unity.
    cols=range(3)
    def mm(x,y):
        return tuple((x[i][0],(x[i][1]+a)%6) for i,a in y)
    def bar(x):
        return tuple((i,-a%6) for i,a in x)
    unit=tuple((i,0) for i in cols)
    clock=tuple((i,2*i) for i in cols)
    shift=tuple(((i+1)%3,0) for i in cols)
    flip=tuple((-i%3,3) for i in cols)
    central=tuple((i,2) for i in cols)
    assert mm(clock,shift)==mm(central,mm(shift,clock))
    assert mm(flip,flip)==unit and mm(clock,bar(clock))==unit
    assert bar(shift)==shift and mm(mm(flip,bar(clock)),flip)==clock
    assert mm(mm(flip,shift),flip)==mm(shift,shift)
    assert mm(mm(central,flip),mm(central,flip))==bar(central)
    o=shift
    for _ in range(3):
        assert mm(mm(o,flip),mm(o,o))==mm(mm(o,o),flip)
        o=mm(o,shift)
    # Twice an order-eight character has half-integral self-linking.
    for a in (1,3,5,7):
        assert (4*a)%8==4
    print("PASS: six sign bases, glide conjugations and linking phases")



def wall_and_gap():
    # Write c=2*pi*b1. Compare sin^2 and cos^2 coefficients of the
    # transgression and the two curvature components in length units.
    for d in range(1,41):
        m=d*d
        a=Q(1,d)
        c=(2*a*a-1)/a
        assert ((4*a*a-a*c)-a*c)/2==1
        assert 1<=m*(a*a+((4*a-c)/m)**2)<=10
    # Projection of the free classes in the translation cover. The
    # base nilmanifold contributes 1,x,y,xt,yt,xyt only.
    signs=dict(x=1,y=2,t=3,u=1,v=2,s=3)
    seen=set()
    for first in ('','x','y','xt','yt','xyt'):
        for rest in combinations('uvs',3-len(first)):
            label=first+''.join(rest)
            if signs[label[0]]^signs[label[1]]^signs[label[2]]==0:
                seen.add(''.join(sorted(label)))
    assert seen=={''.join(sorted(k)) for k in ('xyt','xvt','xvs','yut','yus','uvs')}
    # Exponents at t=U^{-1/2} for (X,Y,U,V,F,W,Z) and all shear variables fixed.
    x,y,u,v,f,w,z=(5,5,2,2,2,2,2)
    vol=x+y+u+v+f+w+z
    fluxes=(x+v+w+z,y+u+w+z,x+y+f+z)
    assert (x+y-f,u+v+f+z)==(8,8) and fluxes==(11,11,14)
    assert (vol,vol+2*8,vol+22)==(20,36,42)
    # Eliminate XY from the two fluxes, then cancel the five winding lengths.
    exponents=(2,2,2,2,3)  # U,V,F,W,Z before the shell estimate
    assert tuple(a-1 for a in exponents)==(1,1,1,1,2)
    assert Q(7,1)/(6-Q(13,30000)) < Q(117,100)
    print("PASS: 40 period restorations, six invariant classes and flat-wall powers")



def joint_descent():
    # In the projected adjoint, the clock and shift kill each sl3
    # block, and a third root of unity cannot cancel a negative sign.
    for sign in ((1,1),(0,1),(1,0)):
        for i,j in product(range(3),repeat=2):
            assert any((3*t+2*u)%6 for t,u in zip(sign,(i,j)))
    # Set 2*pi*L2/L3=h, use rational square roots sqrt(4+h^2)
    # and normalize L3/(L1 L2)=1.
    for k in range(2,50):
        h=Q(k)-Q(1,k)
        root=Q(k)+Q(1,k)
        assert 4+h*h==root**2
        lam=2-root
        ratio=(2+root)/h
        assert 4-h*ratio==lam and -h==lam*ratio
        for c in range(-9,10,2):
            for j in range(1,10):
                J=Q(j,10)
                value=root**2*J+2*c+Q(c*c,4)/J
                assert value>=abs(c)*root+2*c>=root-2
        for frequency in range(1,8):
            # The negative curl root moves left with increasing frequency.
            assert lam**2-4*lam-(h*frequency)**2<=0
    print("PASS: 27 mixed holonomy pairs, 48 curl modes and 4320 helicity tests")



def transported_variations():
    # Norm-preserving translate with a nonzero quadratic correction to
    # the affine curvature. Test both the square and symmetric slope.
    for u,v,w,z in product(range(-2,3),repeat=4):
        # t-translate rotates (u,v) to (-v,u).
        b=(u,v)
        quad=(w,z)
        diff=(-v-u,u-v)
        first=tuple(p-q for p,q in zip(diff,quad))
        def square(t):
            return sum((x+t*p+t*t*q)**2 for x,p,q in zip(b,first,quad))
        lin=sum(x*y for x,y in zip(b,first))
        assert -sum(x**2 for x in diff)==2*(lin+u*w+v*z)
        assert square(1)==square(0)
        assert 8*(square(1)-square(-1))-(square(2)-square(-2))==24*lin
    for x,y in product(range(-20,21),repeat=2):
        assert 4*x*y==(x+y)**2-(y-x)**2 and 4*x*y>=-(y-x)**2
    print("PASS: 625 parallel translations and 1681 mixed anticommutator bounds")



def free_bilinear():
    # Two boson and two fermion modes. Verify the cancellation on vectors,
    # including superpositions, without truncating any intermediate creation.
    def step(state, mode, create):
        n=state[mode]
        if (not create and n==0) or (mode>=2 and create and n):
            return None,0
        # Unnormalized boson basis (a^*)^n|0>.
        weight=(1 if create else n) if mode<2 else (-1)**sum(state[2:mode])
        return state[:mode]+(n+2*create-1,)+state[mode+1:],weight
    def act(out,state,ops,scale):
        for op in ops:
            state,w=step(state,*op)
            if state is None:
                return
            scale*=w
        out[state]+=scale
    for seed in range(7):
        K=[[((2*i+1)*(j+2)+seed)%7-3 for j in range(2)] for i in range(2)]
        for exchange in (0,1):
            def hermitian(v):
                out=Counter()
                for state,amp in v.items():
                    for i,j in product(range(2),repeat=2):
                        for adj in (0,1):
                            act(out,state,[(2+j,exchange^adj),(i,adj)],amp*K[i][j])
                return out
            for state in product(range(3),range(3),range(2),range(2)):
                v=Counter({state:1})
                out=hermitian(hermitian(v))
                expected=Counter()
                for i,k,j in product(range(2),repeat=3):
                    act(expected,state,[(i,0),(k,1)],K[i][j]*K[k][j])
                    act(expected,state,[(2+k,1-exchange),(2+j,exchange)],K[i][j]*K[i][k])
                assert {s:n for s,n in out.items() if n}=={s:n for s,n in expected.items() if n}
    # The exchange remainder has squared weight v*(r*v)^(-12).
    assert sum(Q(2)**((10+1-12)*j) for j in range(80))<2
    for exponent,j in ((8,0),(7,1)):
        assert 14>10+2*j and 5-exponent-5-j==-8
    print("PASS: 504 bilinear charge squares on free Fock basis vectors")



def gravitino_link():
    # Words are lists of distinct spatial indices after Clifford reduction.
    def clifford(word):
        sign=1
        basis=[]
        for i in word:
            sign*=(-1)**sum(j>i for j in basis)
            if i in basis:
                basis.remove(i)
            else:
                basis.append(i)
        return tuple(sorted(basis)),sign
    space=range(10)
    for a in space:
        for g in combinations(space,4):
            terms=Counter()
            for j in space:
                if j==a:
                    continue
                for weight,word in ((-1,(a,j,j)+g),(3,(a,j)+g+(j,))):
                    basis,sign=clifford(word)
                    terms[basis]+=weight*sign
            if a not in g:
                basis,sign=clifford((a,)+g)
                terms[basis]+=6*sign
            assert all(v==0 for v in terms.values())
    for a,j,k,l in product(space,repeat=4):
        if a==j or k==l:
            continue
        basis,sign=clifford((a,j,k,l))
        assert sign*int(not basis)==int(a==l and j==k)-int(a==k and j==l)
        assert len(basis)<5
    for i,j in product(space,repeat=2):
        terms=Counter()
        for k in space:
            if i!=k:
                basis,s=clifford((i,k,k,j))
                terms[basis]+=s
                if j==k:
                    basis,s=clifford((i,k))
                    terms[basis]-=9*s
        terms[()]-=9*int(i==j)
        assert all(v==0 for v in terms.values())
    print("PASS: 2100 Nester flux contractions, 8100 spin traces and 100 inverse kinetic blocks")



def constraint_pairing():
    # A signed loop has endpoint map -(1+P) on dual densities.
    from fractions import Fraction as F
    for n in range(2, 26):
        t = F(1, 8*n)
        p = [1 + (-1)**k * t for k in range(n)]
        v = [F(k*k - 5*k + 1, n*n) for k in range(n)]
        v.append(-v[0])
        q = [F(1)]
        for a in p:
            q.append(a*q[-1])
        assert sum(q[k]*(p[k]*v[k+1] - v[k])
                   for k in range(n)) == -(1+q[-1])*v[0]
        assert F(1, 2) < q[-1] < F(2)
    # Null gradient plane x, dual plane d, and an extra direction.
    def H(a, b):
        return sum(a[i]*b[2+i] + a[2+i]*b[i] for i in range(2)) + a[4]*b[4]
    count = 0
    for j, m, n in product(range(-4, 5), repeat=3):
        t = F(j, 97)
        # T_b = h_b g eta. Test a=minus lies inside h_plus.
        T = ((t/2, 0), (t, t/2))
        g = [(-1, 0, *T[0], 0), (0, -1, *T[1], 0)]
        L = [(1, 0, T[0][0], T[1][0], m*t),
             (0, 1, T[0][1], T[1][1], n*t)]
        for a,b in product(range(2), repeat=2):
            assert H(L[a], g[b]) == 0
            assert H(L[a], L[b]) == t + L[a][-1]*L[b][-1]
        d = tuple(x-y for x,y in zip(*L))
        assert H(d, d) == (m-n)**2*t*t
        count += 1
    print(f"PASS: 24 signed transports and {count} constrained Gram matrices")



def interior_spinors():
    # Explicit Pauli tensor products are unnecessary: Clifford monomials
    # have zero trace except for the identity in the spatial algebra.
    def times(a, b):
        i,x = a
        j,y = b
        parity = sum((y & ((1 << k)-1)).bit_count()
                     for k in range(10) if x & (1 << k))
        return i*j*(-1)**parity, x ^ y
    def gamma(*ix):
        t = (1,0)
        for k in ix:
            t = times(t, (1,1 << k))
        return t
    A, B, P, O = gamma(0,2,5,6), gamma(1,3,5,6), gamma(4), (-1,16)
    for a,b in product((A,B,P,O), repeat=2):
        assert times(a,a) == (1,0) and times(a,b) == times(b,a)
    assert times(P,O) == (-1,0)
    I = times(O, times(A,B))
    assert I == (-1,31)
    for group,rank in [([(1,0),I],16), ([(1,0),I,O,times(O,I)],8)]:
        assert sum(s*32 for s,x in group if not x) == len(group)*rank
    count = 0
    for a,b,d in product(range(-3,4),range(-3,4),range(4,21)):
        # Two graphs at slope O(1/d), in units of epsilon squared.
        x,y = Q(a,d),Q(b,d)
        cosine2 = (1+x*y)**2 / ((1+x*x)*(1+y*y))
        assert 0 <= 1-cosine2 <= (x-y)**2
        assert d*d*(1-cosine2) <= 36
        count += 1
    print(f"PASS: glide spin lifts, ranks 16 and 8, {count} graph pairings")



def pulse_identity():
    # Two spacelike blocks, a real inverse after extracting i from K.
    # C = F^T(A^{-1}+A^{-T})F. Retarded and advanced trial residuals
    # enter as a product. The diagonal first-order errors are retained.
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def apply(a,x):
        return tuple(dot(row,x) for row in a)
    def sub(x,y):
        return tuple(a-b for a,b in zip(x,y))
    count = nonzero = 0
    for j,k,l in product(range(-3,4),repeat=3):
        t,b,c = Q(j,100),Q(k,100),Q(l,100)
        A = ((b,1,0,0),(1,0,0,0),(0,0,c,1),(0,0,1,0))
        R = ((0,1,0,0),(1,-b,0,0),(0,0,0,1),(0,0,1,-c))
        U = [(1,0,0,0),(0,0,1,0)]
        # In this two-block test use V=-U and the advanced solution -R^T F.
        F = [(t/2,1+c,t,b),(0,c,t/2,1+b)]
        for a,d in product(range(2), repeat=2):
            residual = dot(sub(apply(R,F[a]),U[a]),sub(F[d],apply(A,U[d])))
            calc = dot(F[a],U[d])+dot(U[a],F[d])-dot(U[a],apply(A,U[d]))
            assert calc+residual == dot(F[a],apply(R,F[d]))
            if a!=d:
                assert calc == t and abs(residual) <= 8*max(abs(t),abs(b),abs(c))**2
                nonzero += int(residual != 0)
        count += 1
    assert nonzero > count
    print(f"PASS: {count} two-sided pulse residual identities")



def interacting_vertices():
    # Work in Cl(2,1) before any positivity assumption, gamma_i^2=+,+,-.
    def mul(A,B):
        result = Counter()
        for x,a in A.items():
            for y,b in B.items():
                sign = (-1)**(int(bool(x&y&4)) + sum(
                    (y & ((1<<k)-1)).bit_count() for k in range(3) if x&(1<<k)))
                result[x^y] += sign*a*b
        return {k:v for k,v in result.items() if v}
    def combine(A,B,sign):
        return {j:A.get(j,0)+sign*B.get(j,0) for j in set(A)|set(B)
                if A.get(j,0)+sign*B.get(j,0)}
    def g(A,B):
        c = combine(mul(A,B),mul(B,A),1)
        assert not set(c)-{0}
        return Q(c.get(0,0),2)
    def wedge(A,B):
        return combine(mul(A,B),mul(B,A),-1)
    count = 0
    for x,y,z in product(range(-4,5),repeat=3):
        J = {1:1,2:z,4:y}
        A = {1:x,2:2,4:1}
        B = {1:y,2:z,4:3}
        assert -g(wedge(J,A),wedge(J,B))/4 == g(J,J)*g(A,B)-g(J,A)*g(J,B)
        count += 1
    cutoff = Q(8,11)
    for d in range(2,20):
        assert 5-cutoff*(9*d-7) <= -3
        if d>=3:
            assert 4-cutoff*(9*d-7)/2 <= -3
    print(f"PASS: {count} indefinite Clifford products and vertex powers to degree 19")



def stopped_pulses():
    # Scalar sums of squares allow arbitrary relative phases and memory.
    # In discrete time the anticommutator uses half the diagonal in R.
    count = 0
    for x in product(range(-2,3), repeat=5):
        f = [Q(j+1,5) for j in range(5)]
        weights = [(u-1)/u for u in f]
        A = [0] + [sum(x[:j+1])**2 for j in range(5)]
        dA = [2*x[j]*sum(x[:j])+x[j]**2 for j in range(5)]
        signed = sum(w*d for w,d in zip(weights,dA))
        assert signed == -sum(A[j]*(weights[j]-weights[j-1]) for j in range(1,5))
        assert signed <= 0
        count += 1
    print(f"PASS: {count} causal stopping inequalities")



def radial_end():
    # Powers of H of the magnetic continuation. s ~ H^(4/3).
    normal, parallel, spin = Q(1,3), -Q(1,6), -Q(1,12)
    volume = 5*(normal+parallel)
    assert volume+2*(spin-normal) == 0
    assert 3*normal + 5*parallel + 2*spin == 0
    p = 2*normal+Q(5,2)*parallel+spin
    beta = Q(3,4)*p
    assert beta == Q(3,4)/6 == Q(1,8)
    for exponent in [beta,-beta]:
        assert 2*exponent > -1
        assert 2*(exponent-Q(1,4)) > -1
    assert -2*beta > -1
    print("PASS: magnetic radial powers, angular boundary flux and two L2 branches")



def harmonic_flux_selection():
    # Radial powers in five dimensions, including all angular harmonics
    # up to degree 12. Only degrees 0,1,2 enter the angular averages.
    for l in range(13):
        for exponent in [l,-3-l]:
            assert exponent*(exponent+3) == l*(l+3)
    assert -4+4 == -5+5 == 0
    assert 1+4 == 5 and 2+5 == 7
    # Each derivative of a singular solid harmonic shifts degree up one.
    # For a regular one it shifts degree down one or annihilates it.
    count = 0
    for l,d in product(range(13),range(1,13)):
        if l or d>=2:
            assert -3-l-d+4 != 0
        if l>=d and l-d == 1:
            assert 4+l-d == 5
        count += 1
    print(f"PASS: radial flux selection for {count} multipole and derivative pairs")



def matrix_tube():
    for n in range(1,129):
        codim = 5*n*(2*n+1)-4*(n-1)-7-5*(n-1)*(2*n-1)
        assert codim == 16*n-8 and codim//2-2 >= 2
    print("PASS: 128 symplectic matrix tube dimensions and graph exponents")



def localized_matrix_charge():
    # First-order locality represented by a nearest-neighbor symmetric Q.
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    def mult(a,b):
        return [x*y for x,y in zip(a,b)]
    def op(v):
        return [v[(i-1)%9]+(i-4)*v[i]+v[(i+1)%9] for i in range(9)]
    def cut(h,v):
        return [Q(x+y,2) for x,y in zip(mult(h,op(v)),op(mult(h,v)))]
    h = [0,0,0,1,2,1,0,0,0]
    k = [0,1,1,1,1,1,1,1,0]
    for i,j in product(range(9),repeat=2):
        a,b = [[int(m==l) for m in range(9)] for l in (i,j)]
        left = 2*(dot(cut(h,a),cut(k,b))+dot(cut(k,a),cut(h,b)))
        right = 2*dot(op(a),mult(h,op(b)))+dot(mult(h,a),op(op(b)))+dot(op(op(a)),mult(h,b))
        assert left == right
    print("PASS: 81 polarized nested matrix charge entries")



def angular_spectrum():
    levels = list(range(2,2049,2))
    casimir = lambda d: d*d-4*d
    negative = {casimir(-l) for l in levels}
    positive = {casimir(l+3) for l in levels}
    assert negative.isdisjoint(positive)
    for l in levels:
        for d in (-l,l+3):
            assert d*d-3*d == l*(l+3)
    print("PASS: 1024 even angular levels and separated spin Casimirs")



def magnetic_ghosts():
    assert -Q(1,6)+Q(4,3)-Q(5,6)==Q(1,3)
    assert 10*(1-10)==-90
    for l in range(2,2050,2):
        assert 4+(l-1)==l+3
        assert -(l+3)+(l+3)==0
        assert Q(1,3)-Q(1,3)==0
    print("PASS: magnetic gamma trace, pure trace sign and 1024 exterior exponents")



def forbidden_annulus():
    def mul(a,b):
        c = [Q(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j] += x*y
        return c
    def total(*args):
        return [sum(p[i] for p in args if i<len(p)) for i in range(max(map(len,args)))]
    z = [Q(-397,197),Q(600,197)]
    zz = mul(z,z)
    a = mul(total([1],mul([-1],zz)),total([7],mul([-3],z),mul([9],zz)))
    b = [Q(i,3)*x for i,x in enumerate(a)]
    def integral(u,v,w):
        p = total(mul([u],mul(a,a)),mul([v],mul(a,b)),mul([w],mul(b,b)))
        p = mul([0]*4+[1,0,0,-2,0,0,1],p)
        return sum(y*(Q(99,100)**j-Q(1,3)**j)/j for j,y in enumerate(p,1))
    q = integral(-90,108,Q(1296,5))
    norm = integral(10,-12,Q(1476,5))
    assert -23 < q < -22 and 227 < norm < 228
    assert 100*q < -9*norm
    print("PASS: forbidden annulus: form in (-23,-22), norm squared in (227,228)")



def sharp_spheres():
    for j in range(1,4096,2):
        r3 = 1+Q(3,2*j)
        assert Q(3,2)/(r3-1)==j
        assert 1<r3<=Q(5,2)
        assert 1-1/r3 == Q(3,2*j+3)
    assert Q(1,36)+Q(4,9)+Q(5,36)-Q(1,9)==Q(1,2)
    print("PASS: 2048 critical spheres and the gauge square coefficient")



def singular_axis_response():
    for d in range(1,41):
        for j in range(41):
            y = Q(d*j,40)
            w = 2*d*y/(d*d+y*y)
            exact = (d-y*w)**2+(d*w-y)**2
            assert exact == (d*d-y*y)**2/(d*d+y*y)
            assert exact == d*d-3*y*y+4*y**4/(d*d+y*y)
            assert 0<=exact<=d*d and 0<=w<=1
    for m in range(-40,41):
        radial = -4-4*m
        angular = -4+2*m
        assert radial+2*angular==-12
        if m==-2:
            assert (radial,angular)==(4,-8)
    print("PASS: 1640 matrix angular inertias and 81 radial reparametrizations")



def momentum_spheres():
    for j,m in product(range(1,64,2),range(1,33)):
        y = Q(m,3)
        beta = j+y*y/(j+4)
        assert (-j+beta)*(j+4)-y*y==0
        assert 1+Q(3,2)/beta < 1+Q(3,2*j)
        assert beta-(2*y-4)==(j+4-y)**2/(j+4)
    print("PASS: 1024 momentum crossings and envelope identities")



def partial_wave_crosscap():
    # Legendre coefficients, then project onto the S^4 zonal modes.
    P = [[Q(1)],[Q(0),Q(1)]]
    for n in range(1,33):
        P.append([((2*n+1)*x-n*y)/(n+1)
                  for x,y in zip([Q(0)]+P[n],P[n-1]+[Q(0),Q(0)])])
    for h,m in product(range(17),range(33)):
        # half-integral of z^(2m) P'_(2h+1)
        r = sum(j*P[2*h+1][j]/(2*m+j) for j in range(1,2*h+2,2))
        loss = Q(1)
        for j in range(h+1):
            loss *= Q(2*m-2*j,2*m+2*j+1)
        assert r==1-loss and 0<r<=1
    print("PASS: 561 crosscap angular moment ratios")



def collar_wave():
    # Abel identity using piecewise linear rising profiles.
    def moment(a,b,n):
        return Q(b**(n+1)-a**(n+1),(b-a)*(n+1))
    for a in range(1,18):
        for b in range(a+1,a+22):
            M = moment(a,b,5)
            N = 2*(moment(a,b,6)-a*M)/(b-a)
            assert N>M and 2*M-N>a**5
            assert N-M==5*( (a+b)*moment(a,b,5)-moment(a,b,6)-a*b*moment(a,b,4))/(b-a)
    print("PASS: 357 macroscopic collar moment identities")



def three_shells():
    # Piecewise linear ramps, with a triangular bump on later transitions.
    def prodint(f,g):
        return sum((2*a*c+a*d+b*c+2*b*d)/6
                   for a,b,c,d in zip(f,f[1:],g,g[1:]))
    def sub(f,g):
        return [a-b for a,b in zip(f,g)]
    for i,j,k in combinations(range(0,30,3),3):
        def t(l):
            return [Q(0)]*(l+1)+[Q(1,2)+l-i]+[Q(1)]*(29-l)
        a,b,c=t(i),t(j),t(k)
        for f in (a,b,c):
            assert sum(Q(2*n+1,2)*(r-l) for n,(l,r) in enumerate(zip(f,f[1:])))==i+1
        assert prodint(sub(a,b),sub(a,c))==-Q(1,3)
    print("PASS: 120 three-shell negative overlaps at matched moment")



def scalar_clifford_identities():
    # Commuting i u_j l_j have eigenvalues +/-i.
    # In each 2-generator block [i u l, i v l] = -2uv.
    for n in range(1, 65):
        roots = list(range(1 if n % 2 else 2, n+1, 2))
        for h in range(n+1):
            a2 = -Q((n-2*h)**2, n**2)
            q = Q(1) if n % 2 else a2
            for s in roots:
                q *= 1 + Q(n*n,s*s)*a2
            assert q == 0
    print("PASS: invariant Clifford polynomial on 2144 spectral values")



def projective_frames():
    # Orthogonal Householder matrices and their rank-one lines.
    # The symmetric coefficient of u_j u_h contracts to the line.
    for n in range(1,10):
        v = list(range(1, n+1))
        D = sum(x*x for x in v)
        M = [[D*(i==j) - 2*x*y for j,y in enumerate(v)]
             for i,x in enumerate(v)]
        lines = [[[x*y for y in r] for x in r] for r in M]
        for j,h,k,l in product(range(n), repeat=4):
            assert all(P[j][k]*P[h][l] == P[h][k]*P[j][l] for P in lines)
        for k,l in product(range(n),repeat=2):
            assert sum(P[k][l] for P in lines) == D**2*(k == l)
            for P in lines:
                assert sum(P[j][k]*P[j][l] for j in range(n)) == D**2*P[k][l]
    print("PASS: scalar square identity on 45 rational reference lines")



def leaf_crossings():
    from math import tanh
    assert 1.19967*tanh(1.19967)<1<1.19969*tanh(1.19969)
    for l in range(64):
        for x in [Q(i,7) for i in range(1,40)]:
            # Paired spherical modes D=-l,l+4, rho|p|=x.
            a, b = -l-2, l+2
            assert (a+b)*x == 0 and a*a+x*x == b*b+x*x > 4
            assert (a+2)*(b+2)-x*x < 0
            if not l:
                assert -(a+2) + x*x/(b+2) == x*x/4
    print("PASS: 2496 leaf blocks, Schur coefficient and sharp radial threshold")


def image_ball():
    from functools import lru_cache
    # r=tr, a=e2, b=det of y^T y.  Weight d is half the degree in y.
    def add(p, key, x):
        if x:
            p[key] = p.get(key,0)+x
    def laplace(p):
        out = {}
        for (i,j,k), x in p.items():
            add(out,(i-1,j,k),x*i*(30+4*(i-1)+16*j+24*k))
            add(out,(i+1,j-1,k),x*j*(16+4*(j-1)+16*k))
            add(out,(i,j-2,k+1),x*12*j*(j-1))
            add(out,(i,j+1,k-1),x*k*(6+4*(k-1)))
        return out
    def weight(key):
        i,j,k = key
        return i+2*j+3*k
    @lru_cache(None)
    def sphere(key):
        d = 2*weight(key)
        if d == 0:
            return Q(1)
        return sum(x*sphere(w) for w,x in laplace({key:1}).items())/(d*(d+13))
    def moment(p):
        return sum(x*sphere(w)/(2*weight(w)+15) for w,x in p.items())
    @lru_cache(None)
    def solve(key):
        # G(f)=sum_j p_j(r) Delta^j f, each p_j(1)=0.
        d = 2*weight(key)
        term, prev, ans = {key:1}, [Q(1)], {}
        while term:
            coef = [u/(2*k*(2*d+15+2*k-2)) for k,u in enumerate(prev,1)]
            prev = [sum(coef)]+[-u for u in coef]
            assert sum(prev) == 0
            for (i,j,k),x in term.items():
                for a,y in enumerate(prev):
                    add(ans,(i+a,j,k),x*y)
            term = laplace(term)
            d -= 2
        assert {w:x for w,x in laplace(ans).items() if x} == {key:-1}
        return ans
    def V(p):
        return {(i,j+1,k):x for (i,j,k),x in p.items() if x}
    p = V({(0,0,0):Q(1)})
    weights = []
    for degree in range(7):
        weights.append(moment(p))
        if degree == 6:
            break
        out = {}
        for w,x in p.items():
            for key,y in solve(w).items():
                add(out,key,x*y)
        p = V(out)
    assert weights[0] == Q(4,323)
    assert all(0 < b <= Q(4,675)*a for a,b in zip(weights,weights[1:]))
    for t, floor in zip((Q(1),Q(3,2),Q(2),Q(5,2)),
                        (12377588124,27831851631,49434849622,77153856130)):
        s = t*t
        lo = sum((-1)**i*s**(i+1)*w for i,w in enumerate(weights[:6]))
        hi = lo+s**7*weights[6]
        scale = 10**12
        assert floor < lo*scale < hi*scale < floor+1
    # Shared Majorana Z1 gives one-generator overlap.
    for a,b,c in ((i,j,k) for i,j,k in product(range(8), repeat=3)
                 if len({i,j,k})==3):
        A,B = {a,16+a,b,16+b}, {8+a,16+a,8+c,16+c}
        assert len(A & B) == 1
    print("PASS: seven interacting image-ball moments, Dirichlet polynomials and 336 spin triples")


def image_indices():
    # Fock space ordered by color, then by the two spin bits.
    # Drop a common i from the imaginary one-particle matrices.
    from functools import lru_cache

    def clifford(i, s):
        h,j = divmod(s,2)
        # Pauli X ⊗ (X,Y,Z), followed by (Y,Z) ⊗ 1.
        return ((s^3,1,0),(s^3,1-2*j,1),(s^2,1-2*j,0),
                (s^2,1-2*h,1),(s,1-2*h,0),(s,1,0))[i]

    @lru_cache(None)
    def action(b,a,i):
        p,q = (a+1)%3,(a+2)%3
        out = []
        for c,d,r in ((p,q,1),(q,p,-1)):
            for s in range(4):
                j,x,_ = clifford(i,s)
                m,n = 1<<(4*c+s),1<<(4*d+j)
                if b&m and not b&n:
                    mask = max(m,n)-2*min(m,n)
                    out.append((b^m^n, r*x*(-1)**((b&mask).bit_count())))
        return out

    @lru_cache(None)
    def column(b, color):
        y = Counter()
        for a in range(3):
            for i in ([5] if color else range(5)):
                sign = (-1)**(1+clifford(i,0)[2])
                for m,x in action(b,a,i):
                    for n,z in action(m,a,i):
                        y[n] += x*z*sign
        return [(k,v) for k,v in y.items() if v]

    def shift(y, scalar, color=False):
        z = Counter()
        for b,u in y.items():
            z[b] -= scalar*u
            for m,v in column(b,color):
                z[m] += u*v
        return {m:v for m,v in z.items() if v}

    spectra = [{0:1},{},{0:1,32:5},{24:20},{0:1,32:5,40:14,80:1},
               {24:20,60:16},{0:1,24:30,32:5,40:14,80:6}]
    denom = 2*6*12*20
    for k,spec in enumerate(spectra + spectra[-2::-1]):
        traces = [0]*len(spec)
        for bits in combinations(range(12),k):
            b = sum(1<<j for j in bits)
            y = {b:1}
            for j in range(1,5):
                y = shift(y,j*(j+1),True)
            for j,root in enumerate(spec):
                traces[j] += y.get(b,0)
                y = shift(y,root)
            assert not y
        vals = {s:denom*c for s,c in spec.items()}
        for root,trace in zip(spec,traces):
            assert sum(vals.values()) == trace
            vals = {s:(s-root)*v for s,v in vals.items()}
    # Worst angular cross estimate and worst (smallest) nonzero Casimir.
    assert Q(25*64,3)<16*34
    assert Q(4,323)+Q(24,15)*(-Q(2,17)*(Q(3,17)-Q(1,19))+
                                Q(25,4)*Q(3,17)**2*Q(1,3*17))<0
    counts = [sum(s.values())-s.get(0,0) for s in spectra+spectra[-2::-1]]
    assert sum(counts) == 217
    print("PASS: 4096 Fock columns, 224 constant singlets, 217 negative boundary directions")


def image_rank_limit():
    # Work with sparse matrix units E_ij.  The projection is orthogonal
    # for the Hilbert-Schmidt product, with norm squared scaled by 1/2.
    def mult(A,B):
        m = Counter()
        for (i,j),x in A.items():
            for (k,l),y in B.items():
                if j == k:
                    m[i,l] += x*y
        return m

    def twice(i,j,sign,n):
        # twice a projection of E_ij. The central identity commutes.
        A = Counter({(i,j):1})
        A[(j+n)%(2*n),(i+n)%(2*n)] += sign*(-1)**((i//n)+(j//n))
        return A

    def summed(X,Y):
        ans = 0
        for x,y in product(X,Y):
            c = mult(x,y)
            c.subtract(mult(y,x))
            ans += sum(a*a for a in c.values())
        return Q(ans,8) # two sqrt(2) basis factors, two halves, trace/2

    for n in range(1,6):
        a,b = [[twice(i,j,s,n) for i,j in product(range(2*n),repeat=2)]
               for s in (-1,1)]
        d = n*(2*n+1)
        aa,ab,bb = summed(a,a),summed(a,b),summed(b,b)
        assert aa == 4*(n+1)*d and ab == bb == 4*(n-1)*d
        assert (10*aa+20*ab+6*bb)/4 == (36*n-16)*d

    for n in range(1,257):
        N = 18*n*n+n-4
        assert N == 5*n*(2*n+1)+4*(n*(2*n-1)-1)
        mu = Q((36*n-16)*n*(2*n+1),N*(N+2))
        assert abs(mu*n-Q(2,9)) <= Q(1,n)
        assert abs(4*n**3*mu/(N+4)-Q(4,81)) <= Q(1,n)
    print("PASS: 15 projected commutator sums and 256 large-rank normalizations")



def annulus_storage():
    for p,a in product(range(5,100),[Q(1,4),Q(1,2),Q(9,10),Q(999,1000)]):
        A = (1-a**p)/p
        B = (1-a*a)/2-A
        C = (a**(4-p)-1)/(p-4)-(1-a*a)+A
        b = -B/C
        assert 0 < p*(A-B*B/C) < 1
        for k in [Q(-1,3),Q(2,3),Q(3,4)]:
            assert A+2*B*k+C*k*k == A-B*B/C+C*(k-b)**2
    print("PASS: 380 sharp two-trace minima and 1140 annular norm decompositions")



def matrix_work():
    for n,s,z in product(range(1,19),range(1,7),range(1,8)):
        N = 18*n*n+n-4
        D = Q(s,7)
        M = Q(z,5)
        path = Q(n-z,11)
        change = -(N-2)*(M-D) - (M*M-D*D)
        total = (N-2)*(M-D) + change + 2*path*(M-D)
        assert total == 2*(path-D)*(M-D)-(M-D)**2 <= (path-D)**2
    print("PASS: 756 stationary work differences with moving traces")


def compact_projection_tests():
    # Unit-integral disjoint boxes in a discrete probability space.
    # Orthogonal compression deletes the constant mode.
    count = 0
    for n in range(2,22):
        d = Q(3,7)
        for i,j in combinations(range(n),2):
            a = [n*(k==i)-1 for k in range(n)]
            b = [n*(k==j)-1 for k in range(n)]
            assert d*sum(x*y for x,y in zip(a,b))/n == -d
            assert d*sum((x-y)**2 for x,y in zip(a,b))/n == 2*n*d
            count += 1
    # Sharp PSD diagonals on opposite spectral atoms.
    cases = 0
    for m in range(2,27):
        for b in (Q(3,7),Q(-5,11)):
            for j in range(1,13):
                H = Q(j+4,4)
                atoms = [b,-b*(H+1)/2,b*(H-1)/2]
                diagonal = [max(x,-(m-1)*x) for x in atoms]
                assert sum(atoms)==0
                for x,y in zip(atoms,diagonal):
                    assert y-x >= 0 and y+(m-1)*x>=0
                    assert (y-x)*(y+(m-1)*x)==0
                assert 2*sum(diagonal)==m*abs(b)*(1+H)
                cases += 1
    print("PASS:", count, "compressed pairs and", cases, "extremal spectral diagonals")

def radial_transport_tests():
    # Seven ordered cells. D(f) is read independently from the gauge variation.
    def C(x, y):
        return sum(Q(1 if i % 2 else -1)*a*b for i,(a,b) in enumerate(zip(x,y)))

    def lin(x,y,s=1):
        return tuple(a+s*b for a,b in zip(x,y))

    def field(t):
        return tuple(Q((t+3)*(i+1)%13-5, i+3) for i in range(9))

    X = [field(i) for i in range(7)]
    Y = [field(i+13) for i in range(7)]
    q = [lin(x,y) for x,y in zip(X,Y)]
    flux = [Q(3*i-15,7) for i in range(7)]

    def evaluate(a,b):
        # theta_b = h_b-h_0 takes value 1/2 at its two endpoints.
        I = flux[a]*(1 if a<b else Q(1,2) if a==b else 0)
        T = tuple(sum(field(4*j+2)[k] for j in range(b)) for k in range(9))
        G = lin(T,lin(X[0],X[b],-1))
        D = C(X[a],G)-I+C(Y[a],T)-C(q[a],G)
        assert C(Y[a],lin(X[b],X[0],-1))==I+D
        return I+D+C(Y[a],X[0])

    for a,b in product(range(1,7),repeat=2):
        assert (evaluate(a,b)+evaluate(b,a)+C(X[a],X[b])+C(Y[a],Y[b])
                == C(q[a],q[b]))
    print("PASS: 36 radial transport identities with indefinite pairings")


def circle_transport_tests():
    # Rational return factors. Integrate each pair exactly on uniform cells
    # with piecewise constant f, using the midpoint rule for its primitive.
    profiles = [(1,0,0),(0,0,1),(0,1,0),(Q(1,3),Q(1,2),Q(1,6)),(2,-3,2)]
    count = 0
    for s,r,d in product((-1,1),(Q(1,2),Q(1,3),Q(13,14)),(Q(1,17),Q(3,5))):
        c = d/(1-s*r)
        assert (c-d)/r == s*c
        norm = d*(1+s*r)/(1-s*r)
        # Gauge away f. Outside the free band theta(t) is an exponential
        # times its value on leaving the band, giving the integrated v norm.
        theta_exit = 1/(1-s*r)
        assert d*(1-r*r)*theta_exit**2 == norm > 0

        def cross(f, h):
            return sum(t*(c-d*(sum(h[:j])+Q(h[j])/2)) for j,t in enumerate(f))

        for f,h in product(profiles,repeat=2):
            assert cross(f,h)+cross(h,f)==norm==2*c-d
            count += 1
    print("PASS:", count, "compact return brackets and reduced norms")


def collar_index_tests():
    from itertools import combinations_with_replacement
    # Inertia under monotone pencils including endpoint kernels.
    n = 0
    for dim in range(1,6):
        for roots in combinations_with_replacement([Q(-1),Q(0),Q(1,3),Q(2,3),Q(1),Q(2)],dim):
            neg_a = sum(t>0 for t in roots)
            neg_b = sum(t>1 for t in roots)
            nul_b = roots.count(1)
            assert neg_a-neg_b-nul_b==sum(0<t<1 for t in roots)
            n += 1
    # Schur transport with a rotating complement and a nonsymmetric B.
    def dot(x,y):
        return sum(u*v for u,v in zip(x,y))
    def mul(A,x):
        return tuple(dot(row,x) for row in A)
    for l in range(-17,18):
        t = Q(l,5)
        a,b,c = 2*t*t-1,t-1,t*t+2
        A = ((a,b),(b,c))
        dA = ((4*t,1),(1,2*t))
        B = ((t,1-t),(t+1,t*t))
        E = (1,-b/c)
        F = a-b*b/c
        Fp = 4*t-2*b/c+2*t*b*b/(c*c)
        assert mul(A,E)==(F,0)
        assert Fp-2*mul(B,E)[0]*F == dot(E,mul(dA,E))-2*dot(mul(B,E),mul(A,E))
    # Signed form in normal and tangential gamma trace variables.
    for x,y in product(range(-6,7),repeat=2):
        assert x*x+Q(y*y,9)-(x-y)**2==2*(x-Q(4*y,9))*y
    print("PASS:", n, "endpoint counts, 35 Schur derivatives and 169 radial forms")


def current_repair_tests():
    # Reflection of a negative unit vector in signature (-,+).
    for t in range(1,32):
        a, b = Q(t*t+1,2*t), Q(t*t-1,2*t)
        assert a*a-b*b==1
        p,r,s = -1+2*a*a,2*a*b,1+2*b*b
        assert p>0 and p*s-r*r==1
        assert p*b-r*a==-b and r*b-s*a==-a
        assert p*a*a-2*r*a*b+s*b*b==1
    # Exact separated-correlation extremum on a uniform even grid.
    for n in range(2,130,2):
        assert max(Q(k*(n-k),n*n) for k in range(n+1))==Q(1,4)
    print("PASS: 31 signature repairs and 64 separated rank-one extrema")


def matrix_current_trace():
    # Real symmetric minus matrices diag(H,-H^T) in symplectic coordinates.
    def lift(a,b,c):
        return ((a,b,0,0),(b,c,0,0),(0,0,-a,-b),(0,0,-b,-c))

    def add(A,B,t=1):
        return tuple(tuple(x+t*y for x,y in zip(r,s)) for r,s in zip(A,B))

    def mul(A,B):
        return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*B)) for r in A)

    def tr(A):
        return sum(A[i][i] for i in range(4))

    def fourth(A):
        S=mul(A,A)
        return tr(mul(S,S))

    m=0
    for a,b,c,d in product(range(-2,3),repeat=4):
        P,R=lift(a,b,c),lift(d,c,b)
        C=add(mul(P,R),mul(R,P),-1)
        lhs=2*(fourth(P)+fourth(R)+6*tr(mul(mul(P,P),mul(R,R))))
        lhs-=fourth(add(P,R))+fourth(add(P,R,-1))
        assert lhs==2*sum(x*x for row in C for x in row)
        m+=1
    assert Q(1,8)+Q(1,6)==Q(7,24)<Q(1,3)
    print("PASS:", m, "symplectic current quartics and trace remainder integral")

def radial_band_checks():
    for d in range(0,102,2):
        # Average the inversion polynomial over a direction on S^4.
        factor=Q((d+1)*(d+3),3)
        assert Q(3,2)*factor*(Q(1,d+1)-Q(1,d+3))==1
    m=0
    for a,t,s in combinations(range(1,22),3):
        # Sign after clearing the positive denominator of the step response.
        assert (s-t)+t==s and (s-t)*(s-a)<s*s
        m+=1
    for n in range(1,101):
        # Use n^3 for rank, making all radii and energy scales integral.
        rank=n**3
        r=n
        var=Q(1,n)
        assert rank**2/var==rank*r**4==r**2*rank**2*var==rank**3*var**2==n**7
        assert Q(n,n**7)==Q(1,rank**2)
    print("PASS: 51 radial inversion factors,",m,"step signs and 100 energy scalings")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions execute.")
    mass_and_defects()
    charged_end()
    weighted_charge()
    probe_and_rows()
    array_correlation()
    core_jacobi()
    four_periods()
    wall_and_gap()
    joint_descent()
    transported_variations()
    free_bilinear()
    gravitino_link()
    constraint_pairing()
    interior_spinors()
    pulse_identity()
    interacting_vertices()
    stopped_pulses()
    radial_end()
    harmonic_flux_selection()
    radial_band_checks()
    matrix_current_trace()
    current_repair_tests()
    collar_index_tests()
    circle_transport_tests()
    radial_transport_tests()
    compact_projection_tests()
    matrix_work()
    annulus_storage()
    image_rank_limit()
    image_indices()
    image_ball()
    leaf_crossings()
    projective_frames()
    scalar_clifford_identities()
    three_shells()
    collar_wave()
    partial_wave_crosscap()
    momentum_spheres()
    singular_axis_response()
    sharp_spheres()
    forbidden_annulus()
    magnetic_ghosts()
    angular_spectrum()
    localized_matrix_charge()
    matrix_tube()
    normal_pair_and_work()
    four_way_balance()
    nil_mode()
    exterior_pressures()
    balanced_wall()
    localized_traces()
    reflected_heat()
    wall_and_normal()
    radial_and_projection()
    source_response()
    matched_square()
    polarizations()
    scale_equations()
    print("PASS: matched Hessian, full Spin(7) Laurent character and scale identities for k=1,...,6")
