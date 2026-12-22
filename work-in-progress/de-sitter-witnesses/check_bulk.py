"""Finite checks for the bulk calculations in sections 21-59.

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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions execute.")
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
