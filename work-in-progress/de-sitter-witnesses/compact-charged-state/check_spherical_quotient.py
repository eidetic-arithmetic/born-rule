"""Independent exact arithmetic checks for The Compact Charged State, §§608–620."""
from itertools import combinations, combinations_with_replacement
from math import isqrt

from sympy import Matrix, Rational as Q, diff, exp, simplify, sqrt, symbols

# Column j is the indicated basis vector times exp(2 pi i a/10).
IDENTITY = tuple((j, 0) for j in range(4))
A = tuple(zip(range(4), [2, 4, 8, 6]))
P = ((1, 0), (2, 0), (3, 0), (0, 5))


def multiply(left, right):
    return tuple((left[j][0], (left[j][1] + a) % 10) for j, a in right)


def power(g, n):
    answer = IDENTITY
    for _ in range(n):
        answer = multiply(answer, g)
    return answer


def check_group():
    group = {multiply(power(A, i), power(P, j)) for i in range(5) for j in range(8)}
    assert len(group) == 40 and IDENTITY in group
    for g in group:
        assert all(multiply(g, h) in group for h in group)
        # There is an eigenvalue one iff one permutation cycle has phase one.
        remaining = set(range(4))
        cycles = []
        while remaining:
            i = min(remaining)
            phase = 0
            while i in remaining:
                remaining.remove(i)
                i, a = g[i]
                phase += a
            cycles.append(phase % 10)
        assert (sum(cycles) + 5*(4-len(cycles))) % 10 == 0
        assert (0 in cycles) == (g == IDENTITY)
    assert -sum(a*b for a, b in combinations((1, 3, 5, 7), 2)) % 8 == 2
    return group


def multiplicity(group, degree, exterior=False):
    """Count fixed lines per monomial orbit of Sym^d or exterior^d of V_C."""
    # Complexification of the real orthogonal module is W plus conjugate W.
    choose = combinations if exterior else combinations_with_replacement
    unseen = set(choose(range(8), degree))
    count = 0
    while unseen:
        mono = min(unseen)
        phases = {}
        consistent = True
        for g in group:
            image = []
            phase = 0
            for index in mono:
                j, a = g[index % 4]
                image.append(j + (index // 4)*4)
                phase += a if index < 4 else -a
            if exterior:
                phase += 5*sum(i > j for i, j in combinations(image, 2))
            key = tuple(sorted(image))
            consistent &= phases.setdefault(key, phase % 10) == phase % 10
        unseen.difference_update(phases)
        count += consistent
    return count


def check_invariants(group):
    dims = [multiplicity(group, j) for j in range(5)]
    harmonic = [d - (dims[j-2] if j >= 2 else 0) for j, d in enumerate(dims)]
    assert harmonic[:4] == [1, 0, 0, 0] and harmonic[4] > 0
    assert multiplicity(group, 2, exterior=True) == 3
    print(f"Free SU(4) group of order {len(group)}, harmonic dimensions {harmonic}, 3 Killing fields.")


def check_masses():
    x, lam, kap, s = symbols("x lambda kappa s")
    B = 7*x/3 - 6
    scalars = Matrix([[lam, 12*x], [2*lam/3, lam + 2*B]])
    vectors = Matrix([[kap - 12 + 2*x, kap], [2*x, kap]])
    for block, mean, disc, product in [
        (scalars, lam+B, B**2+8*x*lam, lam*(lam-12-10*x/3)),
        (vectors, kap-6+x, (6-x)**2+2*kap*x, kap*(kap-12)),
    ]:
        assert simplify(block.trace() - 2*mean) == 0
        assert simplify(block.det() - product) == 0
        assert simplify(mean**2 - disc - product) == 0
        # Prove both branches >2 by nonnegative coefficients in the margins.
        u, v = symbols("u v")
        shifted = (block - 2*Matrix.eye(2)).det().subs({lam: 40+u, kap: 21+u, x: 6-v})
        assert min(shifted.as_poly(u, v).coeffs()) > 0
        assert shifted.subs({u: 0, v: 0}) > 0
    assert 4*(4-sqrt(12)) > 2
    U = exp(-7*s)*(27-3*x/2-21*exp(-2*s)+x*exp(-14*s)/2)
    assert diff(U, s).subs(s, 0) == 0
    assert simplify(diff(U, s, 2).subs(s, 0)*2/63 - 2*B) == 0
    print("Mass matrices, strict margins, magnetic bound and radion curvature verified.")


def check_lattice():
    x = symbols("x", positive=True)
    number = sqrt(2*x)*(27-3*x/2)**3/(192*40)
    slope = diff(number, x)/number
    assert simplify(slope - (18-7*x)/(2*x*(18-x))) == 0
    assert slope.subs(x, 6) == -Q(1, 6)
    # Certified example at Lambda ell^2=1/100 with integral electric lattice.
    # Rational enclosure from alternating arctan around zero, Machin's identity.
    def atan_bounds(n):
        partial = sum((-1)**i*Q(1, (2*i+1)*n**(2*i+1)) for i in range(12))
        return partial, partial + Q(1, 25*n**25)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    low, high = 16*a-4*d, 16*b-4*c

    def floor_number(y):
        square = (number**2).subs(x, y)*100**6
        bounds = [isqrt(int(square/p**4)) for p in (high, low)]
        assert bounds[0] == bounds[1]
        return bounds[0]

    start, stop = floor_number(6) + 1, floor_number(3)
    assert stop >= start
    print(f"Lambda ell^2=1/100: N={start} through {stop} ({stop-start+1} levels).")


def check_top_forms():
    m, n, u, phi = symbols("m n u phi", real=True)
    center = (m + u*n)/(1 + u**2)
    norm = (m - phi)**2 + (n - u*phi)**2
    assert simplify(norm - (n-u*m)**2/(1+u**2) - (1+u**2)*(phi-center)**2) == 0
    assert simplify(diff(norm, phi).subs(phi, center)) == 0
    assert simplify(diff(norm, phi, 2) - 2*(1+u**2)) == 0
    v, w = symbols("v w", real=True)
    shift = (v + u*w)/(1+u**2)
    difference = norm.subs({m: m+v, n: n+w, phi: phi+shift}) - norm
    assert simplify(difference - (w-u*v)*(2*(n-u*m)+(w-u*v))/(1+u**2)) == 0
    # The integer recurrence gives n^2 - 2m^2 = (-1)^j, hence
    # |n-sqrt(2)m| = 1/(n+sqrt(2)m). No rounded subtraction.
    n0, m0 = 1, 0
    for j in range(1, 101):
        n0, m0 = n0 + 2*m0, n0 + m0
        assert n0**2 - 2*m0**2 == (-1)**j
    print("Top-form projection, return cost, scalar mass and 100 Pell pairs checked.")


def check_persistence():
    a, b, x = symbols("a b x", positive=True)
    equations = Matrix([a-3*b-21+x/2, a-6*b-15-x/2, sqrt(x/6)*(a/18)**3-1])
    endpoint = {a: 18, b: 0, x: 6}
    assert equations.subs(endpoint) == Matrix.zeros(3, 1)
    assert equations.jacobian([a, b, x]).subs(endpoint).det() == Q(1, 2)
    assert simplify(equations[1] - equations[0] - (6-3*b-x)) == 0
    J, E = symbols("J E")
    X = (9*J + 12*E)/2
    assert simplify(-54*(J + X + E) + 88*X + 18*E - (99*J + 168*E)) == 0
    s, t, i, d, j = symbols("s t i d j")
    density = exp(4*s+7*t-2*i*s-2*d*t-4*j*s)
    weight = (diff(density, t)/7 - diff(density, s)/4).subs({s: 0, t: 0})
    assert simplify(weight - i/2 + 2*d/7 - j) == 0
    assert simplify(weight.subs({i: 0, d: (8-j)/2}) - 8*(j-1)/7) == 0
    print("Endpoint Jacobian, scale Hessian and signed observer variation checked.")


def check_mixed_tower():
    # Rotate c to (h,0) and put w=(u,v). All other directions split off.
    h, u, v, lam, D, z = symbols("h u v lambda D z", real=True)
    x, d = h**2, h*u
    B = 7*x/3 - 6
    T = 3*lam + 2*x - 12
    t = 9*lam/T
    K = Matrix([[lam-2*t*x/9, 0, t*h, 0],
                [0, lam, 0, 0],
                [t*h, 0, 9*(7-t)/2, 0],
                [0, 0, 0, 1]])
    M = Matrix([[lam, 0, 12*h, -u],
                [0, lam, 0, -v],
                [2*lam*h/3, 0, lam+2*B, -2*d/9],
                [-lam*u, -lam*v, -7*d, lam+D]])
    assert (K*M - M.T*K).applyfunc(simplify) == Matrix.zeros(4)
    assert simplify(K.extract([0, 2], [0, 2]).det() - 54*lam*(lam-7)/T) == 0
    L = lam-z
    A = L*(L+2*B)-8*x*lam
    trace = 2*(2*lam+z)*d/(9*A)
    solution = Matrix([-(u+12*h*trace)/L, -v/L, trace])
    assert ((M[:3, :3] - z*Matrix.eye(3))*solution - M[:3, 3]).applyfunc(simplify) == Matrix.zeros(3, 1)
    loss = lam*(u**2+v**2)/L + 2*(5*lam+7*z)*(2*lam+z)*d**2/(9*L*A)
    assert simplify((M[3, :3]*solution)[0] - loss) == 0
    margin = 9*(lam-2)*(lam**2-36*lam-28) - 2*(5*lam+14)*(2*lam+2)
    assert min(margin.subs(lam, 40+u).as_poly(u).all_coeffs()) > 0
    print("Full mixed symmetrizer, determinant, Schur loss and uniform margin verified.")


def check_scalar_flux():
    m, phi, q, r, g = symbols("m phi Q r g", positive=True)
    Z = 1+phi**2
    V = g**2*((m-phi)**2+1/Z)/2
    assert simplify(diff(V, phi, 2)/g**2 - 1 - (3*phi**2-1)/Z**3) == 0
    assert simplify(diff(V + Z*q**2/(2*r**14), phi) - diff(V, phi) - phi*q**2/r**14) == 0
    s, eta, x, d, D = symbols("s eta x d D")
    U = exp(-7*s)*(27-3*x/2 - d*eta/2 + D*eta**2/2 - 21*exp(-2*s)
                   + exp(-14*s)*(x+d*eta)/2)
    origin = {s: 0, eta: 0}
    assert simplify(diff(U, s).subs(origin)) == 0 and diff(U, eta).subs(origin) == 0
    assert diff(U, s, eta).subs(origin) == -7*d
    assert simplify(diff(U, s, 2).subs(origin) - 63*(7*x/3-6)) == 0
    assert diff(U, eta, 2).subs(origin) == D
    print("Variable kinetic term, scalar equation and homogeneous mixed Hessian checked.")


if __name__ == "__main__":
    check_invariants(check_group())
    check_masses()
    check_lattice()
    check_top_forms()
    check_persistence()
    check_mixed_tower()
    check_scalar_flux()
