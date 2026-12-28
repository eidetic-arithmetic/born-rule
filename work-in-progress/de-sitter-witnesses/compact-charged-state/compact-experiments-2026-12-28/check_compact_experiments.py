"""Exact small controls for What the Compact Experiments Determine.

Run with python3 -B check_compact_experiments.py. No optimization package.
Clifford words act on the exterior basis of the site Fock space. All amplitudes
in charge examples omit the common sqrt(epsilon). Spins are fixed per block.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def apply(coefficients, vector):
    """Apply sum c_i (creation_i + annihilation_i) by signed bit flips."""
    out = [0] * len(vector)
    for i, c in enumerate(coefficients):
        bit = 1 << i
        for mask, amp in enumerate(vector):
            if amp:
                sign = (-1) ** ((mask & (bit - 1)).bit_count())
                out[mask ^ bit] += sign * c * amp
    return tuple(out)


def words(generators, depth):
    """Return a factorization M_ij = <vector_i, vector_j> of the joint table."""
    one = (1,) + (0,) * ((1 << len(generators["v"])) - 1)
    rows = {"": one}
    for k in range(1, depth + 1):
        for letters in product(generators, repeat=k):
            name = "".join(letters)
            rows[name] = apply(generators[name[0]], rows[name[1:]])
    return rows


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def compare(left, right):
    # The reading of a word is the vacuum coefficient. This also checks every
    # disclosed Gram entry for two words of length <= 3 (reverse the first).
    w1, w2 = words(left, 6), words(right, 6)
    shared = [w for w in w1 if "a" not in w or "b" not in w]
    assert all(w1[w][0] == w2[w][0] for w in shared)
    assert len(shared) == 247
    assert w1["ab"][0] != w2["ab"][0]
    return w1, w2


def check_charges():
    def sharp(z):
        return {"v": (1, 0), "a": (1, 2*z), "b": (1, 2)}
    left, right = compare(sharp(-1), sharp(1))
    for table, m in ((left, -3), (right, 5)):
        gram = [[dot(table[u], table[v]) for v in "vab"] for u in "vab"]
        assert gram == [[1, 1, 1], [1, 5, m], [1, m, 5]]
        for weights, bound in (((0, 1, -1), 10-2*m), ((-2, 1, 1), 6+2*m)):
            v = [dot(weights, column) for column in zip(*(table[k] for k in "vab"))]
            assert dot(v, v) == bound >= 0
    print("Sharp charge interval [-3,5], both endpoint Gram matrices and dual squares.")
    for r in (16, 51, 200):
        eta = F(1, r)
        def bounded(z):
            return {"v": (1, 0, 0), "a": (1, F(1, 4)+3*eta*z, F(3, 4)-eta*z),
                    "b": (1, 1, 1)}
        left, right = compare(bounded(-1), bounded(1))
        assert left["aa"][0] == F(13, 8) + 10*eta**2
        assert right["ab"][0]-left["ab"][0] == 4*eta
    print("Separate vacuum words through length 6 agree for both local constructions.")


def check_profiles():
    # An arbitrary first jet at a point. q(f) = f + L*f', with b=1 near it.
    for t, dt, length in product((F(1, 4), F(1, 2), F(7, 8)), (-2, -1, 0), (-3, 0, 5)):
        def q(j):
            return t**j + length*j*t**(j-1)*dt
        assert 8*((q(1)+q(3))/2)**2-2*q(1)**2-2*q(3)**2-3*q(2)**2 == q(4)
    # Test the full finite-resolution remainder on and off the diagonal.
    for n in range(2, 18, 2):
        for x, y in product((F(0), F(1, 7), F(2, 5), F(1)), repeat=2):
            twice = sum((-1)**(j+1)*comb(n, j)*x**j*y**(n-j) for j in range(1, n))
            assert x**n+y**n-twice == (x-y)**n
        cost = sum(comb(n, j)*(1 if 2*j == n else 3) for j in range(1, n))
        assert cost == 3*(2**n-2)-2*comb(n, n//2)
        if n == 4:
            assert cost == 30
    print("Four-profile cancellation, error cost 15 and even powers through 16.")


def check_pressure():
    # x0 = 3, radius units. Inputs specify the value, slope squared and
    # curvature of the kinetic coupling and scalar potential on each branch.
    branches = [(F(129, 32), F(4), F(825, 2368)), (F(4), F(18600, 719), F(1, 5))]
    results = []
    for x, kappa, s in branches:
        y = x-3
        d2 = kappa*s
        D = kappa+d2/y
        V = 27-3*x/2
        energy, pressure = V+x/2, -V+x/2
        assert (4*energy+2*pressure)/9 == 6
        assert (2*V-6*x)/9 == 6-x
        assert kappa > 2 and (1+1/y)*s < 1
        B = 7*x/3-6
        assert D > 2+14*d2/(9*(2*B-2)) and D > 2*d2/y+d2
        volume = x-d2/(3*D)
        assert volume == F(71, 18)
        # Independent differentiation of 2V/9+x/3 at fixed periods.
        for lam in (40, 72, 112, 1000):
            d_eta = 4*d2/(lam+D-d2/y)
            dx = -8*x-d_eta
            dV = -d_eta/2
            response = -F(3, 8)*(2*dV/9 + dx/3)
            assert response == x+2*d2/(3*(lam+kappa))
            if lam == 40:
                assert response == F(2399, 592)
        results.append(((6-x)/3, energy-7*pressure, response))
    assert [v[0] for v in results] == [F(21, 32), F(2, 3)]
    assert results[0][1]-results[1][1] == -F(15, 32)
    assert results[0][2] != results[1][2]
    print("Pressure pair: common C=71/18, R(40)=2399/592, required kr²=21/32 or 2/3.")


def check_two_shells():
    # Rational checks in Q[delta] via evaluating the cleared polynomials
    # at more points than their degree. The positive root is isolated below.
    def polynomial(z):
        return 99*z*z+94*z-3
    assert polynomial(F(1, 40)) < 0 < polynomial(F(1, 32))
    assert F(4, 3)*F(27, 2)/32 < 1 and F(3, 2)*F(39, 4)/32 < 1
    for delta in (F(0), F(1, 40), F(1, 32), F(1, 16)):
        a, b = F(27, 2), F(39, 4)
        # The rational function (C_A-C_B)/delta, including its value at 0.
        ca_minus_cb = 1-(3*a/(3+a*delta)-(3-delta)*b/(3-delta+b*delta))/3
        assert ca_minus_cb*(9*delta+2)*(35*delta+12) == 2*polynomial(delta)
    for z in (0, 40, 112, 216):
        response = 1+F(180, z+20)-F(416, z+64)
        assert response*(z+20)*(z+64) == (z-40)*(z-112)
        assert (response == 0) == (z in (40, 112))
    print("Exact flat/positive pair, common volume and shells 40,112. Shell 216 separates.")


def check_pole_split():
    # Construct the signed rational interpolant for 2m shells, decompose
    # into honest positive branch spectra and verify the zeros exactly.
    from math import prod
    for m in range(1, 7):
        shells = [4*j*(4*j+6) for j in range(1, 2*m+1)]
        poles = [F(lam*m, m+1) for lam in shells]
        coeff = [prod(-p-lam for lam in shells) /
                 (p*prod(q-p for q in poles if q != p)) for p in poles]
        assert all((-1)**i*b > 0 for i, b in enumerate(coeff))
        assert 1+sum(coeff) == F(m+1, m)**(2*m)
        for z in shells:
            assert 1+sum(b*p/(z+p) for b, p in zip(coeff, poles)) == 0
    print("Partial fraction signs and exact interpolation through 12 harmonic readings.")


def check_resolution():
    """Exact signs of the volume matching experiment at p*=9."""
    from math import prod
    alpha = F(1, 1000)
    for n in (1, 2, 3, 5, 8, 12, 20):
        z = [4*i+3 for i in range(1, n+1)]
        shells = [v*v-9 for v in z]
        P = prod(F(v-3, v+3) for v in z)
        u = 120 + 40//P + max(z)
        P1 = P*F(u-3, u+3)
        assert F(19, 20)*P <= P1 <= P <= F(1, 2)
        constants = [F(3, u+sum(z)), F(0)]
        if (n+1) % 2:
            constants.reverse()
        values = [(1+P1)/(1-P1), (1-P1)/(1+P1)]
        poles = [16**i*17*(9+sum(shells)) for i in range(n)]
        coeffs = [F(prod(-p-lam for lam in shells),
                    p*prod(q-p for q in poles if q != p)) for p in poles]
        assert sum(map(abs, coeffs)) < 2
        assert abs(1+sum(coeffs)) <= F(1, 4)
        for lam in shells:
            assert 1+sum(b*p/(lam+p) for b, p in zip(coeffs, poles)) == 0
        signs = []
        for t in (F(1, 2), F(4)):
            dx = alpha*(constants[0]-constants[1]+t*P)
            assert P/2500 <= dx < F(1, 100)
            readings = []
            for i, sign in enumerate((1, -1)):
                x = 6-i*dx
                y = x-3
                s = F(3, 2)*alpha*(values[i]-constants[i]+t*P*
                                    sum(max(0, sign*b) for b in coeffs))
                assert 0 <= s <= F(21, 2000) and (1+1/y)*s < 1
                readings.append(x-y*s/(3*(y+s)))
                v = x+F(2, 3)*s-3
                c = readings[-1]-3
                assert 3*v*c/(2*v+c) == y
            signs.append(readings[0]-readings[1])
        assert signs[0] < 0 < signs[1]
    print("Sharpness at 1,2,3,5,8,12,20 shells, including volume sign changes.")


def check_page_and_ward():
    # Compare admissible energies, including both signs and Q=0. For fixed Q
    # eta is inferred only for this finite arithmetic stress test.
    for q in (-3, 0, 3):
        rows = []
        for i, j in product(range(-8, 9), range(7)):
            z, b = F(i, 4), F(j, 8)
            rows.append((b+z*z, 5*b+7*z*z, b+2*z*z-q*z))
        for (xa, ja, ea), (xb, jb, eb) in product(rows, repeat=2):
            assert abs(xa-xb) <= abs(ja-jb)/5+abs(ea)+abs(eb)
    # Uniform reference volume weights, exact zero-sum scalar responses.
    h, j = [F(v) for v in (1, 2, 0, 0)], [F(v) for v in (0, 0, 1, 3)]
    x = F(129, 32)
    d_eta = (8, -2, 1, -7)
    dx = [-8*x*(v-sum(h)/4)-a for v, a in zip(h, d_eta)]
    dp = [(v+a)/2 for v, a in zip(dx, d_eta)]
    assert dot(j, dp) == x*sum(j)*sum(h)
    # A curvature density and a bare cosmological density act differently.
    for rho, p in ((-6, 12), (1, -1)):
        assert (4*rho+2*p == 0) == (rho == -6)
    print("Page modulus on 42,483 pairs, disjoint pressure and curvature controls.")


if __name__ == "__main__":
    check_charges()
    check_profiles()
    check_pressure()
    check_two_shells()
    check_pole_split()
    check_resolution()
    check_page_and_ward()
