"""Finite checks for the bulk calculations in sections 21-34.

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


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions execute.")
    source_response()
    matched_square()
    polarizations()
    scale_equations()
    print("PASS: matched Hessian, full Spin(7) Laurent character and scale identities for k=1,...,6")
