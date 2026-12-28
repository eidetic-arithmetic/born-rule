#!/usr/bin/env python3
"""Finite checks for An Odd Charge on the Gauss Space."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

import sympy as s


def clifford(number):
    """Complex Hermitian Clifford generators in independent Pauli factors."""
    x, y, z = [s.Matrix(m) for m in ([[0, 1], [1, 0]], [[0, -s.I], [s.I, 0]], [[1, 0], [0, -1]])]
    factors = (number+1)//2
    return [s.kronecker_product(*([z]*(j//2) + [[x, y][j % 2]] +
                                 [s.eye(2)]*(factors-1-j//2))) for j in range(number)]


def exact_square():
    # Two transverse and two closed components, with noncommuting P,
    # a nondiagonal positive frequency matrix, and closed source offsets.
    x, y, h, k = s.symbols("x y h k", real=True)
    a = s.Matrix([[2, 1], [1, 3]])
    ax = a*s.Matrix([x, y])
    b = [x*y+y, 2*x**2+x*y, x**2+y, y**2-x*y]
    c = clifford(6)
    d = c[0].rows

    def momentum(j, v):
        deriv = -s.I*v.diff((x, y)[j]) if j < 2 else s.zeros(*v.shape)
        return deriv+((0, 0, h, k)[j]-b[j])*v

    def charge(v):
        return sum([c[j]*momentum(j, v) for j in range(4)]
                   +[c[4+j]*v*ax[j] for j in range(2)], s.zeros(*v.shape))

    def difference(v):
        return (charge(charge(v))-sum((momentum(j, momentum(j, v))
                                      for j in range(4)), v*ax.dot(ax))).expand()

    twice = difference(s.eye(d))
    # The entire matrix and its source independence, computed as operators.
    assert not twice.has(h, k)
    assert twice.is_hermitian and twice.trace() == 0
    for xi in [x, y, x*y+x**2-y**2]:
        assert (difference(s.eye(d)*xi)-twice*xi).expand().is_zero_matrix
    f = {(i, j): b[j].diff((x, y)[i])-(b[i].diff((x, y)[j]) if j < 2 else 0)
         for i in range(2) for j in range(i+1, 4)}
    pred = s.I*sum((c[i]*c[j]*v for (i, j), v in f.items()), s.zeros(d))
    pred -= s.I*sum((c[i]*c[4+j]*a[j, i] for i, j in product(range(2), repeat=2)), s.zeros(d))
    assert (twice-pred).expand().is_zero_matrix
    assert s.expand((twice*twice).trace()/d-(a*a).trace()-sum(v*v for v in f.values())) == 0
    print("The sourced 8 by 8 Clifford square and normalized price agree identically.")


def shells():
    wave = set()
    for n in range(3):
        for support in combinations(range(10), n):
            for signs in product([-1, 1], repeat=n):
                v = [0]*10
                for j, u in zip(support, signs):
                    v[j] = u
                wave.add(tuple(v))
    norm = lambda v: sum(i*i for i in v)
    n = Counter(norm(m) for m in wave if norm(m))
    pairs = Counter()
    for p, q in product(wave, repeat=2):
        m = tuple(-i-j for i, j in zip(p, q))
        if m in wave and norm(m):
            pairs[norm(m)] += 1
    # Fix the derivative axis as 9. Enumerate all surviving ordered wedges.
    polar = [frozenset(x) for x in combinations(range(10), 3)]
    surviving = 0
    for i, j in product(polar, repeat=2):
        if i & j or 9 in i | j:
            continue
        surviving += sum(not ((i | j | {9}) & k) for k in polar)
    assert surviving == 1680 and pairs == {1: 760, 2: 6480}
    assert 84*sum(i*c for i, c in n.items()) == 31920
    print("Polarizations and ordered triples by differentiated shell:", surviving, dict(pairs))


def leading(omega, b, order):
    # P V (Z V)^(m-1) P. Use monic Gaussian Hermite polynomials and
    # a single beta=1 sector. The parity partner has the opposite sign.
    n = len(omega)
    vac = ((0,)*n, 0)

    def step(k, i, j):
        return k[:i]+(k[i]+j,)+k[i+1:]

    def v(psi):
        out = defaultdict(F)
        for (k, spin), coeff in psi.items():
            coeff *= (-1)**(1+spin.bit_count())
            for i, (w, c) in enumerate(zip(omega, b)):
                out[step(k, i, 2), spin] += coeff*c
                out[k, spin] += coeff*c*F(2*k[i]+1, 2*w)
                if k[i] > 1:
                    out[step(k, i, -2), spin] += coeff*c*F(k[i]*(k[i]-1), 4*w*w)
        return {key: value for key, value in out.items() if value}

    def z_over_i(psi):
        out = defaultdict(F)
        for (k, spin), coeff in psi.items():
            if (k, spin) == vac:
                continue
            energy = sum(2*w*(k[i]+((spin >> i) & 1)) for i, w in enumerate(omega))
            for i, w in enumerate(omega):
                bit = 1 << i
                value = coeff*(-1)**((spin & (bit-1)).bit_count())/energy
                if spin & bit:
                    out[step(k, i, 1), spin ^ bit] += 2*w*value
                elif k[i]:
                    out[step(k, i, -1), spin ^ bit] -= k[i]*value
        return {key: value for key, value in out.items() if value}

    psi = {vac: F(1)}
    for m in range(1, order+1):
        u = v(psi)
        if m < order:
            assert not u.get(vac)
            psi = z_over_i(u)
    return (-1)**((order-1)//2)*u.get(vac, F(0))

def fifth_formula(w, b):
    # Direct Gaussian polynomial components of the two-inverse vector.
    n = len(w)
    r = range(n)
    t = [F(c, 2*f) for c, f in zip(b, w)]
    assert sum(t) == 0 and sum(F(c**3, f**4) for c, f in zip(b, w)) == 0

    def index(*coordinates):
        return tuple(coordinates.count(i) for i in r)

    def partial(poly, i):
        # Squared norm of X_i times the polynomial, in the same monic basis.
        out = defaultdict(F)
        for k, v in poly.items():
            for step, factor in [(1, 1), (-1, F(k[i], 2*w[i]))]:
                if factor:
                    out[k[:i]+(k[i]+step,)+k[i+1:]] += v*factor
        def norm(k):
            a = F(1)
            for deg, f in zip(k, w):
                a *= F(factorial(deg), (2*f)**deg)
            return a
        return sum(norm(k)*v*v for k, v in out.items())

    scalar = defaultdict(F)
    for i in r:
        scalar[index(i, i)] -= t[i]**2
        for j in r:
            scalar[index(i, i, j, j)] -= F(b[i]*b[j], 4*(w[i]+w[j]))
    parts = [scalar]+[{index(i, j): (t[i]*b[j]-t[j]*b[i])/(2*(w[i]+w[j]))}
                      for i, j in combinations(r, 2)]
    return -sum(b[i]*partial(poly, i) for poly in parts for i in r)


def oscillator_check(g, max_number):
    """Independent numerical test using a guarded square, one circular pair."""
    import numpy as np
    n = max_number+3
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    x, p = (a+a.T)/np.sqrt(2), (a-a.T)/(1j*np.sqrt(2))
    xx, yy = np.kron(x, np.eye(n)), np.kron(np.eye(n), x)
    px, py = np.kron(p, np.eye(n)), np.kron(np.eye(n), p)
    c0, c1, eta0, eta1 = [np.array(m, dtype=complex) for m in clifford(4)]
    beta = c0@c1@eta0@eta1
    electric = np.kron(px, c0)+np.kron(py, c1)-g*np.kron(xx@xx+yy@yy, beta)
    magnetic = np.kron(xx, eta0)+np.kron(yy, eta1)
    ix = [4*(i*n+j)+k for i, j in product(range(max_number+1), repeat=2)
          if i+j <= max_number for k in range(4)]
    e, b = electric[:, ix], magnetic[:, ix]
    def h(t):
        d = np.exp(-2*t)*e+np.exp(t)*b
        return d.conj().T@d/2
    eig, vecs = np.linalg.eigh(h(0))
    v = vecs[:, 0]
    signed = -3*np.vdot((e+b)@v, e@v).real
    delta = .00001
    strain = np.vdot(v, ((h(delta)-h(-delta))/(2*delta))@v).real
    assert abs(strain-2*eig[0]-signed) < 2e-9
    return eig[0], signed


def force_test():
    """Check the velocity signs as polynomial differential operators."""
    x, y = s.symbols("x y", real=True)
    variables = [x, y]
    a = s.Matrix([[2, 1], [1, 3]])
    w = a*s.Matrix(variables)
    b = [x*y, x*x+y*y, x*x+x*y, x*y-2*y*y]
    c = clifford(6)
    d = c[0].rows
    empty = s.zeros(d, 1)
    v = s.Matrix([(k+1)*x**2+(-1)**k*x*y+k*s.I*y for k in range(d)])

    def field(j, vec):
        return (-s.I*vec.diff(variables[j]) if j < 2 else empty)-b[j]*vec

    def D(vec):
        return (sum([c[j]*field(j, vec) for j in range(4)]
                    +[c[4+j]*vec*w[j] for j in range(2)], empty)).expand()

    def H(vec):
        return (D(D(vec))/2).expand()

    def f(i, j):
        return (b[j].diff(variables[i]) if i < 2 else 0)-(b[i].diff(variables[j]) if j < 2 else 0)

    def dot(i, vec):
        return (s.I*(H(field(i, vec))-field(i, H(vec)))).expand()

    r0 = -s.I/2*sum((c[i]*c[j+4]*a[j, i] for i, j in product(range(2), repeat=2)), s.zeros(d))
    r1 = s.I/2*sum((c[i]*c[j]*f(i, j) for i, j in combinations(range(4), 2)), s.zeros(d))
    slopes = [r1.diff(t) for t in variables]

    for i, si in enumerate(slopes):
        force = sum([f(i, j)*field(j, v)+field(j, f(i, j)*v) for j in range(4)], empty)/2
        assert (force-dot(i, v)-(a*w)[i]*v-si*v).expand().is_zero_matrix
        # i times the Heisenberg derivative of si, and all correction terms.
        u = si*H(v)-H(si*v)
        for j, sj in enumerate(slopes):
            u += variables[j]*(dot(i, sj*v)-sj*dot(i, v))
        assert (u-(si*r0-r0*si)*v).expand().is_zero_matrix
        for j in range(4):
            ad = si*c[j]-c[j]*si
            assert (ad-s.I*sum((c[k]*s.diff(f(k, j), variables[i])
                                 for k in range(4)), s.zeros(d))).expand().is_zero_matrix
    print("Electric force, constant-spin extraction and Clifford brackets checked exactly.")


def step_counts():
    # Full wedge contractions on the electric slot. Complementary triples
    # give an ordered-pair norm of 20 for each allowed unit step.
    triples = list(combinations(range(10), 3))
    for axis in range(10):
        for t in triples:
            remaining = set(range(10))-set(t)-{axis}
            contributions = 0 if axis in t else sum(
                len(remaining-set(u)) == 3 for u in triples if axis not in u and set(t).isdisjoint(u))
            assert contributions == (0 if axis in t else 20)
    v = s.symbols("v")
    poly = s.Poly(1-s.prod(1-v/s.Integer(j) for j in range(1, 15)), v)
    assert [poly.eval(j) for j in range(15)] == [0]+[1]*14
    assert sum(abs(coeff) for coeff in poly.all_coeffs()) == 14
    # Enumerate cubical orbits by sorted nonnegative coordinates through N^2=17.
    from itertools import combinations_with_replacement
    seen = set()
    for k in combinations_with_replacement(range(5), 10):
        r = sum(i*i for i in k)
        if not 1 <= r <= 17:
            continue
        for cutoff in range(r, 18):
            numbers = [int(r+1+2*u <= cutoff)+int(r+1-2*u <= cutoff) for u in k]
            for t in triples:
                a = sum(numbers[i] for i in range(10) if i not in t)
                if all(k[i] == 0 for i in range(10) if i not in t):
                    continue  # the coordinate form is closed at k
                assert 1 <= a <= 14
                if cutoff == 1:
                    assert a == 1
                seen.add(a)
    assert seen == set(range(1, 15))
    print("All fourteen positive step counts occur. The inverse coefficient sum is 14.")

if __name__ == "__main__":
    step_counts()
    force_test()
    shells()
    exact_square()
    for w, b, m, answer in [([1], [1], 1, -1),
                            ([1, 2], [1, -2], 3, F(1, 8)),
                            ([1, 1, 4], [1, 1, -8], 5, F(-99, 200))]:
        assert leading(w*2, b*2, m) == answer
        if m == 5:
            assert fifth_formula(w*2, b*2) == answer
        print("First split at order", m, "with coefficient", answer)
    for g in [.04, .02]:
        for n in [6, 10]:
            e, pressure = oscillator_check(g, n)
            assert abs(e/g**2-.5) < g**2 and abs(pressure/e+12) < 14*g**2
            print("Guarded square:", g, n, e/g**2, pressure/e)
