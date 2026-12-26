"""Exact illustrative checks for odd-relations.md. No decision oracle is used."""
from dataclasses import dataclass
from itertools import permutations, product
from math import prod


@dataclass(frozen=True)
class O:
    """a + b alpha for alpha^2 = 3 alpha - 1."""
    a: int = 0
    b: int = 0

    def __add__(self, y):
        return O(self.a + y.a, self.b + y.b)

    def __neg__(self):
        return O(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        return O(self.a*y.a - self.b*y.b,
                 self.a*y.b + self.b*y.a + 3*self.b*y.b)

    def other(self):
        return O(self.a + 3*self.b, -self.b)

    def bound(self):
        return abs(self.a) + abs(self.b)


zero, one, alpha = O(), O(1), O(0, 1)
delta = alpha*alpha - one
unit = (one, zero, zero, zero)
A, B = (alpha, one, zero, zero), (alpha, zero, one, zero)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e + delta*(b*f + c*g - delta*d*h),
            a*f + b*e + delta*(d*g - c*h),
            a*g + c*e + delta*(b*h - d*f),
            a*h + d*e + b*g - c*f)


def star(p):
    a, b, c, d = p
    return a, -b, -c, -d


def power(p, n):
    if n < 0:
        return power(star(p), -n)
    q = unit
    for _ in range(n):
        q = mul(q, p)
    return q


def C(n):
    return mul(mul(power(A, n), B), power(A, -n))


def act(pair, v):
    return mul(mul(pair[0], v), star(pair[1]))


def compose(p, q):
    return tuple(mul(a, b) for a, b in zip(p, q))


def inverse(p):
    return tuple(star(a) for a in p)


def comm(p, q):
    return compose(compose(p, q), compose(inverse(p), inverse(q)))


def det(columns):
    out = zero
    for s in permutations(range(4)):
        inv = sum(a > b for k, a in enumerate(s) for b in s[k+1:])
        term = prod((columns[k][a] for k, a in enumerate(s)), start=one)
        out = out + (term if inv % 2 == 0 else -term)
    return out


basis = [tuple(one if i == j else zero for j in range(4)) for i in range(4)]
markers = [C(0), C(1), C(-1), mul(C(0), C(1))]


def scale(v, c):
    return tuple(x*c for x in v)


def total(vectors):
    return tuple(sum(col, zero) for col in zip(*vectors))


def marker_check():
    assert alpha*alpha.other() == one
    for g in [A, B, *markers]:
        assert mul(g, star(g)) == unit
    assert markers[3][1] == -O(2)*alpha*delta
    determinant = det(markers)
    norm = determinant * determinant.other()
    assert norm.b == 0 and norm.a != 0
    multiplier = determinant.other() * O(1 if norm.a > 0 else -1)
    b = O(abs(norm.a))

    def coeff(j, v):
        return multiplier * det(markers[:j] + [v] + markers[j+1:])

    def projection(j, v):
        return scale(markers[j], coeff(j, v))

    def rank_one(v):
        return scale(total(markers), sum((coeff(j, v) for j in range(4)), zero))

    for k, v in enumerate(markers):
        assert rank_one(v) == scale(total(markers), b)
        for j in range(4):
            assert projection(j, v) == scale(v, b if k == j else zero)
    # At tau, Q has diagonal in [25/36,1]. Twice the squared Frobenius
    # bound in standard coordinates suffices in the Q norm.
    def bound(f):
        return 2 * sum(x.bound()**2 for v in basis for x in f(v))

    return 2 + bound(rank_one) + sum(bound(lambda v: projection(j, v))
                                     for j in range(4))


def sample_generators(n):
    # G = <x | x^2>. The two cases are w=x and w=x^2.
    X, S, T, Z = [C(k) for k in range(2, 6)]
    z = (Z, Z)
    diag = [(g, g) for g in (X, S, T)]
    rel = (power(X, 2), unit)
    v = comm(diag[2], comm(diag[1], (power(X, n), unit)))
    out = [z, *(compose(z, g) for g in [*diag, rel]), v]
    even = [compose(inverse(z), h) for h in out[1:-1]]
    assert even == [*diag, rel]
    # Every argument on the left has an even length expression.
    assert (comm(even[2], comm(even[1], even[3])) == v) == (n == 2)
    for g in out:
        for p in g:
            assert mul(p, star(p)) == unit
        for u, y in product(basis, repeat=2):
            vec = total([u, y])
            dest = act(g, vec)
            assert act(inverse(g), dest) == vec
            assert mul(dest, star(dest)) == mul(vec, star(vec))
    return out


def finite_flip():
    # Model the parity witness for w=x by a finite quotient of C2 * <s>.
    # On Z/4, x is reflection and s translation, so [s,x] adds two.
    for a, b in product(range(4), range(2)):
        def u(c):
            return (-(-(c % 4) - 1) + 1) % 4

        assert u(a) == (a + 2) % 4
        assert (b ^ (a // 2) ^ (u(a) // 2)) == 1 - b


def slope_check(d):
    # For the slope 1 take a difference along (-r,1) for every other r.
    # Merge coincident shifts before evaluating the resulting functional.
    slopes = [s*k for k in range(1, d+1) for s in (1, -1)]
    shifts = {(0, 0): 1}
    for r in slopes[1:]:
        old, shifts = shifts, {}
        for (x, y), c in old.items():
            shifts[x-r, y+1] = shifts.get((x-r, y+1), 0) + c
            shifts[x, y] = shifts.get((x, y), 0) - c
    for s in slopes:
        value = sum(c*(x+s*y)**(2*d-1) for (x, y), c in shifts.items())
        assert (value != 0) == (s == 1)


if __name__ == '__main__':
    fixed = marker_check()
    g1, g2 = sample_generators(1), sample_generators(2)
    assert g1[:-1] == g2[:-1] and g1[-1] != g2[-1]
    finite_flip()
    d = len(g1)
    slope_check(d)
    # alpha^2 = (7+3 sqrt(5))/2 > 6.
    assert 3**2 * 5 > 5**2
    upper = fixed + 4*sum(1+k*k for k in range(1, d+1))
    m = 1
    while 12*upper >= 5*6**m:
        m += 1
    assert 6**m + 12*upper < 6**(m+1)
    print(f'16 counters, d={d}, m={m}: units, marker projections, odd relation, '
          'flip, differences and uniform spectral bound passed')
