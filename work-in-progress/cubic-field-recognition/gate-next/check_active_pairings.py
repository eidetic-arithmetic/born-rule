"""Exact checks for active-pairings.md. Run with python3 -B."""

from check_mixed_erasures import gate
from check_vector_extreme import add, neg, scale

ZERO = (0, 0, 0)
ONE = (1, 0, 0)


def mul(x, y):
    return tuple(sum(t*a for t, a in zip(x, col))
                 for col in zip(y, scale(y, 1), scale(y, 2)))


def smul(m, x):
    return tuple(m * v for v in x)


def weight(x):
    """The product of the two nonidentity conjugates in the real field."""
    a, b, c = x
    s = add(ONE, neg(scale(ONE, 1)))
    p = scale(ONE, -1)
    return tuple(map(sum, zip(
        smul(a*a, ONE), smul(a*b, s), smul(a*c, mul(s, s)),
        smul(b*b - 2*a*c, p), smul(b*c, mul(s, p)), smul(c*c, mul(p, p)))))


def slots(d):
    """Four consecutive levels covering the full rotation group."""
    words = [{tuple(range(1, d + 1))}]
    full = d * 2**d
    for j in range(1, 200):
        out = set()
        for l in (2, 3, 4):
            if l > j:
                continue
            for x in words[j-l]:
                left = x[-1:] + x[:-1]
                right = (-x[0],) + x[1:]
                out.add(neg(left) if l == 2 else left)
                out.add(right if l == 3 else neg(right))
        words.append(out)
        assert len(out) <= full
        if j >= 4 and all(len(w) == full for w in words[-4:]):
            return j - 3
    raise AssertionError(d)


def mass(rounds):
    u, v = ONE, ZERO
    reserve = ZERO
    for _ in range(rounds):
        u, w, v = gate(u, v)
        reserve = add(reserve, weight(w))
        assert add(reserve, add(weight(u), weight(v))) == ONE
        assert v != ZERO and min(v) >= 0
        assert weight(v) != ZERO


def mm(x, y):
    return [[add(mul(x[i][0], y[0][j]), mul(x[i][1], y[1][j]))
             for j in range(2)] for i in range(2)]


A, B, C = [scale(ONE, l) for l in (3, 2, 4)]
IDENT = [[ONE, ZERO], [ZERO, ONE]]
J = [[ZERO, ONE], [ONE, ZERO]]
D = [[[A, B], [C, C]], [[neg(B), neg(A)], [C, C]]]
D += [mm(x, J) for x in D]


def return_mod_prime(p):
    """A common multiple of residue-field group orders, then a p-power."""
    def reduced(x, y):
        return [[tuple(c % p for c in a) for a in row] for row in mm(x, y)]

    assert add(mul(A, C), neg(mul(B, C))) == C
    x = D[0]
    m = p**3
    for f in (1, 2, 3):
        q = p**f
        m *= (q*q-1)*(q*q-q)
    t = IDENT
    while m:
        if m % 2:
            t = reduced(t, x)
        x = reduced(x, x)
        m //= 2
    assert t == IDENT


def shears():
    def word(h):
        x = J
        for digit in h:
            x = mm(x, D[int(digit)])
        return x

    def residue(v):
        return (v[0] - v[1] + v[2]) % 3

    rows = []
    for u, v, t, sign in (
        ("0013", "0112", (-2, -2, 3), 1),
        ("0013", "1112", (-3, 3, 0), 1),
        ("1013", "0112", (-1, -2, 2), 1),
        ("0013", "3112", (-4, 4, -1), -1),
    ):
        assert mm(word(u), word(v)) == [
            [scale(ONE, 16), ZERO], [scale(t, 16), scale(ONE, 16, sign)]]
        assert residue(t) == 0
        if sign == 1:
            rows.append(t)
    (a, b, c), (d, e, f), (g, h, i) = rows
    assert abs(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) == 3
    assert {residue(x) for x in (ZERO, scale(ONE, -1, -1), scale(ONE, 1))} == {0, 1, 2}


if __name__ == "__main__":
    print("First four consecutive full levels start at",
          [slots(d) for d in range(1, 10)])
    mass(192)
    primes = [i for i in range(2, 101) if all(i % j for j in range(2, i))]
    for p in primes:
        return_mod_prime(p)
    print("192 exact transfers and", len(primes), "matrix returns")
    shears()
    print("Four shears, determinant three, all three residues")
