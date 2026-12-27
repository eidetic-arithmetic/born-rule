"""Exact checks for disjoint-pair-trials.md."""

from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random
from check_active_pairings import A, B, C, D, ONE, ZERO, add, neg, mm, mul, scale, weight, shears


def norm(x):
    a, b, c = x
    return a**3+a*a*(b+c)-3*a*b*c-2*a*c*c+b**3+b*b*c+c**3


def matrices():
    H = [[A, B], [neg(B), neg(A)]]
    disc = add(A, B)
    assert mm(H, H) == [[disc, ZERO], [ZERO, disc]]
    M = mm(D[0], H)
    assert M == [[disc, ZERO], [C, neg(C)]]
    for t in product(range(-4, 5), repeat=3):
        s = neg(scale(mul(t, disc), -4))
        assert (s[0]-s[1]+s[2]) % 3 == 0
        assert mm(M, [[ONE, ZERO], [s, ONE]]) == mm([[ONE, ZERO], [t, ONE]], M)
        assert mul(t, weight(t)) == (norm(t), 0, 0)


def boxes():
    # Entries are three times the Bernstein coefficients of (v+X)^j.
    def powers(v, k):
        return [sum(comb(j, l)*v**(j-l)*comb(k, l)*(3//comb(3, l))
                    for l in range(j+1)) for j in range(4)]

    def bound(base):
        rows = [[powers(v, k) for k in range(4)] for v in base]
        return Q(max(abs(9*(a[3]+b[3]+c[3])+3*a[2]*(b[1]+c[1])
                         -3*a[1]*b[1]*c[1]-6*a[1]*c[2]+3*b[2]*c[1])
                     for a, b, c in product(*rows)), 27)

    best = {}
    for i in product(range(3), repeat=3):
        value, e = min((bound([a-3*b for a, b in zip(i, corner)]), corner)
                       for corner in product(range(2), repeat=3))
        best[i] = value, e
    assert max(value for value, _ in best.values()) == 17
    return best


def descent(best):
    rng = Random(314159)
    def wire():
        return tuple(rng.randrange(-90, 91) for _ in range(3))

    longest = 0
    for _ in range(300):
        a, b = wire(), wire()
        original = (a, b)
        quotients = []
        while b != ZERO:
            x = [Q(t, norm(b)) for t in mul(a, weight(b))]
            floors = [v//1 for v in x]
            i = tuple((3*(v-n))//1 for v, n in zip(x, floors))
            t = add(floors, best[i][1])
            remainder = add(a, neg(mul(t, b)))
            assert 27*abs(norm(remainder)) <= 17*abs(norm(b))
            quotients.append(t)
            a, b = b, remainder
        longest = max(longest, len(quotients))
        for t in reversed(quotients):
            a, b = add(b, mul(a, t)), a
        assert (a, b) == original
    return longest


def switches():
    def unary(slot, x):
        from check_active_pairings import gate
        return gate(x, ZERO) if slot == 0 else gate(ZERO, x)

    from check_active_pairings import gate
    for slot in (0, 1):
        first = unary(slot, ONE)
        degree_two = first[1-slot]
        assert first[2] == C
        assert unary(slot, degree_two)[1-slot] == C
    assert gate(ONE, neg(ONE)) == (ONE, ONE, ZERO)
    assert gate(ONE, add(scale(ONE, -4), neg(ONE)))[2] == ONE
    assert gate(A, neg(B))[2] == gate(neg(B), A)[2] == C
    for choices in product((0, 1, 2), repeat=8):
        x = ONE
        for action in choices:
            x = unary(action-1, x)[2] if action else scale(x, 4)
        assert x == scale(ONE, 32)


if __name__ == "__main__":
    shears()
    matrices()
    best = boxes()
    print("729 conjugations and norms, 27 boxes, maximum coefficient bound 17")
    print("longest of 300 exact divisions to a generator", descent(best))
    switches()
    print("four mixed returns and all 6561 corners of a ternary unary cube")
