"""Exact checks for repeated-generators.md. Run with python3 -B."""

from itertools import product

from check_active_pairings import D, IDENT, J, ONE, ZERO, add, mm, mul, neg, scale
from check_unit_pair_group import L, U, act, det, diag, prod, rem


def word(digits):
    out = IDENT
    for i in digits:
        out = mm(D[int(i)], out)
    return [[scale(a, -2*len(digits)) for a in row] for row in out]


def H(k):
    return diag(scale(ONE, k), scale(ONE, -k))


def shears():
    table = (
        ("01101100", 1, (-2, -2, 3)),
        ("01101101", 1, (-1, -2, 2)),
        ("01111100", 1, (-3, 3, 0)),
        ("01131100", -1, (-4, 4, -1)),
        ("01121102", 1, (2, 1, -1)),
        ("01131103", 1, (4, -4, 1)),
    )
    blocks = set()
    for digits, sign, t in table:
        assert rem(t) == 0 and word(digits) == [
            [scale(ONE, 0, sign), t], [ZERO, ONE]]
        blocks.update(digits[j:j+2] for j in range(0, len(digits), 2))
    assert blocks == {f"{i}{j}" for i, j in product(range(2), range(4))}
    (a, b, c), (d, e, f), (g, h, i) = [v for _, _, v in table[:3]]
    assert abs(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) == 3
    assert word("0110") == [[scale(ONE, 3, -1), (0, 1, -2)],
                             [ZERO, scale(ONE, -3, -1)]]
    v = add(scale(ONE, 1), scale(ONE, 2))
    C = word("10")
    assert C == mm(L(v), H(-1))
    K = diag(neg(ONE), ONE)
    inv = mm(H(1), L(neg(v)))
    assert prod(C, K, inv, K) == L(add(v, v))
    assert prod(C, L(v), inv) == L(scale(v, 2))
    assert prod(C, C, C, H(3)) == L(mul(v, (2, 1, 2)))
    assert scale(ONE, 4) == (1, 1, 1)


def safe():
    for i, j in product(range(2), range(4)):
        block = word(f"{i}{j}")
        for sign in (-1, 1):
            mid = act(D[i], scale(ONE, 0, sign), ZERO)
            m = tuple(map(rem, mid))
            assert m[0] == -m[1] != 0
            n = tuple(map(rem, act(D[j], *mid)))
            assert n[0] and not n[1]
        assert abs(det(block)[0]) == 1 and det(block)[1:] == (0, 0)
        assert mm(J, word(f"{i+2}{j}")) == prod(J, block, J)
        (p, q), (r, _) = prod(J, block, J)
        assert p in (scale(ONE, 1), scale(ONE, 5))
        k = 1 if p == scale(ONE, 1) else 5
        assert rem(q) == rem(r) == 0
        diagonal = diag(p, scale(det(block), -k))
        assert prod(L(scale(r, -k)), diagonal, U(scale(q, -k))) == prod(J, block, J)
    for a, b in product((-1, 0, 1), repeat=2):
        outputs = ((b-a) % 3, (b-a) % 3, (a+b) % 3)
        assert (outputs.count(0) >= 2) == (a == b)


if __name__ == "__main__":
    shears()
    safe()
    print("6 words, 8 safe blocks and their swaps, 9 residue pairs")
