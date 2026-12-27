"""Checks of the scalar preparation and restricted law in anchored-frontiers.md."""

from fractions import Fraction as Q
from itertools import product
from random import Random

from check_active_pairings import ONE, ZERO, gate, mul, weight, shears
from check_vector_extreme import add, neg, scale

SHIFTS = ((-2, -2, 3), (-3, 3, 0), (-1, -2, 2))
REFLECTION = (-4, 4, -1)


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def sequence(t):
    residue = (t[0]-t[1]+t[2]) % 3
    start = [ZERO, scale(ONE, -1, -1), scale(ONE, 1)][residue]
    diff = add(t, neg(start))
    moves = []
    for i in range(3):
        rows = list(SHIFTS)
        rows[i] = diff
        c, rem = divmod(det(rows), det(SHIFTS))
        assert rem == 0
        moves.extend([i] * c if c >= 0 else [3, i, 3] * (-c))
    if not moves and not residue:
        moves = [0, 3, 0, 3]
    ratio = start
    for move in moves:
        if move == 3:
            ratio = add(REFLECTION, neg(ratio))
        else:
            ratio = add(SHIFTS[move], ratio)
    assert ratio == t
    return 16*len(moves) + 3*bool(residue)


def reverse_trial(rng, n):
    # Work backwards over actual unit powers. Select small local coefficients
    # to keep the exact integer arithmetic in this stress test inexpensive.
    t, plans = [], []
    tail = 0
    for _ in range(n):
        desired = tuple(rng.randrange(-2, 3) for _ in range(3))
        t.insert(0, scale(desired, -tail))
        corrected = scale(t[0], tail)
        assert corrected == desired
        step = sequence(corrected)
        plans.insert(0, (corrected, step))
        tail += step
    total = 0
    saved = []
    for u, step in plans:
        total += step
        saved.append(scale(u, total))
    assert total == tail and saved == [scale(v, total) for v in t]
    return total


def restricted(rng, n):
    # Family B has squared norm one. Store its weights in Z[theta].
    a, b = [(2, 0, 0)], [ONE]
    C, eps = Q(1), Q(3, 5)
    mixed = 0
    for _ in range(n):
        family = a if rng.randrange(3) else b
        x = family.pop(rng.randrange(len(family)))
        dual = family is a and family and rng.randrange(3)
        y = family.pop(rng.randrange(len(family))) if dual else ZERO
        if rng.randrange(2):
            x, y = y, x
        outputs = [v for v in gate(x, y) if v != ZERO]
        count = (x != ZERO)+(y != ZERO)
        assert len(outputs) >= count
        if family is a:
            mixed += count == 2
            updated = C * Q(count, len(outputs))
            assert count*C == len(outputs)*updated
            C = updated
            assert all(all(t % 2 == 0 for t in z) for z in outputs)
        else:
            assert all(any(t % 2 for t in z) for z in outputs)
        assert add(weight(x), weight(y)) == tuple(map(sum, zip(*map(weight, outputs))))
        family.extend(outputs)
        L = C*len(a)
        assert 0 < L <= 1 and 0 < 1-eps*L < 1
        assert set(a).isdisjoint(b)
    assert tuple(map(sum, zip(*map(weight, b)))) == ONE
    assert tuple(map(sum, zip(*map(weight, a)))) == (4, 0, 0)
    return mixed


if __name__ == "__main__":
    shears()
    rng = Random(16319)
    print("Translation targets", sum(sequence(t) > 0 for t in product(range(-4, 5), repeat=3)))
    print("Longest of 20 eight-companion scales", max(reverse_trial(rng, 8) for _ in range(20)))
    print("Mixed steps in 1200 gates", sum(restricted(rng, 100) for _ in range(12)))
