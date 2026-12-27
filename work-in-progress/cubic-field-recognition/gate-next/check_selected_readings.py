"""Exact checks for selected-readings.md. Run with python3 -B."""

from random import Random

from check_active_pairings import ONE, ZERO, add, gate, mul, neg, scale, slots, weight
from check_mixed_erasures import cycle, reflect, scalar_gates
from check_vector_extreme import rotated_gate


def triples(x):
    return tuple(x[j:j+3] for j in range(0, len(x), 3))


def scalar_product(a, x):
    return tuple(z for y in triples(x) for z in mul(a, y))


def mass(x):
    total = ZERO
    for y in triples(x):
        total = add(total, weight(y))
    return total


def axis_and_addition():
    rng = Random(271828)
    count = inversions = 0
    for d in range(1, 10):
        for _ in range(12):
            x = tuple(rng.randrange(-9, 10) for _ in range(3*d))
            y = tuple(rng.randrange(-9, 10) for _ in range(3*d))
            assert rotated_gate(scale(x, -4), scale(y, -4, -1))[2] == add(x, y)
            for j in range(d):
                axis = ZERO*j + triples(x)[j] + ZERO*(d-j-1)
                reflected = add(x, neg(add(axis, axis)))
                first, second, third = rotated_gate(x, reflected)
                assert third == scale(add(axis, axis), 4)
                assert mass(third) == tuple(
                    4*t for t in scale(mass(axis), -4))
                assert add(mass(first), add(mass(second), mass(third))) == add(mass(x), mass(x))
                unit = scale(ONE, j-3, (-1)**j)
                coefficient = add(unit, scale(ONE, 8))
                w = scalar_product(coefficient, y)
                # Each possible negative output and the old axis module recover x.
                for output, (power, sign, other, other_sign) in zip(
                        gate(x, w), ((3, 1, 2, -1), (2, -1, 3, 1), (4, 1, 4, -1))):
                    sx = scale(add(output, neg(scale(reflect(w), other, other_sign))),
                               -power, sign)
                    assert sx == cycle(x)
                    assert scalar_product(coefficient, reflect(y)) == reflect(w)
                    inversions += 1
                count += 1
    return count, inversions


if __name__ == "__main__":
    print("Full strips in dimensions 1 through 9:", [slots(d) for d in range(1, 10)])
    print("Normalized scalar labels and nonunit insertions:", scalar_gates())
    print("Axis tests and mixed inversions:", axis_and_addition())
