"""Exact checks for the three gates in partial-orbits.md and branching.md."""

from check_hyperbolic_noncentral import (
    ALPHA, ONE, ZERO, add, determinant, gram_entry, multiply, norm, power, scale,
)


def product(left, right):
    return tuple(tuple(add(*(multiply(a, b) for a, b in zip(row, col)))
                       for col in zip(*right)) for row in left)


def check():
    a4, a5, a6, a8 = (power(ALPHA, i) for i in (4, 5, 6, 8))
    u = ((a6, ZERO), (ZERO, scale(3, a6)))
    d = ((ZERO, a4), (scale(3, a4), ZERO))
    g = ((ZERO, scale(3, a4)), (a4, ZERO))
    def columns(matrix):
        return [tuple(tuple(row[j] if i == j else ZERO for j in range(2))
                      for row in matrix) for i in range(2)]

    extra = [((a5, scale(s, a5)), (ZERO, ZERO)) for s in (1, -1)]
    extra.append(((ZERO, ZERO), (scale(2, a6), ZERO)))
    for family, dets in (([d, g], [-27, -27]),
                         (columns(d) + [g], [0, 0, -27]),
                         ([d] + columns(g), [-27, 0, 0])):
        mixed = family + extra
        assert [norm(determinant(t)) for t in [u] + mixed] == (
            [27] + dets + [0, 0, 0]
        )
        for i in range(2):
            for j in range(2):
                grams = (gram_entry(t, i, j) for t in [u] + mixed * 2)
                assert tuple(add(*c) for c in zip(*grams)) == (
                    ONE if i == j else ZERO, ZERO
                )
    assert product(d, g) == ((a8, ZERO), (ZERO, scale(9, a8)))
    assert product(d, columns(g)[0]) == ((a8, ZERO), (ZERO, ZERO))
    assert norm(a8) == 1
    assert all(not v % 3 for entry in d[1] for v in entry)
    assert all(not v % 3 for entry in g[0] for v in entry)
    print("All three Gram sums, the determinants and the two-step action at three passed.")


if __name__ == "__main__":
    check()
