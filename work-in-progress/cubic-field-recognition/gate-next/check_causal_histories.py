"""Two orders of three split levels, then determinant certificates for tomography."""
from collections import Counter
from itertools import combinations

from check_identity import check_twins, gate, replay
from check_three_vector import P, ROOTS, effect, full_rank, verify_field


def split_word(d, word):
    # A signed permutation records each row's source and sign.
    # Scalars are stored as exact powers of epsilon.
    rows = [(0, tuple(range(1, d + 1)))]
    for slot in word:
        out = []
        for e, src in rows:
            if slot == 1:
                acts = ((3, 1), (2, -1), (4, 1))
                perm = src[-1:] + src[:-1]
            else:
                acts = ((2, -1), (3, 1), (4, -1))
                perm = (-src[0],) + src[1:]
            for j, sign in acts:
                out.append((e + j, tuple(sign * s for s in perm)))
        rows = out
    assert len(rows) == 27
    return Counter(rows)


def compare(d):
    left, right = (1, 2, 2), (2, 2, 1)
    labels = split_word(d, left)
    assert labels == split_word(d, right)
    cycle = (d,) + tuple(range(1, d))
    assert all(src == cycle or src == tuple(-i for i in cycle) for _, src in labels)
    identity = tuple(tuple(int(i == j) for j in range(d)) for i in range(d))
    zero = (((0,) * d,) * d,) * 2

    def run(word):
        rows = [(identity, identity)]
        for slot in word:
            rows = [z for x in rows for z in
                    (gate(x, zero) if slot == 1 else gate(zero, x))]
        return Counter(rows)

    a, b = run(left), run(right)
    assert a == b
    pivot = next(iter(a))
    # Right multiplication transports the one-identity experiment.
    def multiply(x, y):
        return tuple(tuple(sum(i*j for i, j in zip(row, col)) % P
                           for col in zip(*y)) for row in x)

    final, _ = replay(d)
    effects = [effect(tuple(multiply(x, y) for x, y in zip(pair, pivot)))
               for pair in final]
    assert [sum(c) % P for c in zip(*effects)] == effect(pivot)
    assert full_rank(effects)


if __name__ == "__main__":
    verify_field()
    check_twins()
    for t in ROOTS:
        rows = ((1 + t, -t), (-t, 1 + t), (t*t, -t*t))
        for (a, b), (c, e) in combinations(rows, 2):
            assert (a*e - b*c) % P != 0
    for d in range(1, 13):
        compare(d)
    print("Scalar twins, all minors and both final experiments passed in dimensions 1 to 12.")
