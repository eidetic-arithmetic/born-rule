"""Finite path and signed gate checks for unary-orders.md."""

from itertools import combinations

from check_vector_extreme import add, neg, rotated_gate, scale


def path_checks(d):
    # Track signed cyclic permutations by their effect on (1,...,d).
    # For a common -1 phase, record the parity of the word length as well.
    identity = tuple(range(1, d+1))
    end = 12*d + 36
    reached = [set() for _ in range(end+1)]
    reached[0].add((identity, 0))
    for k in range(end-1):
        for p, parity in reached[k]:
            sx = p[-1:] + p[:-1]
            rx = (-p[0],) + p[1:]
            for powers in ((neg(sx), sx, sx), (neg(rx), rx, neg(rx))):
                for exponent, child in enumerate(powers, 2):
                    if k+exponent <= end:
                        reached[k+exponent].add((child, 1-parity))
    size = d * 2**d
    # Exponent four supplies a prescribed last step into any target of
    # the next strip, with initial and target offsets from zero to three.
    for start in range(4):
        for target in range(4):
            k = end-3+target-start-4
            assert len({p for p, _ in reached[k]}) == size
            assert len(reached[k]) == size * (1+d % 2)
    return size


def gate_checks(d):
    x = (1, 0, 0)*d
    checked = 0

    def times_d(y):
        return add(scale(y, 3), scale(y, 2))

    for pair in combinations(range(d), 2):
        v = tuple(int(i in pair and j == 0)
                  for i in range(d) for j in range(3))
        u = add(x, neg(v))
        z, z2 = add(u, times_d(v)), add(u, neg(times_d(v)))
        first = rotated_gate(x, add(u, neg(v)))
        second = rotated_gate(z, neg(z2))
        assert first == (z, z2, scale(add(v, v), 4))
        assert second == (times_d(x), times_d(add(v, neg(u))),
                          scale(add(u, u), 4))
        assert len(pair) % 2 == (d-len(pair)) % 2 == 0
        assert any(not a for a in first[2][::3])
        assert any(not a for a in second[2][::3])
        checked += 1
    return checked


if __name__ == "__main__":
    print("Strip rotations in dimensions 1 through 6:",
          [path_checks(d) for d in range(1, 7)])
    print("Two-coordinate comparisons:",
          sum(gate_checks(d) for d in range(4, 15, 2)))
