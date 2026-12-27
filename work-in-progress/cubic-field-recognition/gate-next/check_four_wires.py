"""Exact checks for four-wires.md. Run with python3 -B."""

from collections import Counter

from check_active_pairings import ONE, ZERO, gate, scale


def first(x):
    a, b, c = gate(x, ZERO)
    return b, a, c


def second(x):
    return gate(ZERO, x)


def probes():
    a, b, c = second(ONE)
    assert scale(b, -1, -1) == a and scale(c, -1, -1) == b
    d, e, f = second(a)
    assert [scale(t, -1, -1) for t in (d, e, f)] == [b, d, e]
    assert first(first(ONE)[0])[0] == first(ONE)[2] == scale(ONE, 4)
    labels = {ONE}
    for _ in range(8):
        labels.update({t for x in labels for t in first(x)})
    assert all(scale(ONE, j, sign) in labels
               for sign in (-1, 1) for j in range(8, 17))


def sweep():
    wires = Counter(first(ONE)*2)
    for j, expected in enumerate(((0, 2), (2, 0), (3, 0),
                                  (0, 2), (1, 3), (4, 0)), 2):
        pair = [scale(ONE, j, sign) for sign in (1, -1)]
        assert tuple(wires[t] for t in pair) == expected
        for t in pair:
            while wires[t] > 1:
                wires[t] -= 1
                wires.update(first(t))
        assert all(wires[t] for t in first(ONE))


def amplify(b):
    grandchildren = Counter(z for x in first(ONE) for z in first(x))
    total = 0
    for t in (scale(ONE, 5, -1), scale(ONE, 6, -1), scale(ONE, 7)):
        assert grandchildren[t] == 2 and scale(ONE, 9, -1) in first(t)
        total += grandchildren[t]*(b-2)-1
    assert total == 3*(2*b-5) > b
    return total


if __name__ == "__main__":
    probes()
    sweep()
    assert amplify(amplify(4)) == 39
    print("two probe levels, six sweep levels, amplification 4 to 9 to 39")
