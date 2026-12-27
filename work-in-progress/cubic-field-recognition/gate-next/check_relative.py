"""Exact finite checks for relative stability of the standard gate."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from check_stability import A, B, C, ONE, ZERO, add, mul, neg, power


def marked_norm(x):
    """Squared norm at the complex place, represented at the real place."""
    a, b, c = x
    trace, inverse = add(ONE, neg(power(1))), power(-1)
    trace_square = add(mul(trace, trace), neg(add(inverse, inverse)))
    terms = [(a*a, ONE), (a*b, trace), (a*c, trace_square),
             (b*b, inverse), (b*c, mul(inverse, trace)), (c*c, mul(inverse, inverse))]
    total = ZERO
    for coefficient, value in terms:
        total = add(total, mul((coefficient, 0, 0), value))
    return total


def scalar_column():
    assert add(A, B) == ONE
    assert add(add(marked_norm(A), marked_norm(B)), marked_norm(C)) == ONE
    cross = add(marked_norm(add(A, B)), neg(add(marked_norm(A), marked_norm(B))))
    assert cross == marked_norm(C)
    assert all(marked_norm(power(k)) == power(-k) for k in range(13))
    letters = (B, A, neg(C))
    column = Counter(mul(x, y) for x, y in product(letters, repeat=2))
    exponents = Counter({4: 1, 5: 2, 6: 3, 7: 2, 8: 1})
    expected = {neg(power(k)) if k % 2 else power(k): n for k, n in exponents.items()}
    assert column == expected
    twins = Counter()
    for first, count in exponents.items():
        rest = {5: 1, 7: 3}.get(first, 2)
        for word in product(exponents.elements(), repeat=rest):
            twins[first+sum(word)] += count
    assert min(twins.values()) >= 2


def scale(coefficient, label):
    return tuple(tuple(mul(coefficient, x) if x != ZERO else ZERO for x in row)
                 for row in label)


def plus(left, right):
    return tuple(tuple(add(x, y) for x, y in zip(a, b, strict=True))
                 for a, b in zip(left, right, strict=True))


def basis_label(d, start):
    return tuple(tuple(ONE if j == start+i else ZERO for j in range(2*d))
                 for i in range(d))


def move(label, word):
    for letter in word:
        if letter == 'S':
            label = label[-1:]+label[:-1]
        else:
            label = scale((-1, 0, 0), label[:1])+label[1:]
    return label


class Circuit:
    def __init__(self, d):
        self.d = d
        self.zero = basis_label(d, 2*d)
        self.wires = {}
        self.next_wire = 0

    def make(self, value, origins):
        index = self.next_wire
        self.next_wire += 1
        self.wires[index] = value, origins
        return index

    def gate(self, first, second):
        x, left = self.wires.pop(first) if first is not None else (self.zero, 0)
        y, right = self.wires.pop(second) if second is not None else (self.zero, 0)
        sx, ry = move(x, 'S'), move(y, 'R')
        return tuple(self.make(output, left | right) for output in (
            plus(scale(A, sx), scale(B, ry)),
            plus(scale(B, sx), scale(A, ry)),
            plus(scale(C, sx), scale(neg(C), ry)),
        ))

    def rotate(self, wire, word):
        if wire is None:
            return None
        for letter in word:
            wire = self.gate(wire, None)[0] if letter == 'S' else self.gate(None, wire)[1]
        return wire

    def difference(self, first, second):
        steps = 2*self.d-1
        return self.gate(self.rotate(first, 'S'*steps),
                         self.rotate(second, 'R'*steps))[2]

    def copies(self, wire, depth):
        copies = [wire]
        for _ in range(depth):
            next_copies = []
            for copy in copies:
                for i, branch in enumerate(self.gate(None, copy)):
                    next_copies.append(self.gate(None, branch)[2-i])
            copies = next_copies
        return copies

    def pad(self, wire, exponent):
        fives = exponent % 4
        fours = (exponent-5*fives)//4
        assert fours >= 0
        for branch in [1]*fives + [0]*fours:
            wire = self.gate(None, self.gate(None, wire)[0])[branch]
        return wire

    def combine(self, leaves):
        while len(leaves) > 1:
            leaves = [self.difference(a, b) if a is not None or b is not None else None
                      for a, b in zip(leaves[::2], leaves[1::2], strict=True)]
        return leaves[0]


def matrix_unit(d, i, j):
    return 'S'*((i-j) % d), 'S'*((-j) % d)+'R'+'S'*i


def check_matrix_units(d, label):
    zero = basis_label(d, 2*d)[0]
    for i, j in product(range(d), repeat=2):
        double = scale((2, 0, 0), label[j:j+1])[0]
        expected = tuple(double if row == i else zero for row in range(d))
        direct, reflected = matrix_unit(d, i, j)
        assert plus(move(label, direct), scale((-1, 0, 0), move(label, reflected))) == expected


def prepare(d, terms, exponent, expected):
    """Each term specifies source, sign, scalar exponent, and rotation word."""
    circuit = Circuit(d)
    u, v = basis_label(d, 0), basis_label(d, d)
    required = Counter(source for source, *_ in terms)
    depth = 0
    while 3**depth < max(required[0], required[1]+1):
        depth += 1
    copies = [circuit.copies(circuit.make(u, 1), depth) if required[0] else [],
              circuit.copies(circuit.make(v, 2), depth)]
    reserved = copies[1].pop()

    weight = 6*d+1
    # Leave room for padding both the summands and the reserved copy.
    term_extra = max(3*len(word)-k for _, _, k, word in terms)
    common = 12+6*depth+max(weight-exponent, term_extra)
    positive, negative = [], []
    for source, sign, k, word in terms:
        padding = common+k-6*depth-3*len(word)
        wire = circuit.pad(circuit.rotate(copies[source].pop(), word), padding)
        desired_slot = sign*(-1)**padding
        (positive if desired_slot == 1 else negative).append(wire)
    tree_depth = (max(len(positive), len(negative))-1).bit_length()+1
    leaves = []
    for slot in range(2**tree_depth):
        available = positive if slot.bit_count() % 2 == 0 else negative
        leaves.append(available.pop() if available else None)
    first = circuit.combine(leaves)

    common += tree_depth*weight
    padding = common+exponent-6*depth
    # The scalar word has sign (-1)^padding. An ordered difference with zero
    # adds a positive odd power and makes the remaining padding even.
    if padding % 2:
        reserved = circuit.difference(reserved, None)
        padding -= weight
    second = circuit.pad(reserved, padding)
    assert first != second
    assert circuit.wires[first][0] == scale(power(common), expected)
    assert circuit.wires[second] == (scale(power(common+exponent), v), 2)


def preparations():
    count = 0
    for d in range(1, 6):
        u, v = basis_label(d, 0), basis_label(d, d)
        zero = basis_label(d, 2*d)[0]
        check_matrix_units(d, v)
        # The entries of T exercise both signs and all three power-basis degrees.
        terms = [(0, 1, 0, '')]
        expected = u
        for i, j, k, sign in [(0, 0, 0, 1), (0, d-1, 2, 1), (d-1, 0, 1, -1)]:
            direct, reflected = matrix_unit(d, i, j)
            terms.extend([(1, -sign, k, direct), (1, sign, k, reflected)])
            row = scale(mul((-2*sign, 0, 0), power(k)), v[j:j+1])[0]
            expected = plus(expected, tuple(row if a == i else zero for a in range(d)))
        for exponent in (-23, 0, 3):
            prepare(d, terms, exponent, expected)
            count += 1

        for b in (0, 1):
            terms = [(0, 1, 0, '')]*2 + [(1, 1, 0, '')]*b
            prepare(d, terms, 0, plus(scale((2, 0, 0), u), scale((b, 0, 0), v)))
            count += 1
        for n in (2, 3):
            prepare(d, [(1, 1, 0, '')]*n, 0, scale((n, 0, 0), v))
            count += 1

        circuit = Circuit(d)
        wire = circuit.make(v, 2)
        for j in range(1, 13):
            wire = circuit.rotate(wire, 'S')
            assert circuit.wires[wire] == (scale(power(3*j), move(v, 'S'*j)), 2)
            assert marked_norm(power(3*j)) == mul(marked_norm(A), power(-3*(j-1)))
    return count


def ratios():
    slack = Q(1, 100)
    low, high = 1-slack, 1+slack
    theta_lower = Q(10, 7)
    assert theta_lower > 1 and theta_lower**3-theta_lower**2-1 < 0
    assert theta_lower**4 > 4 and theta_lower**3 > high**2
    bound, update = Q(2), high/4/low
    offset = (Q(5, 4)+slack)/low
    assert 0 < update < 1 and offset+update*bound < bound
    for n in range(16):
        geometric = sum(update**j for j in range(n))
        assert offset*geometric+update**n*bound <= bound

    minimum = Q(7, 4)
    slope, intercept = (2-slack)/high, -(1+slack)/high
    assert slope > 1 and slope*minimum+intercept > minimum

    # After dividing out the exact |tau(a)| factors, check every endpoint path.
    for m in range(11):
        for steps in product((low, high), repeat=m):
            ratio = Q(1)
            for i, step in enumerate(steps, 1):
                previous = ratio
                ratio *= step
                assert low <= ratio/previous <= high
                assert low**i <= ratio <= high**i


if __name__ == '__main__':
    scalar_column()
    count = preparations()
    ratios()
    print(f'{count} exact preparations in dimensions 1–5, scalar twins and ratio bounds passed.')
