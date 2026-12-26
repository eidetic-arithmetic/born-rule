"""Exact final-list rank certificates. Run python3 -B check_three_vector.py."""
from itertools import combinations
from math import comb, gcd


P = 1031
ROOTS = (125, 184, 723)


def verify_field():
    assert all(P % a for a in range(2, 33))
    x, y, z = ROOTS
    assert (x + y + z) % P == 1
    assert (x * y + x * z + y * z) % P == P - 2
    assert x * y * z % P == 1
    for a, b in combinations(ROOTS, 2):
        assert (a + b + 2*a*b + a*a*b*b) % P == 0
        assert (1 + 2*a) % P != 0 and a != b


def rotate(x):
    size = len(x) if len(x) % 2 else len(x) - 1
    return x[size - 1:size] + x[:size - 1] + x[size:]


def swap(x):
    return x[-1:] + x[1:-1] + x[:1]


def verify_words(n):
    order = n if n % 2 else n - 1
    assert gcd(order, 2) == 1
    start = tuple(range(n))
    pairs = set()
    s = start
    for _ in range(order):
        pairs.add(tuple(sorted([s[0], s[-1]])))
        s = rotate(s)
    assert s == start
    # Conjugates of the transposition are the edges of a connected graph.
    found = {0}
    for _ in range(n):
        for i, j in pairs:
            if i in found or j in found:
                found.update([i, j])
    assert found == set(start)
    # Every target generator, its inverse and identity have a common
    # depth. A permutation word acts on all three scalar branches.
    for length in [0, 1, order - 1]:
        assert any((2*order - length - j*order) % 2 == 0
                   for j in range((2*order - length)//order + 1))


def matrix_sum(a, x, b, y):
    return tuple(tuple((a*s + b*t) % P for s, t in zip(row1, row2))
                 for row1, row2 in zip(x, y))


def gate(pair1, pair2):
    outputs = []
    for t, x, y in zip(ROOTS[:2], pair1, pair2):
        u, v = rotate(x), swap(y)
        outputs.append((matrix_sum(1+t, u, t, v),
                        matrix_sum(t, u, 1+t, v),
                        matrix_sum(t*t, u, t*t, v)))
    return tuple(zip(*outputs))


def edges(r):
    small = r % 4
    for i, j in combinations(range(r), 2):
        # Reverse exactly edge 0 -> 2 of each full block.
        if i >= small and (i-small) % 4 == 0 and j == i+2:
            yield j, i
        else:
            yield i, j


def final_list(d, r):
    items = tuple(edges(r))
    m = comb(r, 2)
    assert len(items) == m
    blank = (0,) * r
    zero = ((blank,) * (d+1),) * 2
    active, reference, terminal = {}, {}, []
    steps = 0
    for i in range(r):
        row = tuple(int(i == j) for j in range(r))
        v = (row,) + (blank,) * (d-1) + (tuple(-x for x in row),)
        spare = [(v, v)]
        targets = [j for a, j in items if i == a]
        while len(spare) <= len(targets):
            spare.extend(gate(zero, spare.pop()))
            steps += 1
        active[i] = spare.pop()
        for j in targets:
            reference[i, j] = spare.pop()
        terminal.extend(spare)
    assert steps == (m + 1)//2
    for j in range(r):
        for i in range(r):
            if (i, j) in reference:
                left, active[j], right = gate(reference[i, j], active[j])
                terminal.extend([left, right])
                steps += 1
        terminal.append(active[j])
    assert steps == (3*m + 1)//2
    assert len(terminal) == r*r + m % 2
    return terminal


def effect(pair):
    # Complexifying the Hermitian span gives all matrices. Send the
    # conjugate embeddings to distinct roots in the splitting residue field.
    x, y = pair
    return [sum(a*b for a, b in zip(v, w)) % P
            for v in zip(*x) for w in zip(*y)]


def full_rank(rows):
    cols = len(rows[0])
    assert len(rows) >= cols
    for i in range(cols):
        j = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if j is None:
            return False
        rows[i], rows[j] = rows[j], rows[i]
        inv = pow(rows[i][i], -1, P)
        pivot = rows[i][i:]
        for k in range(i+1, len(rows)):
            ratio = rows[k][i] * inv % P
            if ratio:
                rows[k][i:] = [(u - ratio*v) % P
                               for u, v in zip(rows[k][i:], pivot)]
    return True


if __name__ == "__main__":
    verify_field()
    for d in range(1, 7):
        verify_words(d + 1)
        for r in range(1, 11):
            test = [effect(pair) for pair in final_list(d, r)]
            mass = [sum(col) % P for col in zip(*test)]
            assert mass == [2*int(i == j) for i in range(r) for j in range(r)]
            assert full_rank(test), (d, r)
    print("All 60 final lists have the claimed size, total and full rank.")
    print("For 10 columns, 68 gates give 101 readings of rank 100.")
