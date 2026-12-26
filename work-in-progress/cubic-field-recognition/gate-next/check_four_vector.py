"""Check the four-output gates, common descendant and finite tomography protocol.

Run with python3 -B check_four_vector.py. All computations are integral.
"""
from collections import Counter
from math import lcm


# Triples in Z[a], a^3 = 2a^2 + 1. A pair of triples represents
# an element of the splitting field in the basis 1,z with z=tau(a).
ZERO, ONE, A = (0, 0, 0), (1, 0, 0), (0, 1, 0)
BETA = (0, -2, 1)
TRACE = (2, -1, 0)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def mul(x, y):
    c = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            c[i + j] += a * b
    for i in (4, 3):
        c[i - 3] += c[i]
        c[i - 1] += 2 * c[i]
    return tuple(c[:3])


def powers(limit):
    assert mul(A, BETA) == ONE
    assert add(add(BETA, BETA), mul(BETA, mul(BETA, BETA))) == ONE
    beta = [ONE]
    z = [(ONE, ZERO)]
    for _ in range(limit):
        p, q = z[-1]
        z.append((neg(mul(BETA, q)), add(p, mul(TRACE, q))))
        beta.append(mul(beta[-1], BETA))
    return beta, z


def flatten(rows):
    return tuple(a for row in rows for a in row)


def basis(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def D(label):
    h, x = label
    return h + 1, x[-1:] + x[:-1]


def U(label):
    h, x = label
    return h + 3, (neg(x[0]),) + x[1:]


def negative(label):
    h, x = label
    return h, tuple(neg(r) for r in x)


def split(pool, label, reverse=False):
    assert pool[label] > 0
    pool[label] -= 1
    mixed = D(label)
    pool.update([mixed, negative(mixed) if reverse else mixed, U(label)])
    return mixed


def check_meeting(root, d):
    s = lcm(d, 2)
    first = D(root)
    histories = []
    for reverse in [False, True]:
        pool = Counter([root])
        split(pool, root, reverse)
        different = negative(first) if reverse else first
        for _ in range(s):
            split(pool, different, True)
            different = U(different)
        common = first
        for j in range(3 * s):
            common = split(pool, common, j == 3 * s - 1 and not reverse)
        assert common == (negative(different) if reverse else different)
        histories.append(pool)
    assert histories[0] == histories[1]


def compress(z, w):
    return tuple(tuple(sum(a * b for a, b in zip(i, j))
                       for j in zip(*w)) for i in zip(*z))


def check_protocol(d, r):
    root = (0, tuple(row[:r] for row in basis(d)))
    check_meeting(root, d)
    if d > 1 and r == d:
        assert D(U(root)) != U(D(root))
    beta, z = powers(5 * d + 4)
    n = 2 * d * (d + 1)
    m = n.bit_length()
    pool = Counter([root])
    ref = root
    for level in range(m):
        for _ in range(2**level):
            split(pool, ref)
        ref = D(ref)
    # A pure spectator can coincide with a designated mixed copy.
    assert pool[ref] >= 2**m
    assert ref[0] == m
    chain = ref
    pure = []
    words = {}
    for j in range(3 * d):
        pure.append(U(chain))
        chain = split(pool, chain)
        words[0, j + 1] = chain
    for j, parent in enumerate(pure):
        for k in range(1, d + 1):
            parent = split(pool, parent)
            words[k, j] = parent

    units = set()
    gates = 2**m - 1 + 3 * d + 3 * d * d
    for b in range(d):
        base = None
        for k in range(d + 1):
            t = [words[k, d - k + b + e * d] for e in (0, 1)]
            h = d + b + 3 * int(k > 0)
            assert [label[0] - m for label in t] == [h, h + d]
            # The two phase measurements have independent coefficients
            # in 1,z. Their exact determinant is beta^h B_d.
            p, q = z[h]
            v, w = z[h + d]
            determinant = add(mul(p, w), neg(mul(q, v)))
            assert determinant == mul(beta[h], z[d][1]) != ZERO
            assert t[0][1] == t[1][1]
            for target in t:
                assert pool[ref] > 0
                pool[ref] -= 1
                assert pool[target] > 0
                pool[target] -= 1
                # Both mixed outputs are read at the end. Nothing from
                # this gate is consumed in any further operation.
                gates += 1
            proj = flatten(compress(ref[1], t[0][1]))
            if k == 0:
                base = proj
            else:
                diff = add(base, neg(proj))
                assert set(diff) <= {0, 2} and sum(diff) in (0, 2)
                if 2 in diff:
                    units.add(diff.index(2))
    assert gates <= 9 * d**2 + 9 * d + 1
    assert units == set(range(r**2))
    return gates


if __name__ == "__main__":
    for dimension in range(1, 11):
        for columns in range(1, dimension + 1):
            count = check_protocol(dimension, columns)
    print("55 shapes passed in dimensions 1–10, including both first splits.")
    print(f"Dimension 10 uses {count} gates to recover all 100 matrix units.")
