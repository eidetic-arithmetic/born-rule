"""Exact finite checks for disjoint-total.md, using Python's standard library."""
from itertools import combinations
from random import Random


def incidence(n, k):
    subsets = tuple(combinations(range(n), k))
    pos = {frozenset(s): i for i, s in enumerate(subsets)}
    v = [((i * i + 51 * i) % 97) - 48 for i in range(len(subsets))]
    # Check the up/down identity by applying the incidence operators.
    gram = [0] * len(v)
    for s in combinations(range(n), k+1):
        indices = [pos[frozenset(s) - {i}] for i in s]
        total = sum(v[j] for j in indices)
        for j in indices:
            gram[j] += total
    rhs = [(n - 2*k)*x for x in v]
    if k:
        for s in combinations(range(n), k-1):
            indices = [pos[frozenset(s) | {i}] for i in range(n) if i not in s]
            total = sum(v[j] for j in indices)
            for j in indices:
                rhs[j] += total
    assert gram == rhs


def field_checks():
    # Two distinct conjugates of theta in a splitting residue field.
    # The signed row determinant is 2i times the imaginary coordinate.
    p = 1031
    roots = tuple(t for t in range(p) if (t**3-t*t-1) % p == 0)
    assert len(roots) == 3
    for u, v in combinations(roots, 2):
        assert ((u*v)**2+(u*v)**3+(u*v)**4) % p == 1
        assert (u**3*(-v*v)+v**3*(-u*u)-u**4*v**4) % p == 0
    return p, roots[:2]


def scalar_tie(p, roots):
    for u, v in combinations(roots, 2):
        a, b, c = ((u**3, v**3), (-u**2, -v**2), (u**4, v**4))
        assert all(x*x == y for x, y in zip(b, c))
        weights = [x*y % p for x, y in (a, b, c)]
        assert sum(weights) % p == 1
        assert sum(x*y for i, x in enumerate(weights) for j, y in enumerate(weights)
                   if (i, j) != (1, 1)) % p == (1-weights[2]) % p


def erasing_checks():
    # Use the exact power basis of Z[theta].
    one, zero = (1, 0, 0), (0, 0, 0)

    def scale(x, n):
        for _ in range(n):
            a, b, c = x
            x = c, a, b+c
        return x

    def minus(x):
        return tuple(-a for a in x)

    def add(x, y):
        return tuple(a+b for a, b in zip(x, y))

    def gate(x, y):
        return (add(scale(x, 3), scale(y, 2)),
                minus(add(scale(x, 2), scale(y, 3))), scale(add(x, y), 4))

    a, b, c = gate(one, zero)
    d = add(a, minus(b))
    assert gate(one, minus(one)) == (one, one, zero)
    assert gate(a, b) == (d, zero, c)
    assert gate(d, minus(a)) == (scale(one, 6), minus(scale(one, 1)), scale(one, 6))

    table = {
        '0': ('100', '01 BC0', '01 CB0'),
        '1': ('01 AB2', '1', '01 CB1'),
        '20': ('320', '022', '21 A01'),
        '21': ('21 B30', '3', '01 2C1'),
        '22': ('03 2C1', '01 2C1', '03 2B0'),
    }
    for word, recipes in table.items():
        x = one
        retained = {}
        for digit in word:
            children = list(gate(x, zero))
            x = children.pop(int(digit))
            for y in children:
                retained[str(len(retained))] = y
        for target, recipe in zip(gate(x, zero), recipes):
            pool = retained.copy()

            def mixed(i, j):
                assert i != j
                u, v = pool.pop(i), pool.pop(j)
                assert u != zero and v != zero
                return gate(u, v)

            if " " in recipe:
                inputs, recipe = recipe.split()
                pool.update(zip("ABC", mixed(*inputs)))
            if len(recipe) == 1:
                found = pool[recipe]
            else:
                found = mixed(*recipe[:2])[int(recipe[2])]
            assert found == target


def matrix_trial(rng, p, roots, n):
    def random_matrix():
        return tuple(tuple(rng.randrange(p) for _ in range(4)) for _ in roots)

    def gate(x, y):
        result = []
        for t, a, b in zip(roots, x, y):
            sx = a[2:] + a[:2]
            ry = (-b[0], -b[1], b[2], b[3])
            result.append([tuple((m*i+k*j) % p for i, j in zip(sx, ry))
                           for m, k in ((t**3, -t*t), (-t*t, t**3), (t**4, -t**4))])
        return tuple(zip(*result))

    def norm(x):
        return sum(a*b for a, b in zip(*x)) % p

    def signs(matrices):
        return tuple(sum(a[i]*b[i+2]-b[i]*a[i+2] for a, b in matrices) % p
                     for i in (0, 1))

    def reading(block, rest, parity):
        a, b = signs(block)
        c, d = signs(rest)
        return (sum(map(norm, block)) + parity*(a*d-b*c)) % p

    zero = ((0,)*4,)*2
    inputs = [(random_matrix(), random_matrix() if i % 2 else zero) for i in range(n)]
    outputs = [gate(*pair) for pair in inputs]
    for pair, triple in zip(inputs, outputs):
        assert sum(map(norm, pair)) % p == sum(map(norm, triple)) % p
        assert all((a+b) % p == 0 for a, b in zip(signs(pair), signs(triple)))
    extra = [random_matrix(), random_matrix()]
    for mask in range(1 << n):
        blocks = [outputs[i] if (mask >> i) & 1 else inputs[i] for i in range(n)]
        parity = (-1)**mask.bit_count()
        flat = [x for block in blocks for x in block]
        for i in range(n):
            rest = extra + [x for j, block in enumerate(blocks) if j != i for x in block]
            assert reading(inputs[i], rest, parity) == reading(outputs[i], rest, -parity)
        yield reading(extra[:1], extra[1:] + flat, parity) - norm(extra[0])


if __name__ == '__main__':
    rng = Random(1649)
    p, roots = field_checks()
    scalar_tie(p, roots)
    erasing_checks()
    for k in range(7):
        for n in range(2*k+1, 2*k+4):
            incidence(n, k)
    for n in range(1, 7):
        for _ in range(6):
            deviations = list(matrix_trial(rng, p, roots, n))
            # Two factors T_g+1 annihilate parity times an affine function.
            for i in range(n):
                for j in range(i):
                    a, b = 1 << i, 1 << j
                    for m in range(1 << n):
                        if m & (a | b) == 0:
                            assert sum(deviations[m | s] for s in (0, a, b, a | b)) % p == 0
    print('Scalar overlap, 18 erasing identities, 21 incidence identities and 36 matrix cubes passed.')
