"""Exact checks of the split-two obstruction and the discriminant -431 example."""

from itertools import permutations, product


def multiply(u, v):
    a, b, c = u
    d, e, f = v
    return (a*d - 4*(b*f + c*e) + 4*c*f,
            a*e + b*d + b*e - 2*c*f,
            a*f + c*d + 2*b*e - b*f - c*e + c*f)


def adjugate(v):
    a, b, c = v
    return (a*a + a*c - b*b + 5*b*c - 2*c*c,
            -a*b + b*b - b*c - 2*c*c, -a*c + 2*b*b - 2*b*c)


def norm(v):
    x, y, z = multiply(v, adjugate(v))
    assert y == z == 0
    return x


def trace(v):
    a, _, c = v
    return 3*a + c


def determinant(m):
    return sum((-1)**sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
               * m[0][p[0]] * m[1][p[1]] * m[2][p[2]]
               for p in permutations(range(3)))


def example():
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert determinant([[trace(multiply(v, w)) for v in basis] for w in basis]) == -431
    assert all(431 % j for j in range(2, 21))
    assert all(t**3 - t + 8 for t in range(-8, 9))
    reductions = ((1, 0, 0), (1, 1, 0), (1, 1, 1))
    assert determinant(reductions) % 2
    for r in reductions:
        for i, j in product(range(3), repeat=2):
            z = multiply(basis[i], basis[j])
            assert (sum(a*b for a, b in zip(z, r)) - r[i]*r[j]) % 2 == 0
    u = (3, -1, 2)
    d = (66, -21, 36)
    g = (89, -28, 48)
    assert (norm(u), norm((4, -1, 2)), norm(d), norm(g)) == (4, 4, 54, 41)
    v = (7, -2, 4)
    assert tuple(x + 2*y + 2*z for x, y, z in
                 zip(adjugate(v), adjugate(d), adjugate(g))) == (1, 0, 0)


def binary():
    def cross(m, n):
        return all((m[i] & n[j]).bit_count() % 2 == (i == j)
                   for i, j in product(range(2), repeat=2))

    candidates = [m for m in permutations(range(1, 8), 2)
                  if any(c.bit_count() != 1 for c in m)]
    count = 0
    for m, n, r in product(candidates, repeat=3):
        if not (cross(m, n) and cross(n, r) and cross(r, m)):
            continue
        count += 1
        for p in (1, 2, 3):
            images = [((a if p & 1 else 0) ^ (b if p & 2 else 0))
                      for a, b in (m, n, r)]
            assert len(set(images)) != 1 or images[0].bit_count() != p.bit_count()
    return count


if __name__ == "__main__":
    example()
    print(f"Verified the -431 example and ruled out all {binary()} ordered nonpermutation triples.")
