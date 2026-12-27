"""Exact tests for the two examples in aggregate-conservation.md."""
from fractions import Fraction as Q
from itertools import combinations, product


def branches(labels, m):
    masses = [Q(0)] * 3
    for letter, s in labels:
        masses[letter] += Q(min(s, m), 2**s)
    p = [Q(1, 3 * 2**s)
         * (1 + (masses[(i + 1) % 3] - masses[(i - 1) % 3]) / m)
         for i, s in labels]
    assert min(p) >= 0 and sum(p) == 1
    return p


def split(labels, indices):
    return tuple(v for i, v in enumerate(labels) if i not in indices) + tuple(
        (labels[i][0], labels[i][1] + 1) for i in indices for _ in range(2))


def check_branches():
    count = 0
    for m in range(1, 5):
        delta = Q(1, 3 * m)
        root = ((0, 0), (1, 0), (2, 0))
        assert branches(split(root, [0]), m)[0] == Q(1, 3) - delta
        worst = Q(0)
        for s, t in product(range(m + 2), repeat=2):
            labels = root
            for letter, steps in enumerate((s, t)):
                for _ in range(steps):
                    k = max((j for j, v in enumerate(labels) if v[0] == letter),
                            key=lambda j: labels[j][1])
                    labels = split(labels, [k])
            p = branches(labels, m)
            for i in range(len(labels)):
                assert sum(branches(split(labels, [i]), m)[-2:]) == p[i]
            for i, j in combinations(range(len(labels)), 2):
                gain = sum(branches(split(labels, [i, j]), m)[-4:]) - p[i] - p[j]
                if max(labels[i][1], labels[j][1]) < m:
                    assert gain == 0
                worst = max(worst, abs(gain))
                count += 1
        assert worst == delta / 2**m
    return count


# Gaussian integer rows with one common positive denominator d.
def product_complex(z, w):
    a, b = z
    c, e = w
    return a*c - b*e, a*e + b*c


def linear(a, u, b, v):
    def add(z, w):
        return z[0] + w[0], z[1] + w[1]
    return tuple(add(product_complex(a, x), product_complex(b, y))
                 for x, y in zip(u, v))


def mix(rows, i, j, imaginary):
    out = [tuple((5*a, 5*b) for a, b in u) for u in rows]
    x, y = rows[i], rows[j]
    b, c = ((0, 4), (0, 4)) if imaginary else ((-4, 0), (4, 0))
    out[i] = linear((3, 0), x, b, y)
    out[j] = linear(c, x, (3, 0), y)
    return out


def norm(z):
    return z[0]**2 + z[1]**2


def reading(rows, d):
    def t(u, v):
        value = 0
        for a, b in ((0, 1), (1, 2), (2, 0)):
            x, y = product_complex(u[a], v[b]), product_complex(u[b], v[a])
            value += norm((x[0]-y[0], x[1]-y[1])) * (norm(v[b])-norm(v[a]))
        return value
    p = [Q(sum(map(norm, u)), 3*d**2)
         + Q(sum(t(u, v) for v in rows), 18*d**6) for u in rows]
    assert min(p) >= 0 and sum(p) == 1
    return p


def check_frames():
    rows = [tuple((int(i == j), 0) for j in range(3)) for i in range(6)]
    d, count = 1, 0
    for a, b in [(0, 3), (1, 4), (1, 2), (0, 1), (3, 5), (1, 5), (2, 4)]:
        p = reading(rows, d)
        assert p == reading([(v[1], v[2], v[0]) for v in rows], d)
        assert p == reading([((-x, -y), z, w) for (x, y), z, w in rows], d)
        for i, j in combinations(range(len(rows)), 2):
            for imaginary in (False, True):
                new = mix(rows, i, j, imaginary)
                q = reading(new, 5*d)
                assert q[i] + q[j] == p[i] + p[j]
                count += 1
        rows, d = mix(rows, a, b, d > 1), 5*d
        if d == 5:
            assert reading(rows, d)[1] - p[1] == Q(288, 625*18)
    return count


if __name__ == "__main__":
    print(check_branches(), "binary pair tests and", check_frames(),
          "unitary pair tests passed")
