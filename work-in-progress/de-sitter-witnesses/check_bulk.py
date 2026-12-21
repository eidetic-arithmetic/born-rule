"""Exact finite checks for the bulk calculations in sections 21-27.

The Fourier variables record half-angles on a maximal torus of Spin(7).
This is a test of the representation identity and the scale coefficients.
It does not check analytic or physical hypotheses.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def tensor(a, b):
    result = Counter()
    for i, m in a.items():
        for j, n in b.items():
            result[tuple(x + y for x, y in zip(i, j))] += m * n
    return result


def polarizations():
    zero = (0, 0, 0)
    seven = [zero] + [tuple(sign * (j == i) for j in range(3))
                      for i in range(3) for sign in (2, -2)]
    nine = seven + [zero, zero]
    spin = list(product((-1, 1), repeat=3))
    # Take combinations of indexed weights, including repeated zero weights.
    grav = Counter(tuple(a + b for a, b in zip(x, y))
                   for i, x in enumerate(nine) for y in nine[i:])
    grav[zero] -= 1
    form = Counter(tuple(map(sum, zip(*w))) for w in combinations(nine, 3))
    rs = tensor(Counter(nine), Counter(spin * 2))
    rs.subtract(spin * 2)
    assert [sum(w.values()) for w in (grav, form, rs)] == [44, 84, 128]
    physical = grav + form
    physical.subtract(rs)
    root = Counter(seven + [zero])
    root.subtract(spin)
    physical.subtract(tensor(root, root))
    assert not any(physical.values())


def scale_equations():
    # Columns give K, magnetic, negative Casimir, and electric energy.
    degrees = (-9, -15, -18, -21)
    assert tuple(p + 9 for p in degrees) == (0, -6, -9, -12)
    assert 2 * degrees[0] - degrees[2] == 0
    assert 2 * degrees[0]**2 - degrees[2]**2 == -162
    # Solve 5Z - 6W + 7Y = 0 for Z and substitute in Z-W+Y.
    assert (Q(6, 5) - 1, -Q(7, 5) + 1) == (Q(1, 5), -Q(2, 5))
    for k in range(1, 7):
        # Exponents under dilation of all lengths and of the k fibres.
        def forces(l, b):
            return (b + k - Q(11, 9) * (l + 9), l - b + 9 - k)

        assert forces(-9, -k) == (0, 0)
        assert forces(-9, 2-k) == (2, -2)
        assert forces(-18, -k-11) == (0, 2)
        assert forces(-21, -3*k) == (Q(44, 3) - 2*k, 2*k - 12)
        for j in range(min(4, k) + 1):
            a, h = forces(-15, -k-2*j)
            assert (a, h) == (Q(22, 3) - 2*j, 2*j-6)
            assert (a < 0) == (h > 0) == (j == 4)
        for j in range(k + 1):
            for w in range(8-k):
                m = j + w
                a, h = forces(m - 14, j - 2*k)
                assert (a, h) == (j-k + Q(11, 9)*(5-m), 2-(7-k-w))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions execute.")
    polarizations()
    scale_equations()
    print("PASS: full Spin(7) Laurent character and scale identities for k=1,...,6")
