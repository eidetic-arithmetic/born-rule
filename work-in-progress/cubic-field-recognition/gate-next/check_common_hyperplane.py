"""Exact small checks for common-hyperplane-undecidable.md. Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb


def check_cycles():
    p = 29
    squares = {a*a % p for a in range(1, p)}

    def char(a):
        return 0 if a % p == 0 else 1 if a % p in squares else -1

    # Matrix entries relative to the column minus the row, scaled by p.
    left = [1 + char(i) for i in range(p)]
    right = [1 + p * char(-i) for i in range(p)]
    assert sum(left) == p and sum(right) == p
    assert sum(x > 0 for x in left) == 15
    for i in range(p):
        assert sum(left[j] * right[(i-j) % p] for j in range(p)) == p*p*(i == 0)
        assert sum(right[j] * right[(j-i) % p] for j in range(p)) == (
            p**3*(i == 0) - p*(p-1))
    r = Fraction(max(map(abs, right)), p)
    b = Fraction(p-1, p) + 3*r*r
    assert p-3*b > 0 and 3*r/(p-3*b) < Fraction(1, 5)
    assert 3*b/(p-3*b) < 1 and 3*r/5 < 1
    print("cycle", p, "amplitude", 3*r/(p-3*b), "off contacts", 3*b/(p-3*b))

    # Affine normalization of distinct shift indices gives 0,1,u,v.
    singletons = []
    for u, v in combinations(range(2, p), 2):
        terms = Counter((y + u*z + v*t) % p
                        for _, y, z, t in permutations(range(4)))
        singletons.append(sum(n == 1 for n in terms.values()))
    assert len(singletons) == comb(p-2, 2) and min(singletons) == 2
    print("determinants", len(singletons), "minimum singletons", min(singletons))


def check_coordinates():
    from sympy import Matrix, diag, eye, symbols, zeros

    z, t = symbols("z t")
    shear = Matrix([0, 1, -1, 0]) * Matrix([[t, 1, 1, 1]])
    assert shear**2 == zeros(4)
    shifted = ((eye(4) + shear) * diag(1, z, z**2, z**3)
               * (eye(4) - shear)).expand()
    assert shifted[3, 3] == z**3
    assert (shifted[1, 0] - (1-z)**2*t).expand() == 0

    row = Matrix([[1]*5])
    kernel = Matrix([1, 1, 1, 1, -3])
    projection = eye(5) - kernel*row
    assert projection**2 == projection and projection.rank() == 4
    assert row*projection == zeros(1, 5)
    assert projection*kernel == zeros(5, 1)
    assert all(projection[i, j] != 0 for i in range(5) for j in range(5) if i != j)
    print("shear, field generators and projection verified")


if __name__ == "__main__":
    check_cycles()
    check_coordinates()
