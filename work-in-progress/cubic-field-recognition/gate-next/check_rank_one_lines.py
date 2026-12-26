"""Check the finite places and the change from no laws to multiple laws."""
from fractions import Fraction as Q


def cubic(a):
    return a**3 - 2*a**2 + a - 1


def bound(m, l, r, lower):
    # For beta in [l,r], bound all positive terms by interval arithmetic.
    # z + conjugate(z) = 2 - 1/beta, |z|^2 = beta.
    b, other = (l, r) if lower else (r, l)
    cross = (3 - 2*other) / (2 - 2*b + other**3)
    return 2*b**m * (1/(1-b) + 1/(1-b**2) + cross)


def check():
    assert cubic(0) == -1 and cubic(1) < 0 and cubic(-1) == -5
    assert cubic(Q(1, 3)) < 0
    l, r = Q(569, 1000), Q(57, 100)
    assert 0 < l < r < Q(3, 5)
    assert cubic(1/r) < 0 < cubic(1/l)
    assert bound(4, l, r, True) > Q(23, 20)
    assert bound(5, l, r, False) < Q(7, 10)
    print("Finite-place exclusions checked. R4 > 23/20 and R5 < 7/10.")


if __name__ == "__main__":
    check()
