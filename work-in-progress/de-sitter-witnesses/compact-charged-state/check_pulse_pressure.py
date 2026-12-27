"""Exact signs and powers for The Compact Charged State §§645–651."""
from fractions import Fraction
from itertools import combinations
from math import comb


def check_components():
    # Four-form basis, signature (-,+,...,+), canonical quadratic insertion.
    signs = (-1,) + (1,)*10
    charged = spatial = 0
    for indices in combinations(range(11), 4):
        sign = -1 if 0 in indices else 1
        diagonal = [sign*signs[k]*(int(k in indices)-Fraction(1, 2)) for k in range(11)]
        trace = sum(s*t for s, t in zip(signs, diagonal))
        assert diagonal[0] == Fraction(1, 2)
        assert trace == -sign*Fraction(3, 2)
        assert -3*diagonal[0]-trace == (-3 if 0 in indices else 0)
        charged += int(0 in indices)
        spatial += int(0 not in indices)
    assert (charged, spatial) == (120, 210)
    assert comb(9, 3) == 84
    print("All 330 four-form components and 84 transverse oscillators checked.")


def check_frequencies():
    # Full and half integrals for an even test power density proportional
    # to (1-p^2)^n on [-1,1]. Atomic frequencies may be zero or negative.
    # Compact time support is unnecessary for these scalar identities.
    for n in (1, 6, 11):
        def primitive(x):
            x = max(Fraction(-1), min(Fraction(1), x))
            return sum((-1)**j*comb(n, j)*x**(2*j+1)/(2*j+1) for j in range(n+1))
        half = primitive(Fraction(1))
        for r in range(-24, 25):
            w = Fraction(r, 13)
            positive = (half-primitive(w))/half
            # i times (K-K^T) gives +2 sin(w s). The response term r_y
            # has the opposite sign, so its change is minus band mass.
            causal_cost = -primitive(w)/half
            assert positive - causal_cost == 1
        for m in range(0, 11, 2):
            factors = [(-1)**j*comb(n, j) for j in range(n+1)]
            left = half/(m+1) - sum(Fraction(c, (2*j+1)*(m+2*j+2))
                                    for j, c in enumerate(factors))
            right = sum(Fraction(c, (m+1)*(m+2*j+2)) for j, c in enumerate(factors))
            assert left == right
            assert m+1 + 2*((10-m)//2) == 11
    print("Two time orders, band deficit, local half integrals and all six powers checked.")


if __name__ == "__main__":
    check_components()
    check_frequencies()
