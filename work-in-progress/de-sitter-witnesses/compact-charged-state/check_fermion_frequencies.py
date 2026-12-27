"""Exact Euclidean Clifford, twistor and sign tests for II §§633–636.

Run with leancap-run python3 -B check_fermion_frequencies.py.
"""
from functools import lru_cache
from itertools import combinations, product

from sympy import Matrix, symbols

E = [1 << j for j in range(11)]


@lru_cache(None)
def multiply_sign(a, b):
    swaps = 0
    while a:
        bit = a & -a
        swaps += (b & (bit-1)).bit_count()
        a -= bit
    return (-1)**(swaps % 2)


def sign(*args):
    a, factor = 0, 1
    for b in args:
        factor *= multiply_sign(a, b)
        a ^= b
    return factor


def check_principal():
    # 2S_ij=(2 delta_ij - gamma_i gamma_j) is always one signed word.
    def term(i, j):
        return 1 if i == j else -1
    for i, k, j in product(E, repeat=3):
        # Every summand reduces to the same blade i XOR k XOR j.
        lhs = sum(term(i, l)*term(l, j)*sign(i, l, k, l, j) for l in E)
        alternating = int(len({i, k, j}) == 3)
        rhs = (4*alternating-9)*sign(i, k, j)
        assert lhs == rhs, (i, k, j)
    print("Trace congruence checked for all 1331 principal-symbol entries.")


def check_flux():
    for blade in combinations(E, 4):
        f = sum(blade)
        trace = sum(-1 + 3*sign(k, f, k) for k in E)
        assert trace == -2  # denominator 24
        for i, j in product(E, repeat=2):
            if i == j:
                continue
            actual = sum(-sign(i, k, j, k, f) + 3*sign(i, k, j, f, k)
                         for k in E if k != i and k != j)
            coefficient = 6*(1 - int(i in blade) - int(j in blade))
            assert actual == coefficient*sign(i, j, f)
            if coefficient:
                assert sign(f, j, i) == -sign(i, j, f)
    print("Spinor shift and vector Hermiticity checked on all 330 four-planes.")


def check_frequencies():
    freq, c, k = symbols("lambda c k", positive=True)
    for sigma in (-1, 1):
        matrix = Matrix([[-sigma*freq/2, c], [c, sigma*freq/2]])
        test = Matrix.diag(-sigma, sigma)
        assert test*matrix + matrix*test == freq*Matrix.eye(2)
        assert (matrix*matrix).subs(c**2, 3*freq**2/4-3*k) == (freq**2-3*k)*Matrix.eye(2)
    # Trace, twistor, internal vector each have external spinor signs (+,-).
    # Chirality reverses that sign. A trace insertion interchanges the J signs.
    J = Matrix.diag(-1, 1, 1, -1, 1, -1)
    def link(i, j):
        result = Matrix.zeros(6)
        result[i, j] = result[j, i] = 1
        return result
    warp = link(0, 4) + link(1, 5)
    electric = link(0, 1) + link(2, 3) + link(4, 5) + warp
    magnetic = link(0, 5) + link(1, 4)
    assert J*electric + electric*J == Matrix.zeros(6)
    assert J*magnetic == magnetic*J
    print("Twistor square, opposite trace sign and mixed angular parities checked.")


if __name__ == "__main__":
    check_principal()
    check_flux()
    check_frequencies()
