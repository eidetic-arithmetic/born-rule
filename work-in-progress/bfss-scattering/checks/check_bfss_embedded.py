"""Exact stabilizer ranks for the BFSS singlet count, in doubled weights."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gamma, pi
from check_bfss_channels import ZERO, SLOW, plus, channels, tensor


VECTOR = [ZERO]+[tuple(2*t*(i == k) for i in range(4))
                 for k in range(4) for t in (-1, 1)]
SPINOR = list(product((-1, 1), repeat=4))


def convolution(A, B):
    out = Counter()
    for x, a in A.items():
        for y, b in B.items():
            out[plus(x, y)] += a*b
    return out


def angular_character(weights, flip):
    """Fix the active-plane angle to zero or pi. Keep signed coefficients."""
    out, imag = Counter(), Counter()
    for (x, *v), c in weights.items():
        j = (x*flip) % 4
        out[tuple(v)] += c*(1, 0, -1, 0)[j]
        imag[tuple(v)] += c*(0, 1, 0, -1)[j]
    assert all(i == 0 for i in imag.values())
    return {x: c for x, c in out.items() if c}


def invariant(W):
    rho = (4, 2, 0)
    mult = 0
    for p in permutations(rho):
        sign = (-1)**sum(p[i] < p[j] for i in range(3) for j in range(i+1, 3))
        for a, b in product((-1, 1), repeat=2):
            shift = tuple(s*x-y for s, x, y in zip((a, b, a*b), p, rho))
            mult += sign*W[shift]
    return mult


def compute():
    reps = {}
    reps[84] = Counter(tuple(map(sum, zip(*items))) for items in combinations(VECTOR, 3))
    reps[44] = Counter(plus(x, y) for x, y in combinations_with_replacement(VECTOR, 2))
    reps[44][ZERO] -= 1
    reps[128] = convolution(Counter(VECTOR), Counter(SPINOR))-Counter(SPINOR)
    assert sum(reps.values(), Counter()) == SLOW
    for size, w in reps.items():
        assert sum(w.values()) == size
    table = {i: [] for i in reps}
    for flip in (0, 1):
        f = angular_character(SLOW, flip)
        f2 = convolution(f, f)
        for size, weights in reps.items():
            a = angular_character(weights, flip)
            table[size].append(invariant(convolution(f2, a)))
        assert invariant(convolution(f2, f)) == sum(row[-1] for row in table.values())
    for size in sorted(reps):
        identity, flip = table[size]
        rank, rem = divmod(identity+3*flip, 4)
        assert not rem
        table[size].append(rank)
        print(size, identity, flip, rank)
    assert table == {44: [2002, 62, 547], 84: [2040, 60, 555], 128: [3856, 0, 964]}
    assert sum(row[-1] for row in table.values()) == 2066
    for mu in ((2, 2, 2, 0), (3, 1, 1, 1)):
        witness = plus(mu, (2, 2, 2, 0))
        assert not channels(witness)
        mult = tensor(mu, SLOW)
        assert mult[witness] >= 1 and mult[ZERO] == 1
    c = gamma(.25)**3/(96*(2*pi)**1.5*gamma(13/4))
    print("phase volume coefficient", c, "forced singlet coefficient", 1519*c)


if __name__ == "__main__":
    compute()
    print("PASS stabilizer averages, independent vector-spinor, closed witnesses")
