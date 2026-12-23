"""Exact SU(2) BFSS channel calculator in doubled B4 weight coordinates.

An optional command line consists of four doubled dominant weight labels.
For example "python3 checks/check_bfss_channels.py 4 4 0 0" tests (2,2,0,0).
Only the representation rule is checked here, not the PDE estimates.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
import sys


RHO = (7, 5, 3, 1)
ZERO = (0,)*4


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def dim(lam):
    x = plus(lam, RHO)
    result = prod(Fraction(a, b) for a, b in zip(x, RHO))
    for i in range(4):
        for j in range(i):
            result *= Fraction(x[j]**2-x[i]**2, RHO[j]**2-RHO[i]**2)
    assert result.denominator == 1
    return int(result)


def slow_weights():
    labels = [(1,)+t for t in product((1, -1), repeat=3)]
    out = Counter()
    for signs in product((1, -1), repeat=8):
        v = [sum(s*w for s, w in zip(signs, row)) for row in zip(*labels)]
        assert all(t % 2 == 0 for t in v)
        out[tuple(t//2 for t in v)] += 1
    return out


SLOW = slow_weights()


def tensor(lam, weights):
    """Multiply a Weyl character by a weight character via alternation."""
    result = Counter()
    delta = plus(lam, RHO)
    for vector, mult in weights.items():
        signed = plus(delta, vector)
        a = tuple(map(abs, signed))
        if 0 in a or len(set(a)) < 4:
            continue
        length = sum(x < 0 for x in signed)
        length += sum(a[i] < a[j] for i in range(4) for j in range(i+1, 4))
        out = tuple(x-r for x, r in zip(sorted(a, reverse=True), RHO))
        result[out] += (-1)**length*mult
    assert all(x >= 0 for x in result.values())
    return +result


def harmonic_channels(ell):
    coeff = {w: c for w, c in SLOW.items() if (w[0]-ell) % 2 == 0}
    return tensor((2*ell, 0, 0, 0), coeff)


def channels(lam):
    if (len(lam) != 4 or tuple(sorted(lam, reverse=True)) != lam or
            lam[-1] < 0 or len({n % 2 for n in lam}) != 1):
        raise ValueError("use four decreasing nonnegative labels of one parity")
    return {ell: k for ell in range(lam[0]//2+3)
            if (k := harmonic_channels(ell)[lam])}


def checks():
    first = tensor(ZERO, SLOW)
    assert first == {(4, 0, 0, 0): 1, (2, 2, 2, 0): 1, (3, 1, 1, 1): 1}
    assert {w: dim(w) for w in first} == {
        (4, 0, 0, 0): 44, (2, 2, 2, 0): 84, (3, 1, 1, 1): 128}
    assert sum(SLOW.values()) == 256
    assert max(sum(map(abs, w)) for w in SLOW) == 6
    for ell in range(31):
        types = harmonic_channels(ell)
        assert all(lam[1] <= 4 for lam in types)
        assert sum(dim(w)*k for w, k in types.items()) == 128*dim((2*ell, 0, 0, 0))
    assert channels(ZERO) == {2: 1}
    assert channels((4, 4, 0, 0))[2] == 1
    assert not channels((2, 0, 0, 0))
    assert not channels((6, 6, 0, 0))
    print("PASS slow spin, Weyl dimensions, exchange parity, sharp endpoint")
    for w in (ZERO, (2, 0, 0, 0), (4, 4, 0, 0), (3, 1, 1, 1)):
        print("doubled weight", w, "harmonic multiplicities", channels(w))


if __name__ == "__main__":
    if sys.argv[1:]:
        label = tuple(map(int, sys.argv[1:]))
        print("harmonic multiplicities", channels(label))
        print("radial channels", dim(label)*sum(channels(label).values()))
    else:
        checks()
