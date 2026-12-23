"""Exact weight margins and Clifford calculation in BFSS-Triple-Trace.md."""
from fractions import Fraction as F


def multiply(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            sign = (-1) ** sum(i > j for i in a for j in b)
            key = tuple(sorted(set(a) ^ set(b)))
            result[key] = result.get(key, 0) + sign * x * y
    return {k: v for k, v in result.items() if v}


def commutator(left, right):
    result = multiply(left, right)
    for k, v in multiply(right, left).items():
        result[k] = result.get(k, 0) - v
    return {k: v for k, v in result.items() if v}


# Basis in order Ja, Ka, a, Jb, b, Kd, d.
comm = commutator({(0, 2): 1, (3, 4): -1}, {(1, 2): 1, (5, 6): -1})
assert comm == {(0, 1): -2}
assert multiply(comm, comm) == {(): -4}
for ell in range(6):
    delta = F(7, 2) + ell
    assert F(9, 2) - 8 - ell == -delta
    assert delta + F(11, 2) >= 9
    if ell:
        assert delta + F(11, 2) - 1 >= 9
    assert (delta < 8) == (ell <= 4)
assert 1 + F(1, 2) + 3 - F(11, 2) == -1
print("Triple trace: binary defects, state derivative, and invertible commutator OK")
