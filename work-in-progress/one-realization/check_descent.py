#!/usr/bin/env python3
"""Exact checks for the extended chiral traces and the metric symbol argument."""
from itertools import combinations, combinations_with_replacement as multisets
from flint import nmod_mat
import numpy as np
from check_one_signal import act


def trace_test():
    # Complexify and take the integral sl_5 matrix-unit basis.
    gens = [{(i, j): 1} for i in range(5) for j in range(5) if i != j]
    gens += [{(i, i): 1, (i+1, i+1): -1} for i in range(4)]
    rep = np.array([[act(x, list(v)) for v in np.eye(15, dtype=np.int64)]
                    for x in gens]).transpose((0, 2, 1))
    assert len(rep) == 24
    assert np.max(np.abs(rep)) <= 2
    assert not rep.trace(axis1=1, axis2=2).any()
    # All intermediates are bounded by 8 times 15 cubed.
    raw = np.einsum("aij,bjk,cki->abc", rep, rep, rep, optimize=True)
    assert not (raw+raw.transpose(0, 2, 1)).any()
    print("All linear and polarized cubic traces vanish on sl_5.")


def shear_test(order):
    squares = list(multisets(range(4), 2))
    keys = list(multisets(range(4), order))
    # For l even the symbol is skew under x <-> y. At l=1 it is symmetric.
    pairs = list((multisets if order % 2 else combinations)(squares, 2))
    terms = [(x, y, k) for x, y in pairs for k in keys]
    rows = [(i, y, k) for i in range(4) for y in squares
            for k in multisets(range(4), order+1)]
    index = {row: j for j, row in enumerate(rows)}
    system = np.zeros((len(rows), len(terms)), dtype=np.int64)
    for col, (x, y, k) in enumerate(terms):
        for a, b, sign in [(x, y, 1), (y, x, -(-1)**order)]:
            for i, j in [a, a[::-1]]:
                row = (i, b, tuple(sorted(k+(j,))))
                system[index[row], col] += sign
    rank = nmod_mat(system.tolist(), 13).rank()
    assert rank == len(terms)
    print(f"Metric shear equation in order {order} has rank {rank}/{len(terms)} mod 13.")


if __name__ == "__main__":
    trace_test()
    for degree in range(3):
        shear_test(degree)
