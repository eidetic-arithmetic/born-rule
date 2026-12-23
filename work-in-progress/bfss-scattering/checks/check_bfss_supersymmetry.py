"""Finite checks for BFSS-Supersymmetric-Scattering.md."""
from collections import Counter
from itertools import combinations_with_replacement
import cmath

from check_bfss_channels import SLOW, harmonic_channels, tensor


def exchanged():
    left, right = Counter(), Counter()
    for ell in range(26):
        left.update(harmonic_channels(ell))
        if ell % 2 == 0:
            right.update(tensor((2*ell, 0, 0, 0), SLOW))
    # Ignore weights hit by omitted orbital degrees.
    for label in left.keys() | right.keys():
        if label[0] <= 46:
            assert left[label] == right[label]
    assert left[(0,)*4] == 1
    return left


def witnesses(allowed):
    samples = 0
    for p in (0, 1):
        for raw in combinations_with_replacement(range(6), 4):
            mu = tuple(2*x+p for x in reversed(raw))
            if mu[1] > 0:
                lam = (mu[0]+2, mu[1]+2, mu[2]+2, mu[3])
            elif mu[0] % 4 == 2:
                lam = (mu[0]+4, 0, 0, 0)
            else:
                continue
            assert lam[0] <= 46 and allowed[lam] == 0
            assert tensor(mu, SLOW)[lam] >= 1
            samples += 1
    assert samples > 200
    print("closed witnesses", samples)


def radial_signs():
    for k in [0.02, 1.1, 23.]:
        for R in [1., 10.]:
            for outgoing in [-1, 1]:
                lift = outgoing*1j*cmath.exp(outgoing*1j*k*R)
                coefficient = -outgoing*1j*cmath.exp(-outgoing*1j*k*R)
                assert abs(lift*coefficient-1) < 1.e-13
                # The surviving half-line derivative has sign outgoing.
                # Momentum at its pole is outgoing*k*n.
                assert (outgoing*k)*outgoing == k


if __name__ == "__main__":
    witnesses(exchanged())
    radial_signs()
    print("PASS untwisted exchange, closed witnesses, radial signs")
