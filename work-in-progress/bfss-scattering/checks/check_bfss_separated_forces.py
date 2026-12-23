"""Degree and geometry tests for BFSS-Separated-Forces.md."""
from fractions import Fraction as F

import numpy as np
from numpy.testing import assert_allclose

from check_bfss_bulk_index import spin9_gamma


def orders():
    force = {}
    for j in range(4, 15, 2):
        w, d = 3*j//2-1, j//2
        assert w > d+1
        if w < 20:
            assert d <= 7
            assert d-1 <= (w-2)//3
        if w >= 11:
            force[w] = [m for m in range(1, 12) if w-9+2*m <= d]
    assert force == {11: [1], 14: [], 17: [], 20: []}
    assert 2*(11-1) == 20
    assert 3*7//2 == 10
    assert F(3*13-1, 2) == 19
    assert (12//2+1, 5//2+4) == (7, 6)
    for i in range(1, 15):
        for j in range(13):
            if i+j >= 13:
                assert F(3*(i+j)-1, 2)-(j//2+1) >= 12
    return force


def rotations():
    rng = np.random.default_rng(220)
    # A common real plane rotation of the far doublet kills the equal
    # frequency Gaussian. In unitary oscillator coordinates use sqrt ratios.
    points = rng.normal(size=(2, 8))
    for R in [5, 100, 1.e5]:
        for delta in [-.8, 0, .2, 1]:
            s = np.sqrt((R+delta)/R)
            v = np.array([[0, -s], [1/s, 0]])
            contraction = (points*(v@points)).sum()
            assert_allclose(contraction, (1/s-s)*points[0]@points[1],
                            atol=1.e-13)
            assert abs(contraction) <= 2*np.linalg.norm(points)**2/R
            if delta == 0:
                assert abs(contraction) < 1.e-13


def null_trace():
    gamma = spin9_gamma()
    n = gamma[1]+1j*gamma[2]
    a = gamma[0]
    eye = np.eye(16)
    for t in [-3., -1., 1j, 2-1j, .001]:
        rot = (a+t*n/2)@(a-t*n/2)
        assert_allclose((rot-eye)@(rot-eye), 0, atol=1.e-12)
        assert np.linalg.matrix_rank(rot-eye) == 8
        # Square of the normalized spin character.
        assert_allclose(np.linalg.det((eye+rot)/2), 1, atol=1.e-12)


if __name__ == "__main__":
    print("Possible pole orders before nonlinear sources", orders())
    rotations()
    null_trace()
    print("Far rotation and null transfer checks passed")
