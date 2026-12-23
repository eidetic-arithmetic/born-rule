"""Finite checks for the dilation pairing and narrow-shell estimate.

The homogeneous degree-two Clifford multiplier is modeled by a Pauli
matrix times x^2. No BFSS eigenfunction is approximated here.
"""
import numpy as np
from numpy.polynomial.hermite import hermgauss


def dilation_pair(t):
    # Smooth spinor-valued core tests P(x) exp(-x^2/2).
    x, w = hermgauss(32)
    s = np.exp(t)
    a = np.sqrt((1+s*s)/2)
    x, w = x/a, w/a
    y = s*x
    c = np.array([[0, 1], [1, 0]], complex)
    b = np.array([[0, -1j], [1j, 0]])

    def pair(u, v):
        return np.sum(w * (u.conj() * v).sum(axis=0)) * np.sqrt(s)

    def charge(poly, dpoly, x):
        return -1j*c @ (dpoly-x*poly) + x**2*(b @ poly)

    u = np.array([x**2 + 1j*x, x - 1j])
    du = np.array([2*x + 1j, np.ones_like(x)])
    v = np.array([y - 1j*y**2, 2+y**3])
    dv = np.array([1-2j*y, 3*y**2])
    q = pair(charge(u, du, x), v)
    kinetic = s * pair(u, charge(v, dv, y))
    potential = pair(u, x**2 * (b @ v))
    assert abs(potential) > 0.05
    return abs(q-kinetic-(1-s**3)*potential)


def shells():
    for e in np.geomspace(1.e-7, .45, 32):
        upper, lower = 2*(1+e)**2, 2*(1-e)**2
        y2 = np.linspace(0, 5, 3001)
        # Volume after suppressing the unit-ball volume.
        volume = np.maximum(upper-y2, 0)**4.5-np.maximum(lower-y2, 0)**4.5
        assert np.all(volume >= 0)
        assert volume.max() <= 4.5 * upper**3.5 * 8*e
        # A growing ball of radius e^(-1/18) still loses all norm.
        np.testing.assert_allclose((e**(-1/18))**9 * e, np.sqrt(e))


if __name__ == "__main__":
    errors = [dilation_pair(t) for t in np.linspace(-1., 1., 21)]
    assert max(errors) < 1.e-11
    shells()
    print(f"Dilation identity residual {max(errors):.3g}")
    print("Nine-dimensional pair Fourier shell bound OK")
