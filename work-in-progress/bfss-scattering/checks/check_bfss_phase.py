"""Exact coefficient checks and direct integration of the fast ODE.

This numerical test evolves a quadratic system at finite endpoints. It
does not integrate the full matrix scattering problem.
"""
from fractions import Fraction as F
from math import factorial, prod

import numpy as np
from scipy.integrate import quad, solve_ivp
from numpy.polynomial import Polynomial as Poly


def normalize(p):
    return tuple(p.trim().coef.tolist())


def exact():
    # (P/w^m)' = ((1+s^2)P' - msP)/w^(m+2)
    s = Poly([F(0), F(1)])
    w2 = 1+s*s

    def deriv(p, m):
        dp = Poly([k*v for k, v in enumerate(p.coef) if k] or [F(0)])
        return dp*w2 - m*s*p

    def oscillator(ell):
        # b=B/w^5 and c=C/w^11 from equation (5).
        B = F(ell, 2)-F(1, 4)+F(3, 8)*s*s
        dB = deriv(B, 5)
        ddB = deriv(dB, 7)
        C = (-B*B-ddB*F(1, 2)+B*F(1, 2)
             + dB*s*F(3, 2)-s*s*B*F(3, 2))*F(1, 2)
        return B, C

    b0, c0 = oscillator(0)
    b3, c3 = oscillator(3)
    C2 = b0*7+b3-1
    C4 = c0*7+c3+F(1, 16)-s*s*F(9, 4)
    assert normalize(C2) == normalize(deriv(s, 3)*F(-3, 2))
    assert normalize(16*C4) == (-51, 0, 399, 0, -297)

    def integral(j, m):
        # Gamma(j+1/2) Gamma(m-j) / Gamma(m+1/2).
        return F(2**(m-j)*factorial(m-j-1),
                 prod(2*i+1 for i in range(j, m)))

    assert sum(C4.coef[2*j]*integral(j, 5) for j in range(3)) == -1
    assert integral(0, 3) == F(16, 15)
    # Central and tail error powers when P=b^(15/8).
    delta = F(1, 8)
    S = (1-2*delta)/3
    assert S == F(1, 4)
    assert delta+2*S == 1-delta-S > 3*delta
    print("Exact fast energy integrals 0 and -1, line coefficient 15/16")


def transport(eta, S, chirped=True):
    w = np.hypot(1., S)

    def ground(s):
        phi = .5*np.arctan(s)
        return np.array([-np.sin(phi), np.cos(phi)])

    def ode(s, z):
        a, b, _, f, g = z
        omega = 1+s*s
        # i eta log(prefactor)' = 7a+b for all 16 bosons.
        return (-1j/eta)*np.array([a*a-omega, b*b-omega-3*eta**2/omega**2,
                                   7*a+b, f+s*g, s*f-g])

    # Match the order-eta imaginary Gaussian width at both ends.
    # At fixed S, real uncorrected widths introduce a phase of order
    # eta / S^2 which must not be divided blindly by eta^3.
    width = w - 1j*eta*S/(2*w*w) if chirped else w
    init = np.r_[width, width, 0, ground(-S)].astype(complex)
    sol = solve_ivp(ode, (-S, S), init, method="DOP853", rtol=3.e-11, atol=2.e-12)
    assert sol.success
    a, b, L, f, g = sol.y[:, -1]
    amplitude = np.exp(L)*(2*w/(width+a))**7 * (2*w/(width+b)) * (ground(S) @ [f, g])**8
    assert abs(amplitude) <= 1+1.e-7
    C2 = -3*S/w**3
    C4 = quad(lambda s: (-297*s**4+399*s**2-51)/(16*(1+s*s)**5.5), -S, S)[0]
    # For instantaneous endpoints the ket has phase -eta*w'/(8*w^2)
    # against a real normalized Gaussian in each real mode. The bra
    # at the opposite endpoint supplies the same sign, for 16 modes.
    surface = 0. if chirped else -4*eta*S/w**3
    adjusted = (np.angle(amplitude)+eta*C2-surface)/eta**3
    print(f"eta {eta:.4f}, S {S}, chirped {chirped}, phase after endpoint subtraction / eta^3 "
          f"{adjusted:.8f}, fourth-order prediction {-C4:.8f}")
    return adjusted+C4


if __name__ == "__main__":
    exact()
    assert abs(transport(.125, 4., chirped=False)) < .025
    for eta in (.20, .125):
        err = transport(eta, 4.)
        assert abs(err) < .01
