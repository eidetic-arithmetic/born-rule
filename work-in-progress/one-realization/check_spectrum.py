#!/usr/bin/env python3
"""Exact chiral pair spectrum, including the angular and phase space factors."""
import sympy as s
from itertools import product, combinations_with_replacement as pairs

x, y, z = n = s.symbols('x y z', real=True)
pauli = (s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -s.I], [s.I, 0]]), s.diag(1, -1))
plus = (s.eye(2) + sum((a*b for a, b in zip(pauli, n)), s.zeros(2)))/2
minus = s.eye(2)-plus


def angular(f):
    # Uniform integral of monomials on the real two-sphere.
    value = 0
    for degrees, coeff in s.Poly(f.expand(), *n).terms():
        if all(d % 2 == 0 for d in degrees):
            value += (coeff*s.prod(s.factorial2(d-1) for d in degrees)/
                      s.factorial2(sum(degrees)+1))
    return s.expand(value)


def spin_block():
    p = s.Matrix(3, 3, lambda i, j: (minus*pauli[i]*plus*pauli[j]).trace().expand())
    a = s.Matrix(3, 3, lambda i, j: angular(p[i, j]))
    assert a == s.eye(3)*s.Rational(2, 3)
    # d^3p d^3q delta^4(k-p-q) / [(2pi)^2 4p^0 q^0], k=(1,0).
    shell = 4*s.pi/(4*2*(2*s.pi)**2)
    assert shell*a == s.eye(3)/(12*s.pi)
    tensors = []
    for i, j in pairs(range(3), 2):
        t = s.zeros(3)
        t[i, j] = t[j, i] = 1
        tensors.append(t)
    for t, u in product(tensors, repeat=2):
        left = (s.Matrix(n).T*t*p*u*s.Matrix(n))[0]
        target = (t*u).trace()-t.trace()*u.trace()/3
        assert angular(left)*shell/16 == target/(640*s.pi)
    print("The full spin-1 and spin-2 forms have coefficients 1/(12 pi) and 1/(640 pi).")


def ward():
    k = s.Matrix(s.symbols('k0:4', real=True))
    m = s.diag(1, -1, -1, -1)
    k2 = (k.T*m*k)[0]
    H = k*k.T-k2*m
    assert (H*m*k).expand() == s.zeros(4, 1)
    for i, j in pairs(range(4), 2):
        t = s.zeros(4)
        t[i, j] = t[j, i] = 1
        J = H*t*H-H*(H*t).trace()/3
        assert (J*m*k).expand() == s.zeros(4, 1)
        assert (m*J).trace().expand() == 0
    print("The exact transverse tensors annihilate coordinate, gauge and conformal changes.")


if __name__ == "__main__":
    spin_block()
    ward()
