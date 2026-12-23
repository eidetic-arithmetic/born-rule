"""Finite algebra checks for BFSS-Many-Center-Division.md."""
import numpy as np
import sympy as sp
from functools import reduce
from math import factorial


def transfers():
    # A complex Clifford basis suffices to check ranks by similarity.
    u = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    gamma = [reduce(np.kron, [z]*j+[a]+[u]*(3-j))
             for j in range(4) for a in (x, y)]
    gamma.append(reduce(np.kron, [z]*4))
    for i, a in enumerate(gamma):
        for j, b in enumerate(gamma):
            assert np.array_equal(a@b + b@a, 2*(i == j)*np.eye(16))
    n = [(gamma[2*j]+1j*gamma[2*j+1]) for j in range(4)]
    m = [a.conj().T/2 for a in n]
    ranks = [np.linalg.matrix_rank(b) for b in (
        gamma[0]@gamma[1], gamma[2]@n[0],
        m[0]@n[0]-m[1]@n[1],
        (m[0]+n[1])@n[0]-m[1]@n[1])]
    assert ranks == [16, 8, 8, 12]
    return ranks


def action(i, psi, create):
    out = {}
    for a, value in psi.items():
        if bool(a & (1 << i)) != create:
            sign = (-1)**((a & ((1 << i)-1)).bit_count())
            out[a ^ (1 << i)] = sign*value
    return out


def add(out, a, factor):
    for monomial, coeff in a.items():
        out[monomial] = out.get(monomial, 0) + coeff*factor
    return {i: v for i, v in out.items() if v}


def exterior(s):
    # K in standard symplectic blocks. Compute exp(-tP) on the top.
    series = [{(1 << (2*s))-1: 1}]
    for j in range(s):
        out = {}
        for l in range(s):
            term = action(2*l, action(2*l+1, series[-1], False), False)
            out = add(out, term, -1)
        assert all(v % (j+1) == 0 for v in out.values())
        series.append({k: v//(j+1) for k, v in out.items()})
    assert series[-1] == {0: 1}
    for j in range(s+2):
        for i in range(2*s):
            left = action(i, series[j], True) if j <= s else {}
            right = action(i ^ 1, series[j-1], False) if j else {}
            assert add(left, right, (-1)**i) == {}


def ray_integrals():
    # Work in dimension two in a patch x>0, with e=(1,0).
    x, y = sp.symbols("x y", positive=True)
    for l in range(1, 6):
        b = [(j+1)*y**(j+2)/x**(j+6) for j in range(l)]
        f = [sp.diff(v, x)+sp.diff(u, y) for v, u in
             zip(b+[0], [0]+b)]
        curl = sum((-1)**(l-j)*sp.diff(u, x, j, y, l-j)
                   for j, u in enumerate(f))
        assert sp.expand(curl) == 0
        g = sp.S(0)
        for j, u in enumerate(f[:-1]):
            g = sp.integrate(sp.cancel(u-sp.diff(g, y)), x)
            assert sp.cancel(g-b[j]) == 0
        assert sp.cancel(sp.diff(g, y)-f[-1]) == 0
        assert sp.diff(1/x**3, x, l) == (-1)**l*(factorial(l+2)//2)*x**(-3-l)


if __name__ == "__main__":
    print("Clifford ranks", transfers())
    for count in range(1, 9):
        exterior(count)
    ray_integrals()
    print("All eight degrees and five ray recursions passed")
