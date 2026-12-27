#!/usr/bin/env python3
"""Exact split-coordinate checks of the moving array, on all 90 columns.

Run with NumPy.  Fixed data and a fixed random seed give reproducible tests.
All products are reduced over F_13. The time-polynomial test retains all
spatially linear terms of the explicit chart in equations (rows) and (lifted).
"""
from itertools import combinations
import numpy as np

p = 13
j = (p + 1)//2
delta = 3 - 9  # omega=3 in the chosen component
assert delta**2 % p == (-3) % p
rng = np.random.default_rng(104729)
charges = [-2, -2, -2, 3, 3]
word = [sum(s) for k in (2, 4) for s in combinations(charges, k)] * 3
d, m = len(word), 2*len(word)
assert (d, m) == (45, 90)
I, J, K = [np.eye(n, dtype=np.int64) for n in (2, d, m)]


def random_mat(*shape):
    return rng.integers(0, p, size=shape, dtype=np.int64)


def tl(a):
    return (a - I*np.trace(a)*pow(2, -1, p)) % p


def partial(a):
    return (pow(d, -1, p)*np.trace(a.reshape(2, d, 2, d), axis1=1, axis2=3)) % p


def det(a):
    return (a[0, 0]*a[1, 1] - a[0, 1]*a[1, 0]) % p


def inv(a):
    return ((np.trace(a)*I - a)*pow(int(det(a)), -1, p)) % p


def same(a, b):
    assert np.all((a-b) % p == 0)


def price(a):
    mu = pow(m, -1, p)
    return (2*(mu*np.trace(a))**2 - mu*np.trace(a@a)) % p


def check_covariance():
    # Independent split components can give a genuine change of observer h.
    b = np.array([[1, 2], [1, 3]], dtype=np.int64)
    c = np.array([[1, 0], [4, 1]], dtype=np.int64)
    u = np.diag([pow(2, q, p) for q in word])
    ui = np.diag([pow(2, -q, p) for q in word])
    a, aa = np.kron(b, u), np.kron(c, ui)
    ai, aai = np.kron(inv(b), ui), np.kron(inv(c), u)
    same(a@ai, K)
    same(aa@aai, K)
    h = (c@b) % p
    hi = inv(h)
    same(aa@a, np.kron(h, J))
    charge = np.diag(word)
    for shift in (0, 1):
        # A unit phase on each LETTER acts by the length of each WORD.
        phase = (charge + shift*np.diag(([2]*10 + [4]*5)*3)) % p
        x, y = tl(random_mat(2, 2)), tl(random_mat(2, 2))
        da = a@(np.kron(x, J) + np.kron(I, phase)) % p
        daa = (np.kron(y, J) - np.kron(I, phase))@aa % p
        dh = (y@h + h@x) % p
        dz, dzs = random_mat(m, m), random_mat(m, m)
        gamma = (pow(2, -1, p)*(tl(partial(dz))-tl(partial(dzs)))) % p
        gp = tl(partial(ai@((dz@a+da) % p)))
        gs = tl(partial(((aa@dzs+daa) % p)@aai))
        new_gamma = (gp + pow(2, -1, p)*hi@(dh-gs@h-h@gp)) % p
        same(new_gamma, inv(b)@gamma@b+x)
        e = random_mat(2, 2)
        beta = (np.kron(e*pow(delta, -1, p), J)+np.kron(I, charge)) % p
        new_beta = (ai@(((beta + np.kron(gamma, J))@a+da) % p)
                    - np.kron(new_gamma, J)) % p
        same(new_beta, ai@beta@a+np.kron(I, phase))
        new_mark = delta*np.kron(h, J)@new_beta % p
        same(partial(new_mark), c@e@b+delta*h*np.trace(phase)*pow(d, -1, p))
        assert (np.trace(phase) % p == 0) == (shift == 0)
        if not shift:
            vertical = 4*delta**2*np.trace(charge@charge)*pow(d, -1, p)
            same(price(delta*new_beta), det(e)-vertical)
    print("Local spin, internal phase, frame mark and joint price verified.")


def mult(*args):
    a = args[0]
    for b in args[1:]:
        c = np.zeros((p, a.shape[1], b.shape[2]), dtype=np.int64)
        for i in range(p):
            c[i:] += a[i]@b[:p-i]
        a = c % p
    return a


def deriv(a):
    b = np.zeros_like(a)
    b[:-1] = np.arange(1, p)[:, None, None]*a[1:]
    return b % p


def t(a):
    b = np.zeros_like(a)
    b[1:] = a[:-1]
    return b


def tail(*shape):
    a = random_mat(p, *shape)
    a[:j] = 0
    return a


def verify_rows(raw, beta):
    # Q=(I,tI,xI,yI,zI,U)^t, Y=(Yc-sum x_i Yi,Yt,Y1,Y2,Y3,I).
    # Z=Z'=I.  Their two constant contributions already give the identity.
    psi, chi, u, yc, yt, *ys = raw
    same(mult(psi, chi)+yc+t(yt)+u, 0)
    same(mult(psi, deriv(chi))+yt+deriv(u), beta[0])
    for i in range(3):
        same(ys[i], beta[i+1])


def apply_tail(raw, changes):
    psi, chi, u, yc, yt, *ys = raw
    a, b, ct, *cs = changes
    du = -mult(psi, b)
    vt = ct-mult(a, deriv(chi))+mult(deriv(psi), b)
    vc = -mult(a, chi)-t(vt)
    result = [psi+a, chi+b, u+du, yc+vc, yt+vt, *[x+y for x, y in zip(ys, cs)]]
    for old, new in zip(raw, result):
        same(old[:j], new[:j])
    return [a % p for a in result]


def check_translation():
    psi, chi = random_mat(p, m, 1), random_mat(p, 1, m)
    beta = [random_mat(p, m, m) for _ in range(4)]
    yt = (beta[0] - mult(psi, deriv(chi))) % p
    yc = (-mult(psi, chi)-t(yt)) % p
    raw = [psi, chi, np.zeros_like(yt), yc, yt, *beta[1:]]
    verify_rows(raw, beta)
    changes = [[tail(m, 1), tail(1, m), *[tail(m, m) for _ in range(4)]]
               for _ in range(2)]
    first = apply_tail(raw, changes[0])
    verify_rows(first, [x+y for x, y in zip(beta, changes[0][2:])])
    assert np.any(deriv(changes[0][1])[j-1])  # the naive derivative leaks
    both = apply_tail(first, changes[1])
    combined = [(x+y) % p for x, y in zip(*changes)]
    verify_rows(both, [x+y for x, y in zip(beta, combined[2:])])
    for x, y in zip(both, apply_tail(raw, combined)):
        same(x, y)
    for x, y in zip(raw, apply_tail(both, [-z for z in combined])):
        same(x, y)
    print("Full-width late changes, additivity, early rows and inverse verified.")


if __name__ == "__main__":
    check_covariance()
    check_translation()
