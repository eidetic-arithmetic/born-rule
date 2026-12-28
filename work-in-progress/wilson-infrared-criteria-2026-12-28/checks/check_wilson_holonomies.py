"""Finite determinant and period-bracketing checks for Wilson-holonomies."""
from itertools import combinations, product
import numpy as np


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1.e-8, rtol=1.e-9)


def one_character(n, theta):
    """Tree pins and a unitary flat local system on the four-cube."""
    sites = list(product(range(n), repeat=4))
    v = n**4
    coords = {x: j for j, x in enumerate(sites)}
    delta = []
    tree = []
    pins = []
    for i in range(4):
        step = np.zeros((v, v), dtype=complex)
        for j, x in enumerate(sites):
            y = list(x)
            y[i] = (y[i]+1) % n
            step[j, coords[tuple(y)]] = 1 if y[i] else np.exp(1j * theta[i])
            if all(z == 0 for z in x[i+1:]):
                if y[i]:
                    tree.append(i*v + j)
                elif all(z == 0 for z in x[:i]):
                    pins.append(i*v + j)
        delta.append(step - np.eye(v))
    d = -np.vstack(delta)
    f = np.zeros((6*v, 4*v), dtype=complex)
    for h, (i, j) in enumerate(combinations(range(4), 2)):
        f[h*v:(h+1)*v, j*v:(j+1)*v] = delta[i]
        f[h*v:(h+1)*v, i*v:(i+1)*v] = -delta[j]
    close(f @ d, 0)
    d0 = d[:, 1:]
    i = np.eye(4*v)
    free = sorted(set(range(4*v)) - set(tree + pins))
    assert len(free) == 3*v - 3
    e = i[:, free]
    w = i[:, pins]
    u = np.hstack((d0, e, w))
    close(np.linalg.slogdet(u)[1], 0)
    r = np.linalg.inv(u)[-4:]
    k = f.conj().T @ f
    b = k + d @ d.conj().T
    x = k + d0 @ d0.conj().T + r.conj().T @ r
    assert np.linalg.matrix_rank(b-x, tol=1.e-9) <= 5
    fre = f @ e
    q, _ = np.linalg.qr(fre, mode="reduced")
    m = f @ w
    residual = m - q @ (q.conj().T @ m)
    logdet = lambda a: np.linalg.slogdet(a)[1]
    close(logdet(x), 2*logdet(d0.conj().T @ d0) + logdet(fre.conj().T @ fre)
          + logdet(np.eye(4) + residual.conj().T @ residual))
    momenta = (np.array(sites)*2*np.pi + np.array(theta)[None, :])/n
    symbol = np.sum(abs(np.exp(1j*momenta)-1)**2, axis=1)
    close(np.linalg.eigvalsh(b), np.sort(np.repeat(symbol, 4)))


def bracket():
    count = 0
    for q, m, p in product([10, 17, 55, 64, 125], [1, 2, 3, 4], [2, 3, 7, 13]):
        # The subtracted bulk disappears from all pressures before rounding.
        for offset in range(p):
            t = q*p + offset
            h = q**(1/3)
            def squeeze(k):
                left, right = k // p, -(-k // p)
                return [(k / (r*p))**4 * (m*h/2) for r in [right, left]]
            lo, hi = squeeze(t)
            biglo, bighi = squeeze(2*t)
            target = 15*m*h/2
            assert 16*lo - bighi <= target + 1.e-10
            assert 16*hi - biglo >= target - 1.e-10
            assert (16*(hi-lo) + bighi-biglo) < 64*m*h/q
            count += 1
    return count


if __name__ == "__main__":
    shifts = [[0]*4, [.4, -.6, 1.8, 2.1], [-np.pi]*4, [1.e-15, 0, 0, 0]]
    for side, angles in product([2, 3, 4], shifts):
        one_character(side, angles)
    print(3*len(shifts), "twisted determinants and", bracket(), "rounding checks")
