"""Exact finite checks for the three-port comparison in sections/clock.tex.

Standard library only. No statistical inference. The lift reduction is proved
in the text. For an independent check we also exhaust small integer boxes.
"""
from collections import Counter
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

D, H = 96, 281
ZERO, ONE = (0, 0, 0), (1, 0, 0)
U, V = (2, 2, 1), (3, 2, 2)
START, LENGTH = 10_000, 1 << 16

# Outward rational bounds for theta, theta^2.
B = 10**18
L = 1259921049894873164
assert L**3 < 2 * B**3 < (L + 1)**3
T = F(L, B), F(L + 1, B)


def brightness(a):
    """Coefficients of |tau(a)|^2 in 1, theta, theta^2."""
    x, y, z = a
    return x*x - 2*y*z, 2*z*z - x*y, y*y - x*z


def bounds(a):
    lo, hi = T
    x, y, z = a
    return (x + min(y*lo, y*hi) + min(z*lo**2, z*hi**2),
            x + max(y*lo, y*hi) + max(z*lo**2, z*hi**2))


def geometry():
    assert brightness(U) == (0, -2, 2)
    assert brightness(V) == (1, 2, -2)
    assert bounds(brightness(V))[1] < bounds(brightness(U))[0]
    assert bounds(brightness(U))[1] < F(81, 100)**2
    lo, hi = bounds(brightness((446, 354, H)))
    assert F(54, 1000)**2 < lo <= hi < F(55, 1000)**2
    # The same strict separation survives the true boundary error at START.
    assert F(2, 32)**2 * (1 - F(26, START)) > hi
    assert F(162, 3200)**2 * (1 + F(26, START)) < lo
    assert all(bounds(a)[1] < 32 for a in (U, V, ONE))
    assert F(1, 3) - F(2, 32) - F(21, 320) > F(55, 1000)


def norm(x, y, z):
    return x**3 + 2*y**3 + 4*z**3 - 6*x*y*z


def wins(n, j, a, p, q):
    x, y, z = D*p - 32*j, D*q, D*n
    b, c, d = a
    return (norm(x-b, y-c, z-d) + 2*norm(x, y, z)
            < norm(x+b, y+c, z+d))


def lifts(n, j):
    qlo = (2*n*L+B)//(2*B)
    qhi = (2*n*(L+1)+B)//(2*B)
    plo = (6*n*L**2+(2*j+3)*B**2)//(6*B**2)
    phi = (6*n*(L+1)**2+(2*j+3)*B**2)//(6*B**2)
    assert qlo == qhi and plo == phi
    assert n <= plo <= 2*n and n <= qlo <= 2*n
    return plo, qlo


def scan(a, b, times, crosscheck=False):
    hits = []
    for n in times:
        firing = []
        for j, entry in enumerate((a, b, ONE)):
            signal = tuple(3*t for t in entry) if j < 2 else ONE
            win = wins(n, j, signal, *lifts(n, j))
            if crosscheck:
                assert win == any(wins(n, j, signal, p, q)
                                  for q in range(n, 2*n+1)
                                  for p in range(n, 2*n+1))
            if win:
                firing.append(j)
        assert len(firing) <= 1
        hits.append(firing[0] if firing else -1)
    return hits


def main():
    geometry()
    records = []
    for name, a, b in (("parent", ONE, ZERO), ("split", U, V)):
        scan(a, b, range(10, 71), True)
        hits = scan(a, b, range(START, START + LENGTH + H))
        n = Counter(hits[:LENGTH])
        pairs = [START+i for i in range(LENGTH)
                 if hits[i] in (0, 1) and hits[i+H] in (0, 1)]
        print(name, "ports and empty", [n[j] for j in (0, 1, 2, -1)],
              "pairs", pairs)
        records.append((hits, pairs))
    (x, px), (y, py) = records
    assert all((a == 2) == (b == 2) for a, b in zip(x, y))
    assert px and not py


if __name__ == "__main__":
    main()
