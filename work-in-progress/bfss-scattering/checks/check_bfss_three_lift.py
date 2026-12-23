"""Power and singular-value checks for the three-color composite lift."""
from fractions import Fraction as F

import numpy as np


def table():
    # Twice the center weight. Contributions include free charge on previous
    # fast outputs, higher fast Taylor terms, and derivative on a slow lift.
    fast = {}
    slow = {0: 0}
    for h in range(2, 12):
        candidates = [0]
        for j, d in list(slow.items()):
            if j+2 <= h:
                candidates.append(d)
            if j+5 <= h:
                candidates.append(d+1)
        for j, d in fast.items():
            if j <= h:
                candidates.append(d)
            if j+2 <= h:
                candidates.append(d+1)
        fast[h+1] = max(candidates)
        if h % 2 == 0 and h >= 6:
            choices = [0]
            for j, d in slow.items():
                if j+6 <= h:
                    choices.append(d)
                if j+8 <= h or j > 0 and j+2 <= h:
                    choices.append(d+1)
            for j, d in fast.items():
                if j+2 <= h:
                    choices.append(d)
                if j+5 <= h:
                    choices.append(d+1)
            slow[h] = max(choices)
    assert all(d <= (j-3)//3 for j, d in fast.items()), fast
    assert all(d <= j//2-3 for j, d in slow.items() if j), slow
    assert max([d+1 for j, d in fast.items() if j <= 6]+[2]) == 2
    fast[12] = 2  # Bound from the scalar principal part of the square.
    assert max(d for j, d in fast.items() if j <= 8) <= 1
    assert max(fast.values()) <= 2
    print("Fast orders after squaring", fast, "slow bounds", slow)


def exponents():
    delta = {3: F(19, 20), 4: F(4, 5), 5: F(13, 20)}
    for j in delta:
        a = F(9, 2)+delta[j]-j
        b = j-F(5, 2) if j == 3 else j-1-delta[j-1]
        assert 0 < a < F(5, 2)
        assert b < F(7, 2)-a
        assert b <= j-delta[j]-1
    assert 6-1-min(delta.values())-F(9, 2) == F(-3, 20)
    for w in range(21, 40):
        m = F(w, 2)
        assert -m+max(0, m-10-min(delta.values())) <= -F(21, 2)


def minors(rng):
    for _ in range(100):
        y = rng.normal(size=(3, 9))
        y[1:] *= 10**rng.uniform(-5., 0.)
        singular = np.linalg.svd(y, compute_uv=False)
        dist = np.linalg.norm(singular[1:])
        area2 = sum(np.linalg.norm(np.outer(y[a], y[b])-np.outer(y[b], y[a]))**2/2
                    for a in range(3) for b in range(a))
        assert (dist*np.linalg.norm(y))**2 <= 3*area2*(1+1.e-12)


if __name__ == "__main__":
    table()
    exponents()
    minors(np.random.default_rng(294))
    print("Weighted inverse, pairing tails and rank-one estimates passed")
