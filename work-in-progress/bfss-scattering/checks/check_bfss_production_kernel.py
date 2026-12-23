"""Order arithmetic for the kernel of the physical production coefficient."""
from fractions import Fraction as F

for m,b in [(1,4), (2,2), (3,0)]:
    assert 2*(9-m-F(b,2)) < F(25,2)
for maximum, bound in [(3,5),(4,6)]:
    for j in range(maximum+1):
        for shifts in range(4):
            if j+3*shifts <= 10:
                assert j+shifts <= bound
# Earliest raw fast indices as a function of positive derivative order.
early = {1:F(3), 2:F(9,2), 3:F(6)}
for d in range(4,7):
    early[d] = min(early[d-1]+F(3,2), d+3+F(3,2), d-1+3+3)
assert list(early.values())[-3:] == [F(15,2),9,F(21,2)]
assert all(t-d >= 2 for d,t in early.items())
for d,t in [(0,F(3,2)), *early.items()]:
    for p in range(2,9):
        if t+p <= 10:
            assert d+p-2 <= 6
assert 11-F(17,2)-4-1 < 0
print("Derivative counts and effective dimension 25/2 passed")
