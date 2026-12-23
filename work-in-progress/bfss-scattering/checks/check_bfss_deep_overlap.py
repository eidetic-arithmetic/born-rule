"""Candidate degrees in the strengthened matching theorem."""
from fractions import Fraction as F

for n in range(1, 10):
    candidates = [l for l in range(2, 16)
                  if F(5, 2)+l < F(27, 2)-n]
    assert candidates == list(range(2, 11-n))
    for l in candidates:
        assert n <= 6 or n == 7 and l-2 < 2 or n == 8 and l == 2
        assert n-15 < -F(5, 2)-l
for j in range(4):
    for shifts in range(4):
        if j+3*shifts <= 6 and j+shifts >= 4:
            assert (j, shifts) == (3, 1)
print("All internal roots before the ninth extra power accounted for")
