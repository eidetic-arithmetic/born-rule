"""Finite arithmetic for the ninth binary lift."""
from fractions import Fraction as F
from itertools import product

freq = [sum(signs)//2 for signs in product((-1, 1), repeat=4)]
assert min(freq) == -2 and max(freq) == 2
assert max(freq)-min(freq) > 2
for i in range(3, 10):
    a = 6-i
    assert -F(9,2) < a-F(1,4) < a+F(1,4) < F(7,2)
    assert -F(9,2) < 7-i-F(1,4) < F(9,2)
    assert i-6-1-F(9,2) < 0
    assert i-2 < 8
    assert int(i-1-F(3,2)) == i-3
    for j in range(3, 2*i):
        w = F(j,2)
        for extra in (0, 1):
            if w+1+extra*F(3,2) <= i:
                assert int(w-F(3,2))+extra <= i-3
print("Weights 3 through 9, two-sided spin frequency width 8")
