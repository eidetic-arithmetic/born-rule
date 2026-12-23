"""Outgoing correction and resolvent exponents."""
from fractions import Fraction as F
eta = F(1, 25)
for j in (1, 2):
    a = F(9,2)-j-(j+1)*eta
    assert -F(9,2) < a < F(7,2)
    assert a+1+j-1-F(9,2)+j*eta < 0
assert F(3,2)+3-F(17,2)+1+1 < 0
assert 8-F(3,2) == F(13,2)
assert F(13,2)+F(15,2) == 14
assert 8+F(13,2) > F(27,2)
print("Two inverse margins, spatial and state-pole gains passed")
