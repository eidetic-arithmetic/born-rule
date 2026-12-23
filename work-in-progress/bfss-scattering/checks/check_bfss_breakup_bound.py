"""Power counts in the physical breakup estimate."""
import sympy as sp
from fractions import Fraction as F

x = sp.Symbol("x")
columns = [sp.Poly((1+sign*x)**4*x**j, x)
           for sign in (-1, 1) for j in range(4)]
assert sp.Matrix([[col.nth(i) for col in columns] for i in range(8)]).rank() == 8
# (small s exponent, large s exponent) after the spatial trace.
powers = [(2-1, -4-1), (2-F(3,2), 1-F(3,2)),
          (1+F(1,2), -2+F(1,2)), (1-F(1,2), -2-F(1,2))]
for low, high in powers:
    assert low > 0 > high
assert F(9,2)+F(1,2) == 5
assert F(9,2)+F(3,2) == 6
assert F(7,2)+3 == F(13,2)
eta = F(3,20)
assert 6-1-F(13,20)-F(9,2) == -eta
assert F(9,2)-eta > 0 and F(5,2)-1 > 0
print("Eight low coefficients recovered, shell sums convergent apart from the stated logarithm")

for j in (3, 4, 5):
    a = 6-j
    assert 0 < a-F(1,4) < a+F(1,4) < F(7,2)
    assert j-F(5,2)-F(9,2) == -1-a
for m, order, extra in [(7, 3, 1), (F(15,2), 5, 0), (F(21,2), 6, 0)]:
    assert F(3,2)+order+extra-m < 0
    assert min(m-1, F(15,2)) >= 6
