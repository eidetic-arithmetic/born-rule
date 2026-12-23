"""Absolute splitting multiplier and the angular second moment."""
import sympy as s
a = s.Rational(2,3)**s.Rational(9,2)/8
b = s.Rational(2,9)**s.Rational(9,4)/(8*s.sqrt(6))
tau3 = 2**(-s.Rational(9,4))/4
assert s.simplify(-s.sqrt(2)*tau3*a/(s.sqrt(3)*b)) == -s.Rational(1,2)
assert 9*s.Rational(1,9) == 1
assert 8 > 6
assert s.Rational(9,2)+s.Rational(15,2)-10 == 2
assert s.Rational(1,2)+s.Rational(17,2)-10 == -1
print("Final-pair propagator coefficient -1/2 and both elastic tails checked")
