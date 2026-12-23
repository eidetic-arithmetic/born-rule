"""Small exact checks for the distributional five-particle calculation."""
from fractions import Fraction as F
import sympy as sp

assert 8+F(7,2)+10+1-9 == F(27,2)
assert F(7,2)+F(19,2) < F(27,2)-F(1,5)
assert 9+3-F(21,2) > 0
assert 9-F(17,2)-4 == -F(7,2)
assert 11-F(7,2) < 10
assert -F(11,2)+F(17,2)-F(17,2)+2 < 0
for j in range(4):
    assert (3-j+10-j)%2 == 1
    assert 1-j < 3-j

# Test all four angular cancellations on the 9D sphere via monomial averages.
def average(n):
    if n%2:
        return sp.Integer(0)
    return sp.prod(sp.Rational(2*i+1,9+2*i) for i in range(n//2))

x = sp.symbols("x")
def mean(p):
    return sum(c*average(i) for (i,), c in sp.Poly(p,x).terms())

harmonics = [1, x, x**2-sp.Rational(1,9), x**3-sp.Rational(3,11)*x]
for j in range(4):
    assert mean(harmonics[3-j]*harmonics[2]*x**(10-j)) == 0
    if j <= 1:
        assert mean(harmonics[3-j]*x**(1-j)) == 0
assert mean(harmonics[2]) == 0

# H(r)=r^8/(1+r^4), h_10=0. Subtract r^8 everywhere.
r = sp.symbols("r", positive=True)
assert sp.integrate(-r/(1+r**4), (r,0,sp.oo)) == -sp.pi/4
assert sp.simplify((r**8/(1+r**4)-r**8)/r**11+r/(1+r**4)) == 0
print("Full production shell margins, angular cancellations and finite part passed")
