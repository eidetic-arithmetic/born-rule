"""Exact kinematics and radial powers for physical production."""
from fractions import Fraction as F
import sympy as s

E = s.eye(9)
a, y, w, d, m, n = [E[:, j] for j in range(6)]
z = y+s.I*w
t = a-s.Rational(3, 2)*y+s.I*s.sqrt(13)*d/2
b = [a+t, -a/2+z, -a/2-z-t]
u, v = a+s.I*m, y+s.I*n
N = u*v.T-v*u.T
assert N.T == -N and N*N == s.zeros(9)
def sq(x):
    return s.expand(x.dot(x))
assert sum(map(sq,b)) == s.Rational(3,2)
assert sq(t) == sq(z) == 0
T = [sq(x-a) for x in b]
R = [sq(x+a/2) for x in b]
assert T[0] == R[1] == 0 and all([T[1], T[2], R[0], R[2]])
p = (2*a+b[1])/s.sqrt(2)
assert sq(p) == sq(p+s.sqrt(2)*t) != 0
derivs = [z.dot(N*(b[1]-b[2])), t.dot(N*(b[0]-b[2])),
          t.dot(N*(b[0]-b[1])), -2*t.dot(N*a)]
assert all(derivs)
assert F(7,2)+9+8+10+1-18 == F(27,2)
assert 9+F(13,2) > F(27,2)
assert F(9,2)-F(11,2)+4-F(17,2) == -F(11,2)
assert -F(11,2)-F(9,2)+F(15,2) == -F(5,2)
print("Double pole",T,R,"and transverse derivatives",derivs)

# Overall powers after stripping the common (2 pi)^-15.
G0 = (2/s.sqrt(3))**9
tau3 = 2**(-s.Rational(9,4))/4
tau4 = 2**(-s.Rational(9,2))/4
tau5 = s.Rational(2,9)**s.Rational(9,4)/8
assert s.simplify(2*G0*tau3*tau4-tau5) == 0
aa, zz, tt, az, at, zt = s.symbols("aa zz tt az at zt")
energy = aa+tt+2*at + aa/4+zz-az + aa/4+zz+tt+az+at+2*zt
assert s.expand(energy-3*aa/2) == 2*tt+2*zz+3*at+2*zt
assert 6*2+10 < 40
print("Einstein double-residue multiplier, shell ideal and numerator degree checked")
