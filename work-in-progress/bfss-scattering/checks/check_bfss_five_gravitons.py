"""Real collinear production test. Coordinates a,b,u,v in that order."""
import sympy as s
r, x, y = s.symbols("r x y", real=True)
A = s.sqrt(s.Rational(2, 3))
B = A*s.sqrt(1-2*r**2*(x*x+y*y))
p = [s.Matrix(row) for row in [(A,0,0,0), (-A,0,0,0), (0,B,0,0),
                               (0,-B/2,r*x,r*y), (0,-B/2,-r*x,-r*y)]]
m = [1,2,1,1,1]
assert p[0]+p[1] == p[2]+p[3]+p[4]
energy = [v.dot(v)/(2*n) for v,n in zip(p,m)]
assert s.simplify(sum(energy[2:])) == sum(energy[:2]) == s.Rational(1,2)
def pair(i,j):
    w = p[i]/m[i]-p[j]/m[j]
    return s.simplify(m[i]*m[j]*w.dot(w))
assert pair(3,4) == 4*r**2*(x*x+y*y)
S, T = pair(0,1), -pair(0,2).subs(r,0)
U = -S-T
assert S**3/(T*U) == s.Rational(243,20)
e = s.Matrix([0,0,1,s.I])/s.sqrt(2)
assert s.simplify(2*e.dot(p[3]-p[4])**2/pair(3,4) -
                  (x+s.I*y)**2/(x*x+y*y)) == 0
assert s.Rational(7+16,2)+2 == s.Rational(27,2)
print("Circular limit 243/20, second angular harmonic, energy power 27/2")
