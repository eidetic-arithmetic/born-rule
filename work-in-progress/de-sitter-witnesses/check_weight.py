"""Rational certificate for the fixed-offset, growing-weight limit.
Run with python3 check_weight.py (without -O). See manuscript for tails.
"""
from fractions import Fraction as Q
from casimir import casimir, pi_bounds

if not __debug__:
    raise SystemExit("Run with assertions enabled")
X,U,V,F,W,Z = map(Q, ['1739928.167825896','187.651414076579',
    '123.697372824537','1253.39670101304','94.7186688748974','198.454008968510'])
sigma = (0,2,2,3,1,2)
rows = [(-2,-2,0,0,0,-1),(-2,0,-2,0,-2,-2),
        (2,-4,-2,-4,-2,-4),(0,-2,-2,-6,0,-4)]
def positive(pi):
    q = (2*pi)**3
    Y = U*V*F**2*Z/(2*q*X)
    return (2*q/(3*Z*X**2*U**2), (q/(3*X*V*W*Z))**2,
            (q/(3*Y*U*W*Z))**2, (q*79966/(2*X*Y*F*Z))**2)

D,g,H = casimir([U,V,F,W,Z])
g = [(0,0)] + g
H = [[(0,0)]*6]+[[(0,0)]+r for r in H]
def ratio(interval):
    a,b = interval
    low = min(a/D[0],a/D[1])
    high = max(b/D[0],b/D[1])
    n = 10**13
    m = Q((low*n)//1,n)
    assert m <= low <= high <= m+Q(1,10**11)
    return m
p = list(map(ratio,zip(*map(positive,pi_bounds()))))
g = list(map(ratio,g))
H = [list(map(ratio,row)) for row in H]
I = range(6)
e = sum(p)-1
assert Q(214,10**5) < e < Q(215,10**5)-Q(4,10**11)
a = [[x-y for x,y in zip(row,sigma)] for row in rows]
grad = [sum(c*r[i] for c,r in zip(p,a))-g[i]+sigma[i] for i in I]
assert max(map(abs,grad)) < Q(1,10**9)
A = [[sum(c*r[i]*r[j] for c,r in zip(p,a))-H[i][j]
    +sigma[i]*g[j]+sigma[j]*g[i]-sigma[i]*sigma[j]
    -(Q(9,100) if i==j else 0) for j in I] for i in I]
assert A == list(map(list,zip(*A)))
for k in I:
    assert A[k][k]>0
    for i in range(k+1,6):
        for j in range(k+1,6):
            A[i][j]-=A[i][k]*A[k][j]/A[k][k]
print("PASS: energy in (.00214,.00215), rounded gradient max < 1e-9, rounded Hessian > .09 I")
