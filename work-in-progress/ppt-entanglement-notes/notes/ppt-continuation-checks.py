"""Exact checks for sections 1.1, 6 and 7. Python standard library only."""
from fractions import Fraction as Q
from math import isqrt

def hybrid(d, bound):
    """Return a sufficient length and a minimizing k given a VALID bound."""
    assert d >= 2
    best = (2*d-2, 0)
    s, k = d, 0
    while 2**k-1 < best[0]:
        best = min(best, (2**k+2*s-3, k))
        next_s = bound(s)
        assert isinstance(next_s, int) and 1 <= next_s <= s
        s, k = next_s, k+1
    return best

def psd(matrix):
    a = [list(map(Q, row)) for row in matrix]
    assert a == list(map(list, zip(*a)))
    while a:
        x = a[0][0]
        assert x >= 0
        if not x:
            assert not any(a[0])
            a = [r[1:] for r in a[1:]]
        else:
            a = [[a[i][j]-a[i][0]*a[0][j]/x for j in range(1,len(a))]
                 for i in range(1,len(a))]

def witness():
    indices = range(16)
    v = [int(i in (1,11)) for i in indices]
    w = [Q(v[i]-v[i%4*4+i//4],2) for i in indices]
    def J(i,j):
        return Q(9,8)*(i==j)+(i==j%4*4+j//4)+v[i]*v[j]
    def W(i,j):
        return Q((i==j)-(i==j%4*4+j//4),4)-w[i]*w[j]
    for f in (J,lambda i,j:J(j//4*4+i%4,i//4*4+j%4)):
        psd([[f(i,j)-Q(i==j,8) for j in indices] for i in indices])
    assert sum(J(i,i) for i in indices)==24
    assert sum(W(i,j)*J(j,i) for i in indices for j in indices)==-Q(1,4)
    print("PPT margins >= 1/8, trace 24, pairing -1/4")

if __name__ == "__main__":
    witness()
    for d in range(2,10001):
        lo=d-isqrt(2*d-2)
        hi=d+1-isqrt(2*d+2)
        assert 0<=hi-lo<=1
        assert (d-lo)**2 < 2*d-1 <= (d-lo+1)**2
        assert hybrid(d,lambda s:max(1,s-1))[0]==2*d-3
    print("Integer bounds and hybrid baseline checked through 10000")
