"""Finite integer check for the five short pressures in The Compact Charged State.
Only the Python standard library is needed. Coordinates are U,V,Z,F/6,W.
"""
from math import isqrt
from fractions import Fraction as Q
from itertools import product

unit = 10**8
precision = 10**22
H = (2, 2, 3, 2, 2)
def floor_grid(x):
    return int(x*unit)
def ceil_grid(x):
    return -((-x*unit)//1)
def enclosure(p):
    assert min(p)*11 >= unit or min(p)*11 >= unit-11
    # If a lower endpoint is rounded below 1/11, the proof uses a=0.09.
    assert min(p)*100 >= 9*unit
    T = S = 0
    R = [0]*5
    A = precision**2 * unit**13
    B = precision**2 * unit**11
    entries = 0
    odds = range(1,24,2)
    for i,j,k,m,n in product(odds,repeat=5):
        if (m-n)%12 and (m+n)%12:
            continue
        # Each admissible absolute quintuple has sixteen choices of signs.
        z = (i*i-1,j*j-1,k*k-1,m*m-1,n*n-1)
        den = unit + sum(x*y for x,y in zip(p,z))
        value = 16*isqrt(A//den**13)
        T += value
        S += 16*isqrt(B//den**11)
        for l in range(5):
            R[l] += value*z[l]
        entries += 1
    assert entries == 82944
    # One common bound covers all tails and all roundoff errors.
    err = Q(1,4000) if min(p)*6 >= unit else Q(1,80)
    return Q(T, precision), tuple(Q(r,precision) for r in R), Q(S,precision), err

lo = tuple(floor_grid(Q(h-1,11)) for h in H)
hi = tuple(ceil_grid(Q(h,6)) for h in H)
for step in range(7):
    T,R,S,err = enclosure(hi)
    t,r,s,e = enclosure(lo)
    print(step,lo,hi)
    if step==6:
        break
    q = [h*T/(T+u+e) for h,u in zip(H,r)]
    w = [h*(t+e)/(t+e+u) for h,u in zip(H,R)]
    lo = tuple(floor_grid(x/(x+sum(w)-y)) for x,y in zip(q,w))
    hi = tuple(ceil_grid(y/(y+sum(q)-x)) for x,y in zip(q,w))
    assert all(a<=b for a,b in zip(lo,hi))
# Square the final interval to stay in the rationals.
def square_product(p,D,pi):
    v = Q(9,4)*2**11*32*Q(945,32)*36*D/pi**6
    for x in p:
        v *= Q(x,unit)
    return v*v*Q(p[2],unit)
left = square_product(lo,S,Q(31415926536,10**10))
right = square_product(hi,s+e,Q(31415926535,10**10))
assert Q(4135,10)**2 < left < right < Q(4139,10)**2
print('413.5 < 9 |n1 n2| / 4 < 413.9 would be required.')
