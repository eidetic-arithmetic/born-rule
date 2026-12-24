"""Companion phase +1/6 in The Compact Charged State, five short pressures.
All inequalities use integers. Only the Python standard library is needed.
"""
from math import isqrt
from functools import lru_cache

D = 72 * 2**48                       # length-square grid
Q = 10**16                           # theta and conditional moments
L = 10**70                           # powers of the quadrature nodes
A = 10**75                           # repeated squaring
pi_lower = 31415926535897932384626433832795028841971
pi_scale = 10**40
nodes = [(9**max(j,0)*8**max(-j,0), 8**max(j,0)*9**max(-j,0))
         for j in range(-60,18)]
def theta(u,v,d):
    """x=u/v. Unnormalized sum and second moment, then conditional mean."""
    assert 10**8*u >= v
    if 2000*u <= v:
        step = 12 if d else 2
        G = isqrt(A*A*pi_lower*v//(pi_scale*step**2*u))
        M = G*v//(2*u)
    else:
        start, step = (d,12) if d else (1,2)
        G = M = 0
        N = isqrt(120*v//u)
        for n in range(-N+(start+N)%step,N+1,step):
            e = A - (A*u*n*n//(v<<120)+1)
            for _ in range(120):
                e = e*e//A
            G += e
            M += n*n*e
    g,m = Q*G//A,Q*M//A
    # The approximations before flooring are within 1/Q of both exact sums.
    gl,gh,ml,mh=max(0,g-1),g+2,max(0,m-1),m+2
    low=Q*ml//gh
    high=Q*10**8 if not gl else (Q*mh+gl-1)//gl
    return gl,gh,low,high

@lru_cache(None)
def table(p,d):
    return [theta(p*s*s,D*t*t,d) for s,t in nodes]

# Integrands use one sign of the fourth residue. The other contributes
# equally and is included in the constant for the final product.
base=[]
for (s,t),(g,G,h,H) in zip(nodes,table(D,0)):
    z = L*s**11//t**11
    w = L*s**13//t**13
    base.append((z*g*g,(z+1)*G*G,w*g*g,(w+1)*G*G,h,H))
def keep(lo,hi):
    if lo[1]>hi[2]:
        return False
    left,right=[0]*3,[0]*3
    mass = small = large = 0
    for d in (1,3,5):
        low = [table(p,r) for p,r in zip(lo,(0,d,6-d))]
        high = [table(p,r) for p,r in zip(hi,(0,d,6-d))]
        for (zl,zh,wl,wh,h,H),a,b,c,e,f,g in zip(base,*low,*high):
            m = e[0]*f[0]*g[0]
            M = a[1]*b[1]*c[1]
            small += zl*m
            large += zh*M
            m *= wl
            M *= wh
            mass += M*H
            for i,r,q,p,weight in ((0,a,e,D,3),(1,b,f,D,2),(2,c,g,D,2)):
                lower = 2*lo[i]*q[2] - weight*p*H
                upper = 2*hi[i]*r[3] - weight*p*h
                left[i] += lower*(m if lower>0 else M)
                right[i] += upper*(M if upper>0 else m)
    if max(max(left),-min(right))*10**5 > 2*D*mass:
        return False
    def product_floor(p,integral,constant):
        v=integral*p[0]*p[1]*p[2]*constant
        w=100*L*Q**5*D**3
        return isqrt((v*v*p[0])//(w*w*D))
    return product_floor(lo,small,146768)!=product_floor(hi,large,146769)

boxes=[((D,D//72,D//72),(3*D,2*D,2*D))]
checked=0
for level in range(43):
    result=[]
    for lo,hi in boxes:
        checked += 1
        if not keep(lo,hi): continue
        j=0
        for i in (1,2):
            if hi[i]*lo[j] > hi[j]*lo[i]: j=i
        assert not (hi[j]+lo[j])%2
        m=((hi[j]+lo[j])//2,)
        result.extend([(lo,hi[:j]+m+hi[j+1:]),(lo[:j]+m+lo[j+1:],hi)])
    boxes=result
    print(level,len(boxes),checked,flush=True)
    if not boxes: break
assert not boxes
print("No pressure shape has an integral product in units of 4/9.")
