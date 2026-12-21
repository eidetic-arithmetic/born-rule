"""Check outward bounds used in the explicit gap with rational arithmetic."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise SystemExit("Assertions required")
# 3.14159 < pi < 3.14160
p,P=Q(314159,100000),Q(314160,100000)
assert (2*p)**3 > 248 and (2*p)**8/2 > 1200000
# square bounds for sqrt(pi), sqrt(pi/(1-a)), sqrt(a)
a=Q(3,5)
assert Q(1773,1000)**2>P
assert Q(2803,1000)**2>P/(1-a)
assert Q(774,1000)**2<a
gamma=Q(15,8)*Q(1773,1000)
# 128 kappa^2/pi^(11/2) times pi^2 = 16384 pi^(9/2)
factor=16384*P**4*Q(1773,1000)/(1-a)**2
assert 1+Q(49,15) < Q(25,12)**2
assert Q(10**10)*Q(25,2)/(64*248**2*1300**2)<Q(19,1000)
assert Q(14,3)*Q(19,1000)<Q(3,10)**2
assert 1+Q(3,10)**2<Q(13,12)**2
def amgm(weights):
    S=sum(weights)
    return 4**S*prod(Q(i,S)**i for i in weights)
# fourth powers, since these are doubled weights
assert amgm([4,3,2])<Q(21,10)**4
assert amgm([10,6,9,14])<2**4
for f,A,c,u,L in [(25,10**10,45000,Q(1,15),1300),
                  (13,5200000000,850000,Q(65,100),2600)]:
    upper=factor*(f*gamma/(a**3*Q(774,1000))+2*Q(2803,1000)/a**3)
    assert upper<A
    assert c*c*Q(7,6)*Q(f,12)**2 < (2*248**2*u)**2*Q(2*248,3)
    if f==13:
        assert (Q(3,2)*A*Q(21,10)*Q(f,2)/c)**2 < L**3
    assert (16*1200000*2*248*u*c*Q(2,3)*10**56)**2 > (2*Q(f,2)**5)**2*L**39
    print("PASS: f =",f,"heat bound <",A,"product coefficient >",c,"energy/D-fraction > 1e-56")
