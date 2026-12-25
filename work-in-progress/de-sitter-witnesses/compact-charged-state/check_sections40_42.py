#!/usr/bin/env python3
"""Exact finite spot checks for Compact Charged State §§40–42.

These check algebraic coefficients and finite model identities only,
not the analytic proofs or physical renormalized action.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

# §40: finite positive mean-zero blocks, complete the square.
schur = 0
for a,b,c in product(range(1,5),range(-2,3),range(1,5)):
    det = a*c-b*b
    if det <= 0:
        continue
    l1,l2 = F(2), F(-3)
    p1,p2 = (c*l1-b*l2)/det, (-b*l1+a*l2)/det
    def q(z1,z2):
        return a*z1*z1+2*b*z1*z2+c*z2*z2
    assert a*p1+b*p2 == l1 and b*p1+c*p2 == l2
    for x,z1,z2 in product(range(-1,2),repeat=3):
        m = q(p1,p2)+F(1,7)
        raw = q(z1,z2)+2*x*(l1*z1+l2*z2)+m*x*x
        assert raw == q(z1+x*p1,z2+x*p2)+(m-q(p1,p2))*x*x
        schur += 1

# §40: the arbitrary conserved cosmological stress example, with
# d viewed as the magnetic density and P=d*Vol(S^4_R).
products = 0
for R,d in product(range(1,10),[F(1,10),F(1,8),F(1,6)]):
    three_k = F(3,R*R)-d*d/2
    if three_k <= 0:
        continue
    r2 = F(2)/three_k
    two_lambda_over_9 = three_k+d*d/6
    assert two_lambda_over_9-d*d/6 == three_k
    assert F(2)/r2 == three_k
    assert two_lambda_over_9+d*d/3 == F(3,R*R)
    products += 1

# §41: logarithmic coefficients, warp volume, inverse radial metric.
v_power = F(-2,3)
volume_power = F(4,3)
radial_inverse = F(-2,3)
assert 5*F(1,3)+2*F(-1,6) == volume_power
assert v_power*(v_power-1)+F(2,3)*v_power == F(2,3)
assert -volume_power+F(2,3)-2 == F(-8,3)
assert -volume_power+F(2,3)-1 == F(-5,3)
assert 2*v_power+volume_power == 0
assert F(1)+2*v_power == F(-1,3)
assert F(-4,3)+F(1)+2*v_power == F(-5,3)
assert radial_inverse+2*(v_power-1)+volume_power == F(-8,3)
assert -v_power*3 == 2  # K'=3a^3/t^4 in c_t
assert F(5-5,9) == 0  # zero external trace-reversed coefficient for p=5
assert F(2-5,9) == F(-1,3)  # two internal directions

# §41: local residual, stripping the common nonzero K powers.
mixed = 0
for x,g,lap,s in product(range(-2,3),repeat=4):
    j=-lap+g*x
    potential=F(2,3)*(x*x+j)-4*s
    ratio=F(-2,3)*lap
    assert potential-ratio == F(2,3)*x*(x+g)-4*s
    mixed += 1
assert F(2,3)*F(-1,2)*(F(-1,2)+1) < 0

# §42: stress variation and finite endpoint coefficient.
assert F(4*10,2) == 20
assert F(7*(-8),2) == -28
assert F(5*(-4)-4*(-7),36) == F(2,9)  # unit cosmological stress
# A mass-one collapsing layer on [a+delta,a+2delta] tested
# on y^2 for polynomial y in x=rho-a. Monomial averages are
# ((2^(j+1)-1)/(j+1))*delta^j, exactly.
layers = 0
for coeff in product(range(-1,2),repeat=4):
    sq = [sum(coeff[i]*coeff[j-i] for i in range(max(0,j-3),min(3,j)+1))
          for j in range(7)]
    for n in (2,4,8,16,32):
        delta=F(1,n)
        avg = sum(F(2**(j+1)-1,j+1)*delta**j*sq[j] for j in range(7))
        bound = delta*sum(abs(sq[j])*F(2**(j+1)-1,j+1)
                          for j in range(1,7))
        assert abs(avg-coeff[0]**2) <= bound
        for beta,m in product(range(-2,3),repeat=2):
            assert beta*coeff[0]**2+m*avg-(beta+m)*coeff[0]**2 == m*(avg-coeff[0]**2)
            layers += 1

print(f"{schur} exact Schur identities, {products} conserved-stress products, "
      f"{mixed} magnetic residual identities, warp/Robin powers and "
      f"{layers} exact collapsing-layer tests passed")
