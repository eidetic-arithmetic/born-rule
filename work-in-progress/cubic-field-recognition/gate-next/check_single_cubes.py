"""Finite algebra and combinatorial checks for single-cubes.md."""
from fractions import Fraction as F
from itertools import product
from random import Random
from sympy import Poly, symbols, gcd

def spectral():
    u = symbols('u')
    p = (u**2+u**3+u**4)**2-1
    assert (p-(u+1)*(u**3+u-1)*(u**4+u**3+u**2+1)).expand() == 0
    # t = -1/u. Clear u^2 from the mixed-coefficient numerator.
    assert gcd(Poly(u**3-u**2-1,u), Poly(1+u-u**2,u)).degree() == 0
    assert gcd(Poly(p,u), Poly((u**8*p.subs(u,1/u)).expand(),u)).monic().as_expr() == u+1

def cube(k, rng):
    # Each block's input mass may depend on every other switch.
    # Draw small independent errors on the operated total edges.
    bits = list(product((0,1), repeat=k))
    base = [{b[:i]+b[i+1:]: rng.randrange(1, 100) for b in bits} for i in range(k)]
    errors = [{v: rng.randrange(-2,3) for v in row} for row in base]
    residual = 0
    signed_edges = 0
    for b in bits:
        sign = (-1)**(k-sum(b))
        left = 1000*k
        for i, switch in enumerate(b):
            v = b[:i]+b[i+1:]
            change = switch*errors[i][v]
            left -= base[i][v]+change
            signed_edges += sign*change
        residual += sign*left
    assert residual == -signed_edges
    assert abs(residual) <= 2*k*2**(k-1)

def tilt(k, rng):
    # Test a fixed spectator and k independently replaced blocks.
    weights = [rng.randrange(1,60) for _ in range(k+1)]
    total = sum(weights)
    t = F(1,7)
    def group(w):
        return [(F(w,3*total),rng.randrange(2)) for _ in range(3)]
    choices = [([(F(w,total),rng.randrange(2))],group(w)) for w in weights[1:]]
    mass = {}
    for b in product((0,1), repeat=k):
        blocks = [[(F(weights[0],total),1)]]+[c[i] for c,i in zip(choices,b)]
        mean = sum(q*x for block in blocks for q,x in block)
        mass[b] = [sum(q*(1+t*(x-mean)) for q,x in block) for block in blocks]
        assert sum(mass[b]) == 1 and min(mass[b]) > 0
    for b in mass:
        for i in range(k):
            other = b[:i]+(1-b[i],)+b[i+1:]
            assert mass[b][i+1]*(1-t) <= mass[other][i+1]*(1+t)
    assert sum((-1)**sum(b)*m[0] for b,m in mass.items()) == 0

if __name__ == '__main__':
    spectral()
    random = Random(1649)
    for k in range(1,9):
        for _ in range(10):
            cube(k,random)
        if k>=2:
            tilt(k,random)
    print("Spectral identities, 80 complement cubes and 7 normalized tilt cubes passed.")
