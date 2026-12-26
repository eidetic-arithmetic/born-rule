"""Exterior standing waves. Run beside winding_pressure.py with Python 3."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

from winding_pressure import X, Y, U, V, F, W, Z, SHEAR, VOLUME

P = Q('3.14159265358979')
T = P+Q('1e-14')
C = (2*T)**8/2
L = X/(4*821+2)


def root(a):
    return Q(1+isqrt(a.numerator*10**40//a.denominator), 10**20)


def count(d):
    scalar = energy = 0
    short = 0
    theta = -Q(5, 6)+SHEAR*W/F
    assert d*V < 2*P and d*max(U, Z) < 4*P
    assert d*F < 20*P and d*W/(2*P)+9*abs(theta) < 10
    assert d*L < 9*P
    for u, f, h, z in product(range(-1, 2), range(-9, 10), range(-9, 10), range(-1, 2)):
        if (u+f+h+z) % 2:
            continue
        p0 = (2*P)**2*((u/U)**2+(f/F)**2+((h-theta*f)/W)**2+(z/Z)**2)
        if p0 > d*d:
            continue
        short += 1
        for j in range(1, 9):
            a = p0+(j*P/L)**2
            if a > d*d:
                continue
            R = root(d*d-a)
            axis = 4*T*R**3/3
            four = Y/(2*P)*T**2
            scalar += axis+four*R**4/2
            J = d**5/5-a*d**3/3+2*a*a*root(a)/15
            energy += (21 if z else 14)*(d*axis+2*four*J)
    return short, C*X*scalar/(2*L*(2*P)**3), 821*C*energy/(2*P)**3


def main():
    assert 511<L<512
    n, r, e = count(Q('.05'))
    m, q, _ = count(Q('.02'))
    print('Labels, scalar bounds, ordinary zero-point bound',
          n, m, float(r), float(q), float(e))
    assert (n, m)==(53, 3)
    assert r < 5800000 and q < 18000 and e < 1823000
    assert 120*C*Q('.02')**3*3*3*54/(6*P*P)<10000
    assert 1823000*root(Q(103,97))*Q('2.218')+1000<4170000
    pb = 2*3*54/(L*Y*U*V*Z)
    assert pb*16*8*T**2/15*24**5<Q('.012')
    assert pb*16*8*T**2/3*16**4*9*12*Q(110,95)<Q('.061')
    r, s, b = Q('6.5e6'), Q('.0055'), Q('.052')
    g = Q('1.6e-13')
    vb = 120*b*r/VOLUME
    assert r/(4*s)*(20*g+75*vb/4)<Q('.0016')
    z = root(Q('.0032'))
    l = Q('2.1')
    assert Q('.62')**2*b/s+Q('.67')**2 < l*l
    t = 1/(2*s)
    assert 2*t*l*l*r/VOLUME<Q('3.5e-6')**2
    a, h = Q('11.5'), Q('.073')
    assert z/(s*Q('.90'))+Q('1e-20') < a
    assert Q('.05')*a*a/t+Q('1e-20') < h
    assert z*(l/2*(z+root((z+root(h/t))**2+2*b*h))+Q('.62')*b*a)<Q('.033')
    h0 = l*root(120*r/(2*s))
    h1 = l*(z/s+a)
    assert root(g)*h0+Q('.0015')*Q('1.003')*h1<Q('.30')
    assert Q('1.003')*(root(vb)*(h0+h1)+l*root(240*r*r/VOLUME))+Q('.013')*z<Q('.19')
    assert Q('.033')+2*z*Q('.49')+20*Q('.0016')<Q('.13')


if __name__=='__main__':
    main()
