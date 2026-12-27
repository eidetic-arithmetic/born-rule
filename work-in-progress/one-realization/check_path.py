#!/usr/bin/env python3
"""Exact checks on the ticket path and numerical checks of both physical readings."""
from math import log, exp, pi, sqrt
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import quad
from scipy.special import lambertw
from check_ranks import Q, Mat, harmonic, moments, identity, positive_ldl


def prices(n):
    vertex = [Q(1)] + [Q(1,j)+Q(1,j+1) for j in range(1,n+1)]
    edge = [Q(1,2*(j+1)) for j in range(n)] + [Q(1,n+1)]
    return vertex,edge


def diagonal(xs):
    a = Mat(len(xs),len(xs))
    for i,x in enumerate(xs):
        a[i,i] = x
    return a


def path(n):
    v,c = prices(n)
    # Exact occurrence count at each site with the unmatched step reflected.
    x = Mat(n+1,n+1)
    x[0,0] = Q(1,2) if n else 1
    if n:
        x[0,1] = Q(1,2)
    for j in range(1,n+1):
        x[j,j-1] = Q(j+1,4*j+2)
        x[j,j] = Q(1,2)
        x[j,min(j+1,n)] += Q(j,4*j+2)
    assert sum(v) == harmonic(n)+harmonic(n+1)
    weight = diagonal(v)
    links = diagonal(c)
    adj = identity(n+1)
    for j in range(n):
        adj[j,j+1] = 1
    left = weight.inv()*adj.transpose()*links
    assert left*adj == x
    kinetic = left.transpose()*weight*left
    positive_ldl(kinetic, n+1)
    positive_ldl(links-kinetic,n)
    assert links-kinetic == left.transpose()*weight*(x.inv()-identity(n+1))*left
    ret = Mat([[int(i==0)] for i in range(n+1)])
    for m in moments(2*n):
        assert ret[0,0] == m
        ret = x*ret
    print(f"Exact N={n}: returns through {2*n}, link identity, kinetic and mass positivity.")


def numerical():
    # The measured 45-dimensional representation, t=p=1, angular units.
    gamma = 16*pi**3/5
    alpha = 1280*pi**3/45
    v = lambertw(-alpha*exp(gamma))
    pole = -alpha/v
    residue = 1/(-1+pole/alpha)
    assert abs(pole*(log(abs(pole))+1j*np.angle(pole)+gamma)+alpha) < 1e-9

    def tensor(y):
        raw = 1/(1+y*(log(y)+gamma)/alpha)
        return raw-2*(residue*y/(y-pole)).real

    def integrated(y):
        def integrand(u):
            s = exp(u)
            return (y/(y+s))*alpha*s/((alpha-s*(u+gamma))**2+(pi*s)**2)
        return 1+quad(integrand,-90,90,points=[log(abs(pole))],
                      epsabs=1e-12,epsrel=1e-12,limit=500)[0]

    def vector(y):
        return y/(y-1)-1/log(y) if y != 1 else 0.5

    for y in [1e-5,0.3,1,9,100,1e6]:
        assert abs(tensor(y)-integrated(y)) < 1e-10
    print("Tensor pole subtraction agrees with independent positive integration.")
    ys = np.exp(np.linspace(-30,30,121))
    truth = np.array([vector(y) for y in ys])
    target = np.array([tensor(y) for y in ys])
    for n in (4,16,64,256,1024):
        price,links = (np.array([float(a) for a in items]) for items in prices(n))
        diag = np.full(n+1,0.5)
        diag[-1] = 1-links[-2]/price[-1]
        off = links[:-1]/np.sqrt(price[1:]*price[:-1])
        x,basis = eigh_tridiagonal(diag,off,lapack_driver="stev" if n<32 else "stevd")
        assert x[0]>0 and abs(x[-1]-1)<1e-13
        x[-1] = 1
        w = basis[0,:]**2
        assert abs(w[-1]-1/price.sum())<1e-8
        s = (1-x[:-1])/x[:-1]
        R = alpha*s*(np.log(s)**2+pi**2)/((alpha-s*(np.log(s)+gamma))**2+(pi*s)**2)
        T = ys[:,None]*x/(1-x+ys[:,None]*x)
        vdiff = T@w-truth
        tdiff = 1+T[:,:-1]@(w[:-1]*R)-target
        assert vdiff.min()>-1e-10 and vdiff.max()<1/price.sum()+1e-9
        print(f"Numerical N={n:4}: vector gap {vdiff.max():.7g} <= {1/price.sum():.7g}, "
              f"max tensor error {abs(tdiff).max():.7g} on 121 log-spaced readings.")
    assert abs(tdiff).max() < 2e-6


if __name__ == "__main__":
    for order in (0,1,2,3,5,10,24,48):
        path(order)
    numerical()
