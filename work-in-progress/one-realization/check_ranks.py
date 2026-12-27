#!/usr/bin/env python3
"""Exact ticket returns, endpoint extremum, and rational mass matrices."""
from math import comb
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Poly

Z = Poly([0, 1])


def moments(n):
    m = [Q(1)]
    for i in range(1, n+1):
        m.append(sum(m[i-j] / (j*(j+1)) for j in range(1, i+1)))
    return m


def harmonic(n):
    return sum((Q(1,j) for j in range(1,n+1)), Q(0))


def shifted(n):
    return Poly([(-1)**(n-j) * comb(n,j) * comb(n+j,j) for j in range(n+1)])


def uniform_clock(n):
    d = (shifted(n+1)+shifted(n))/2
    q = Poly([sum(d[j]/(j-i) for j in range(i+1,n+2)) for i in range(n+1)])
    assert d(0) == 0 and d(1) == 1
    assert q(1) == harmonic(n) + harmonic(n+1)
    # Exact uniform moments through degree 2n are equivalent to this orthogonality.
    for j in range(n):
        assert sum(d[i]/(i+1+j) for i in range(n+2)) == 0
    return q, d


def positive_ldl(g, rank):
    # Successive exact Schur complements, allowing a final zero block.
    a = g.tolist()
    for i in range(rank):
        assert a[i][i] > 0
        for j in range(i+1, len(a)):
            ratio = a[j][i]/a[i][i]
            for k in range(i+1, j+1):
                a[j][k] -= ratio*a[k][i]
    assert all(a[j][k] == 0 for j in range(rank,len(a)) for k in range(rank,j+1))


def identity(d):
    m = Mat(d,d)
    for j in range(d):
        m[j,j] = 1
    return m


def verify(n):
    m = moments(2*n)
    q, d = uniform_clock(n)
    node = (Z-1)*q
    size = n+1
    gram = Mat([[m[i+j] for j in range(size)] for i in range(size)])
    positive_ldl(gram, size)
    # Every admissible endpoint weight w has gram - w*ones >= 0.
    ones = Mat([[1] for _ in range(size)])
    inverse_fraction = (ones.transpose() * gram.solve(ones))[0,0]
    assert inverse_fraction == q(1)
    positive_ldl(gram-ones*ones.transpose()/inverse_fraction, n)
    # Matrix of x in the quotient, with the original Hankel price.
    x = Mat(size,size)
    for j in range(n):
        x[j+1,j] = 1
    for j in range(size):
        x[j,n] = -node[j]/node[size]
    unit = identity(size)
    mass = x.inv() - unit
    assert mass.transpose()*gram == gram*mass
    positive_ldl(gram*mass,n)
    assert mass.rank() == n
    e = Mat([[int(i == 0)] for i in range(size)])
    v = e
    for j in range(2*n+1):
        assert (e.transpose()*gram*v)[0,0] == m[j]
        v = x*v
    for y in (Q(1,10), Q(2), Q(97,5)):
        value = (e.transpose()*gram*(y*unit+mass).solve(e))[0,0]
        zeta = 1/(1-y)
        assert value == 1/(y-1) + d(zeta)/(y*q(zeta))
    zero_mode = gram.solve(ones)
    assert mass*zero_mode == Mat(size,1)
    print(f"N={n:2d}: {2*n+1} exact readings, nonnegative rank {n}, free fraction {1/inverse_fraction}")


if __name__ == "__main__":
    for order in [0,1,2,3,4,6,8,12,16,24,32,48,64]:
        verify(order)
