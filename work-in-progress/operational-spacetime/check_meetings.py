"""Closed-count replay on an asymmetric simplicial cone and arithmetic meshes."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import isqrt, prod


def cost(x, y):
    return max(x, y, -x-y)


def simplicial(x, y, w):
    t = cost(x, y)+w
    # Count by closed circuits through an intermediate station, followed
    # by a variable number of integer waits before finishing the request.
    total = 0
    for a, b in product(range(-2*t, t+1), repeat=2):
        direct = cost(x, y)+cost(-x, -y)
        circuit = cost(a, b)+cost(x-a, y-b)+cost(-x, -y)
        total += max(0, 1+w+direct-circuit)
    return total


def boxes(x, y, w):
    t = cost(x, y)+w
    # Orthant coordinates. Only sums divisible by three are on the mesh.
    limits = (t-x, t-y, t+x+y)
    def progression(m, r):
        return (m-r)//3+1
    return sum(prod(progression(m, r) for m, r in zip(limits, residues))
               for residues in product(range(3), repeat=3) if sum(residues) % 3 == 0)


def simplicial_tests():
    vectors = [(1, 0), (0, 1), (-1, -1)]
    for x, y in product(range(-4, 5), repeat=2):
        for w in range(6):
            assert simplicial(x, y, w) == boxes(x, y, w)
        # Cone measure gives the six ordered possibilities for the active
        # covectors at opposite points equal mass, by permutation symmetry.
        u = [a*x+b*y for a, b in vectors]
        assert sum(u) == 0
        h = -Q(1, 3)*sum(a*b for a, b in permutations(u, 2))
        assert h == Q(2, 3)*(x*x+x*y+y*y)
        gamma = max(u)
        # With slack one, the normalized limiting count is the product
        # of the three linear factors 1+r*(gamma-u_i). Check the germ.
        a, b, c = (gamma-t for t in u)
        assert a+b+c == 3*gamma
        assert a*b+b*c+c*a == 3*gamma**2-3*h/2
    # Choose targets with distinct volume coefficients on reversal.
    t, x, y = 5, 1, 1
    assert (t-x)*(t-y)*(t+x+y) != (t+x)*(t+y)*(t-x-y)
    # Compare the normalized counts with the volume of the orthant box.
    for k in (1, 4, 100, 10000):
        answer = Q(boxes(k, k, 4*k), boxes(0, 0, k))
        assert abs(answer-4*4*7) <= Q(600, k)


def mesh_price(a, b, c):
    h = a*a+b*b+3*c*c
    t = isqrt(h)
    return t+int(t*t < h)


def mesh_counts(x, y, z, t):
    first = 0
    for a, b, c in product(range(-t, t+1), repeat=3):
        i = mesh_price(a, b, c)
        j = mesh_price(x-a, y-b, z-c)
        first += max(0, t-i-j+1)
    return first


def slices(x, y, z, t):
    # Count each section by its allowed c range using the two determinant
    # inequalities. This does not use the price or the slack formula.
    count = 0
    for i in range(t+1):
        for a, b in product(range(-i, i+1), repeat=2):
            m = (i*i-a*a-b*b)//3
            n = ((t-i)**2-(x-a)**2-(y-b)**2)//3
            if min(m, n) >= 0:
                count += max(0, min(isqrt(m), z+isqrt(n))
                             - max(-isqrt(m), z-isqrt(n))+1)
    return count


def mesh_tests():
    for x, y, z in product(range(3), repeat=3):
        for w in range(4):
            t = mesh_price(x, y, z)+w
            assert mesh_counts(x, y, z, t) == slices(x, y, z, t)
    for k in (1, 2, 4, 8):
        # Comparison to a rest interval of time 8k for target (3,4,0)*k.
        answer = Q(slices(3*k, 4*k, 0, 8*k), slices(0, 0, 0, 8*k))
        assert abs(answer-Q(39, 64)**2) < Q(1, 2*k)


def erased():
    # One visible integer and two invisible counters. Collapse the second
    # invisible radius with a floor square root, using the cutoff ball.
    def count(l, m, w):
        r = l*m
        v = 0
        for x in range(-l*w//2, l*w//2+1):
            b = isqrt(r*r-x*x)
            cells = sum(2*isqrt(r*r-x*x-y*y)+1 for y in range(-b, b+1))
            v += cells*max(0, 1+l*w-2*abs(x))
        return v
    for l in (8, 16, 32, 64):
        ratio = Q(count(l, 6, 2), count(l, 6, 1))
        assert 4-Q(6, l)-Q(1, 20) < ratio < 4


if __name__ == "__main__":
    simplicial_tests()
    mesh_tests()
    erased()
    print("486 orthant and 108 Hermitian interval counts, opposite slopes and erased counters passed")
