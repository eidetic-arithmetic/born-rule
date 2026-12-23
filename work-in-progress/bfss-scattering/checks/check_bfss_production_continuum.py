"""Exact finite arithmetic for the full simplex production limit."""
from fractions import Fraction as Q
from itertools import permutations

assert 3*Q(9,4)-Q(5,2)-Q(23,4) == -Q(3,2)
assert 1+Q(23,4) == Q(27,4)
assert Q(7,4)-Q(3,2)-Q(1,2) == -Q(1,4)
assert 7-2*3 >= 0 and 2*3 < 8
count = 0
for N in range(3, 14):
    for m in range(1, N):
        x = Q(m, N)
        for i in range(1, N-1):
            for j in range(1, N-i):
                a, b, c = Q(i,N), Q(j,N), Q(N-i-j,N)
                F = x*(1-x)*a*b*c
                area = x*(1-x)*((1-a)*(1-b)-a*b)
                assert area == x*(1-x)*c >= F
                assert x*(b+c)*(1-a) == x*(1-a)**2 >= F
                count += 1
# Six vertices of the Voronoi hexagon in one unit of mesh.
vertices = set(permutations([2, -1, -1])) | set(permutations([-2, 1, 1]))
assert len(vertices) == 6
for v in vertices:
    assert sum(v) == 0 and max(v)-min(v) == 3 and max(map(abs, v)) == 2
adjacent = [(a,b) for a in vertices for b in vertices if
            sum((x-y)**2 for x,y in zip(a,b)) == 6 and a[0]*b[1] > a[1]*b[0]]
assert len(adjacent) == 6
assert sum(Q(a[0]*b[1]-a[1]*b[0],18) for a,b in adjacent) == 1
print(count, "fraction tuples, exact areas, hexagon and production scaling OK")
