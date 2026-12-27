"""Sort the two opposite slopes. Exact cone quadrature on a polygon."""
from fractions import Fraction as Q
from itertools import product

from check_detours import add, cross, dot, mul, mv, polytope, sub
from check_bridge import chart


def replay(prices):
    atoms = []
    for x, y in polytope(prices):
        mid = mul(Q(1, 2), add(x, y))
        order = sorted(prices, key=lambda p: dot(p, mid))
        for v, weight in [(x, 1), (mid, 4), (y, 1)]:
            atoms.append((v, order[-1], order[0], weight*cross(x, y)))
    mass = sum(row[3] for row in atoms)
    _, _, _, h = chart(prices, (1, 0, 0))
    signs = set()
    for z in product(range(-2, 3), repeat=2):
        if z == (0, 0):
            continue
        mu = sum(dot(a, z)*w for _, a, b, w in atoms)/mass
        p = max(prices, key=lambda a: abs(dot(a, z)-mu))
        if dot(p, z) > mu:
            z = mul(-1, z)
            mu = -mu
        target = mu-dot(p, z)
        u2 = ug = gap = total = 0
        for v, x, y, w in atoms:
            a, b = dot(sub(x, p), z), dot(sub(y, p), z)
            g = Q(a-b, 2)
            u = dot(sub(x, p), v)-1
            assert min(a, b) >= 0 and abs(u) <= 1
            u2 += w*u*u/mass
            ug += w*u*g/mass
            gap += w*abs(g)/mass
            total += w*a*b/mass
        cov = total-(target+gap)*(target-gap)
        value = dot(z, mv(h, z))
        assert 2*ug == target and u2 <= Q(7, 9)
        assert value == 2*(gap**2-cov)
        assert value >= target**2/(3*u2) >= Q(3, 7)*target**2
        assert value >= target**2/2 and cov <= gap**2-ug**2
        if target == 2*gap:
            assert cov <= 0
        if z == (1, 0) and (0, 0) in prices:
            assert target == 2*gap
            assert (cov == 0) == ((2, 0) not in prices)
        signs.add((cov > 0)-(cov < 0))
    return signs


if __name__ == "__main__":
    shapes = [[(0, 0), (1, 1), (1, -1)],
              [(0, 0), (1, 1), (1, -1), (2, 0)],
              [(1, 0), (0, 1), (-1, 0), (0, -1)],
              [(1, -2), (3, 1), (-1, 3), (-2, -3), (2, 0)]]
    assert set.union(*(replay(p) for p in shapes)) == {-1, 0, 1}
    print("96 height identities, three covariance signs and the product comparison passed")
