"""Exact register calculation and mark recovery from componentwise thresholds."""
from fractions import Fraction as Q
from itertools import permutations
from check_even import multiply, symmetric_menu, transpose
from check_split_actions import groups


def matrices():
    a = [[-5, 1, 0, 4], [0, -2, 2, 0], [0, 1, -4, 3], [5, 0, 2, -7]]
    s = range(4)
    d = [[a[i][j]+a[j][i] for j in s] for i in s]
    c = [[-2*((i == 1)-(i == 3))*((j == 1)-(j == 3)) for j in s] for i in s]
    assert max(sum(map(abs, r)) for r in a+transpose(a)) == 14
    assert sum(all(d[i][j] == d[p[i]][p[j]] for i in s for j in s)
               for p in permutations(s)) == 1
    for x in range(-25, 2):
        determinant = 0
        for p in permutations(s):
            term = (-1)**sum(p[i] > p[j] for i in s for j in s if i < j)
            for i in s:
                term *= x*(p[i] == i)-d[i][p[i]]
            determinant += term
        assert determinant == x*(x**3+36*x**2+344*x+888)
    scale = 10**6
    z = [[(i == j)*scale**2+scale*a[i][j]+c[i][j] for j in s] for i in s]
    assert all(min(row) >= 0 and sum(row) == scale**2 for row in z+transpose(z))
    for i, (b, f) in enumerate(((z, a), (transpose(z), transpose(a)))):
        p = multiply(b, transpose(b))
        assert min(map(min, p)) > 0
        aa, dd = multiply(f, transpose(f)), multiply(d, d)
        quad = [[8*c[j][k]+4*aa[j][k]-dd[j][k] for k in s] for j in s]
        assert (quad[0][2], quad[1][3]) == [(4, 8), (-8, 20)][i]
        residual = [[25*p[j][k]-16*scale**4*(j == k) for k in s] for j in s]
        assert min(map(min, residual)) >= 0
        assert symmetric_menu(residual) >= 1
    e = Q(1, scale)
    assert (29*e)**3/(1-29*e)+(Q(113, 2)+Q(205*57, 8))*e**3 < 27000*e**3
    assert 27000*e < Q(1, 2)


def inventory(group, h, orbits):
    sizes = {}
    for stabilizer, copies in orbits:
        unseen = set(group.cosets(stabilizer))
        while unseen:
            coset = next(iter(unseen))
            orbit = {frozenset(group.mul[g][x] for x in coset) for g in h}
            unseen.difference_update(orbit)
            sizes[len(orbit)] = sizes.get(len(orbit), 0)+copies
    return sizes


def recover(group):
    subs = sorted({min(group.conjugates(h), key=lambda x: tuple(sorted(x)))
                   for h in group.subgroups()}, key=len, reverse=True)
    hidden = [(k, (i*i+5*i+17) % 8+1) for i, k in enumerate(subs)]
    n = sum(w*group.n//len(k) for k, w in hidden)
    answer = []
    bits = 0
    for h in subs:
        need = inventory(group, h, hidden)
        assert sum(i*k for i, k in need.items()) == n
        low, high = 0, n
        while low < high:
            mid = (low+high)//2
            supplied = {j: n//j for j in range(2, len(h)+1)}
            supplied[1] = mid
            if all(v <= supplied[k] for k, v in need.items()):
                high = mid
            else:
                low = mid+1
            bits += 1
        # Subtract previously recovered orbits and divide by diagonal mark.
        rest = low-inventory(group, h, answer).get(1, 0)
        unit = inventory(group, h, [(h, 1)])[1]
        assert rest % unit == 0
        answer.append((h, rest//unit))
    assert answer == hidden
    return len(subs), bits


if __name__ == "__main__":
    matrices()
    results = [recover(g) for g in groups()]
    print(f"Two rational Gram menus and {sum(a for a, _ in results)} marks "
          f"read by {sum(b for _, b in results)} binary comparisons")
