"""Finite checks of the five-or-six theorem. No use of an effective genus bound."""
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(M, u):
    return tuple(dot(row, u) for row in M)


def det(M):
    (x, y, u), (_, z, v), (_, _, w) = M
    return x*(z*w-v*v)-y*(y*w-u*v)+u*(y*v-z*u)


def gram(a, b, c, u, v, w):
    # Multiply the inverse coefficient pairing H_* by u+v*t+w*t^2.
    x = 2*b*u-2*c*v
    y = a*u-2*c*w
    return ((x, y, u), (y, u+a*v-2*b*w, v), (u, v, w))


def quadratic(h, x):
    return dot(x, mv(h, x))


def test_classes():
    # Enumerate lambda mod 8 with lambda^{-1}=r+2*t^2 mod 8.
    # (r+2*t^2)^{-1}=r-2*t^2+4*r*t^4 mod 8, where r is odd.
    count = 0
    for a, b, c in product(range(8), range(1, 4, 2), range(4)):
        for r in range(1, 8, 2):
            h = gram(a, b, c, r, 0, -2+4*r*a*a)
            if -det(h) % 8 != 3:
                continue
            count += 1
            assert h[0][0] % 4 == 2
            assert (h[1][1]*h[2][2]-h[1][2]**2) % 8 == 2
            assert (det(h)+h[1][1]*h[2][2]-h[1][2]**2) % 4 == 3
            if a % 2:
                assert quadratic(h, (1, 1, 1)) % 4 == 1
                assert quadratic(h, (0, 1, 1)) % 8 == 7
                assert sum(h[0]) % 2 == 0
    assert count == 8*2*4
    for a, b, c in product(range(4), range(0, 4, 2), range(1, 4, 2)):
        assert (2*b-2*a*b+6*c+4*b*b-4*a*c) % 4 == 2


def reflect(d, w):
    assert dot(d, d) == 4 and dot(d, w) % 2 == 0
    k = dot(d, w)//2
    return tuple(x-k*y for x, y in zip(w, d))


def test_heads():
    # r and s are lifted residues. The normal has last position omitted.
    checked = 0
    for w in [(3, 1, 0, 0, 0), (1, 1, 2, 2, 0), (1, 1, 2, 0, 2)]:
        rset, sset = [], []
        for z in product(range(4), repeat=5):
            if sum(z[:4]) % 2 or dot(w, z) % 4 != 3:
                continue
            if dot(z, z) % 4 == 2:
                sset.append(z)
            elif dot(z, z) % 4 == 3:
                rset.append(z)
        for r, s in product(rset, sset):
            v = tuple(x+y+z for x, y, z in zip(w, r, s))
            if dot(v, v) % 8 != 1 or not dot(r, s) % 2:
                continue
            assert (r[0]+s[0]) % 2
            d = (1, 1, 1, 1, 0)
            if w[0] == 3:
                rows = [reflect(d, x) for x in (w, r, s)]
            elif s[w.index(0)] % 2:
                assert w[4] == 2
                if dot(d, s) % 4:
                    d = (1, 1, 1, -1, 0)
                assert dot(d, s) % 4 == 0
                rows = [reflect(d, x) for x in (w, r, s)]
            else:
                rows = [w, r, s]
            a, b, c = rows
            assert sorted(map(abs, a)) == [0, 1, 1, 2, 2]
            for i in range(5):
                if a[i] % 2:
                    assert (b[i]+c[i]) % 2
            for z in (b, c):
                assert any(abs(x) == 2 and y % 2 for x, y in zip(a, z))
            checked += 1
    return checked


def discriminant_556():
    a, b, c = 1, -1, 2
    assert (2*a*b)**2-32*b**3-8*a**3*c-108*c**2+72*a*b*c == -556
    assert all(x**3+x*x-2*x+4 for x in (-4, -2, -1, 1, 2, 4))
    h = gram(a, b, c, 1192003, -1079082, 735318)
    assert -det(h) == 19
    assert h[1][1]*h[2][2]-h[1][2]**2 == 3402 == 10*19+4*(28**2+19)
    pre = [(0, 0, 3, 1, 0), (-673, -1099, 150, -447, -222),
           (609, 995, -135, 405, 201), (-415, -678, 92, -276, -137)]
    d = (1, 0, 1, 1, 1)
    cols = [reflect(d, x) for x in pre]
    w, *z = cols
    assert w == (-2, 0, 1, -1, -2)
    assert [dot(w, x) for x in cols] == [10, 3, 0, 0]
    assert all(dot(x, y) == h[i][j]+(i == j == 0)
               for i, x in enumerate(z) for j, y in enumerate(z))
    assert list(zip(*z)) == [(-77, 69, -47), (-1099, 995, -678),
                             (746, -675, 460), (149, -135, 92),
                             (374, -339, 231)]
    from check_four_at_two import cubic
    _, adj, _ = cubic(1, -2, 4)
    values = [adj(x) for x in zip(*z)]
    assert tuple(map(sum, zip(*values))) == (1, 0, 0)
    assert [t % 2 for t in z[0]] == [1, 1, 0, 1, 0]
    assert [sum(x) % 2 for x in zip(*z)] == [1, 0, 1, 0, 0]

    def norm(x):
        p, q, r = x
        a, b, c = adj(x)
        return p*a-4*(q*c+r*b-r*c)

    u = (11, -10, 7)
    y = (12, -10, 7)
    d1, d2 = (3, -3, 2), (201, -182, 124)
    assert [norm(x) for x in (u, y, d1, d2)] == [8, 64, 2, 3]
    total = zip(adj((23, -20, 14)), adj(d1), adj(d2))
    assert tuple(a+2*b+2*c for a, b, c in total) == (1, 0, 0)


if __name__ == "__main__":
    discriminant_556()
    test_classes()
    n = test_heads()
    assert n
    print(f"Discriminant -556, trace congruences, opposite heads and {n} reflection tests passed.")
