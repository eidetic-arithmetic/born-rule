"""Exact tests of four-at-two.md. Lift the repeated-root cases to 18 bits."""
from itertools import product

one = (1, 0, 0)
basis = (one, (0, 1, 0), (0, 0, 1))
bits = tuple(product(range(2), repeat=3))


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(n, x):
    return tuple(n*t for t in x)


def red(x, m=2):
    return tuple(t % m for t in x)


def cubic(a, b, c):
    """Use t^3 + a t^2 + b t + c = 0."""
    def mul(x, y):
        z = [0]*5
        for i in range(3):
            for j in range(3):
                z[i+j] += x[i]*y[j]
        for i in (4, 3):
            for j, k in enumerate((c, b, a)):
                z[i-3+j] -= k*z[i]
        return tuple(z[:3])

    def tr(x):
        return sum(mul(x, e)[i] for i, e in enumerate(basis))

    def adj(x):
        square = mul(x, x)
        s = tr(x)**2 - tr(square)
        assert s % 2 == 0
        return add(square, scale(-tr(x), x), scale(s//2, one))

    def F(u, z):
        return add(scale(tr(u), one), scale(-1, u),
                   scale(2, adj(u)), one, adj(z))
    return tr, adj, F


def check_repeated(a, b, c):
    trace, adj, F = cubic(a, 2*b, 2*c)

    def system(u, z):
        f = F(u, z)
        assert trace(f) % 2 == 0
        return f[1], f[2], trace(f)//2

    if not (b % 2 or c % 2):
        for v in product(range(4), repeat=3):
            x, y, z = adj(v)
            assert (x-a*y+a*a*z-v[0]**2) % 4 == 0
        return 0

    for x, y in product(range(2), repeat=2):
        z = (1, x, y)
        u = red(add(one, adj(z)))
        assert red(F(u, z)) == (0, 0, 0)
        assert system(u, z)[2] % 2 == (1+b*x+(a*b+c)*x*y) % 2
    z = (1, 1, 1-b%2)
    u = red(add(one, adj(z)))
    for j in range(1, 18):
        lifts = []
        for step in bits:
            w = add(u, scale(1 << j, step))
            if not any(red(system(w, z), 1 << (j+1))):
                lifts.append(w)
        u, = lifts
    assert not any(red(F(u, z), 1 << 18))
    return 1


def check_etale():
    # Test the smooth Jacobian in F8 and in F2 x F4 via the power basis.
    for poly in ((0, 1, 1), (1, 1, 0)):
        trace, adj, F = cubic(*poly)
        z = next(w for w in bits if w[1:] != (0, 0) and trace(adj(w)) % 2)
        u = red(add(one, adj(z)))
        assert not any(red(F(u, z)))
        assert any((trace(adj(add(z, e))) - trace(adj(z)) - trace(adj(e))) % 2
                   for e in basis)
    # In F2^3 the derivative of S at (1,1,0) in (1,0,0) is one.
    z = (1, 1, 0)
    assert (sum(z)**2-sum(z))//2 == 1
    assert (sum(z)*sum(one)-z[0]) % 2 == 1


if __name__ == "__main__":
    check_etale()
    assert sum(check_repeated(*p) for p in product(range(4), repeat=3)) == 48
    for m, r in product(range(1, 8, 2), range(8)):
        assert (4*m**3-r**3) % 8
    print("Three etale algebras, 16 obstructions and 48 unique 18-bit lifts passed.")
