"""Independent finite checks of exchange, hidden relations and short cycles."""
from itertools import product
from math import gcd


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def negative(x):
    return tuple(-v for v in x)


def replace(rows, i, m):
    """Perform the reply operation directly on an entire list."""
    new = tuple(m*sum(col) - (m+1)*col[i] for col in zip(*rows))
    return rows[:i] + [new] + rows[i+1:]


def reflect(x, i, m):
    return tuple(-v if k == i else v+m*x[i] for k, v in enumerate(x))


def form(x, m):
    a = m*(len(x)-1)-2
    return m*sum(x)**2 - a*sum(v*v for v in x)


def test_orbit(n, m):
    a = m*(n-1)-2
    e = basis(n)
    layer = set(e)
    all_seen = set(layer)
    for depth in range(5):
        new = set()
        for w in layer:
            assert form(w, m) == m-a and sum(w) >= 1
            assert not a or (sum(w)-1) % a == 0
            if a:
                l = (sum(w)-1)//a
                assert sum((v-m*l)**2 for v in w) == 1+m*(m+2)*l*l
            for i in range(n):
                t = reflect(w, i, m)
                assert reflect(t, i, m) == w
                if t not in all_seen:
                    new.add(t)
        layer = new
        all_seen |= new
    for i, j in product(range(n), repeat=2):
        rows = replace(replace(e, i, m), j, m)
        assert set(rows) <= all_seen
    return all_seen


def test_saturation(n, m):
    a = m*(n-1)-2
    assert a > 0
    count = 0
    for x in product(range(-2, 4), repeat=n):
        if sum(x) <= 0 or form(x, m) < 0:
            continue
        count += 1
        y = x
        word = []
        while min(y) < 0:
            i = y.index(min(y))
            z = reflect(y, i, m)
            assert 0 < sum(z) < sum(y)
            word.append(i)
            y = z
        signals = [b for b, k in zip(basis(n), y) for _ in range(k)]
        for i in reversed(word):
            signals = [reflect(s, i, m) for s in signals]
        assert tuple(map(sum, zip(*signals))) == x
        assert all(form(s, m) == m-a and sum(s) > 0 for s in signals)
        assert len(signals) >= 2 or not form(x, m)
    return count


def test_cycle(n, m):
    e = basis(n)
    steps = e[1:]*m + [negative(e[0]), negative(replace(e, 0, m)[0])]
    x = (0,)*n
    path = []
    for v in steps:
        assert x not in path
        path.append(x)
        x = add(x, v)
    assert x == path[0]
    assert (len(steps) == 5) == (n == 4 and m == 1)


def test_hidden_relation(M):
    """An explicit high cover splits in the rank-three quotient."""
    z = (M, -M, 1, -1)
    assert sum(z) == 0 and gcd(*z) == 1
    # A primitive rank-one column from the spinor (1,k), k real.
    # Its dominant second coordinate pairs positively with z.
    k = M+3
    w = (1-k, k*k-k, k, 0)
    assert form(w, 1) == 0 and gcd(*w) == 1
    target = add(w, z)
    assert form(target, 1) > 0 and sum(target) > 0
    # In the box of all events of heights <= M//3 there is no collision.
    assert 2*(M//3) < max(map(abs, z))


if __name__ == "__main__":
    count = 0
    for n, m in product(range(3, 8), range(1, 5)):
        seen = test_orbit(n, m)
        test_cycle(n, m)
        if (n, m) == (3, 1):
            assert all(sum(w) == 1 for w in seen)
        elif n <= 5:
            count += test_saturation(n, m)
        if m == 1:
            r = (2, 2, -1) + (0,)*(n-3)
            assert (r in seen) == (n == 4)
    for M in range(1, 101):
        test_hidden_relation(M)
    print("20 exchange rules, 100 hidden quotients,", count, "integral descents passed")
