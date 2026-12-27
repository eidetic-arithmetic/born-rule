"""Exact arithmetic for plane-phase.md. Run with python3 -B check_plane_phase.py."""

from functools import cache
from itertools import product


# Triples represent the basis 1, theta, theta^2. Use integral intervals at
# the real root, including an exact zero test by irreducibility.
zero = (0, 0, 0)
one = (1, 0, 0)
theta = (0, 1, 0)
den = 10**16
lo, hi = 14655712318767680, 14655712318767681
assert lo**3 - den * lo**2 < den**3 < hi**3 - den * hi**2


def add(x, y):
    return x[0]+y[0], x[1]+y[1], x[2]+y[2]


def sub(x, y):
    return x[0]-y[0], x[1]-y[1], x[2]-y[2]


def mul(x, y):
    u, v, w = x
    p, q, r = y
    t = v*r+w*q
    z = w*r
    return u*p+t+z, u*q+v*p+z, u*r+v*q+w*p+t+z


def sign(x):
    if x == zero:
        return 0
    a, b, c = x
    p = a*den**2 + b*lo*den + c*lo**2
    e = abs(b)*den + abs(c)*(hi+lo)
    assert abs(p) > e
    return 1 if p > 0 else -1


def absolute(x):
    return x if sign(x) >= 0 else sub(zero, x)


def power(k):
    x = one
    for _ in range(abs(k)):
        x = mul(x, theta if k > 0 else (0, -1, 1))
    return x


r = power(-1)
a, b, c = power(3), sub(zero, power(2)), power(4)
D = sub(a, b)
assert mul(theta, r) == add(a, b) == one
reference = one, theta


@cache
def marked(x):
    # For the nonreal root z write tau(x) = U + V z, with
    # z+bar(z) = 1-theta and z bar(z) = 1/theta.
    u, v, w = x
    U, V = (u, w, -w), (v+w, -w, 0)
    return add(mul(U, U), mul(V, add(mul((1, -1, 0), U), mul(r, V))))


def area(X):
    # Im(conj(tau(x)) tau(y)) / Im(z)
    (u, v, w), (p, q, s) = X
    t = u*s-p*w
    z = v*s-q*w
    return u*q-p*v+t, -t-z, z


def height(X):
    x, y = X
    u, v = absolute(x), absolute(y)
    return mul(u if sign(sub(u, v)) >= 0 else v, add(marked(x), marked(y)))


def scale(k, X):
    return mul(k, X[0]), mul(k, X[1])


def diff(X, Y):
    return sub(X[0], Y[0]), sub(X[1], Y[1])


def gate(X, Y):
    V = diff(X, Y)
    return diff(X, scale(b, V)), diff(X, scale(a, V)), scale(c, V)


def creation(X, T):
    return (diff(X, scale(sub(zero, b), T)), diff(X, scale(a, T)),
            diff(X, scale(D, T)))


@cache
def canonical(X):
    x, y = map(absolute, X)
    if sign(sub(x, y)) < 0:
        x, y = y, x
    if x == zero:
        return zero, zero
    while sign(sub(x, one)) < 0:
        x, y = scale(theta, (x, y))
    while sign(sub(x, theta)) >= 0:
        x, y = scale(r, (x, y))
    return x, y


def base(X):
    x, y = X  # canonical
    return y == zero or x == y or x == mul(theta, y)


def copies(X, exponents):
    for k in exponents:
        x, y = scale(power(k), X)
        for u, v in product((x, sub(zero, x)), (y, sub(zero, y))):
            yield u, v
            yield v, u


def vectors():
    # See the interpolation bound in the note. Enumerate the coordinate
    # box first, then retain normalized pairs at height at most 600.
    coords = []
    top = (600, 0, 0)
    for x in product(range(-38, 39), repeat=3):
        if (sign(x) >= 0 and sign(sub(x, theta)) < 0 and
                sign(sub(marked(x), top)) <= 0):
            coords.append(x)
    for x in coords:
        if sign(sub(x, one)) < 0:
            continue
        for y in coords:
            if sign(sub(x, y)) < 0:
                continue
            H = height((x, y))
            if sign(sub(H, top)) <= 0:
                yield (x, y), H


def initial_script():
    X = one, a
    E = add(theta, power(2))
    assert gate(reference, scale(r, reference[::-1])) == (
        X, (one, sub(zero, one)), (zero, E))
    Y = scale(a, reference)
    assert gate(X, Y) == (
        (sub(zero, E), zero), ((2, 1, 2), (2, 1, 2)),
        scale(sub(zero, power(5)), reference[::-1]))
    assert area(X) == sub(one, theta)
    assert add(area(X), area(Y)) == mul(sub(one, r), area(X))


def prepare(X, known, candidates):
    # Check the two arithmetic gates with the same library of older labels.
    def inside(Z):
        return canonical(Z) in known

    sums = []
    for T in candidates:
        U, V, W = creation(X, T)
        if U != (zero, zero) and V != (zero, zero) and inside(U) and inside(V) and inside(W):
            assert gate(U, V) == (X, W, scale(c, T))
            s = add(area(X), add(area(W), area(scale(c, T))))
            if s != zero:
                sums.append(s)
    if not sums:
        return False
    for Y in candidates:
        if all(map(inside, gate(X, Y))):
            q = add(area(X), area(Y))
            if q == zero or any(sign(q) == sign(sub(s, q)) for s in sums):
                return True
    return False


def recover(X, known, candidates):
    # A nonzero coefficient on the unknown wire suffices, even when the
    # known area sum is zero.
    if any(all(canonical(Z) in known for Z in gate(X, Y)) for Y in candidates):
        return True
    for k in range(-6, 7):
        if k == 0:
            continue
        for Y in copies(X, [k]):
            if all(canonical(Z) in known for Z in gate(X, Y)):
                return True
    return False


def closure(small, test):
    known = {X for X in small if base(X)}
    known.add((zero, zero))
    counts = [len(known)-1]
    while small.keys() - known:
        if test == prepare:
            candidates = {Y for X in known if X in small and sign(sub(small[X], (10, 0, 0))) < 0
                          for Y in copies(X, range(-6, 2))}
        else:
            candidates = set(copies(reference, range(-7, 7)))
        new = {X for X in small.keys() - known if test(X, known, candidates)}
        assert new, small.keys() - known
        counts.append(len(new))
        known.update(new)
    return counts


def midrange():
    small, count = {}, 0
    recoveries = [(power(i), power(j)) for i, j in ((-1, -2), (-2, -1), (0, -1), (-3, -2))]
    offsets = [(r, r), (r, zero), (power(-3), sub(zero, power(-3))), (one, one), (one, zero)]
    steps = [(power(i), y) for i in (-4, -3, -5) for y in (power(i), zero)]
    steps.append((power(-4), power(-5)))
    assert all(sign(sub(height(Y), (30, 0, 0))) < 0 for Y in offsets + steps)
    for X, H in vectors():
        count += 1
        if sign(sub(H, (30, 0, 0))) <= 0:
            small[X] = H
            continue
        if base(X):
            continue

        def below(Z):
            return sign(sub(height(Z), H)) < 0

        assert any(all(map(below, gate(X, Y))) for Y in recoveries), X
        assert any(all(map(below, gate(X, Y))) for Y in offsets), X
        for T in steps:
            U, V, W = creation(X, T)
            if ((zero, zero) in (U, V) or not all(map(below, (U, V, W)))):
                continue
            beta = sign(add(area(W), area(scale(c, T))))
            if beta and sign(area(X)) in (0, beta):
                break
        else:
            raise AssertionError(X)
    return small, count


def large():
    # At each corner, check L (sqrt(A) + sqrt(B))^2 < 600 u exactly.
    # Scale all real coordinates by 500 to keep the cut 421/500 integral.
    k = (500, 0, 0)
    cut = (421, 0, 0)
    bound = (600, 0, 0)
    checks = 0

    def check(Z, A, B):
        nonlocal checks
        x, y = map(absolute, Z)
        L = x if sign(sub(x, y)) >= 0 else y
        gap = sub(mul(bound, u), mul(L, add(A, B)))
        assert sign(gap) > 0
        assert sign(sub(mul(gap, gap), mul((4, 0, 0), mul(mul(L, L), mul(A, B))))) > 0
        checks += 1

    for U, diag in product((one, theta), (False, True)):
        u = mul(k, U)
        for v in (cut, u if diag else zero):
            X = u, v
            W = one, one if diag else zero
            for j in (3, 4, 5):
                T = scale(power(-j), W)
                for Z, m in zip(creation(X, scale(k, T)), (b, a, D)):
                    companion = mul(marked(m), add(marked(T[0]), marked(T[1])))
                    check(Z, bound, mul(U, companion))
            for Y in (scale(r, W), (r, power(-2))):
                sq = add(marked(Y[0]), marked(Y[1]))
                for Z, p, q in zip(gate(X, scale(k, Y)), (a, b, c), (b, a, c)):
                    check(Z, mul(bound, marked(p)), mul(theta, mul(marked(q), sq)))
    return checks


if __name__ == "__main__":
    initial_script()
    corners = large()
    assert corners == 120
    print("Large-height corner inequalities:", corners)
    small, count = midrange()
    assert (len(small), count) == (223, 87718)
    print("Normalized nonzero vectors through heights 30 and 600:", len(small), count)
    prep = closure(small, prepare)
    recovery = closure(small, recover)
    assert prep == [26, 7, 32, 146, 12]
    assert recovery == [26, 2, 6, 12, 28, 57, 77, 15]
    print("Preparation by rounds:", prep)
    print("Recovery by rounds:", recovery)
