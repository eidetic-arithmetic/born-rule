"""Integer checks for the unit return in dimensions four and eight."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

THETA, U, V = (0, 1, 0, 0), (3, 0, 2, 0), (7, 0, 5, 0)


def multiply(x, y):
    z = [0] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[(i+j) % 4] += (1 if i+j < 4 else 2) * a * b
    return tuple(z)


def relative(x):
    a, b, c, d = x
    return a*a + 2*c*c - 4*b*d, 2*a*c - b*b - 2*d*d


def norm(x):
    p, q = relative(x)
    return p*p - 2*q*q


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def transpose(A):
    return tuple(zip(*A))


def mm(A, B):
    t = transpose(B)
    return tuple(tuple(dot(row, col) for col in t) for row in A)


def gram_test(D):
    g = [[sum(n*x[i]*x[j] for x, n in D.items()) for j in range(4)] for i in range(4)]
    assert g[0][0] - 2*g[2][2] == 1
    assert g[0][1] == 2*g[2][3]
    assert g[0][2] == g[1][1] == 2*g[3][3]
    assert g[0][3] == g[1][2] and g[1][3] == g[2][2]
    assert sum(n*norm(x) for x, n in D.items()) == 1
    return g


def scalar():
    P = Counter({
        U: 3, V: 2, multiply(THETA, U): 2, multiply(THETA, V): 2,
        (3, -3, 2, -2): 1, (3, 4, 2, 3): 1,
        (4, 0, 3, 0): 1, (7, 3, 5, 2): 1,
    })
    assert [norm(x) for x in P] == [1, 1, -2, -2, -1, -7, 4, 7]
    assert sum(n*norm(x) for x, n in P.items()) == 0
    D = P + P + Counter([U])
    print("Scalar Gram", gram_test(D))
    return D


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def matrix(x, S):
    M = transpose([multiply(x, e) for e in eye(4)])
    return tuple(tuple(w*a for w in s for a in row) for s in S for row in M)


def frame2():
    scalars = scalar()
    D = Counter(multiply(x, y) for x in scalars.elements() for y in scalars.elements())
    gram_test(D)
    u, v = multiply(U, U), multiply(U, V)
    assert norm(u) == 1 and u[1] == u[3] == 0
    D[u] -= 1
    assert all(n % 2 == 0 for n in D.values())
    P = Counter({(x, eye(2)): n//2 for x, n in D.items()})
    group = [((a, 0), (0, b)) for a, b in product((-1, 1), repeat=2)]
    group += [((0, a), (b, 0)) for a, b in product((-1, 1), repeat=2)]
    for S in group:
        for x in [u, v]:
            P[x, eye(2)] -= 1
            P[x, S] += 1
    assert min(P.values()) > 0
    assert P[u, eye(2)] and P[multiply(THETA, u), eye(2)]
    for C in group:
        assert mm(C, transpose(C)) == eye(2)
        assert Counter({(x, mm(mm(C, S), transpose(C))): n
                        for (x, S), n in P.items()}) == P
    assert mm(group[1], group[4]) != mm(group[4], group[1])
    assert sum(n*norm(x) for (x, _), n in P.items()) == 0
    full = P + P + Counter([(u, eye(2))])
    assert full.total() == 729
    return [(matrix(x, S), n) for (x, S), n in full.items()]


def half_hessian(x):
    # P = (x^t A x)^2 - 2 (x^t B x)^2 on two four-coordinate blocks.
    def apply(v):
        a, b, c, d, e, f, g, h = v
        return (a, -2*d, 2*c, -2*b, e, -2*h, 2*g, -2*f), (c, -b, a, -2*d, g, -f, e, -2*h)
    A, B = map(transpose, zip(*map(apply, eye(8))))
    p, q = apply(x)
    r, s = dot(x, p), dot(x, q)
    assert (r, s) == tuple(map(sum, zip(relative(x[:4]), relative(x[4:]))))
    return tuple(tuple(4*p[i]*p[j] + 2*r*A[i][j] - 8*q[i]*q[j] - 4*s*B[i][j]
                       for j in range(8)) for i in range(8))


def check():
    D = frame2()
    refs = eye(8) + tuple(tuple(a+b for a, b in zip(v, w))
                          for v, w in combinations(eye(8), 2))
    for x in refs:
        H = half_hessian(x)
        total = [[0]*8 for _ in range(8)]
        for M, n in D:
            term = mm(transpose(M), mm(H, M))
            for i, j in combinations_with_replacement(range(8), 2):
                total[i][j] += n*term[i][j]
        assert all(total[i][j] == H[i][j] for i, j in combinations_with_replacement(range(8), 2))
    print("729 indexed entries, 8 signed permutations, all 36 reference coefficients passed.")


if __name__ == "__main__":
    check()
