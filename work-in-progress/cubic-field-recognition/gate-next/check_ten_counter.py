"""Finite algebra checks for ten-counter-hyperplane.md, not an orbit cutoff."""
from fractions import Fraction as F
from itertools import combinations, permutations


def interpolation():
    # A sample comparison constant for the product of the two norm ratios.
    c = 7
    lam = F(1, 100)
    assert 3*lam*c/(1+lam) < 1/(4+lam)
    count = 0
    for n in range(4):
        for occupied in combinations(range(4), n):
            chosen = min(set(range(4))-set(occupied))
            f = [int(i == chosen) for i in range(4)]
            for i in range(4):
                lhs = (1+lam)*f[i]+sum(f[(i+j) % 4] for j in range(1, 4))
                assert lhs == 1+lam*f[i]
                if i in occupied:
                    assert lhs == 1
            count += 1

    # Two computations of the inverse at the same test value of lambda.
    u, coeff = [], []
    for n in range(256):
        a = u[n-1] if n else 0
        b = u[n-4] if n >= 4 else 0
        u.append((lam*a+b)/(1+lam) if n else F(1))
        coeff.append((u[n]-a)/(1+lam))
        assert 0 <= u[-1] <= 1
        assert abs(coeff[-1]) <= 1/(1+lam)
        assert (1+lam)*coeff[-1]+sum(coeff[-4:-1]) == int(n == 0)
    print(count, "residue patterns and", len(coeff), "inverse coefficients")


def algebra():
    from sympy import Matrix, diag, eye, symbols, zeros, cancel

    # Parametrize alpha + sqrt(delta) by b. The norm-one relation
    # makes the conjugate relative to the quadratic base 1/b.
    b, t = symbols("b t", nonzero=True)
    alpha = (b+1/b)/2
    d = (b-1/b)/2
    delta = d*d
    assert cancel(alpha**2-delta) == 1
    left = Matrix([[alpha, delta, 0, 0], [1, alpha, 0, 0],
                   [0, 0, alpha, delta], [0, 0, 1, alpha]])
    right = Matrix([[alpha, delta, 0, 0], [1, alpha, 0, 0],
                    [0, 0, alpha, -delta], [0, 0, -1, alpha]])
    shift = left**2*right
    h = diag(1, -delta, -delta, delta**2)
    assert (shift.T*h*shift-h).applyfunc(cancel) == zeros(4)
    vec = Matrix([[1, 0, 0, 1], [-1/d, 0, 0, 1/d],
                  [0, 1, 1, 0], [0, -1/d, 1/d, 0]])
    exponents = [-3, -1, 1, 3]
    assert (shift*vec-vec*diag(*(b**i for i in exponents))).applyfunc(cancel) == zeros(4)
    row = Matrix([[1]*4])
    assert all(cancel(x) != 0 for x in row*vec)
    shear = Matrix([0, 1, -1, 0])*row
    assert ((eye(4)+t*shear)*(eye(4)-t*shear)).expand() == eye(4)
    # Each nonidentity permutation loses at least two already
    # with three consecutive gaps of length one.
    losses = [sum(i*(e-f) for i, (e, f) in enumerate(zip(exponents, order)))
              for order in permutations(exponents)]
    assert sorted(losses)[:2] == [0, 2]
    print("norm, eigenvalues, shear and", len(losses), "permutation terms checked")


if __name__ == "__main__":
    interpolation()
    algebra()
