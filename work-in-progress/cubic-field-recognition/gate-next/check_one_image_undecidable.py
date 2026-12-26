"""Exact checks for the five contacts and the marker basis in one-image-undecidable.md."""
from itertools import product
from check_odd_relations import O, alpha, delta, one, zero, markers, mul, total, scale

N = 13
E = (0, 1, 3, 9)
HITS = (*E, N)
COLS = tuple(i for i in range(N) if i not in E)


def unit(j):
    return tuple(int(k == j) for k in range(N))


def lin(a, u, b, v):
    return tuple(a*x + b*y for x, y in zip(u, v))


L = tuple(int(i in E[1:]) for i in range(N))
X = unit(1)
X_INV = tuple(int(i == N-1) - 5*int(i in (0, 2, 8)) for i in range(N))


def multiply(u, v, modulus):
    out = [0]*(2*N - 1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                out[i+j] += a*b
    for i in range(2*N-2, N-1, -1):
        for s in E:
            out[i-N+s] += (5 if s else 1)*out[i]
    return tuple(x % modulus for x in out[:N])


def power(k, modulus):
    u = X if k >= 0 else X_INV
    ans = unit(0)
    k = abs(k)
    while k:
        if k % 2:
            ans = multiply(ans, u, modulus)
        k //= 2
        u = multiply(u, u, modulus)
    return ans


def rank(columns, p):
    pivots = {}
    for v in columns:
        v = [v[i] % p for i in COLS]
        for i in range(len(v)):
            if v[i] == 0:
                continue
            if i in pivots:
                v = [(x-v[i]*y) % p for x, y in zip(v, pivots[i])]
            else:
                a = pow(v[i], -1, p)
                pivots[i] = [a*x % p for x in v]
                break
    return len(pivots)


def quotient_reduction(v, num, den, modulus):
    """Return den*v/num mod 5, ignoring the coordinates of W."""
    assert num
    divisor = 1
    while num % 5 == 0:
        num //= 5
        divisor *= 5
    assert modulus % (5*divisor) == 0
    assert all(v[i] % divisor == 0 for i in COLS)
    return tuple((v[i]//divisor)*den*pow(num, -1, 5) % 5
                 if i in COLS else 0 for i in range(N))


def contact_check():
    assert multiply(X, X_INV, 1000003) == unit(0)
    assert power(13, 1000003) == lin(1, unit(0), 5, L)
    assert len({(i-j) % 13 for i, j in product(E, repeat=2)}) == 13
    exact = {r-s: s for s in HITS for r in HITS if s != r}
    assert len(exact) == 20
    p = 1000000007
    for sign in (1, -1):
        step = X if sign == 1 else X_INV
        z = unit(0)
        for j in range(1, 501):
            z = multiply(step, z, p)
            images = [multiply(z, unit(i), p) for i in E]
            assert rank(images, p) == 4 - int(sign*j in exact)
    # Each listed source maps to the indicated monomial, in either direction.
    for k, s in exact.items():
        assert multiply(power(k, p), power(s, p), p) == power(s+k, p)
    assert 88 < 6**3 and 16 < 6**6  # alpha^2 > 6


def lifted_check():
    # All types of residue classes, including very high 5-adic valuations
    # of t, t-1 and t+1. For i=0,j!=0 reverse the ordered contact.
    modulus = 5**25
    L2 = multiply(L, L, 5)
    L3 = multiply(L2, L, 5)
    assert L3[7] == 3
    for c, k in product((-1, 1), (-1, 0, 1)):
        t = c*5**18+k
        base = power(13*t, modulus)
        for i, j in product(E[1:], E):
            if i == j:
                continue
            leading = multiply(unit(i), L if j else L2, 5)
            ordinary = [unit((i-j+s) % 13) for s in E if s != j]
            assert rank([*ordinary, leading], 5) == 4
            z = multiply(unit(i), base, modulus)
            if j:
                row = quotient_reduction(z, 5*t, 1, modulus)
            else:
                v = multiply(z, lin(1, unit(0), -5*t, L), modulus)
                row = quotient_reduction(v, -25*t*(t+1), 2, modulus)
            assert all(row[s] == leading[s] for s in COLS)

        cols = [quotient_reduction(multiply(unit(i), base, modulus), 5*t, 1,
                                   modulus) for i in E[1:]]
        # Double the corrected source to keep integer coefficients.
        v = multiply(base, lin(2, unit(0), -5*(t-1), L), modulus)
        row = quotient_reduction(v, -125*t*(t-1)*(t+1), 6, modulus)
        assert all(row[s] == L3[s] for s in COLS)
        assert rank([*cols, row], 5) == 4


def fifth_marker():
    e5 = mul(markers[1], markers[0])
    u = alpha*alpha + delta
    den = alpha*(one-u)
    num = delta*u - alpha*alpha
    coeff = (O(2)*alpha*den - O(2)*u*num, O(2)*alpha*den + num, num, -den)
    assert all(b != zero for b in coeff)
    assert total(scale(v, b) for v, b in zip(markers, coeff)) == scale(e5, den)
    assert coeff[1]*O(2)*alpha*delta == den*(O(2)*delta*delta + O(4)*delta + one)


if __name__ == '__main__':
    contact_check()
    lifted_check()
    fifth_marker()
    print('26 counters: 20 signed contacts, all leading ranks, high 5-adic '
          'valuations and the fifth marker passed')
