"""Exact polynomial witnesses for the possible and missing whole tick counts."""
from math import comb


def product(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    z = [1]
    for _ in range(n):
        z = product(z, a)
    return z


def consecutive():
    # Lattice polynomial from Dugué, as in Ercan, Example 6.1.
    a = [1, 2, -1, 3, 3]
    assert power(a, 2) == [1, 4, 2, 2, 19, 6, 3, 18, 9]
    assert power(a, 3) == [1, 6, 9, 5, 36, 60, 8, 81, 117, 27, 54, 81, 27]
    # Negative coefficient detected using only integer transform samples.
    # Take z=2^(-k) at the kth sample. Finite differences weight each
    # coefficient at index j by x^k(1-x)^l, x=2^(-j).
    def difference(k, l):
        return sum(c*2**((4-j)*(k+l))*(2**j-1)**l for j, c in enumerate(a))
    assert difference(10, 30) < 0
    assert difference(10, 30) == sum(
        (-1)**i*comb(30, i)*2**(4*(30-i))*sum(c*2**((4-j)*(10+i))
                                             for j, c in enumerate(a))
        for i in range(31))


def three_four():
    a = [3, 3, -3, 7, 3, 3]
    q = [1, -3, 11, -9, 16, -3, 18]
    u = [abs(x) for x in q]
    u[0] += 1
    assert [min(power(a, j)) for j in range(1, 6)][:2] == [-3, -9]
    assert all(min(power(a, j)) >= 0 for j in (3, 4, 5))
    assert [min(product(power(a, j), q)) for j in (3, 4, 5)] == [0, 54, -81]
    b = [1]+[0]*(3*21+18)
    for l, row in enumerate([q, power(u, 2), power(u, 3)], start=1):
        for i, x in enumerate(row):
            b[21*l+i] += x
    p = product(a, b)
    assert len(p) == 87
    for j in (1, 2, 5):
        pj = power(p, j)
        assert pj[26 if j == 5 else 2] == {1: -3, 2: -9, 5: -405}[j]
    assert all(min(power(p, j)) == 0 for j in (3, 4))
    assert sum(p) > 0
    # All j>=6 are obtained by starting at 6,7,8 and adding threes.
    assert [3*a+4*b for a, b in [(2, 0), (1, 1), (0, 2)]] == [6, 7, 8]


if __name__ == "__main__":
    consecutive()
    three_four()
    print("positive powers <2,3> and <3,4>, negative finite difference and gap 5 passed")
