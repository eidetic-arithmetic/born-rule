#!/usr/bin/env python3
"""Exact integer certificates for the sixteen-spinor, external-leg tests in II.

No optimization or numerical eigenvalues are used for verification.
Slots 012 are external, 34 wrapped, 56789 transverse.
"""
from itertools import combinations
from math import isqrt

from sympy import Matrix, eye


SHORT = "012 013 014 024 034 057 068 078 079 123 124 156 158 169 234 259 269 278 289".split()
SIX = "034 057 156 169 278 289".split()
FULL = ["".join(x) for x in combinations("0123456789", 3)
        if x[0] < "3" and sum(t >= "5" for t in x) % 2 == 0]


def integer_table(source):
    return Matrix([list(map(int, row.split())) for row in source.strip().splitlines()])


FOUR_TIMES_SHORT = integer_table("""
-2 1 2 -2 5 0 0 0 4 1 2 6 2 0 5 0 0 1 0
1 1 -2 1 0 0 0 -1 -4 -2 0 0 0 4 -7 0 0 -1 0
2 -2 0 0 0 -12 0 -4 -8 2 -2 -2 0 4 -8 -2 -2 -2 4
-2 -1 0 2 -1 14 0 4 0 -1 0 6 -2 -4 -1 -2 4 1 -4
0 0 0 -1 3 0 -2 -1 -2 -1 -2 6 -2 0 2 0 0 1 2
0 0 0 -4 -4 0 -2 2 4 0 -2 -4 -6 2 0 0 6 -6 0
1 0 -2 0 -6 -8 0 4 0 0 0 -8 -2 -6 2 2 0 0 0
0 1 2 0 5 2 4 -4 0 1 0 -6 6 8 1 2 -6 2 0
0 0 0 4 -2 4 0 0 6 0 4 2 4 -8 6 0 -2 4 -2
1 -2 0 1 -5 0 0 1 0 1 -2 -6 -2 -4 2 0 0 0 0
2 2 -2 0 -4 -2 0 0 4 -2 0 -10 0 0 4 4 -2 0 0
0 0 4 6 6 0 0 -6 2 0 2 2 8 2 0 2 -2 8 -2
-1 0 -2 -2 -2 12 0 2 4 0 2 8 -2 -4 4 -4 0 -4 0
-3 0 0 -4 0 2 0 8 -2 0 -2 2 -6 -2 0 0 6 -2 -2
-2 1 2 -1 2 0 2 1 6 2 4 0 4 0 3 0 0 0 -2
1 0 -2 0 0 -12 2 2 -10 0 -2 -6 0 0 -4 2 -4 2 2
2 0 -2 -2 0 6 0 -6 0 0 0 4 0 6 -2 -4 -4 -6 4
0 -1 -2 0 1 -6 -2 2 -10 -1 -2 8 -4 -2 -7 -2 2 0 2
0 0 4 2 2 0 -2 -4 6 0 0 -2 2 4 0 2 4 2 -2
""")

FOUR_THOUSAND_TIMES_STRICT = integer_table("""
-4111 2495 3152 -4025 9309 4076 864 1312 1616 1616 4984 4572 5216 4704 9208 -844 1208 3124 -744
2495 1481 -4992 2441 599 -3652 -1536 -2984 -2552 -3976 -2016 1008 -1116 892 -12672 184 -848 -2124 -124
3152 -4992 1412 -688 1696 -8212 840 -8372 -6564 1808 -3876 -3200 -236 4336 -10888 -1712 -784 -3040 3652
-4025 -1087 -688 3777 499 9508 -360 4744 -644 -456 936 8428 -1772 -6904 -4524 -3504 1096 3888 -2088
-1691 599 1696 499 3645 1776 -2776 452 -4796 -1848 -1220 7916 -900 2792 5664 1160 1684 3356 -260
1796 -628 248 -4820 -8176 -1828 -1504 2168 3616 -424 -5372 -1836 -4392 2516 2300 892 3788 -12020 -680
3348 -620 -3620 -2232 -12392 -7452 -664 6100 1620 672 -1344 -6376 -2516 -9164 3640 1804 936 -2396 -108
-136 2928 4948 624 10196 2168 6100 -4036 616 1672 2316 -11924 1660 11540 860 3316 -5716 1252 1604
-828 -176 -2156 4424 -5376 3616 -964 616 7088 936 5592 1412 4056 -10712 6412 -1296 -1364 7960 -1252
1616 -3976 1840 1584 -9908 -424 672 1672 936 2360 -2968 -5580 -4100 -5596 3464 660 -360 -1000 868
4984 3584 -3876 936 -11504 -5372 -1344 2316 5592 -2968 -2044 -9800 -3208 -2136 6204 6060 -1520 -3972 -820
-1340 504 3404 8428 7916 1148 268 -11924 1412 -216 3668 -468 8256 5212 -3344 932 312 12348 -2304
-2836 -60 -1940 -1772 -900 9920 -568 6440 4056 480 3268 8256 -1684 -6760 6116 -4032 -2612 -1992 1160
-3960 964 1000 -6904 2792 2516 804 11540 -4496 896 -1016 5212 -3128 -652 1912 -1248 4604 -3344 -1688
-2420 1896 1456 -4524 5664 2300 3640 860 6412 3464 6204 -3344 6116 1912 3544 -2004 -476 -232 -484
2380 184 -1712 -1836 1160 -9240 1804 3316 -9084 160 -1564 -5952 -2180 -968 -5072 2208 -1488 1664 1824
1952 -848 -784 708 1684 3788 -408 -5716 1464 -1352 -1308 1632 -2612 4604 -2208 -1488 -5852 -6608 4100
-832 -2124 -3040 -228 3356 -3956 -3632 1252 -11320 -2184 -2536 12348 -1324 -3344 -9572 -2912 3292 2808 328
456 -124 3652 3608 -260 -680 -1236 -9756 5028 -640 -1704 -2304 3864 7728 -1044 1824 4100 328 -2984
""")


def orbit(left, right):
    def types(triple):
        return "".join(sorted("0001122222"[int(x)] for x in triple))

    i, j, common = types(left), types(right), types(set(left) & set(right))
    if len(common) % 2 == 0:
        i, j = sorted((i, j))
    return i, j, common


def full_certificate():
    keys = sorted({orbit(i, j) for i in FULL for j in FULL})
    weights = [
        -25776, 8592, 154512, 8364, 3718, -16028, 7260, -7926, 4234,
        -162980, -30, -4167, -8592, 124, 79232, 37640, 12534, -16704,
        0, 15, -25068, 4008, -7308, 8708, -5316, -4708, 3720,
    ]
    assert len(keys) == len(weights) == 27
    values = dict(zip(keys, weights))
    return Matrix([[values[orbit(i, j)] for j in FULL] for i in FULL]) / 96000


def pieces(labels, certificate):
    n = len(labels)
    incidence = Matrix([[int(k in x) for x in labels] for k in "0123456789"])
    assert incidence.rank() == 10 and certificate.shape == (n, n)
    assert (incidence * certificate).is_zero_matrix and certificate.trace() == 1
    odd = certificate.multiply_elementwise(
        (incidence.T * incidence).applyfunc(lambda x: 1 - x % 2))
    assert odd == odd.T
    return incidence, odd


def positive_definite(matrix):
    # Bareiss elimination. The successive pivots are leading principal minors.
    assert matrix == matrix.T
    den, integers = matrix.to_DM().clear_denoms(convert=True)
    assert den.to_sympy() > 0
    a = [list(map(int, row)) for row in integers.to_list()]
    last = 1
    for k in range(len(a)):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j], rem = divmod(a[i][j] * pivot - a[i][k] * a[k][j], last)
                assert rem == 0
        last = pivot


def ceil_norm(q):
    return 1 + isqrt(int(q))


def strict(labels, certificate, t):
    incidence, odd = pieces(labels, certificate)
    n = len(labels)
    null = eye(n) - incidence.T * (incidence * incidence.T).inv() * incidence
    assert null * null == null and null * certificate == certificate
    positive_definite(odd + t * null - eye(n) / 1000)
    even = certificate - odd
    norms = (sum(abs(x) for x in even), sum(abs(x) for x in odd),
             sum(abs(x) for x in certificate), ceil_norm(sum(x*x for x in certificate)))
    print(n, "probes,", n-10, "relations, penalty", t, "absolute bounds", *norms)
    return norms


def main():
    assert len(FULL) == 40 and set(SIX) <= set(SHORT) <= set(FULL)
    incidence, odd = pieces(SHORT, FOUR_TIMES_SHORT / 4)
    b = Matrix([int(x in SIX) for x in SHORT])
    w = Matrix([2, 2, 2, 1, 1, 2, 2, 2, 2, 2])
    assert incidence * b == w and incidence * odd * incidence.T == w * w.T
    assert (sum(x*x for x in w) - sum(w)**2 / 9) / 2 == -1
    print("six-response square at unit electric normalization = -1")
    low = strict(SHORT, FOUR_THOUSAND_TIMES_STRICT / 4000, 80)
    high = strict(FULL, full_certificate(), 4)
    assert low[2] < 291 and low[3] <= 21
    assert high[2] < 115 and high[3] <= 7


if __name__ == "__main__":
    main()
