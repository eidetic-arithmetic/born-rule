"""Rational calculations for the response-free null experiments."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

from check_diamonds import (BIANCHI, FRAME, G, Q, RAYS, SCALAR, add, constant_curvature,
                            correction, det_mod, dot, g, mul, rank, ric, secant, sectional, sub)

BASIS = [e[1:] for e in FRAME[1:]]
DIRECTIONS = BASIS+[mul(-1, e) for e in BASIS]+[
    add(mul(Q(3, 5), x), mul(Q(4, 5), y)) for x, y in combinations(BASIS, 2)]
MATTER = list(combinations_with_replacement(range(4), 2))[1:]  # B00=0
FIRST = BIANCHI+(0,)*9


def spatial(u, x):
    t = dot(u[1:], x)
    return (t,)+add(x, mul(t/(u[0]+1), u[1:]))


def null(u, direction, volume=True):
    z = spatial(u, direction)
    k = add(u, z)
    assert g(z, z) == 1 and g(k, k) == 0
    r = mul(8, sectional(z, u))
    if volume:
        r = sub(r, mul(96, correction(u, u)))
    return r+tuple(-(1+(i != j))*k[i]*k[j] for i, j in MATTER)


def angular(velocities, differences=False, volume=True):
    rows = [FIRST]
    for u in velocities:
        sky = [null(u, x, volume) for x in DIRECTIONS]
        rows.extend([sub(y, sky[0]) for y in sky[1:]] if differences else sky)
    return rows


def diamond(velocities, i, a, j, b):
    x, y = mul(a, velocities[i]), mul(b, velocities[j])
    z = sub(y, x)
    assert z[0] > 0 and g(z, z) < 0
    return secant(x, y)+(0,)*9


# Number of observers, full (F) or angular differences only (D), groups
# of marked rays at successive levels. Use modular elimination on all rows.
TIMES = (1, 2, 5, 13, 30)
TESTS = [
    (2, "F", "02 1 23 3"), (2, "F", "023 13 23"),
    (2, "F", "01 24 34"), (2, "F", "01234 234"), (2, "F", "0125 345"),
    (2, "D", "0 1 23 2 3"), (2, "D", "012 13 23"),
    (2, "D", "01 23 4 4"), (2, "D", "0234 1234"),
    (3, "F", "0 1 2 3"), (3, "F", "013 23"),
    (3, "D", "012 3 3"), (3, "D", "0123 23"),
    (4, "F", "23 3"), (4, "D", "2 3 3"), (4, "D", "123 3"),
    (5, "F", ""), (5, "D", "0 0"),
]


def select(rows):
    """Greedily retain independent rows modulo 1009, in the supplied order."""
    pivots, accepted = [], []
    for v in rows:
        w = [Q(x).numerator*pow(Q(x).denominator, -1, 1009) % 1009 for x in v]
        for j, p in pivots:
            if w[j]:
                w = [(x-w[j]*y) % 1009 for x, y in zip(w, p)]
        if any(w):
            j = next(j for j, x in enumerate(w) if x)
            pivot = pow(w[j], -1, 1009)
            pivots.append((j, [x*pivot % 1009 for x in w]))
            accepted.append(v)
    return accepted


def schedules():
    @lru_cache(None)
    def row(i, a, j, b):
        return diamond(RAYS, i, a, j, b)

    sky = {}
    for letter, ranks in (("D", (8, 16, 22, 26, 28)), ("F", (9, 17, 23, 27, 29))):
        for m, wanted in enumerate(ranks, 1):
            selected = select(angular(RAYS[:m], letter == "D"))
            assert len(selected) == 1+wanted
            sky[m, letter] = selected
    for m, letter, groups in TESTS:
        points = [(int(i), t) for t, group in zip(TIMES, groups.split()) for i in group]
        extra = [row(i, a, j, b) for (i, a), (j, b) in combinations(points, 2) if a < b]
        selected = select(sky[m, letter]+extra)
        assert len(selected) == 30
        det = det_mod(selected)
        print(m, letter, groups, det)
        yield det


def masks():
    # Leading products and fourth-order matches with nonuniform efficiency
    # on exactly nine rays. The reference has row d_1-d_1=0.
    pmf = tuple(Q(i, 45) for i in range(1, 10))
    columns = [(Q(1, 2),)*9]
    for i in range(3):
        columns.append(tuple(Q(1, 2)+x[i]/Q(4) for x in DIRECTIONS))
    for i, j in list(combinations_with_replacement(range(3), 2))[:-1]:
        columns.append(tuple(Q(1, 2)+x[i]*x[j]/Q(4) for x in DIRECTIONS))
    assert rank(columns) == 9
    assert all(0 < x < 1 for row in columns for x in row)
    gram = [tuple(dot(pmf, tuple(x*y for x, y in zip(h, k))) for k in columns)
            for h in columns]
    assert rank(gram) == 9
    rows = []
    for h in columns:
        q = dot(pmf, h)
        rows.append(tuple(p*(x-q*q) for p, x in zip(pmf, h)))
    assert rank(rows) == 9

    def cap(t):
        return (1, 1-t, (1-t)*(1-2*t))

    for i, j in combinations(range(1, 11), 2):
        a, b = Q(i, 10), Q(j, 10)
        result = mul(1/(1-a/b), sub(cap(a), mul(a/b, cap(b))))
        assert result == (1, 1, 1-2*a*b)


def sign_checks():
    spaceform = constant_curvature()+(0,)*9
    for u in RAYS[:5]:
        assert dot(angular([u])[1], spaceform) == -4
        assert dot(angular([u], volume=False)[1], spaceform) == -8
        assert dot(diamond([u], 0, 1, 0, 2), spaceform) == Q(1, 2)
        for use_volume, ric_coefficient in [(False, Q(1, 36)), (True, Q(1, 90))]:
            mean = tuple(sum(column)/Q(6*48)
                         for column in zip(*angular([u], volume=use_volume)[1:7]))
            assert mean[:21] == sub(mul(ric_coefficient+Q(1, 36), ric(u, u)),
                                    mul(Q(1, 240) - Q(1, 144) if use_volume else 0, SCALAR))
            # On B=P+6Z, the P part from the null contraction has yet
            # to be included in the mean above.
            observed = []
            for i, j in MATTER:
                unit_entry = Q(1+(i != j))*u[i]*u[j]
                trace = G[i] if i == j else 0
                observed.append(-unit_entry/36-Q(trace, 144))
            assert mean[21:] == tuple(observed)


if __name__ == "__main__":
    masks()
    sign_checks()
    assert list(schedules()) == [473, 270, 698, 47, 527, 615, 412, 587, 154,
                                 801, 541, 987, 515, 235, 982, 222, 800, 800]
    print("All 18 schedules, nine unknown angular weights and 45 cap pairs")
