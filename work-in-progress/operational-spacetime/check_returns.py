"""Learn a return table from binary equality only. Python 3.10+, no packages."""
from collections import deque
from fractions import Fraction as Q
from itertools import product, permutations
from math import gcd, lcm


def compose(x, y):
    """Right action: first x, then y. Entries are (state, signed carry)."""
    return tuple((y[j][0], k + y[j][1]) for j, k in x)


def inverse(x):
    assert sorted(j for j, _ in x) == list(range(len(x)))
    t = [None] * len(x)
    for i, (j, k) in enumerate(x):
        t[j] = (i, -k)
    return tuple(t)


def evaluate(transitions, word):
    t = tuple((i, 0) for i in range(len(transitions[0])))
    for g in word:
        t = compose(t, transitions[g])
    return t


def power(x, n):
    if n < 0:
        return power(inverse(x), -n)
    y = tuple((i, 0) for i in range(len(x)))
    while n:
        if n % 2:
            y = compose(y, x)
        x = compose(x, x)
        n //= 2
    return y


def learn(m, h, equal):
    # Nothing below receives the underlying labels or the number of tags.
    price = [Q(1)]
    for x in range(1, m):
        hit = next((Q(j, i) for i in range(1, h+1) for j in range(1, h+1)
                    if equal((x,)*i, (0,)*j)), None)
        if hit is None:
            return None
        price.append(hit)
    r = price.index(max(price))
    price = [x/price[r] for x in price]
    reps, lengths = [()], [Q(0)]
    trans = [[] for _ in range(m)]
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for x in range(m):
            y = reps[i]+(x,)
            val = lengths[i]+price[x]
            for j, w in enumerate(reps):
                k = val-lengths[j]
                if k.denominator != 1:
                    continue
                k = int(k)
                if equal((r,)*max(-k, 0)+y, (r,)*max(k, 0)+w):
                    trans[x].append((j, k))
                    break
            else:
                if len(reps) >= h:
                    return None
                queue.append(len(reps))
                trans[x].append((len(reps), 0))
                reps.append(y)
                lengths.append(val)

    trans = tuple(map(tuple, trans))
    for t in trans:
        inverse(t)
    ball = {(0, 0)}
    for _ in range(h):
        ball |= {(t[i][0], n+t[i][1]) for i, n in ball for t in trans}
    if len(ball) >= (h+1)*(h+2)//2:
        return None
    # In pilot units the additive group contains 1.
    L = lcm(*(p.denominator for p in price))
    assert gcd(*(int(L*p) for p in price)) == 1

    def fiber(date):
        result = []
        for w, val in zip(reps, lengths):
            k = Q(date, L)-val
            if k.denominator == 1:
                result.append(compose(power(trans[r], int(k)), evaluate(trans, w)))
        return result

    kernel, lifts = fiber(0), fiber(1)
    assert len(kernel)*L == len(reps) and len(kernel) == len(lifts)
    table = [[kernel.index(compose(x, y)) for y in kernel] for x in kernel]
    z = lifts[0]
    action = [kernel.index(compose(compose(z, x), inverse(z))) for x in kernel]
    assert sorted(action) == list(range(len(kernel)))
    return trans, [int(L*p) for p in price], table, action


def crosscheck(sizes, value, h, expected, tag_count=None):
    m = len(sizes)
    calls = []

    def bit(x, y):
        calls.append(max(len(x), len(y)))
        return value(x) == value(y)

    result = learn(m, h, bit)
    assert max(calls, default=0) <= 2*h
    assert len(calls) <= 2*m*h*h
    assert (result is not None) == expected
    if result is None:
        return
    trans, date, table, _ = result
    assert date == sizes
    assert tag_count is None or len(table) == tag_count
    forward, reverse = {}, {}
    for n in range(6):
        for word in product(range(m), repeat=n):
            real, got = value(word), evaluate(trans, word)[0]
            assert forward.setdefault(real, got) == got
            assert reverse.setdefault(got, real) == real
    return result


def arithmetic():
    for a in range(1, 13):
        for b in range(1, 13):
            if gcd(a, b) != 1:
                continue
            sizes = [a, b]

            def value(w):
                return sum(sizes[x] for x in w)

            for h in sorted({1, max(a, b), max(1, max(a, b)-1)}):
                crosscheck(sizes, value, h, h >= max(a, b), 1)

    def independent(w):
        return (len(w), w.count(1))

    def dihedral(w):
        # Both letter squares agree, yet their two reflections generate
        # arbitrarily many labels at equal length.
        return len(w), sum((-1)**i*x for i, x in enumerate(w))

    for h in range(1, 17):
        crosscheck([1, 1], independent, h, False)
        crosscheck([1, 1], dihedral, h, False)
    print("Primitive duration pairs through 12 and two triangular obstructions passed.")


def finite_tags():
    def twisted(w):
        return len(w), sum((-1)**i*x for i, x in enumerate(w)) % 3

    _, _, _, action = crosscheck([1, 1], twisted, 9, True, 3)
    assert action == [0, 2, 1]

    tags = list(permutations(range(3)))

    def group(w):
        r = tags[0]
        for i in w:
            r = tuple(tags[i][j] for j in r)
        return len(w), r

    _, _, table, _ = crosscheck([1]*6, group, 13, True, 6)
    assert any(table[i][j] != table[j][i] for i in range(6) for j in range(6))
    print("Recovered the tick inversion on three tags and a noncommutative six-tag group.")


def excursions():
    # Outward edge 0, home edge 1, satellite loop 2, root loop 3.
    # Short letters U_1 and the three corresponding V's may repeat.
    letters = [(0, 1), (0, 1), (0, 1), (0, 2, 1), (3,)]
    labels = [(1, 0), (1, 1), (2, 1), (1, 2)]

    def hidden(path):
        date = tag = 0
        for e in path:
            d, t = labels[e]
            tag = (tag+(-1)**date*t) % 3
            date += d
        return date, tag

    def oracle(x, y):
        return hidden(sum((letters[i] for i in x), ())) == hidden(sum((letters[i] for i in y), ()))

    trans, dates, _, _ = learn(len(letters), 32, oracle)
    assert dates == [2, 2, 2, 4, 1]
    src = [0, 1, 1, 0]
    edges = [compose(inverse(trans[0]), trans[e+1]) if src[e] else trans[e+1]
             for e in range(4)]
    forward, reverse = {}, {}
    for i in range(6):
        for j in range(21):
            w = (3,)*i + (0,) + (2,)*j + (1,)
            real, got = hidden(w), evaluate(edges, w)[0]
            assert forward.setdefault(real, got) == got
            assert reverse.setdefault(got, real) == real
    print("Recovered non-root excursions with up to 20 satellite laps.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    arithmetic()
    finite_tags()
    excursions()
