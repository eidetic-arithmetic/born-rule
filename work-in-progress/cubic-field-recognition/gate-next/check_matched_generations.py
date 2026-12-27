"""Exact finite checks for matched-generations.md. Only Python stdlib is needed."""
from fractions import Fraction as F
from random import Random


def skew_example(rng, depth):
    # Three families of labelled leaves in a finite split experiment.
    # The relative branch weights are arbitrary. K(i,j) is a cyclic skew
    # form times the two leaf weights, and need not be zero at finite depth.
    fractions = (F(1, 2), F(1, 3), F(1, 6))
    rates = [F(1, 4), F(1, 3), F(5, 12)]
    step = F(1, 100)
    leaves = {(i, ()): F(1) for i in range(3)}
    k = ((0, 1, -1), (-1, 0, 1), (1, -1, 0))
    for m in range(1, depth+1):
        todo = [key for key in leaves if key[0] != 2]
        rng.shuffle(todo)
        for key in todo:
            i, word = key
            weight = leaves.pop(key)
            initial = rates[i]*weight
            for j in range(3):
                rates[j] += step*weight*k[i][j]
            assert min(rates) >= 0 and sum(rates) == 1
            for letter, part in enumerate(fractions):
                leaves[i, word+(letter,)] = weight*part
            assert initial == sum(rates[i]*leaves[i, word+(l,)] for l in range(3))
        assert rates[0] == F(1, 4)-m*step
        assert rates[1] == F(1, 3)+m*step
        r = F(2, 5)
        residuals = []
        for (i, word), w in leaves.items():
            if i == 0:
                assert leaves[1, word] == w
                residuals.append((rates[1]-r*rates[0])*w)
        assert sum(residuals)-(F(1, 3)-r*F(1, 4)) == m*(1+r)*step


def norm(v):
    return sum(abs(x) for x in v)


def stages(rng, n):
    # Rational model of the size argument, following a 1/3 daughter.
    # Cover ties, skipped bins, very small tails and zero readings.
    length = 1
    while 3**length < n:
        length += 1
    exponents = [0]+[rng.choice([0, 1, length, 2*length-1, 2*length,
                                 rng.randrange(1, 12*length)]) for _ in range(n-1)]
    q = [F(1, 3**e) for e in exponents]
    p = [F(rng.randrange(12)) for _ in q]
    p[0] += 1
    total_q, total_p = sum(q), sum(p)
    q, p = [x/total_q for x in q], [x/total_p for x in p]
    top = max(q)
    bins = sorted({e for e in exponents if e < 2*length}, reverse=True)
    tail = {i for i, e in enumerate(exponents) if e >= 2*length}
    assert sum(q[i] for i in tail) <= F(1, n)
    end = 3*length
    kept = {}
    splits = 0
    merge_cost = F()
    for level in bins:
        block = {i for i, e in enumerate(exponents) if e == level}
        a, b = (sum(q[i] for i in group) for group in (block, tail))
        u, v = (sum(p[i] for i in group) for group in (block, tail))
        for t in range(level, end):
            parent = top/3**t
            kept[t] = (parent/2, parent/6)
            assert sum(kept[t])+parent/3 == parent
            splits += 1
        end = level
        assert set(kept) == set(range(level, 3*length))
        bottom = top/3**(3*length)
        assert n*bottom <= a and (n+2*splits)*bottom <= 7*a
        f, avg = u/a, (u+v)/(a+b)
        cost = norm((f-avg)*q[i] for i in block)
        if tail:
            cost += norm((v/b-avg)*q[i] for i in tail)
        assert cost == 2*a/(a+b)*abs(v-f*b)
        merge_cost += cost
        tail |= block
    assert splits == 3*length and len(tail) == n
    assert merge_cost >= 0
    return splits


def rare_branch():
    # With a threshold 1-alpha, a modified operated sum can be any point
    # of [1-alpha,1]. For an untouched dominant, the same multiplier
    # applies at both ends, including when it is zero.
    for j in range(3, 15):
        alpha = F(1, 2**j)
        tail = alpha**2
        for u in (F(), alpha/2, alpha):
            for share in (F(), F(1, 7), F(1)):
                operated = 1-tail+share*tail
                after = 1-u+share*u
                assert 1-alpha <= after/operated <= 1/(1-alpha)
                assert (tail*share)*(u/tail) == share*u
        assert alpha-tail >= alpha/2


if __name__ == '__main__':
    rng = Random(1649)
    for _ in range(12):
        skew_example(rng, 5)
    trials = [stages(rng, n) for n in range(2, 72) for _ in range(5)]
    rare_branch()
    print(f"60 skew generations, {len(trials)} lists, {sum(trials)} splits and rare-branch endpoints passed.")
