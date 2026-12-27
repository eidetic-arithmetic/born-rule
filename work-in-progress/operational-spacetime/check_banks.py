"""Exact checks on the first variation of route pools and the batch law."""
from fractions import Fraction as Q
from itertools import combinations, product

from check_cuts import ZERO, add, sub, det, positive

E = [(1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 1, 0), (1, 1, 0, 1)]


def scale(q, x):
    return tuple(q*z for z in x)


def pool(banks):
    """Input pairs of base interval and moving displacement."""
    q = [det(h) for h, _ in banks]
    assert min(q) > 0
    d = [det(add(h, x))-det(h)-det(x) for h, x in banks]
    aa, ab, bb = sum(t*t for t in q), sum(s*t for s, t in zip(q, d)), sum(u*u for u in d)
    return Q(aa*bb-ab*ab, 2*aa*aa)


def check_frame(k):
    # Congruence by diag(k,1) changes the square by k^2. Inputs need
    # not be integral in this new frame.
    e = [(k*k*a, b, k*x, k*y) for a, b, x, y in E]
    j = tuple(map(sum, zip(*e)))
    c = k*k
    assert det(j) == 6*c
    pairs = [add(e[0], v) for v in e[1:]]

    def space(x):
        return pool([(sub(j, v), x) for v in e])

    def five(x):
        return pool([(sub(j, v), x) for v in e]
                    + [(sub(j, e[0]), ZERO)])

    for x in product(range(-2, 3), repeat=4):
        time = pool([(j, x), (j, ZERO)])
        splits = sum(pool([(p, x), (sub(j, p), x)]) for p in pairs)
        assert c * (12*time-splits) == det(x)
        assert 36*space(x) == splits
        t = (five(j)+five(x)-five(sub(j, x)))/(2*five(j))
        assert t*t == 2*time
        assert Q(4, 5)*space(x)+Q(18, 25)*t*t == five(x)
        for sign in [1, -1]:
            for h in range(-4, 7):
                diff = h+sign*t
                assert positive(add(scale(h, j), scale(sign, x))) == \
                       (diff >= 0 and diff*diff >= 6*space(x))


def check_partition(b):
    theta = Q(1, 7)
    chi = Q(0)
    moment = Q(0)
    for signs in product([-1, 1], repeat=b):
        path = [x*y for x, y in zip(signs, signs[1:])]
        reconstructed = [1]
        for v in path:
            reconstructed.append(reconstructed[-1]*v)
        assert tuple(reconstructed) == scale(signs[0], signs)
        score = sum(x*y for x, y in combinations(signs, 2))
        k = signs.count(1)
        lr = ((1+theta)**k * (1-theta)**(b-k)
              + (1-theta)**k * (1+theta)**(b-k))/2
        chi += (lr-1)**2 / 2**b
        moment += lr * score / 2**b
    assert chi == ((1+theta**2)**b+(1-theta**2)**b)/2-1
    assert moment == b*(b-1)*theta**2/2


if __name__ == "__main__":
    for k in [1, 2, 3]:
        check_frame(k)
    for b in range(2, 11):
        check_partition(b)
    print("1,875 frame and event tests, both radar directions and batches through ten passed")
