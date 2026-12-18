"""Rational certificate for dimension six, as detailed in ppt-six.md."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

angle = run_path(str(Path(__file__).with_name("ppt-angle.py")))
up, root, root_up = (angle[k] for k in ["up", "root", "root_up"])


def exp4(x):
    """An upper bound on exp(x), for 0 <= x <= 4."""
    assert 0 <= x <= 4
    term = val = Q(1)
    for i in range(1, 21):
        term *= x / i
        val += term
    return up(val + term / 4)


def weights(t):
    c1, c3, c5, c7 = [(t**k + t**(-k)) / 2 for k in [1, 3, 5, 7]]
    b = 16 / (c5 - c3)
    return (t, c1, (t - 1 / t) / 2, max(0, 8 - b * c3), b,
            max(8 / c3, 24 / c5, 48 / c7))


shifts = [weights(Q(k, 20)) for k in [48, 42, 38, 35, 54, 60, 70, 80, 32, 30, 28]]


def perp_bounds(u, y, loss, r, v, G):
    for t, c, b, a0, a1, a2 in shifts:
        if t**2 * v >= 1:
            continue
        f = 5 / (6 * c)
        total = 0
        for s in [t, 1 / t]:
            z = s**2 * v
            imag = ((c - f) * y + root_up(u / 2) * (s * r * (2 + r) + b * loss)) / 2
            val = (s * r)**2 + imag**2 + z**2 / (2 * (1 - z))
            if s == t:
                val += f * b * loss
            val = up(val)
            if val > 4:
                break
            total += exp4(val)
        else:
            E = Q(6**6, 5**5) * c**5 * (1 + r)**2 * total / 2
            yield min(a0 * G + a1 * E, a2 * E)


def balanced(lo, hi, ylo, yhi):
    if ylo**2 > 3 * hi:
        return True
    g = (6 - lo)**2
    k = 1 + g / 36
    delta = Q(2)
    for _ in range(4):
        a = (1 - delta / 6) * ylo**2
        floor = Q(5, 7) * (36 + 2 * a) + a**2 / 21
        if g < floor:
            return True
        delta = min(delta, up((g / 6 - root(k * floor - g)) / k))

    alpha = delta / 6
    x = root(1 - hi)
    loss = 1 - x
    r = up(loss / (1 + x))
    h = root(1 - hi / 2)
    v = up(max(r**2, (1 - h) / (1 + h)))
    if v >= 1:
        return False
    lhs = (27 * (2 - alpha)**2 - 72
           + 2 * alpha * (2 - alpha) * (18 - 6 * r))
    V = up(hi * (6 + hi) + hi**2 * (1 - lo / 2) / ((1 - hi) * x))
    b = min(4, Q(3, 2) * (2 - alpha)**2 - 2)
    Vstar = V * (1 - b * (1 - v)**3 / (4 * (1 + v)))
    lead = up(V / (1 - root_up(yhi**2 + loss**2) / 6))

    j = root(2 * (1 - hi))
    J1 = up(1 + 2 * hi / (j * (1 + j)))
    J2 = up(2 * J1 - 1 + 2 * hi**2 * (1 + 2 * j) / (j**3 * (1 + j)**2))
    W = delta**2 * (Q(739, 100) * J2 - 2 + Q(136, 1000))
    G = up(24 * (J1 - 1) / (1 - yhi / 6))
    return any(lhs > Vstar + W + 2 * alpha * (lead + perp)
               for perp in perp_bounds(hi, yhi, loss, r, v, G))


def verify(lo, hi, a, b, depth=0):
    if balanced(lo, hi, a, b):
        return 1, depth
    assert depth < 24, (lo, hi, a, b)
    if (hi - lo) * 10 >= b - a:
        mid = (hi + lo) / 2
        children = [(lo, mid, a, b), (mid, hi, a, b)]
    else:
        mid = (a + b) / 2
        children = [(lo, hi, a, mid), (lo, hi, mid, b)]
    (l, dl), (r, dr) = [verify(*c, depth + 1) for c in children]
    return l + r, max(dl, dr)


if __name__ == "__main__":
    print("unbalanced", [angle["verify"](256, 6, m, Q(0), Q(17, 18))
                         for m in [2, 4, 6]], flush=True)
    print("balanced", verify(Q(0), Q(17, 18), Q(0), Q(7, 4)))
