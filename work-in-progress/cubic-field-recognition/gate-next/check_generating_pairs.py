"""Finite incidence certificates for the disjoint-split argument in generating-pairs.md."""

from fractions import Fraction as Q
from itertools import product
from random import Random

from check_active_pairings import gate, ONE, ZERO
from check_vector_extreme import scale


def combined(*terms):
    values = {}
    for k, row in terms:
        for symbol, coeff in row.items():
            values[symbol] = values.get(symbol, Q(0))+k*coeff
    return {s: x for s, x in values.items() if x}


def row(**kw):
    return kw


def certificate(outside, catalogue, rest):
    # Deviations of the already classified wires are +/- t (or +/- th).
    base = row(t=outside-catalogue)
    after = row(th=outside+2-catalogue)
    h = row(t=1, th=-3)
    z_before, z_after, h_after = [], [], []
    for i in range(rest):
        z, zh, tg, tgh = (prefix+str(i) for prefix in ("z", "zh", "tg", "tgh"))
        base[z], after[zh] = 1, 1
        z_before.append({z: 1, "t": 1, tg: -3})
        z_after.append({zh: 1, "th": 1, tgh: -3})
        h_after.append({tg: 1, tgh: -3})
    # Three times the later normalization minus the earlier one, corrected
    # by all the operated equations, leaves just 2t.
    result = combined((3, after), (-1, base),
                      *((1, r) for r in z_before), *((-3, r) for r in z_after),
                      *((3, r) for r in h_after),
                      (outside+2-catalogue-rest, h))
    assert result == {"t": 2}


def exceptional(x):
    a, b, c = x
    return (a-b+c) % 3


def exact_primes():
    representatives = [ZERO, ONE, (2, 0, 0)]
    for w in representatives[1:]:
        for order in ((w, ZERO), (ZERO, w)):
            assert all(exceptional(z) for z in gate(*order))
        for k in range(-24, 25):
            assert exceptional(scale(w, k))
    return len(representatives[1:])*49


def partner_checks():
    # Coordinates of G(z,u) at every residue field of degree one in this list.
    tests = 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 41):
        for t in range(p):
            if (t**3-t**2-1) % p == 0:
                for z in range(p):
                    assert any((t*z+u) % p and (z+t*u) % p and (z+u) % p
                               for u in range(1, p))
                    tests += 1
    # Eliminate the three t-readings in the two orders of h and g.
    before = row(z=1, t=-1, tg=3)
    after = row(zh=1, th=-1, tgh=3)
    h = row(t=1, th=-3)
    h_after = row(tg=1, tgh=-3)
    assert combined((3, after), (-1, before), (-1, h), (3, h_after)) == row(zh=3, z=-1)
    return tests


if __name__ == "__main__":
    cases = 0
    for a, b, n in product(range(3, 12), range(1, 12), range(13)):
        certificate(a, b, n)
        cases += 1
    rng = Random(20261227)
    for _ in range(12):
        certificate(rng.randrange(3, 10**8), rng.randrange(1, 10**8), rng.randrange(40, 200))
    print("normalization certificates", cases+12)
    print("unit multiples at the exceptional prime", exact_primes())
    print("partner tests", partner_checks())
