"""Exact finite checks for What Nonlinear Electric Response Determines.

Run python3 -B check_nonlinear_response.py.  Integer exterior signs are
computed from ordered index strings.  No finite-dimensional truncation
of the oscillator Fock space enters.
"""
from fractions import Fraction as Q
from itertools import combinations


def sign(*multi):
    legs = sum(multi, ())
    if len(set(legs)) != len(legs):
        return 0
    return (-1)**sum(i > j for k, i in enumerate(legs) for j in legs[k+1:])


def check_harmonics():
    # Strip the factor i|m| from each harmonic Hessian on one complex block.
    axes = set(range(9))
    triples = list(combinations(range(9), 3))
    assert len(triples) == 84
    edges = {u: set() for u in triples}
    projectors = {u: set() for u in triples}
    for s in triples:
        for u in triples:
            if set(u).intersection(s):
                continue
            v = tuple(sorted(axes.difference(u, s)))
            assert sign(u, s, v)*sign(v, s, u) == -1
            edges[u].add(v)
            projectors[u].add(s)
    assert len({tuple(sorted(row)) for row in projectors.values()}) == 84
    assert all(len(row) == 20 for row in projectors.values())
    # Every pair has a common neighbor, so a nonzero real invariant
    # line in one complex coordinate also sees i by an odd cycle.
    assert all(edges[u] & edges[v] for u, v in combinations(triples, 2))
    print("84 separate lines, degree 20, diameter two, each edge in a triangle.")


def check_bridge():
    axes = set(range(10))
    count = 0
    # For each pair of unit momenta and each possible harmonic output
    # check both cos^2 and sin^2 terms in X wedge dX with no sign guess.
    for i, j in combinations(range(10), 2):
        for s in combinations(sorted(axes.difference((i, j))), 3):
            for k in (i, j):
                rest = tuple(sorted(axes.difference((k,), s)))
                a, b = rest[:3], rest[3:]
                assert sign(a, (k,), a, s) == sign(b, (k,), b, s) == 0
                co = sign(a, (k,), b, s)
                si = -sign(b, (k,), a, s)
                assert co == si and abs(co) == 1
                # Choosing b's sign makes the two constant outputs coincide.
            count += 1
    assert count == 2520
    print("2520 shared harmonic choices for distinct first-shell axes.")


def check_pressure():
    triples = list(combinations(range(10), 3))
    assert len(triples) == 120
    for coeff in combinations(range(10), 4):
        surviving = [s for s in triples if sign(s, coeff)]
        assert len(surviving) == 20
        for i in range(10):
            assert sum(i in s for s in surviving) == 10*(i not in coeff)
    print("120 response channels, 210 four-form coefficients, multiplicities 20 and 10.")


def check_grading():
    # If ad_D has weights d, a weighted sum of iterated brackets with
    # D projects onto one desired homogeneous term. H is unavailable
    # so its interpolation polynomials must have zero constant term.
    for weights, wanted in (((-1, 1, 2), (-1, 2)),
                            ((-2, 0, 1, 2, 3, 4), (-2, 2, 4))):
        for w in wanted:
            poly = [Q(1)]
            for k in weights:
                if k == w:
                    continue
                product = [Q(0)]*(len(poly)+1)
                for a, v in enumerate(poly):
                    product[a] -= v*k/(w-k)
                    product[a+1] += v/(w-k)
                poly = product
            for x in weights:
                assert sum(c*x**a for a, c in enumerate(poly)) == int(x == w)
            if 0 in weights:
                assert poly[0] == 0
    print("Dilation isolates kinetic, quadratic and quartic terms without measuring H.")


if __name__ == "__main__":
    check_harmonics()
    check_bridge()
    check_pressure()
    check_grading()
