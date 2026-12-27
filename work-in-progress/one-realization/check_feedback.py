#!/usr/bin/env python3
"""Rational computations for recovering the raw gate from the scale response."""
from itertools import permutations, product
from fractions import Fraction as F

import sympy as s

X = s.Matrix([[0, 0, 2], [1, 0, 0], [0, 1, 0]])
Y = s.Matrix([[0, -1], [1, -1]])
assert X**3 == 2*s.eye(3) and Y**2+Y+s.eye(2) == s.zeros(2)
kron = s.kronecker_product
root, phase = kron(X, s.eye(2)), kron(s.eye(3), Y)


def gate(x):
    return [a*s.eye(x.rows)+b*x+c*x**2 for a, b, c in
            ((1, 1, 1), (30, 24, 19), (13, 10, 8))]


def split(x):
    return x+x+x[-1:]


def algebra(matrices):
    basis = [s.eye(matrices[0].rows)]
    for b in basis:
        for x in matrices:
            a = b*x
            if s.Matrix.hstack(*(t.vec() for t in basis+[a])).rank() > len(basis):
                basis.append(a)
    return len(basis)


def solve(g):
    n = g[0].rows
    assert algebra(g) == n
    # The rational kernel on actual ordered pairs, with no chosen embedding.
    eq = sum((kron(d.T, d.T) for d in split(g)), -s.eye(n*n))
    m = s.Matrix.hstack(*eq.nullspace())
    assert m.cols == 6
    acts = []
    for d in g:
        for pull in [kron(d.T, s.eye(n)), kron(s.eye(n), d.T)]:
            y, params = m.gauss_jordan_solve(pull*m)
            assert params.rows == 0
            acts.append(y)
    assert algebra(acts) == 6
    assert all(x*y == y*x for x, y in product(acts, repeat=2))
    print(f"{n} raw counters, pair kernel and generated action both of dimension 6.")
    return m


def graph():
    i = s.eye(6)
    plain = solve(gate(X))
    # Cube-root theta is marked at omega times its real root.
    th = root*phase
    bar_th = root*phase**2
    a, bar_a = gate(th)[0], gate(bar_th)[0]
    unit = a*(bar_th-i)
    assert unit*bar_a == a and unit.det() == 1
    new = [unit*d for d in gate(th)]
    twisted = solve(new)
    # Every conserved bilinear price is invariant under the third turn.
    assert kron(phase.T, phase.T)*twisted == twisted
    # On the original machine no primitive nontrivial order-three action
    # belongs to the cubic, as follows also from the field degree.
    assert plain.rows == 9

    # Matrix multiplication in the regular integral representation computes
    # all comparisons in the normal closure without a floating tolerance.
    labels = list(permutations(range(3), 2))
    roots = [root*phase**j for j in range(3)]
    op = [gate(r) for r in roots]
    matched = lambda a, b: sum((x*y for x, y in zip(split(a), split(b))), -i) == s.zeros(6)
    assert all(matched(op[j], op[k]) == (j != k) for j, k in product(range(3), repeat=2))
    def twist(j, k):
        return [op[j][0]*(roots[k]-i)*x for x in op[j]]
    edges = [(u, v) for u, v in product(labels, repeat=2) if matched(twist(*u), twist(*v))]
    assert edges == [(t, t[::-1]) for t in labels]
    print("All 9 original and 36 twisted slot pairs verified. Triangle and matching confirmed.")


def inventories(n, k0=2):
    # k is a unitary multiplicity, e a primitive incidence multiplicity.
    if n == 0:
        yield ()
    for k in range(k0, n+1):
        for e in range(1, n//k+1):
            for tail in inventories(n-k*e, k):
                yield ((k, e),)+tail


def rate_test():
    # Before ruling out passive slots, a slot may have size greater than c.
    # For c >= 7 the exponential cost is larger by induction.
    assert 4*2**(7-3) > 11*(7-2)
    allowed = set()
    for c in range(4, 7):
        for inv in inventories(c):
            for cost in range(2*2**(c-3), 11*(c-2)//2+1):
                ds = [(k*k-1, F(11*k, e*cost)-2) for k, e in inv]
                if min(r for _, r in ds) >= 0 or sum(m*r for m, r in ds) <= 0:
                    continue
                # Each orbit has >=2 slots. Even a single partly passive
                # active orbit would cost at least the following.
                assert cost < 2*2**(c+1-3)
                # No passive idempotent. Every slot now has n=c, t=1.
                d, rem = divmod(cost, 2**(c-3))
                if rem == 0 and d >= 3:
                    allowed.add((c, inv, d))
    assert allowed == {(5, ((2, 1), (3, 1)), 3)}
    print("All surviving active incidence patterns:", allowed)


if __name__ == "__main__":
    graph()
    rate_test()
