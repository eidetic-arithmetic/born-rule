#!/usr/bin/env python3
"""Ranks for three current insertions in the actual fifteen moving positions."""
from itertools import product
from sympy import Matrix, eye, I, diag, Rational, zeros
from check_one_signal import act, generators, PRIME, pivots


def current_products():
    # One family. The Pauli matrices and the family multiplicity factor out.
    # Reduction sends i to 5 as in the original rank-71 test.
    i = 5
    raw = [Matrix.hstack(*(Matrix(act(x, list(v))) for v in eye(15).columnspace()))
           for x in generators(i)]
    charges = [raw[-1][j, j]//i for j in range(15)]
    roles = [[j for j in range(15) if charges[j] == q] for q in (-4, 1, 6, 2, -3)]
    assert list(map(len, roles)) == [3, 6, 1, 3, 2]
    slots = [u for r in roles for u in product(r, repeat=2)]
    assert len(slots) == 59
    assert all(a[r, s] == 0 for r, s in product(range(15), repeat=2)
               if charges[r] != charges[s] for a in raw)
    def flat_product(indices):
        mat = raw[indices[0]]
        for k in indices[1:]:
            mat = mat*raw[k]
        return [int(mat[u, v]) % PRIME for u, v in slots]
    for k in range(1, 4):
        # Homogeneous lengths only.
        b, rows, det = pivots(flat_product(ix) for ix in product(range(12), repeat=k))
        print(f"Exactly {k} insertions give rank {len(b)} mod {PRIME}.")
        if k == 3:
            assert len(b) == 59
            assert det != 0
            print(f"Final pivot row {rows[-1]}, product of pivots {det}.")


def phase_pair():
    # Two noncollinear spin lines suffice to read the complex cross term.
    s = [eye(2), Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1)]
    u, v = Matrix([1+I, 2]), Matrix([1, 2-I])
    assert Matrix.hstack(u, v).det() != 0
    z = [(u.H*m*v)[0].expand().as_real_imag() for m in s]
    assert Matrix(z).rank() == 2
    x = Matrix.hstack(*(Matrix((a*u*v.H*b).reshape(4, 1)) for a, b in product(s, repeat=2)))
    assert x.rank() == 4
    # The null square test spans the trace-free hyperplane of symmetric tensors.
    directions = [Matrix([1, *(s*eye(3)[:, i])]) for s, i in product((-1, 1), range(3))]
    directions.extend([Matrix([1, *((3*eye(3)[:, i]+4*eye(3)[:, (i+1) % 3])*Rational(1, 5))])
                       for i in range(3)])
    eta = diag(1, -1, -1, -1)
    assert all((t.T*eta*t)[0] == 0 for t in directions)
    assert Matrix.hstack(*((t*t.T).reshape(16, 1) for t in directions)).rank() == 9
    print("Complex spin extraction and nine independent null squares verified.")


if __name__ == "__main__":
    current_products()
    phase_pair()
