#!/usr/bin/env python3
"""Integer checks for the projected Pauli and metric vertices in II §§244–247.

Run python3 -B check_probe_rank.py. Use the real matrices from the contact
calculation. Slot zero is time. All four-form entries below use increasing
indices, and the bilinear matrix includes C on the left. The factors 1/sqrt(2)
on the two test spinors are restored by doubling the expected compression.
"""

from itertools import combinations
from math import prod

import numpy as np

from check_direct_contact import real_matrices, require


def main():
    gamma = real_matrices()
    gamma[0] = -gamma[0]  # Raised index, including on the Majorana matrix C.
    c = gamma[0]
    identity = np.eye(32, dtype=np.int64)

    def blade(indices):
        result = identity
        for i in indices:
            result = result @ gamma[i]
        return result

    four = list(combinations(range(11), 4))
    one = list(range(1, 11))
    four_matrices = np.stack([blade(i) for i in four])
    vector = np.stack([c @ gamma[i] for i in one])
    target = c @ four_matrices
    rows = np.concatenate((vector, target)).reshape(340, -1)
    require(np.array_equal(rows @ rows.T, 32 * np.eye(340, dtype=np.int64)),
            "Clifford trace orthogonality")

    # For a wall with normal slot 10 the reflected term carries an
    # additional gamma on the right. The whole direct span must miss it.
    crossed = (rows.reshape(340, 32, 32) @ gamma[10]).reshape(340, -1)
    require(not np.any(rows @ crossed.T), "direct and reflected spans")

    hits = np.zeros(330, dtype=int)
    seen = np.zeros(10, dtype=int)
    wall_hits = np.zeros_like(hits)
    wall_seen = np.zeros_like(seen)
    for y, z in combinations(range(3, 11), 2):
        a, b = gamma[y], gamma[z]
        require(np.array_equal(a.T @ a + b.T @ b, 2 * identity), "isometry")
        require(np.array_equal(a @ a - b @ b, 0 * identity), "gamma trace")

        def off_diagonal(block):
            # Omit the common factor 1/2. The reversed vector block is -block.
            return -a.T @ block @ b + b.T @ block @ a

        avoid = [n for n, i in enumerate(four) if y not in i and z not in i]
        hits[avoid] += 1
        six = c @ a @ four_matrices[avoid] @ b
        require(np.array_equal(off_diagonal(six), 2 * target[avoid]), (y, z, "six"))

        for n, indices in enumerate(four):
            if y in indices and z in indices:
                tail = tuple(i for i in indices if i not in (y, z))
                sign = prod(-1 if i > j else 1 for i in (y, z) for j in tail)
                two = sign * c @ blade(tail)
                require(np.array_equal(off_diagonal(two), 2 * target[n]), (y, z, indices))

        keep = np.array([int(i not in (y, z)) for i in one])
        seen += keep
        if z < 10:
            require(np.array_equal(gamma[10] @ a, -a @ gamma[10]), "wall Y")
            require(np.array_equal(gamma[10] @ b, -b @ gamma[10]), "wall Z")
            wall_hits[avoid] += 1
            wall_seen += keep
        actual = a.T @ vector @ a + b.T @ vector @ b
        require(np.array_equal(actual, 2 * keep[:, None, None] * vector), (y, z, "metric"))

    require((hits.min(), seen.min()) == (6, 21), "lower bounds")
    require((wall_hits.min(), wall_seen.min()) == (3, 15), "wall lower bounds")
    print("Direct and reflected spans orthogonal. Minimum wall coverage",
          wall_hits.min(), wall_seen.min())
    print("330 four-form and 10 spatial vector matrices, Gram = 32 I.")
    print("All 28 spectator pairs passed. Minimum coverage", hits.min(), seen.min())


if __name__ == "__main__":
    main()
