#!/usr/bin/env python3
"""Exact ranks for II, electric contacts in the ordered form measurements.

Three external and five internal slots suffice. A missing row has
symmetric difference equal to the selected mask. In the exceptional
external pair case restore either type of missing row separately.
"""
from itertools import combinations

from check_exterior_forms import allowed, jacobi
from check_three_form import demand, rank


def retained(labels, mask, restore=None):
    pairs = combinations(labels, 2)
    for pair, row in zip(pairs, jacobi(labels), strict=True):
        left, right = pair
        if set(left) ^ set(right) != mask or pair == restore:
            yield row


def main():
    labels = allowed(8)
    full = 8 * len(labels)
    demand(full == 368, full)
    demand(rank(jacobi(labels), 17) == full, "full Jacobi")
    for ext in range(4):
        for inner in range(6):
            if ext + inner not in (2, 4, 6):
                continue
            mask = set(range(ext)) | set(range(3, 3 + inner))
            rows = list(retained(labels, mask))
            omitted = len(labels) * (len(labels) - 1) // 2 - len(rows)
            value = rank(rows, 17)
            demand(value == full - int(mask == {0, 1}), (ext, inner, value))
            print(f"Degrees {ext}+{inner}, omit {omitted}, rank {value}")
    for common in ((2, 3), (3, 4)):
        restored = ((0,) + common, (1,) + common)
        value = rank(retained(labels, {0, 1}, restored), 17)
        demand(value == full, (restored, value))
        print(f"Restoring {restored} gives rank {value}")


if __name__ == "__main__":
    main()
