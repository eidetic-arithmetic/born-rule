"""First-shell Hessian and finite-lattice checks for Only Transverse Electric Drives.

Use python3 -B check_transverse_drives.py.  Masks denote ordered sets of
coordinate legs.  A generator is a signed partial permutation. We keep
its support because every edge we use has a single contributing term.
"""
from collections import defaultdict
from itertools import combinations

DIM = 10
AXES = [1 << i for i in range(DIM)]
FULL = (1 << DIM)-1
TRIPLES = [sum(legs) for legs in combinations(AXES, 3)]


def check_graph():
    vertices = [(i, a) for i in AXES for a in TRIPLES if not a & i]
    assert len(vertices) == 840
    matrix = {(i, a): {s: FULL ^ (s | i | a) for s in TRIPLES if not s & (i | a)}
              for i, a in vertices}
    edges = defaultdict(set)
    single = 0
    for u, v in combinations(vertices, 2):
        # The proof uses inputs whose triples avoid both momentum axes.
        # Other single-entry Hessians also exist and are unnecessary.
        if u[0] == v[0] or u[0] & v[1] or v[0] & u[1]:
            continue
        match = matrix[u].keys() & matrix[v].keys()
        if len(match) != 1:
            continue
        single += 1
        s = match.pop()
        i, j = u[0], v[0]
        a, b = matrix[u][s], matrix[v][s]
        assert a & j and b & i and not a & b
        # Each standing phase can independently be selected on input.
        for t in (0, 1):
            for w in (0, 1):
                edges[i, a, t].add((j, b, w))
                edges[j, b, w].add((i, a, t))
    assert single == 75600
    assert len(edges) == 1680 and all(len(row) == 90 for row in edges.values())
    visited = set()
    frontier = {next(iter(edges))}
    radius = 0
    while frontier:
        visited.update(frontier)
        frontier = set().union(*(edges[x] for x in frontier))-visited
        radius += bool(frontier)
    assert len(visited) == 1680
    print("First shell. 1680 vertices, 75600 distinct edges, distance from first at most", radius)


def check_unit_tests():
    tested = 0
    for i in AXES:
        triples = [t for t in TRIPLES if not t & i]
        assert len({tuple(bool(t & j) for j in AXES if j != i) for t in triples}) == 84
        for a, b in combinations(triples, 2):
            j = a & -a
            rest = FULL ^ (i | a | b)
            c = sum([l for l in AXES if l & rest][:3])
            assert c.bit_count() == 3 and not c & (i | a | b | j)
            tested += 1
    print("Second shell. Common partner for every pair of triples:", tested)


if __name__ == "__main__":
    check_graph()
    check_unit_tests()
