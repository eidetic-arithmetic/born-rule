"""Linear algebra for angular BFSS cluster thresholds."""
from itertools import combinations, permutations

import numpy as np


def centered(points, masses):
    return points-np.average(points, axis=0, weights=masses)


def subclusters(rng, partition):
    mass = np.array(list(map(sum, partition)))
    center = centered(rng.normal(size=(len(mass), 9)), mass)
    norm2 = mass@np.sum(center**2, axis=1)
    refined, weights = [], []
    for j, atoms in enumerate(partition):
        w = np.array(atoms)
        local = centered(rng.normal(size=(len(w), 9)), w)
        norm2 += w@np.sum(local**2, axis=1)
        refined.extend(center[j]+local)
        weights.extend(w)
    refined = np.array(refined)
    assert np.linalg.norm(np.array(weights)@refined) < 1.e-13
    assert np.isclose(np.array(weights)@np.sum(refined**2, axis=1), norm2)
    if len(mass) >= 3:
        edges = list(combinations(range(len(mass)), 2))
        order = sorted(edges, key=lambda ij: np.linalg.norm(center[ij[0]]-center[ij[1]]))
        for p in permutations(range(len(mass))):
            image = [tuple(sorted((p[i], p[j]))) for i, j in order]
            assert (image == order) == (list(p) == list(range(len(p))))
    return center


def transverse(rng, center):
    # One real component of one color pair. All pair blocks have this shape.
    d = center[1]-center[0]
    N = np.linalg.qr(d[:, None], mode="complete")[0][:, 1:]
    t = N@rng.normal(size=8)
    assert abs(d@t) < 1.e-13
    left = sum((d[i]*t[j]-d[j]*t[i])**2 for i, j in combinations(range(9), 2))
    assert np.isclose(left, (d@d)*(t@t))
    for R in (1., 21., 3000.):
        D = np.column_stack((R*d, N))
        assert np.isclose(abs(np.linalg.det(D)), R*np.linalg.norm(d))
        # At small internal displacement, the inverse differs linearly.
        U = np.column_stack((d, N))
        e = rng.normal(size=9)
        e *= .01*np.linalg.norm(d)/np.linalg.norm(e)
        T = np.column_stack((d+e, N))
        assert np.linalg.norm(np.linalg.inv(T)@T-np.eye(9)) < 1.e-13
        np.testing.assert_allclose(np.linalg.inv(T)-np.linalg.inv(U),
                                   -np.linalg.inv(T)@(T-U)@np.linalg.inv(U),
                                   atol=1.e-13)


if __name__ == "__main__":
    rng = np.random.default_rng(419)
    for _ in range(20):
        for partition in (((1, 1), (1,)), ((1,), (2, 1), (1, 2)),
                          ((1, 3, 1), (2,), (2, 2), (1,))):
            transverse(rng, subclusters(rng, partition))
    print("PASS center refinement, exchange, normal Jacobian and wedge coercivity")
