"""Finite, noncommuting checks of the measured-space and entropy identities."""

import numpy as np

rng = np.random.default_rng(801505)


def norm2(x):
    return np.vdot(x, x).real


def adj(x):
    return x.conj().T


def rand(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def check(d, k, L):
    energy = rng.uniform(0, 1.35, d)
    energy[0] = 0
    p = np.exp(-L * energy)
    p /= p.sum()
    matrices = rand((k, d, d)) / np.sqrt(d)
    # The count bound holds even for arbitrary maps.
    bins = np.floor(-np.log2(p)).astype(int)
    cost = captured = 0
    # Columns of the block matrix are the images of the input states.
    stack = np.hstack([u*p**.25 for u in matrices]) / np.sqrt(k)
    fourth = norm2(stack @ adj(stack))
    for h in np.unique(bins):
        ix = np.where(bins == h)[0]
        r = int(rng.integers(1, d+1))
        q, _ = np.linalg.qr(rand((d, r)))
        cost += r * p[ix].max()
        captured += sum(norm2(adj(q) @ (u[:, ix] * np.sqrt(p[ix])))
                        for u in matrices) / k
    assert captured**2 <= cost * fourth + 1e-11
    # Diagonalize in an unrelated output basis.
    densities = [x @ adj(x)/k for x in matrices.transpose(2, 1, 0)]
    D = sum(a*x for a, x in zip(p, densities))
    vals, vec = np.linalg.eigh(D)
    m = np.array([a*np.diag(adj(vec) @ x @ vec).real
                  for a, x in zip(p, densities)])
    assert np.allclose(m.sum(axis=0), vals)
    ratio = vals[None, :] / p[:, None]
    second = sum(norm2((adj(v) @ u)*np.sqrt(p))
                 for u in matrices for v in matrices) / k**2
    assert np.isclose((ratio*m).sum(), second)
    for x in np.exp(np.linspace(-15, 12, 63)):
        assert m[ratio <= x].sum() <= k*x + 1e-11
        price = sum(2.**(-h)*np.count_nonzero(vals >= x * 2.**(-h-1))
                    for h in np.unique(bins))
        assert price <= 4*m.sum()/x + 1e-11
    q = m.sum(axis=1)
    lhs = -vals @ np.log(vals) + q @ np.log(q)
    rhs = -(m*np.log(ratio)).sum() + q @ np.log(q/p)
    assert np.isclose(lhs, rhs)
    # Fourier selection on an integer spectrum, with two distinct strict heights.
    grid = np.arange(d)
    omega = grid[:, None]-grid
    selected = []
    for u, r in zip(matrices[:2], [1.1, .65]):
        support = (omega >= 1) & (omega <= 3)
        actual = (u*np.exp(-r*omega))
        integral = np.zeros_like(u)
        times = 2*np.pi*np.arange(2*d+1)/(2*d+1)
        for t in times:
            kernel = sum(np.exp((r+1j*t)*j) for j in (1, 2, 3))
            integral += kernel*actual*np.exp(-1j*omega*t)/len(times)
        assert np.allclose(integral, u*support, atol=1e-7)
        selected.append(u*support)
    left, right = selected
    ext = np.eye(3)
    assert np.allclose(np.kron(right, ext) @ np.kron(left, ext),
                       np.kron(right @ left, ext))


if __name__ == "__main__":
    for d in (5, 7, 9, 12):
        for k in (2, 3, 5):
            for L in (5, 10, 15, 20):
                check(d, k, L)
    print("48 weighted projections, entropy identities, two-jump and spectator checks passed")
