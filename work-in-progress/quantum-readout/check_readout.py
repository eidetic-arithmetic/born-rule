"""Deterministic finite checks for One Game and a Detector.

Run here with leancap-run python3 -B check_readout.py --full.
Requires NumPy and SciPy. No finite check can certify a halting tail or
implement the missing boundary.
"""

import argparse
from fractions import Fraction as Q
from itertools import product

import numpy as np
from numpy.linalg import norm
from numpy.testing import assert_allclose
from scipy import sparse as sp
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import expm_multiply
from scipy.special import j0, j1, roots_legendre


def close(left, right, tol=1e-10):
    assert_allclose(left, right, rtol=tol, atol=tol)


def bonds():
    """Check exact rational plateaux, gaps and no-click layers."""
    a = Q(1, 2)
    v = Q(5, 7)
    extra = 1 / (1 - v) - 1 / (1 - a**2)
    spent = Q(0)
    profile = []
    for n in range(11):
        lower = extra * (1 - Q(1, 4**n))
        copies = (lower - spent) // a ** (2 * n)
        spent += copies * a ** (2 * n)
        assert 0 <= lower - spent < a ** (2 * n)
        profile += [a**n] * (1 + copies)
    total = Q(0)
    for j, x in enumerate(profile):
        total += x * x
        reading = 1 - 1 / total
        assert 1 - (1 - v) * total == total * (v - reading)
        if j:
            assert x / profile[j - 1] in (a, 1)
    for length in range(1, 9):
        for r in product((0.5, 1.0), repeat=length):
            r = np.array(r)
            f = np.r_[1.0, np.cumprod(r)]
            diagonal = np.r_[r, 0] + np.r_[0, 1 / r]
            eig, basis = eigh_tridiagonal(diagonal, -np.ones(length))
            close(eig[0], 0)
            assert eig[1] >= 2 / (length * (length + 1)) - 1e-12
            close(abs(basis[:, 0]), f / norm(f))
            layers = [np.eye(length + 1) for _ in range(2)]
            for i, ratio in enumerate(r):
                z = np.array([1, ratio])
                layers[i % 2][i:i+2, i:i+2] = np.outer(z, z) / (z @ z)
            even, odd = layers
            kernel = even @ odd @ even
            close(kernel @ f, f)
            p = np.linalg.eigvalsh(kernel)
            assert p[0] >= -1e-12 and p[-2] < 1 - 1e-10
            close(p[-1], 1)
    print(f"Chain: 510 short strings, gap and no-click tests. Plateau bias {float(reading):.9f}")


def difference_walk():
    """Compare the two-site interference term against a finite Fourier sum."""
    x = np.linspace(0, 40, 513)
    theta = 2 * np.pi * np.arange(256) / 256
    phase = np.exp(-1j * np.outer(x, np.cos(theta)))
    diagonal = phase.mean(axis=1)
    nearest = (phase * np.exp(1j * theta)).mean(axis=1)
    kernel = j0(x)**2 + j1(x)**2
    close(abs(diagonal)**2 + abs(nearest)**2, kernel)
    assert np.all(np.diff(kernel) < 0)
    print("Difference walk: 513 two-site return amplitudes and monotonicity checked")


def strings():
    """Green matrix, zero-mode complement, lifted diagonal and Hilbert cuts."""
    rng = np.random.default_rng(497)
    for count in (3, 5, 18, 32):
        h = np.r_[1, 0.1 / np.arange(1, count)]
        r = rng.uniform(0.1, 1, count)
        dif = np.eye(count) - np.eye(count, k=1)
        weighted = dif / h[None, :] / np.sqrt(r[:, None])
        b = np.triu(np.ones((count, count))) * h[:, None]
        green = (b * r[None, :]) @ b.T
        energy = weighted.T @ weighted
        close(energy @ green, np.eye(count), 2e-9)
        p = np.eye(count) - np.outer(h, h) / (h @ h)
        free = weighted[:-1].T @ weighted[:-1]
        close(free @ p @ green @ p, p, 2e-9)
        lifted = h * (1 - np.r_[0, np.cumsum(r[:-1])] / r.sum())
        close(energy @ lifted, np.eye(count)[0] / r.sum(), 2e-9)
        # Noncommuting increasing contractions from partial row sums.
        dim = 4
        factors = rng.standard_normal((count, dim))
        factors /= norm(factors, 2)
        resolvents = np.cumsum(np.einsum("ij,ik->ijk", factors, factors), axis=0)
        labels = np.arange(count)
        d = abs(labels[:, None] - labels[None, :])
        gamma = np.where(d % 2 == 1, 1 / np.maximum(1, d), 0)
        cross = gamma[:, :, None, None] * (resolvents[None, :] - resolvents[:, None])
        cross = cross.transpose(0, 2, 1, 3).reshape(count*dim, count*dim)
        assert norm(cross, 2) < 6
    print("Strings: both inverse formulas, static lift and ordered commutators checked")


def two_site():
    """The omitted resistance is tested against a two-coordinate anchor."""
    rho, coupling = 8.0, 1.5
    first = 1 / (rho * coupling)
    delta_max = (rho - 1 / rho) * coupling
    trials = 0
    ratios = []
    for count in (2, 3, 5, 9):
        root_mass = np.r_[1., rho, .0001 / np.arange(1, count-1)]
        b = np.triu(np.broadcast_to(root_mass[:, None], (count, count)))
        w = np.r_[rho * coupling, -coupling, np.zeros(count-2)]
        for delta in np.linspace(.5, 5, 10):
            total = 1 / (rho**2 * (delta_max - delta))
            r = np.r_[first, np.full(count-1, total / (count-1))]
            green = (b * r) @ b.T
            close(green @ w, np.eye(count)[0])
            inverse_levels, vectors = np.linalg.eigh(green)
            assert inverse_levels.min() > 0
            energy = 1 / inverse_levels
            scale = (vectors.T @ w) * (vectors.T @ root_mass)
            freq = np.hypot(coupling, delta/2)
            df = delta / (4 * freq * rho**2 * total**2)
            for time in (.98, 1., 1.02):
                anchor = 1 - (coupling * np.sin(time * freq) / freq)**2
                slope = 2 * coupling**2 * np.sin(time * freq) / freq**3 * (
                    np.sin(time * freq) - time * freq * np.cos(time * freq)) * df
                amp = (vectors[0]**2) @ np.exp(-1j * time * energy)
                close(abs(amp)**2, anchor, 2e-7)
                kernel = time * np.sinc(time * (energy[:, None] - energy) / (2*np.pi))
                kernel = kernel * np.exp(-.5j * time * (energy[:, None] + energy))
                derivative = 1j * scale @ kernel @ scale
                prob_slope = 2 * np.real(amp.conjugate() * derivative)
                ratios.append(prob_slope / slope)
                assert slope > 0 and abs(prob_slope / slope - 1.) < .0001
                trials += 1
    print(f"Half-line: {trials} chain and time combinations, "
          f"largest relative slope error {max(abs(np.array(ratios)-1)):.3g}")


def heat_order():
    """Check the two-by-two minor inequality, its sign and normalization."""
    rng = np.random.default_rng(582)
    grids = 0
    for size in range(2, 10):
        mass = rng.uniform(.6, 1.3, size)
        edges = rng.uniform(.7, 1.8, size)
        d = np.diag(1/mass) - np.diag(1/mass[1:], 1)
        a = d.T @ np.diag(1/edges) @ d
        direction = a @ mass
        close(direction[:-1], 0)
        levels, eig = np.linalg.eigh(a)
        assert levels[0] > 0
        for beta in (.2, .8, 2., 6.):
            def heat(t):
                return (eig * np.exp(-t*levels)) @ eig.T

            h = heat(beta)
            z = np.trace(h)
            g = direction @ h @ direction
            points, weights = roots_legendre(36)
            numerator = 0
            for node, weight in zip(points, weights):
                s = (1 + node) * beta/2
                left, right = heat(s), heat(beta-s)
                product_matrix = left * right
                close(product_matrix.sum(axis=1), h.diagonal())
                lower = np.outer(product_matrix[:, -1], product_matrix[0])
                assert (lower - product_matrix[0, -1]*product_matrix).min() > -1e-13
                term = (left[0] @ direction) * (right[0] @ direction)
                assert z * term <= h[0, 0] * g + 1e-12
                numerator += beta/2 * weight * term
                grids += 1
            derivative = (numerator * z - h[0, 0] * beta * g)/z**2
            assert derivative < 0
            def reading(step):
                e, u = np.linalg.eigh(a + np.outer(d[-1], d[-1]) * (
                    1/(edges[-1]+step) - 1/edges[-1]))
                return u[0]**2 @ np.exp(-beta*e) / np.exp(-beta*e).sum()
            close(derivative, (reading(1e-5)-reading(-1e-5))/2e-5, 3e-9)
    print(f"Heat: {grids} kernel inequalities and 32 normalized derivatives checked")


def block_error(matrix):
    return np.max(abs(matrix.data), initial=0)


def search_packet(m, changes, width):
    """Simulate the finite ideal graph, without diagonalizing the gates.

    The simulation uses all five auxiliary sites per matched pair. Neither
    the initialization nor the output clock routes a precomputed answer.
    """
    assert 0 <= changes < 2**m
    work = 2 ** (m + 1)
    ident = sp.eye(work, format="csr")
    had = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    gates = []
    phases = []
    for step in range(m):
        gate = sp.csr_matrix([[1.]])
        for bit in range(m + 1):
            factor = had if bit in (step, m) else np.eye(2)
            gate = sp.kron(gate, factor, format="csr")
        gates.append(gate)
        place = m - step
        signs = []
        for label in range(work):
            prefix = label >> (place + 1)
            threshold = (2 * prefix + 1) << (place - 1)
            negative = bool((label >> place) & 1) and changes >= threshold
            signs.append(-1 if negative else 1)
        phases.append(np.array(signs))
    # Even edges form the matching. Intervening edges change basis.
    start = 3 * width + 24
    start += start % 2
    length = 2 * start + 2 * m
    gates = [ident] + gates + [ident]
    wires = {}
    for d in range(m + 1):
        wires[start - 1 + 2*d] = gates[d+1] @ gates[d]
    signs = np.ones((length // 2, work), dtype=int)
    for d, phase in enumerate(phases):
        signs[start//2 + d] = phase
    query = (signs.ravel() < 0).astype(int)
    pairs = len(query)
    n = length * work
    odd_wires = sp.block_diag([wires.get(i, ident) for i in range(1, length-1, 2)],
                              format="coo")
    col = (2*(odd_wires.col // work) + 1)*work + odd_wires.col % work
    row = (2*(odd_wires.row // work) + 2)*work + odd_wires.row % work
    a = sp.csr_matrix((odd_wires.data, (row, col)), shape=(n, n))
    a = a + a.T
    p = (2*(np.arange(pairs) // work))*work + np.arange(pairs) % work
    q = p + work
    edge = sp.csr_matrix((signs.ravel(), (q, p)), shape=(n, n))
    clock = a + edge + edge.T
    columns = np.arange(5*pairs)
    rows = np.r_[np.repeat(p, 5), np.repeat(q, 5)]
    coeff = np.r_[np.tile([1, 1, 2, 1, 2], pairs), np.tile([-1, 1, 2, 1, 2], pairs)]
    b = sp.csr_matrix((coeff, (rows, np.tile(columns, 2))), shape=(n, 5*pairs))
    d = np.array([[2., 10, 10, -5, -5], [-2., 5, 5, -10, -10]])[query].ravel()
    g = 1.5
    assert block_error(a - b @ sp.diags(1/d) @ b.T - clock) < 1e-12
    assert block_error(b @ sp.diags(d**-2) @ b.T - (g-1)*sp.eye(n)) < 1e-12
    rel = sp.bmat([[a, b], [b.T, sp.diags(d)]], format="csr")
    assert np.max(abs(rel).sum(axis=1)) < 32
    center = width + 6
    travel = length - 1 - 2*center
    duration = g * travel / 2
    source = np.zeros(n, dtype=complex)
    j = np.arange(length)
    source[::work] = (-1j)**j * np.maximum(1 - ((j-center)/width)**2, 0)**4
    lift = np.r_[source, -(b.T @ source)/d - (b.T @ (clock @ source))/(g*d**2)]
    lift /= norm(lift)
    result = expm_multiply((-1j * duration) * rel, lift, traceA=-1j * duration * d.sum())
    close(norm(result), 1, 1e-8)
    label = 2 * changes  # Spare bit is the least significant bit.
    register = np.r_[np.arange(n) % work, np.repeat(p % work, 5)]
    readout = np.r_[np.arange(n) // work, np.repeat(p // work, 5)]
    correct = (register == label) & (readout > start + 2*m)
    prob = norm(result[correct])**2
    print(f"Search: {m} bits, index {changes}, width {width}, "
          f"{len(result)} coordinates, full answer in output pad {prob:.8f}")
    assert prob > 0.9


def car_and_speed():
    """Compress the even detector effect to all states of a background mode."""
    z = np.diag([1., -1.])
    a = np.array([[0., 1.], [0., 0.]])
    eye = np.eye(2)
    modes = [np.kron(np.kron(a, eye), eye), np.kron(np.kron(z, a), eye),
             np.kron(np.kron(z, z), a)]
    background, injected, reference = modes
    bell = np.array([0., 1., 1., 0.]) / np.sqrt(2)
    embed = np.kron(eye, bell[:, None])
    points, weights = roots_legendre(160)
    k = 2048
    width = 1 / 16
    norm2 = width * (weights @ np.exp(-2 / (1 - points**2)))
    readings = []
    for theta in np.linspace(-np.pi + 0.1, -0.1, 21):
        delta = theta / k
        half = width + delta / 2
        t = points * half - delta / 2
        g = lambda x: np.exp(-1 / (1 - (x/width)**2))
        alpha = half * (weights @ (g(t) * g(t+delta))) * np.exp(1j * theta) / norm2
        detector = alpha * injected + np.sqrt(1 - abs(alpha)**2) * background
        product_op = detector.conj().T @ reference
        effect = (np.eye(8) + product_op + product_op.conj().T) / 2
        probability = (1 + alpha.real) / 2
        close(embed.T @ effect @ embed, probability * eye)
        readings.append(probability)
    assert np.all(np.diff(readings) > 0)
    # The speed perturbation has the same integrated delay at every scale.
    sup = []
    for n in [8, 16, 32, 64]:
        b = 2.0**(-n)
        y = np.geomspace(1e-25, 1, 5000)
        baseline = 1 + 1 / (y * (4 - np.log(y))**2)
        bump = b / ((y*y + b*b) * np.arctan(1/b))
        sup.append(np.max(1 / baseline - 1 / (baseline + 0.02 * bump)))
        # Integrate over log y to resolve the narrowing reciprocal peak.
        from scipy.integrate import quad
        area, _ = quad(lambda x: b*np.exp(x) / (np.exp(2*x) + b*b),
                       -100, 0, points=[np.log(b)], epsabs=1e-13, epsrel=1e-13)
        close(area / np.arctan(1/b), 1)
    assert np.all(np.diff(sup) < 0) and sup[-1] < 1e-10
    print(f"CAR: 21 scalar effects, range [{readings[0]:.6f}, {readings[-1]:.6f}]. "
          f"Fixed extra delay 0.02, final sampled speed error {sup[-1]:.2e}")


def scalar_packet():
    """Independently evolve a Dirichlet sine series and summed full-line images."""
    from scipy.fft import dst, fft, fftfreq, ifft

    n = 8192
    t = 1 / 8192
    k = 5 / (8*t)
    readings = []
    for length in np.linspace(0.975, 1.025, 9):
        step = length / n
        grid = np.arange(1, n) * step
        packet = np.zeros(n-1, complex)
        interior = abs(grid - 0.25) < 1/16
        x = grid[interior]
        packet[interior] = np.exp(1j*k*x - 1 / (1 - (16*(x-0.25))**2))
        packet /= norm(packet)
        energies = (np.pi * np.arange(1, n) / length)**2
        coeff = dst(packet, type=1, norm="ortho")
        evolved = dst(coeff * np.exp(-1j*t*energies), type=1, norm="ortho")
        # Whole-line propagation in a much larger periodic box.
        full = np.zeros(12*n, complex)
        full[1:n] = packet
        phase = np.exp(-1j*t*(2*np.pi*fftfreq(len(full), step))**2)
        image = ifft(fft(full)*phase).reshape(6, 2*n).sum(axis=0)
        close(evolved, image[1:n]-image[:n:-1], 1e-9)
        close(norm(evolved), 1)
        readings.append(norm(evolved[(grid >= 0.5) & (grid <= 0.75)])**2)
    assert np.all(np.diff(readings) > 0)
    assert readings[0] < 0.03 and readings[-1] > 0.97
    print(f"Scalar: nine Dirichlet and image propagations agree, "
          f"range [{readings[0]:.6f}, {readings[-1]:.6f}]")


def projections():
    """Test the two-projection angle, erasure pulses and a trace commutator."""
    from scipy.linalg import expm

    eye = np.eye(2)
    p = np.diag([1., 0.])
    for z in [0., 0.125, 0.37, 0.5, 0.998, 1.]:
        v = np.sqrt([z, 1-z])
        q = np.outer(v, v)
        close(p @ q @ p + (eye-p) @ (eye-q) @ (eye-p), z*eye)
        pointer = np.zeros((6, 6))
        for j, cell in enumerate((eye-q, q)):
            d = np.eye(3)[0] - np.eye(3)[1+j]
            pointer += np.kron(cell, np.outer(d, d))
        for u in (np.pi/4, 1.3, np.pi/2, 2.2):
            dilation = expm(-1j*u*pointer)
            close(dilation[::3, ::3], np.exp(-1j*u) * np.cos(u) * eye)
            for j, cell in enumerate((eye-q, q)):
                close(dilation[1+j::3, ::3], 1j*np.exp(-1j*u) * np.sin(u) * cell)
    # Traceless diagonal sorted by the sign of the running sum.
    for count in range(2, 41):
        diagonal = np.sin(17*np.arange(count))
        diagonal -= diagonal.mean()
        remaining = list(diagonal)
        ordered = []
        while remaining:
            y = min(remaining) if sum(ordered) > 0 else max(remaining)
            remaining.remove(y)
            ordered.append(y)
        start = np.argmin(np.r_[0., np.cumsum(ordered)])
        y = np.roll(ordered, -start)
        weights = np.maximum(0, y.cumsum()[:-1])
        shift = np.diag(np.sqrt(weights), -1)
        close(shift.T @ shift - shift @ shift.T, np.diag(y))
        assert weights.max() <= 4 + 1e-12
    print("Algebra: angles, heralded pointers and 39 self-commutators checked")


def address_tree(depth):
    """Use permutations and diagonal variables on every basis vector."""
    dimension = 8 * 4**depth
    all_ids = np.arange(dimension)
    positions = 2**(depth+1)-1
    digits = np.random.default_rng(308).integers(2, size=positions)
    digits[2**depth-2] = 1
    digits[2**depth-1:] = 0
    tails = np.zeros(positions+1)
    for n in reversed(range(positions)):
        tails[n] = (digits[n] + tails[n+1])/8
    successor = all_ids.copy()
    quarter = all_ids.copy()
    select = np.zeros(dimension, bool)
    last = np.zeros(dimension, bool)
    addr = np.full(dimension, positions)
    root = all_ids[:dimension//2]
    cursor = 0
    layers = []
    for m in range(depth+1):
        count = 2**m
        size = dimension // (2*4**m)
        layer = all_ids[cursor:cursor+size*count].reshape(count, size)
        layers.append(layer)
        cursor += size*count
        successor[layer] = np.roll(layer, -1, axis=0)
        quarter[layer] = np.roll(layer, -size//4, axis=1)
        select[layer[:, :size//4]] = True
        addr[layer] = np.arange(count-1, 2*count-1)[:, None]
        last[layer[-1]] = True
    rem = all_ids[cursor:]
    quarter[rem] = np.roll(rem, -len(rem)//4)
    select[rem[:len(rem)//4]] = True
    assert select.sum()*4 == dimension
    assert np.all(successor[root] == root)
    assert np.all(quarter[successor] == successor[quarter])
    assert np.all(addr[quarter] == addr)
    d = tails[addr]
    q = np.r_[digits, 0][addr]
    next_value = 8*d - q
    assert next_value.min() >= -1e-14 and next_value.max() < 1/7 + 1e-14
    transport = []
    safe = all_ids < layers[-1][0, 0]
    for child in (0, 1):
        w = np.full(dimension, -1)
        for row, children in zip(layers, layers[1:]):
            w[row[:, :row.shape[1]//4]] = children[child::2]
        w[select & ~safe] = np.array_split(rem, 2)[child]
        w[~select] = np.setdiff1d(all_ids, w[select])
        assert np.array_equal(np.sort(w), all_ids)
        transport.append(w)
    left, right = transport
    assert np.all(np.sort(np.r_[left[select], right[select], root]) == all_ids)
    assert np.all((d != 0) == safe)
    middle = ~last
    edge = select & last
    src = (d != 0) & select  # The rightmost D gates just the two discrete rules.
    close(d[successor[middle]], next_value[middle])
    close(d[left[successor[edge]]], next_value[edge])
    assert np.all(successor[left[src]] == right[src])
    assert np.all(successor[right[src]] == left[successor[src]])
    assert not last[left[src]].any()
    assert np.all(last[right[src]] == last[src])
    close(np.mean(~safe), 2.0**(-depth))
    # Test every digit and every internal root coordinate, correcting the
    # measured quarter before each transfer.
    for target in range(positions):
        v = root.copy()
        for child in bin(target+1)[3:]:
            for _ in range(3):
                v = np.where(select[v], v, quarter[v])
            assert select[v].all()
            v = transport[int(child)][v]
        assert np.all(addr[v] == target) and np.all(q[v] == digits[target])
        m = (target+1).bit_length()-1
        close(np.mean(addr == target), 2.0**(-2*m-1))
    print(f"Tree: {dimension} coordinates, {positions} addresses, "
          "all transport equations hold including the terminal row")


def switches():
    """Exact tail rotations, two boundary models, and three-arm discrimination."""
    a, b, delta = Q(3, 5), Q(4, 5), Q(1, 1000)
    lowest = 1.0
    count = 0
    for n in range(3, 13):
        eye = np.array([[Q(i == j) for j in range(n)] for i in range(n)])
        lengths = [Q(1)] + [delta * a**j for j in range(n - 1)]
        h = np.array([Q(1)] + [b * x for x in lengths[1:-1]] + [lengths[-1]])
        diff = (eye - np.diag([Q(1)] * (n - 1), k=1)) / h
        free = diff[:-1].T @ diff[:-1]
        fixed = diff.T @ diff
        assert (free @ h == 0).all()

        def tail(j):
            return np.array([Q(0)] * j + list(h[j:] / lengths[j]))

        for s in range(2, n):
            w = eye.copy()
            w[:, s] = tail(s)
            for j in range(s, n - 1):
                w[:, j + 1] = a * eye[:, j] - b * tail(j + 1)
            assert (w.T @ w == eye).all()
            rotated = w.T @ free @ w
            assert (rotated[:s - 1] == fixed[:s - 1]).all()
            assert not np.triu(rotated, 3).any()
            count += 1

        # Use resistance 1/n on each edge. The inverse formulas keep
        # the low modes stable when high eigenvalues are very large.
        h = h.astype(float)
        factor = np.triu(np.ones((n, n))) * h[:, None] / np.sqrt(n)
        green = factor @ factor.T
        orth = np.linalg.qr(h[:, None], mode="complete")[0][:, 1:]
        d, u = np.linalg.eigh(green)
        k, v = np.linalg.eigh(orth.T @ green @ orth)
        v = orth @ v
        assert min(d) > 0 and min(k) > 0

        def arms(t):
            at_d = u @ (np.exp(-1j*t/d) * u[0])
            at_n = v @ (np.exp(-1j*t/k) * v[0]) + h / (h @ h)
            return at_d, at_n

        triangle = np.array([np.vdot(y, x) for x, y in map(arms, (0, 2, 4))])
        weights = np.linalg.solve(np.vstack([triangle.real, triangle.imag, np.ones(3)]),
                                  [0, 0, 1])
        assert min(weights) > 0
        close(weights @ triangle, 0)
        for t in np.linspace(0.9, 1.1, 31):
            x, y = arms(3*t)
            lowest = min(lowest, abs(x[0] - y[0])**2 / 8)
    assert lowest > 1/3
    print(f"Boundary: {count} rational basis rotations, 10 phase triangles, "
          f"minimum sampled four-arm success {lowest:.8f}")


def register_basis():
    """Test the bandwidth bound for an indicator in moving Haar bases."""
    had = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                    [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
    depth = 4
    size = 4**depth
    bases = []
    for j in range(depth + 1):
        width = size // 4**j
        basis = list(np.kron(np.eye(4**j), np.ones(width) / np.sqrt(width)))
        for k in range(j, depth):
            width = size // 4**(k+1)
            contrasts = np.kron(had[1:], np.ones(width) / np.sqrt(width))
            basis.extend(np.kron(np.eye(4**k), contrasts))
        basis = np.array(basis)
        close(basis @ basis.T, np.eye(size))
        bases.append(basis)
    max_degree = 0
    for j, first in enumerate(bases):
        for second in bases[j:j+3]:
            steps = np.repeat(np.arange(1, 4**j + 1), size // 4**j)
            matrix = (first * steps) @ second.T
            max_degree = max(max_degree, int(np.count_nonzero(matrix, axis=0).max()),
                             int(np.count_nonzero(matrix, axis=1).max()))
    assert max_degree <= 16
    print(f"Register: five quaternary levels on {size} cells, "
          f"at most {max_degree} entries per level pair")


def comparison_estimates():
    """Pressure, Hilbert-Schmidt and relative form bounds on dense examples."""
    rng = np.random.default_rng(9827)
    cuts = 0
    shapes = 0
    for n in (4, 6, 11, 19):
        eye = np.eye(n)
        for _ in range(6):
            u = np.linalg.qr(rng.standard_normal((n, n)))[0]
            levels = np.exp(rng.uniform(-2, 3, n))
            a = (u * levels) @ u.T
            root = (u * np.sqrt(levels)) @ u.T
            beta = rng.uniform(0.2, 2.5)
            heat = (u * np.exp(-beta * levels / 2)) @ u.T
            resolvent = (u / (1 + beta*levels / 2)) @ u.T
            for j in range(1, n):
                e, w = np.linalg.eigh(a[:j, :j])
                w = np.pad(w, ((0, n-j), (0, 0)))
                part = (w * np.exp(-beta * e / 2)) @ w.T
                gap = np.exp(-beta*levels).sum() - np.exp(-beta*e).sum()
                assert norm(heat - part, "fro")**2 <= gap + 2e-11
                missing = resolvent - (w / (1 + beta*e / 2)) @ w.T
                spectrum = np.linalg.eigvalsh(missing)
                assert min(spectrum) > -2e-12
                defect = np.exp(2 - 2 / np.maximum(spectrum, 1e-14)).sum()
                assert defect <= gap + 2e-11
                cuts += 1
            for eps in (0.002, 0.08, 0.4):
                noise = rng.standard_normal((n, n))
                noise += noise.T
                b = a + eps * root @ (noise / norm(noise, 2)) @ root
                f, v = np.linalg.eigh(b)
                y = v @ ((v.T @ (b-a) @ u) / (f[:, None] + levels[None, :])) @ u.T
                close(b @ (eye-y), (eye+y) @ a)
                assert norm(y, 2) <= eps / (2*np.sqrt(1-eps))
                x = rng.standard_normal(n)
                x /= norm(x)
                for t in (0.2, 1, 3):
                    ua = (u * np.exp(-1j*t*levels)) @ (u.T @ x)
                    ub = (v * np.exp(-1j*t*f)) @ (v.T @ x)
                    assert norm(ub-ua) <= eps*(1 + t*norm(a@x)) / np.sqrt(1-eps)
                shapes += 1
    print(f"Thermal calibration: {cuts} cuts, {shapes} noncommuting form perturbations")


def query_overlaps():
    """Check the two-candidate Gram recursion and step-count estimate."""
    worst = 0
    cases = 0
    for b, rho in product((0.5, 0.27, 0.1, 0.02), (0.045, 0.1, 0.3, 0.8, 1.0)):
        r = 1 - b*b
        steps = 1
        while r > 0:
            t = min(b, r/rho)
            if t == r/rho:
                a = 1.
            else:
                q = 1 - t*t + (t*rho)**2
                a = (r*t*rho + np.sqrt((1-t*t)*(q-r*r))) / q
            assert 0 <= a <= 1 + 1e-13 and 0 <= t <= b
            new = np.sqrt(max(0., 1-a*a) * (1-t*t))
            close(new + a*t*rho, r, 1e-9)
            if new:
                assert np.sqrt(1 - new) - np.sqrt(1 - r) >= 0.25*b*rho
            r = new
            steps += 1
            assert steps*b*rho < 6
        worst = max(worst, steps)
        cases += 1
    print(f"Two-port Gram control: {cases} trajectories, longest {worst} queries")


def tree_packet(m, count, width):
    """Evolve the entire finite comparison tree, including all inactive edges."""
    assert 0 <= count < 2**m
    pad = 3*width + 20
    outputs = [-1] * pad
    wires = [(i, i+1) for i in range(pad - 1)]
    comparisons = []

    def vertex(label=-1):
        outputs.append(label)
        return len(outputs)-1

    def fork(parent, prefix, depth):
        threshold = (2*prefix + 1) << (m-depth-1)
        bit = int(count >= threshold)
        for child in (0, 1):
            tip = vertex()
            comparisons.append((parent, tip, child, bit))
            address = 2*prefix + child
            if depth + 1 < m:
                new_parent = vertex()
                wires.append((tip, new_parent))
                fork(new_parent, address, depth+1)
            else:
                for _ in range(pad-1):
                    new_tip = vertex(address)
                    wires.append((tip, new_tip))
                    tip = new_tip

    fork(pad-1, 0, 0)
    n = len(outputs)
    ii, jj = zip(*wires)
    ordinary = sp.csr_matrix((np.ones(len(ii)), (ii, jj)), shape=(n, n))
    ordinary += ordinary.T
    degree = np.zeros(n, dtype=int)
    rows, cols, entries, diagonal = [], [], [], []
    expected = ordinary.tolil()
    terminal = []
    coeff_u = np.array([1., 1., 2., 1., 2.])/2
    coeff_v = np.array([-1., 1., 2., 1., 2.])/2
    shifts = ((2, 10, 10, -5, -5), (-2, 5, 5, -10, -10))
    for u, v, child, bit in comparisons:
        degree[u] += 1
        degree[v] += 1
        if child == bit:
            expected[u, v] = expected[v, u] = 1
        for reference in (0, 1):
            values = shifts[1-child if reference else bit]
            sign = (-1)**(child + reference)
            for _ in range(2):
                offset = len(diagonal)
                rows.extend([u]*5 + [v]*5)
                cols.extend(list(range(offset, offset+5))*2)
                entries.extend(np.r_[coeff_u, sign*coeff_v])
                diagonal.extend(values)
                terminal.extend([-1]*5)
    for u in range(n):
        for _ in range(2-degree[u]):
            rows.extend([u, u])
            cols.extend([len(diagonal), len(diagonal)+1])
            entries.extend([1., 1.])
            diagonal.extend([2., -2.])
            terminal.extend([outputs[u]]*2)

    d = np.array(diagonal)
    b = sp.csr_matrix((entries, (rows, cols)), shape=(n, len(d)))
    clock = ordinary - b @ sp.diags(1/d) @ b.T
    assert block_error(clock - expected.tocsr()) < 1e-12
    assert block_error(b @ sp.diags(d**-2) @ b.T - sp.eye(n)) < 1e-12
    h = sp.bmat([[ordinary, b], [b.T, sp.diags(d)]], format="csr")
    center = width + 6
    duration = 2*(pad-1-center) + 2*m-1
    x = np.zeros(n, dtype=complex)
    j = np.arange(pad)
    x[:pad] = (-1j)**j * np.maximum(1-((j-center)/width)**2, 0)**4
    lifted = np.r_[x, -(b.T @ x)/d - (b.T @ (clock @ x))/(2*d**2)]
    lifted /= norm(lifted)
    result = expm_multiply((-1j * duration)*h, lifted, traceA=-1j * duration * d.sum())
    close(norm(result), 1, 1e-8)
    labels = np.array(outputs + terminal)
    correct = norm(result[labels == count])**2
    leakage = norm(result[(labels >= 0) & (labels != count)])**2
    assert correct > 0.9 and leakage < 1e-20
    print(f"Routed tree: {m} bits, index {count}, success {correct:.8f}, "
          f"wrong-terminal mass {leakage:.2e}")


def cubic_graph(radius=None, period=None):
    """Actual small Dirichlet balls or finite cyclic lamplighter quotients.

    A relation testing a ball of radius <= 6 has length <= 13. In each
    periodic coordinate a nonempty word after cancellations, with even
    counts of every label, would have to visit alternating distinct
    positions at least four times cyclically. Each trip costs >= 4 shifts.
    Hence only the separate lamp coordinates matter for these tests.
    """
    assert (radius is None) != (period is None)
    assert radius is None or 1 <= radius <= 6
    root = (0, frozenset())
    order = [root]
    indices = {root: 0}
    distances = [0]
    edges = []
    for i, (x, lamps) in enumerate(order):
        left = x-1 if period is None else (x-1) % period
        right = x+1 if period is None else (x+1) % period
        for y in ((left, lamps), (right, lamps), (x, lamps ^ {x})):
            if y not in indices:
                if distances[i] == radius:
                    continue
                indices[y] = len(order)
                order.append(y)
                distances.append(distances[i]+1)
            edges.append((i, indices[y]))
    walk = np.zeros((len(order), len(order)))
    for i, j in edges:
        walk[i, j] = 1/3
    close(walk, walk.T)
    assert np.count_nonzero(walk[0]) == 3
    if period is not None:
        assert len(order) == period * 2**period
        close(walk.sum(axis=1), 1)
    return walk


def optical_modes():
    """Compare direct four-port occupation with the calibrated regular formula."""
    from scipy.optimize import brentq
    balls = [cubic_graph(radius=r) for r in range(1, 7)]
    quotients = [cubic_graph(period=p) for p in range(4, 7)]
    counts = 0
    worst = 0
    prior = {}
    for index, walk in enumerate(balls + quotients):
        x, vectors = np.linalg.eigh(walk)
        reference = vectors[0]**2
        mode = walk[:, 0].copy()
        mode[0] += 2
        close(mode @ mode, 4 + 1/3)
        mode /= norm(mode)
        weights = (vectors.T @ mode)**2
        if index >= len(balls):
            close(x[-1], 1)
            for k in range(4 + index - len(balls)):
                close(reference @ x**k, np.linalg.matrix_power(balls[-1], k)[0, 0])
        for beta, density in product((0.2, 1.0, 4.0, 20.0), (0.5, 1, 2)):
            def defect(offset):
                return reference @ (1/np.expm1(beta*(x[-1] - x + offset))) - density

            offset = brentq(defect, 1e-14, 10/beta, xtol=1e-18)
            if index < len(balls):
                assert x[-1] + offset > prior.get((beta, density), 0)
                prior[beta, density] = x[-1] + offset
            t = x[-1] + offset
            y = x[-1] - x + offset
            occupied = 1/np.expm1(beta*y)
            close(reference @ occupied, density)
            exact = 1/(1 + weights @ occupied)
            moment = density*(2+t)**2 - reference @ ((4+t+x)*y*occupied)
            regular = 1/(1 + moment/(4 + 1/3))
            close(exact, regular)
            worst = max(worst, abs(exact - regular))
            counts += 1
    print(f"Optical modes: {counts} density settings on 6 balls and 3 cyclic "
          f"lamp quotients, max regularization discrepancy {worst:.2g}")

def gapped_boxes():
    """Rational endpoint cover, blank clock, row spectrum and Gaussian filter."""
    from scipy.special import erfc

    def amplitude(j):
        t = Q(j, 1000)
        return (1-t*t)/(1+t*t), 2*t/(1+t*t)

    a = Q(1, 5)
    delta = a/2
    alphabet = [(amplitude(j), amplitude(j+4)) for j in range(230, 631)]
    low, high = zip(*[(p[1]**2, q[1]**2) for p, q in alphabet])
    slopes = [r-l for l, r in zip(low, high)]
    xi = max(slopes)/(4*delta*(1-delta))
    assert 0 < xi < Q(1, 4)
    assert min(low) > delta and max(high) < 1-delta
    assert all(sum(x*x for x in col) == 1 for pair in alphabet for col in pair)
    left = [l+a*h for l, h in zip(low, slopes)]
    right = [l+(1-a)*h for l, h in zip(low, slopes)]
    assert left[0] < a < 1-a < right[-1]
    assert all(left[j] < left[j+1] < right[j] < right[j+1]
               for j in range(len(left)-1))
    for n in range(1, 33):
        pulses = np.zeros((2, 2*n+1), dtype=bool)
        pulses[0, 0] = pulses[1, -1] = True
        collisions = []
        for t in range(4*n+1):
            collisions += [(int(i)-n, t-2*n) for i in np.flatnonzero(pulses.all(axis=0))]
            pulses[0, 1:] = pulses[0, :-1].copy()
            pulses[1, :-1] = pulses[1, 1:].copy()
            pulses[0, 0] = pulses[1, -1] = False
        assert collisions == [(0, -n)]
    worst_gap = 1.0
    trials = 0
    for target, length in product((Q(5, 7), Q(2, 5), Q(13, 19)), range(2, 8)):
        residual, word = target, []
        for i in range(length):
            j = max(h for h, l in enumerate(left) if l <= residual)
            residual = (residual-low[j])/slopes[j]
            assert a <= residual <= 1-a
            word.append(j)
        reading = Q(0)
        for j in reversed(word):
            reading = low[j]+slopes[j]*reading
        assert 0 < target-reading < max(slopes)**length
        strings = list(product((0, 1), repeat=length))
        psi = []
        hamiltonian = np.zeros((2**length, 2**length))
        for row, x in enumerate(strings):
            weight = Q(1)
            for i, j in enumerate(word):
                neighbor = x[i+1] if i+1 < length else 0
                weight *= alphabet[j][neighbor][x[i]]
                if x[i] == 0:
                    h = [alphabet[j][neighbor][u] *
                         (alphabet[word[i-1]][u][x[i-1]] if i else 1)
                         for u in (0, 1)]
                    denom = h[0]**2+h[1]**2
                    indices = [row, row+2**(length-i-1)]
                    for b, c in product((0, 1), repeat=2):
                        entry = int(b == c)-h[b]*h[c]/denom
                        assert b == c or entry <= 0
                        hamiltonian[indices[b], indices[c]] += float(entry)
            psi.append(weight)
        assert sum(v*v for v in psi) == 1
        assert sum(v*v for x, v in zip(strings, psi) if x[0]) == reading
        close(hamiltonian @ np.array(psi, dtype=float), 0)
        eigen = np.linalg.eigvalsh(hamiltonian)
        close(eigen[0], 0)
        assert eigen[1] >= float(1-2*xi)-1e-10
        worst_gap = min(worst_gap, eigen[1])
        trials += 1

    rng = np.random.default_rng(61439)
    nodes, weights = roots_legendre(320)
    for _ in range(16):
        matrix = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
        matrix = (matrix+matrix.T.conj())/5
        a = np.diag([0, 0, 1, 1])
        b = np.kron(np.eye(2), [[0, 1], [1, 0]])
        e, u = np.linalg.eigh(matrix)
        gaps = e[1:]-e[0]
        coeff = (u[:, 0].conj() @ a @ u[:, 1:]) * (u[:, 1:].conj().T @ b @ u[:, 0])
        exact = -2*(coeff/gaps).real.sum()
        for scale in (0.2, 1.0, 4.0):
            t = 8*np.sqrt(scale)*(1+nodes)
            z = np.exp(1j*np.outer(t, gaps))
            commutator = 2*((z-z.conj()) @ coeff).imag
            estimate = -4*np.sqrt(scale)*weights @ (erfc(t/(2*np.sqrt(scale)))*commutator)
            close(estimate, -2*((1-np.exp(-scale*gaps**2))*coeff/gaps).real.sum())
            assert abs(estimate-exact) <= 2*np.exp(-scale*gaps[0]**2)/gaps[0] + 1e-10
    print(f"Spin boxes: {len(alphabet)} rational letters, 32 pulse grids, {trials} rows, "
          f"minimum gap {worst_gap:.7f}, 48 boundary filters")

def radial_checks():
    """Probe cone heights, real scalar constraints and the entropy dilation."""
    from scipy.integrate import solve_ivp

    def quadrature(n, a, b):
        x, w = roots_legendre(n)
        return (a+b+(b-a)*x)/2, (b-a)*w/2

    def chi(x):
        return np.exp(-1/((x-.5)*(1-x)))

    grid, weights = quadrature(192, .5, 1.)
    factor = weights @ (grid * chi(grid))
    total = 0
    peak = Q(5, 7)
    for j in range(1, 17):
        length = 2.**-j
        tau, wt = quadrature(128, length/2, length)
        height = float(peak)*length
        total += wt @ (tau*height/length**2 * chi(tau/length))/factor
        close(total, float(peak)*(1-length))

    # Integrate each annulus in its own radius units. Use a C2 quintic
    # for the finite check instead of the smooth cutoff in the proof.
    x, w = quadrature(80, .5, 1.)
    t, v = quadrature(48, 0., 1.)
    compactness = []
    for speed in (0., .25, 1.):
        mass = 0
        for j in range(15, -1, -1):
            scale = 2.**-j
            change = .02/(1+j)

            def gradient(r):
                u = 2*r-1
                return -60*change*u**2*(1-u)**2

            def damping(r):
                return 4*np.pi*r*gradient(r)**2

            def source(r):
                return 2*np.pi*r**2*(1+speed**2)*gradient(r)**2

            def equation(r, y):
                # Independent density formula, with P proportional to U'.
                dr = gradient(r)
                return 2*np.pi*r**2*((speed*dr)**2+(1-2*y/r)*dr**2)

            start = mass/scale
            path = solve_ivp(equation, (.5, 1.), [start], method="DOP853",
                             t_eval=np.linspace(.5, 1., 65), atol=2e-14, rtol=1e-12)
            assert path.success and np.diff(path.y[0]).min() > -1e-11
            compactness.append(np.max(2*path.y[0]/path.t))
            tail = (1-x)*(damping(x[:, None]+(1-x[:, None])*t) @ v)
            answer = start*np.exp(-w @ damping(x)) + w @ (source(x)*np.exp(-tail))
            close(path.y[0, -1], answer, 1e-11)
            assert 0 <= answer-start <= w @ source(x)+2e-12
            mass = answer*scale
    assert max(compactness) < .1
    y, v = quadrature(128, 0., 1.)
    limiting = 4*np.pi**2*float(peak)**2/3
    for k in range(1, 21):
        radius = 2.**-k
        copies = 4**k
        field = float(peak)*np.exp(-(radius*y)**2)
        grad = -2*radius*y*field
        entropy = 4*np.pi**2*radius**2 * (v @ (y**2*(
            radius**2*(1-y**2)*grad**2/2 + field**2)))
        scaled_field = np.sqrt(copies)*radius*field
        scaled_gradient = np.sqrt(copies)*radius**2*grad
        scaled = 4*np.pi**2*(v @ (y**2*((1-y**2)*scaled_gradient**2/2 + scaled_field**2)))
        close(copies*entropy, scaled)
    close(scaled, limiting)
    print(f"Radial: 16 focus heights, 48 mass constraints (peak 2Gm/r "
          f"{max(compactness):.5f}), 20 entropy dilations")

def ordered_phases():
    """Exact residue moments, Jacobi stripping, and the phase correction."""
    from math import comb, factorial
    from scipy.linalg import qr

    for r in range(1, 41):
        d, n = 2*r+1, 256*r
        ratio = 10 * 2**r * Q(15*n, 4)**d * Q(3, 5)**(n-d) / factorial(d)
        assert ratio < 1

    def stripped(weights, t, r):
        # Use unnormalized integer weights for exact rational arithmetic.
        total = sum(weights.values())
        moments = [Q(sum(x**k*w for x, w in weights.items()), total)
                   for k in range(2*r+2)]
        jacobi = []
        resolvent = sum(w/(t+x) for x, w in weights.items()) / total
        path = [resolvent]
        while len(moments) >= 4:
            a = moments[1]
            b2 = moments[2]-a*a
            assert b2 > 0
            jacobi.append((a, b2))
            # Coefficients of 1/(sum m_k z^k) = 1-a z-b^2 z^2 M_tail(z).
            inv = [Q(1)]
            for k in range(1, len(moments)):
                inv.append(-sum(inv[h]*moments[k-h] for h in range(k)))
            moments = [-v/b2 for v in inv[2:]]
            assert moments[0] == 1
            resolvent = (t+a-1/resolvent)/b2
            path.append(resolvent)
        return jacobi, moments[1], path

    for r in (1, 2, 3):
        d, n, size = 2*r+1, 256*r, 2**r
        digits = [1]
        for _ in range(n):
            padded = [0]*3 + digits + [0]*3
            digits = [sum(padded[k:k+4]) for k in range(len(digits)+3)]
        assert sum(digits) == 4**n
        for j in range(size):
            weights = {}
            residue = (3-j) % 4
            for ell in range(d+1):
                c = comb(d, ell) * (size + j*(-1)**(d-ell))
                for k in range(residue, len(digits), 4):
                    x = n+k+4*ell
                    weights[x] = weights.get(x, 0)+c*digits[k]
            total = sum(weights.values())
            assert total == size*2**d * 4**(n-1)
            assert all(n <= x <= 5*n and x % 4 == residue for x in weights)
            high = Q(sum(x**d*w for x, w in weights.items()), total)
            jacobi, mean, path = stripped(weights, Q(0), r)
            other = stripped(weights, Q(5, 2), r)[-1]
            if j:
                assert jacobi == old_jacobi
                assert high-old_high == Q(2**d*factorial(d), size)
                assert mean > old_mean
                assert all(a > b > 0 for a, b in zip(old_path, path+other))
            old_jacobi, old_mean, old_path, old_high = jacobi, mean, path+other, high

    rng = np.random.default_rng(20261227)
    for size in (2, 3, 4, 5):
        phases = np.array(list(product((1, 1j, -1, -1j), repeat=size)))
        count = len(phases)
        rows, cols = np.triu_indices(size, 1)

        def coordinates(gram):
            z = gram[:, rows, cols].T
            return np.vstack((np.ones(count), z.real, z.imag))

        ideal = coordinates(phases.conj()[:, :, None]*phases[:, None, :])
        dim = 1 + size*(size-1)
        assert np.linalg.matrix_rank(ideal) == dim
        target = np.eye(dim)[0]
        close(ideal.mean(axis=1), target)
        pivots = qr(ideal, mode="economic", pivoting=True)[2][:dim]
        # Perturb in phase and in a direction outside the nominal modes.
        noise = rng.standard_normal((count, size, 3, 2))
        actual = 1e-6*(noise[..., 0]+1j*noise[..., 1])
        actual[:, :, 0] += phases
        actual /= norm(actual, axis=2, keepdims=True)
        gram = actual.conj() @ actual.transpose(0, 2, 1)
        matrix = coordinates(gram)
        p = np.full(count, 1/count)
        p[pivots] += np.linalg.solve(matrix[:, pivots], target-matrix @ p)
        assert p.min() > 0
        close(np.einsum("i,ijk->jk", p, gram), np.eye(size))
    print("Phases: 40 rational bounds, 14 exact laws through Jacobi deletion, "
          "4 joint Gram corrections")


def gate_lift():
    """Check the Schur lifts of a sparse circuit on every candidate count."""
    from scipy.linalg import expm

    r = 3
    core = r+2
    # w0=y0+y1, w1=2y0-w0, w2=w1/2, w3=w0+w1.
    depend = np.array([[0., 0, 0, 0], [-1, 0, 0, 0],
                       [0, .5, 0, 0], [1, 1, 0, 0]])
    source = np.zeros((4, core))
    source[:2, r:] = [[1, 1], [2, 0]]
    gate = np.eye(4)-depend
    outputs = np.linalg.solve(gate, source)
    links = (np.eye(core)-.5*np.eye(core, k=1))[:r]
    common = links.T @ links
    e = np.eye(core)[:, 0]
    zero = np.eye(core+4)[:, :core]
    for s in range(3):
        active = np.diag([0, 1, int(s < 1), int(s < 2)])
        ideal = common + outputs.T @ active @ outputs
        previous = np.inf
        for penalty in (10, 100, 1000):
            cost = penalty*gate.T @ gate + active
            minimum = np.linalg.solve(cost, penalty*gate.T @ source)
            reduced = (common + penalty*source.T @ (source-gate @ minimum))
            gap = norm(reduced-ideal, 2)
            assert gap < previous and np.linalg.eigvalsh(ideal-reduced).min() > -1e-10
            previous = gap
            for scale in (.25, .125, .0625):
                residual = np.hstack((-source, gate/scale))
                h = zero @ common @ zero.T + penalty*residual.T @ residual
                h[core:, core:] += active/scale**2
                lift = np.vstack((np.eye(core), scale*minimum))
                close(h @ lift, zero @ reduced, 1e-9)
                close(np.linalg.matrix_power(h, r) @ (zero @ e),
                      zero @ np.linalg.matrix_power(ideal, r) @ e)
                err = norm(expm(-1j*h) @ zero-zero @ expm(-1j*reduced), 2)
                assert err <= (2+norm(reduced, 2))*norm(lift-zero, 2)+1e-9
    print("Circuit: 27 dominated Schur lifts, protected powers and time-one errors")

def quartic_revivals():
    """Cross-check the time scale from both normalized laws against rational rows."""
    from math import comb, isqrt
    from scipy.special import ellipk

    def birth(n):
        return (4*n+1)*(4*n+2)**2*(4*n+3)

    def death(n):
        return (4*n-1)*(4*n)**2*(4*n+1)

    def mass(n):
        return Q(comb(2*n, n)**2, 16**n*(4*n+1))

    def length(n):
        den = 200*(n+1)**3
        return Q(isqrt(4*den**2//(n+1)), den)

    for n in range(160):
        assert mass(n)*birth(n) == mass(n+1)*death(n+1)
        assert abs(length(n)**2-Q(4, n+1)) < Q(1, 10*(n+1)**3)
        slack = length(n)**2-length(n+1)**2-mass(n)
        assert Q(4, 5*(n+1)**2) <= slack <= Q(5, (n+1)**2)
        assert mass(n)+slack+length(n+1)**2 == length(n)**2

    # This integer similarity transform calculates the exact moment at site zero.
    column = [1]+[0]*18
    moments = []
    for order in range(17):
        moments.append(column[0])
        column = [(birth(j)+death(j))*entry
                  - birth(j)*(column[j+1] if j+1 < len(column) else 0)
                  - death(j)*column[j-1] for j, entry in enumerate(column)]
    assert moments[:3] == [1, 12, 3024]
    assert (moments[2]+2*moments[1])//2+1 == 1525
    elliptic = ellipk(.5)
    scale = (elliptic/np.pi)**4
    phase = []
    for parity in (0, 1):
        support = np.arange(2-parity, 160, 2)
        w = 4*np.pi/elliptic**2 * (support*np.pi/np.sinh(support*np.pi))
        if parity == 0:
            support = np.r_[0, support]
            w = np.r_[np.pi/elliptic**2, w]
        energies = support.astype(float)**4/scale
        for h, moment in enumerate(moments):
            close((w @ energies**h)/float(moment), 1, 2e-12)
        phase.append(w @ np.exp(-1j*np.pi*scale*energies))
        close(phase[-1], (-1)**parity)
    hadamard = np.array([[1, 1, 1, 1], [1, 1, -1, -1],
                         [1, -1, 1, -1], [1, -1, -1, 1]])/2
    for index, value in enumerate(phase):
        result = hadamard @ np.diag([1, 1, value, value]) @ hadamard[:, 0]
        close(result, np.eye(4)[index])
    print(f"Quartic: 160 rational slack blocks, 34 spectral moments, "
          f"two opposite revivals at T={np.pi*scale:.10f}")

def clustered_lines():
    """Exact product gaps, fourth-root phases and extremely flat shared moments."""
    from math import factorial, prod

    def convolve(mu, nu, factor):
        answer = {}
        for x, p in mu.items():
            for y, q in nu.items():
                answer[x+factor*y] = answer.get(x+factor*y, 0)+p*q
        return answer

    tables = 0
    for r, groups in ((1, 1), (1, 5), (2, 1), (2, 3), (3, 2), (4, 4)):
        b = 2*r
        length = (groups+4)*r-1
        d = 2*length+1
        points = [136*b*l*l+2*j-j%2 for l in range(groups+1)
                  for j in range(b if l else 4*b)]
        assert len(points) == d+1
        weights = [Q(1, prod(abs(u-v) for v in points if v != u)) for u in points]
        z = sum(weights[::2])
        assert z == sum(weights[1::2])
        for l in range(1, groups+1):
            for j in range(b):
                assert weights[(3+l)*b+j]*2**(5*b)*l**(6*b) <= weights[j]
        laws = [{points[j]: weights[j]/z for j in range(c, d+1, 2)}
                for c in (0, 1)]
        for c, law in enumerate(laws):
            assert sum(law.values()) == 1
            assert all(u % 4 == c for u in law)
            assert sum(w*u**b for u, w in law.items()) <= (16*b)**b
        for order in range(d+1):
            difference = sum((-1)**(j+1)*u**order*weights[j] for j, u in enumerate(points))
            assert difference == int(order == d)
        for shift in (128*b, 512*b, 10**6):
            def gap(t):
                return 1/(z*prod(u+t for u in points))

            actual = sum((-1)**j*weights[j]/(shift+u) for j, u in enumerate(points))/z
            assert actual == gap(shift)
            assert gap(Q(shift+24*b, 32)) > 4**(4*b)*gap(Q(shift, 2))
        # Taylor bound for every clock width assigned this group count.
        spectral_max = 8000*b*groups**2
        assert Q(spectral_max, 2**18*groups)**length * 4**length <= factorial(length)
        if (r, groups) in ((1, 1), (2, 1)):
            prev = None
            for i in range(2**r):
                a, c = (3-i) % 2, ((3-i)//2) % 2
                bias = {x: w*Q(i if j else 2**r-i, 2**r)
                        for j, law in enumerate(laws) for x, w in law.items() if j == 0 or i}
                distribution = convolve(convolve(laws[a], laws[c], 2), bias, 32)
                assert sum(distribution.values()) == 1
                assert all(x % 4 == a+2*c for x in distribution)
                first_b = sum(w*(128*b+x)**b for x, w in distribution.items())
                assert first_b <= (688*b)**b
                low = sum(w*(128*b+x)**(d-1) for x, w in distribution.items())
                high = sum(w*(128*b+x)**d for x, w in distribution.items())
                resolvent = sum(w/(128*b+x) for x, w in distribution.items())
                if prev is not None:
                    assert low == prev[0] and high > prev[1] and resolvent < prev[2]
                prev = low, high, resolvent
                tables += 1
    print(f"Jitter: 6 clustered lists, 18 exact product gaps, {tables} complete phase laws")

def spectral_lift():
    """Restore old eigenvalues and one dark mode after simultaneous lattice rounding."""
    rng = np.random.default_rng(73019)
    low_dim, free_dim = 6, 10
    # Five prescribed eigenvalues and one invisible eigenvector.
    root = np.eye(low_dim)[:, 0]
    eigenvalues = np.pi*np.array([1., 3., 5., 7., 9.])
    basis = np.eye(low_dim)
    basis[:5, :5] = np.linalg.qr(rng.standard_normal((5, 5)))[0]
    old = basis @ np.diag(np.r_[eigenvalues, 2*np.pi+.3]) @ basis.T
    hidden = 1
    cap = 34.
    k = cap*np.eye(5)-old[1:, 1:]
    # Inverse with off-diagonal block of full column rank.
    inverse = np.block([[k, 3*np.eye(5)], [3*np.eye(5), np.diag([7., 9., 13., 18., 22.])]])
    d = np.linalg.inv(inverse)
    assert np.linalg.eigvalsh(d)[0] > 0
    fixed = old.copy()
    fixed[1:, 1:] = cap*np.eye(5)
    b = np.zeros((low_dim, free_dim))
    b[1:, :5] = np.eye(5)
    close(fixed-b @ inverse @ b.T, old)
    init = np.r_[root, np.zeros(free_dim)]
    size = len(init)
    errors = []
    accepted = []
    for n in (350, 700, 1050, 1400):
        def lifted(block):
            return np.block([[fixed, n*b], [n*b.T, n*n*block]])

        spectrum = np.linalg.eigvalsh(lifted(d))
        target = (2*np.rint((spectrum[low_dim:]/np.pi-1)/2)+1)*np.pi
        assert np.diff(target).min() > 0
        prescribed = np.delete(np.arange(size), hidden)
        values = np.r_[eigenvalues, target]
        current = d.copy()
        for step in range(12):
            eig, vectors = np.linalg.eigh(lifted(current))
            residual = np.r_[eig[prescribed]-values, vectors[0, hidden]]
            low = vectors[low_dim:, :]
            derivatives = [np.outer(low[:, j], low[:, j]) for j in prescribed]
            # Derivative of the signed, normalized eigenvector overlap.
            direction = low[:, prescribed] @ (
                vectors[0, prescribed]/(eig[hidden]-eig[prescribed]))
            tangent = np.outer(direction, low[:, hidden])
            derivatives.append((tangent+tangent.T)/2)
            jacobian = n*n*np.reshape(derivatives, (size, -1))
            scales = norm(jacobian, axis=1)
            rhs = residual/scales
            change, _, rank, _ = np.linalg.lstsq(jacobian/scales[:, None], rhs, rcond=None)
            assert rank == size
            if norm(residual, np.inf) < 5e-9:
                break
            update = change.reshape(current.shape)
            current -= (update+update.T)/2
        assert norm(residual, np.inf) < 5e-9 and eig[0] > 0
        motion = vectors @ (np.exp(-1j*eig)*vectors[0, :])
        errors.append(norm(motion+init))
        assert errors[-1] < 1e-8
        assert abs(np.sum(1/eig)-np.trace(np.linalg.inv(old))) < .01

        # Test the actual, untuned principal block landing separately.
        stiff = np.linalg.inv(inverse-.05*np.eye(free_dim))
        if np.linalg.eigvalsh(stiff-current)[0] <= 0:
            # The first rounding need not preserve order. A larger n is essential.
            assert n == 350
            continue
        accepted.append(n)
        schur = fixed-b @ np.linalg.inv(stiff) @ b.T
        lift = np.vstack((np.eye(low_dim), -np.linalg.solve(stiff, b.T)/n))
        close(lifted(stiff) @ lift, np.vstack((schur, np.zeros((free_dim, low_dim)))), 1e-9)
        lam, vec = np.linalg.eigh(lifted(stiff))
        direct = norm(vec @ (np.exp(-1j*lam)*vec[0, :])+init)
        assert direct <= norm(schur-old, 2)+(2+norm(schur, 2))*norm(np.linalg.inv(stiff) @ b.T, 2)/n

    assert len(accepted) >= 3
    # Every factor of the address rotation mixes at most four neighbors.
    walsh = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                      [1, 1, -1, -1], [1, -1, -1, 1]])/2
    changes = [np.eye(64)]
    for j in range(3):
        block = np.kron(np.eye(4**j), np.kron(walsh, np.eye(4**(2-j))))
        assert (np.count_nonzero(block, axis=1) == 4).all()
        changes.append(block @ changes[-1])
    for s in range(64):
        phase = np.array([(-1)**((i & s).bit_count()) for i in range(64)])
        answer = changes[-1].T @ (phase[:, None]*changes[-1])
        assert np.array_equal(answer, np.eye(64)[np.arange(64) ^ s])
    print(f"Spectral lift: {len(accepted)} accepted scales, largest revival residual "
          f"{max(errors):.3g}, 64 sparse Walsh counters")

def resonant_trials():
    """Finite slow, fast, and aliased spectra under the repeated pulse schedule."""
    count = 0
    for b, g in ((1/16, 2), (1/32, 4)):
        for scale in (1024, 2048, 4096):
            duration = b/g
            steps = int(np.ceil(duration*scale**2))
            dt = duration/steps
            angle = g*dt
            alias = 2*np.pi/dt
            # An exactly aliased mode with a uniformly bounded scaled fourth moment.
            for resonant in (False, True):
                frequencies = np.array([0 if resonant else scale, scale/2,
                                        1.25*scale, 2.5*scale, alias])
                site = np.array([1., .0002, .0003, .0001, (scale/alias)**2])
                site /= norm(site)
                assert norm((frequencies/scale)**2*site) < 2
                start = np.eye(len(site)+1)[0]
                port = np.r_[0, site]
                rotate = (np.eye(len(start))
                          - 2*np.sin(angle/2)**2*(np.outer(start, start)+np.outer(port, port))
                          + np.sin(angle)*(np.outer(port, start)-np.outer(start, port)))
                step = np.exp(-1j*dt*np.r_[0, frequencies])[:, None]*rotate
                close(step.conj().T @ step, np.eye(len(site)+1))
                for j in np.unique(np.linspace(0, steps, 47).astype(int)):
                    vector = np.linalg.matrix_power(step, j) @ start
                    close(norm(vector), 1, 2e-9)
                    assert norm(vector[1:]) <= 2*b
                    assert norm(frequencies*vector[1:]) <= 4*g
                    assert abs(vector[0]-1) <= 3*b**2
                    assert abs(vector[-1])*alias <= 2*b
                root = abs(port @ vector)
                if resonant:
                    assert root >= b/2
                else:
                    assert root <= 4*g/scale
                count += 1
    print(f"Resonance: {count} pulsed comparisons including an exact grid alias")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also test both designs on all two-bit searches")
    args = parser.parse_args()
    bonds()
    difference_walk()
    strings()
    two_site()
    heat_order()
    switches()
    register_basis()
    comparison_estimates()
    query_overlaps()
    optical_modes()
    gapped_boxes()
    radial_checks()
    ordered_phases()
    gate_lift()
    quartic_revivals()
    clustered_lines()
    spectral_lift()
    resonant_trials()
    car_and_speed()
    scalar_packet()
    projections()
    for depth in (1, 3, 5):
        address_tree(depth)
    for changes in range(2):
        search_packet(1, changes, 10)
        tree_packet(1, changes, 10)
    if args.full:
        for changes in range(4):
            search_packet(2, changes, 12)
            tree_packet(2, changes, 12)


if __name__ == "__main__":
    main()
