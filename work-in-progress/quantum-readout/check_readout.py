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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also test all two-bit searches")
    args = parser.parse_args()
    bonds()
    difference_walk()
    strings()
    car_and_speed()
    scalar_packet()
    projections()
    for depth in (1, 3, 5):
        address_tree(depth)
    for changes in range(2):
        search_packet(1, changes, 10)
    if args.full:
        for changes in range(4):
            search_packet(2, changes, 12)


if __name__ == "__main__":
    main()
