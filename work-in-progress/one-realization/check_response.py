#!/usr/bin/env python3
"""Independent checks of the measured phase, Weyl block and causal pairing."""
from itertools import product
from math import isqrt
from sympy import I, Matrix, Rational as Q, diag, eye, zeros


def check_characters(bound):
    count = 0
    for p in range(7, bound + 1, 6):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        inv = pow(3, -1, p)

        def gap(j):
            diff = (3 * (j * inv % p) - 2*p) % (3*p)
            return min(diff, 3*p - diff)

        gaps = sorted((gap(j), j) for j in range(p))
        assert gaps[:2] == [(1, 1), (2, p - 2)]
        # The exact identity for phases with denominator d is checked
        # modulo one by clearing pd, including for negative amplitudes.
        for d in range(1, min(p, 101)):
            j, rem = divmod(d * pow(d, -1, p) - 1, p)
            assert rem == 0 and (j * p + 1) % d == 0
            assert ((j+1) % d == 0) == ((p-1) % d == 0)
            if (p-1) % d == 0:
                for a in (-p-12, -1, 0, 1, p + 13):
                    r = a * pow(d, -1, p) % p
                    assert (r*d + (p-1)*a) % (p*d) == 0
        count += 1
    print(f"Unique nearest turn, gap and denominator identity at {count} primes.")


def check_mixed():
    eta = diag(1, -1, -1, -1)
    c = [eye(2), Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1)]
    ct = [m.adjugate() for m in c]
    gen = [[(ct[i]*c[j]-ct[j]*c[i])/4 for j in range(4)] for i in range(4)]

    def contract(v):
        return sum((c[i]*v[i] for i in range(4)), zeros(2))

    axes = [eye(4)[:, i] for i in range(4)]
    pairs = [(a, b) for a, b in product(axes, repeat=2) if list(a) >= list(b)]
    # Polarizing this list tests every quadratic differential symbol.
    for a, b in pairs:
        k = a+b
        raised = eta*k
        k2 = k.dot(raised)
        for left, right in pairs:
            h = left*right.T+right*left.T
            tr = (eta*h).trace()
            div = h*raised
            H = div-tr*k/2
            w = zeros(2)
            for mu in range(4):
                spin = sum((-k[i]*h[mu, j]*gen[i][j]/2
                            for i, j in product(range(4), repeat=2)), zeros(2))
                for nu in range(4):
                    e = eta[nu, nu]*c[nu]
                    assert (spin.H*e+e*spin).expand() == (
                        h[mu, nu]*contract(k)-k[nu]*contract(h[:, mu]))/2
                w += c[mu]*spin
            assert w.expand() == (contract(k*tr-div)/4).expand()
            assert (w-contract(k)*tr/8+contract(H)/4).expand() == zeros(2)
            ric = (k*div.T+div*k.T-k*k.T*tr-k2*h)/2
            ein = ric-eta*(eta*ric).trace()/2
            adj = -(k*H.T+H*k.T)/2 + eta*H.dot(raised)/2
            assert -ein-adj == k2*(h-eta*tr/2)/2
        for a0 in axes:
            assert (k*a0.T+a0*k.T)*raised-k*a0.dot(raised) == k2*a0
            # Divergence of the varied curvature and Lorenz correction.
            assert -(k*a0.T-a0*k.T).T*raised-k*a0.dot(raised) == -k2*a0
    print("Spin connection, derivative cancellation, gauge symbols and ghost verified.")


def check_intrinsic():
    # Each component uses a two-row signal by three family*role columns.
    # The fourth-power pair of roles spans the five using just six spin-family
    # columns in all. Test exact nonzero simultaneous Jacobian of four current norms.
    pauli = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1)]
    fixed = [eye(2), *pauli]
    four = [Matrix([[2, 0, 0, 2, 0, 0], [0, 1, 0, 0, 0, 0]]),
            Matrix([[0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0]]),
            Matrix([[0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]])]
    # Each vector is a dual five. Project onto its colour and weak pieces.
    columns = Matrix.vstack(*four)[:5, :]
    assert columns.rank() == 5

    def signal(first, last):
        return Matrix.hstack(*[columns[first:last, 2*j:2*j+2].T for j in range(3)])

    signals = [signal(0, 3), signal(3, 5),
               Matrix([[1, 2, 0], [I, 1, 0]]),
               Matrix([[1, 2, I, 0, 0, 0, 0, 0, 0], [1, 0, 1, 1, 0, 0, 0, 0, 0]])]
    labels = zeros(4)
    for a, s in enumerate(signals):
        m = s*s.H
        assert m.det() > 0
        current = Matrix([(u*m).trace() for u in fixed])
        assert (current.T*diag(1, -1, -1, -1)*current)[0].expand() == 4*m.det()
        derivs = []
        for j in range(3):
            z = zeros(2)
            if a == j+1:
                z = m
            if a == 0 and j == 0:
                z = -pauli[0]*m
            derivs.append(z*m.inv()*s/(16*m.det()))
        dt = -sum((sig*d for sig, d in zip(pauli, derivs)), zeros(2, s.cols))
        for j, d in enumerate([dt, *derivs]):
            dm = d*s.H+s*d.H
            dj = Matrix([(u*dm).trace() for u in fixed])
            labels[a, j] = (2*current.T*diag(1, -1, -1, -1)*dj)[0].expand()
    assert labels == eye(4)
    print("Four current positions give the identity Jacobian with a full internal frame.")


def check_spatial_reduction():
    # Derive the principal matrices from the linearized Ricci trace
    # and from the divergence, allowing non-diagonal metrics.
    axes = [eye(3)[:, j] for j in range(3)]
    d = diag(-3, 1, 1)
    for a in (Q(-1, 9), Q(0), Q(1, 9)):
        s = Matrix([[1, a, 0], [a, 1, -a], [0, -a, 1+2*a]])
        g = s.inv()
        h = g*d*g-(g*d).trace()*g
        assert h[0, 0] < 0 and h[1:, 1:].is_positive_definite
        if not a:
            assert h == diag(-2, 2, 2)
        for i, k in product(axes, repeat=2):
            w = i+k
            def dric(mu, nu):
                return sum(g[m, n]*(w[m]*w[mu]*d[nu, n] + w[m]*w[nu]*d[mu, n]
                           -w[m]*w[n]*d[mu, nu] - w[mu]*w[nu]*d[m, n])/2
                           for m, n in product(range(3), repeat=2))
            assert (g*Matrix(3, 3, dric)).trace() == w.dot(h*w)
        coords = [eye(3)] + [axes[0]*w.T+w*axes[0].T for w in axes[1:]]
        for w in axes:
            b = Matrix.hstack(*(m*g*w for m in coords))
            assert b == b.T
            if w == axes[0]:
                assert b.is_positive_definite
    print("Lorentzian scalar, symmetric momentum and positive time blocks verified.")


if __name__ == "__main__":
    check_characters(5000)
    check_mixed()
    check_intrinsic()
    check_spatial_reduction()
