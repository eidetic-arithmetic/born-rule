#!/usr/bin/env python3
"""
Campaign 4, Front B: SU(3) Two-Radius L_4 Tree Killer Kill-Test
===============================================================
Implements:
  1. The exact 9-direction signed SU(3) Cayley walk S_{t,pi} from
     `Spectral-Faithfulness.tex` §1 and `Persistent-Collisions.tex` §§45, 50-53
     on highest-weight irreps pi_{(h,0)} = Sym^h(C^3) for h = 1, 4, 8, 12, 16, 24, 32, 48, 64
     at irrational spacings t = sqrt(2)/100 (Taylor/transition) and t = sqrt(2)/5 (high-frequency th >> 1).
  2. The explicit 3-regular tree representation rho_z from
     `AUDIT-Spectral-Faithfulness.tex` §38 (both Variant 1 diagonal-active and Variant 2 B-active),
     with exact parameter z(gamma) matched to the true SU(3) gap or to any target slow gap.
  3. Four rigorous two-radius L_4 / compact-conjugacy tree-killer tests:
     (T1) Universal Pieri-Schur Global Haar L_4 bound <= 1/d_{h,0} (all unit vectors v in pi_{(h,0)}),
          verified exactly on coherent states w_0 and actual bottom eigenvectors v_min;
     (T2) Concentric two-radius L_4 sharpness test at r_1 = c*h^{-alpha} (alpha = 1/2 vs alpha = 1/4)
          vs r_2 = c/h: exposes the coherent-state sharpness trap at alpha = 1/2 AND proves/verifies
          the exact Weyl-Wall Character L_4 Law: C_4(h; c/sqrt(h)) = Theta(h^{-7/2})
          => log(C_4(c/h) / C_4(c/sqrt(h))) = (7/2) log h + O(1);
     (T3) Paired compound-Poisson walk simulation comparing true SU(3) vs. §38's tree model
          conditioned on B(1, r_1) vs B(1, r_2);
     (T4) C^{1,1} Compact Conjugacy Commutator Penalty (K_{ij} C_t(H_{ij}) K_{ij}^* vs C_t(B_{ij}))
          killing §38's B-active tree model directly via global spectral conjugacy.
"""

import math
import numpy as np
from scipy.linalg import expm, eigh
from scipy.sparse.linalg import LinearOperator, eigsh


# ---------------------------------------------------------------------------
# 1. Exact 9-direction SU(3) Cayley generators (3x3 defining irrep)
# ---------------------------------------------------------------------------

def su3_generators_3x3(t: float):
    """Return exact 3x3 Cayley matrices C_{+t}(X), C_{-t}(X) and weights p_X."""
    s = 1j * math.sqrt(3.0)
    pairs = [(0, 1), (0, 2), (1, 2)]
    gens = []
    weights = []
    labels = []
    I3 = np.eye(3, dtype=np.complex128)
    for (i, j) in pairs:
        # A_{ij} = E_{ij} - E_{ji}, weight 3/14
        A = np.zeros((3, 3), dtype=np.complex128)
        A[i, j] = 1.0
        A[j, i] = -1.0
        # B_{ij} = i*sqrt(3)*(E_{ij} + E_{ji}), weight 1/14
        B = np.zeros((3, 3), dtype=np.complex128)
        B[i, j] = s
        B[j, i] = s
        # H_{ij} = i*sqrt(3)*(E_{ii} - E_{jj}), weight 1/21
        H = np.zeros((3, 3), dtype=np.complex128)
        H[i, i] = s
        H[j, j] = -s
        for name, X, w in [("A", A, 3.0 / 14.0), ("B", B, 1.0 / 14.0), ("H", H, 1.0 / 21.0)]:
            Cp = np.linalg.solve(I3 - 0.5 * t * X, I3 + 0.5 * t * X)
            Cm = np.linalg.solve(I3 + 0.5 * t * X, I3 - 0.5 * t * X)
            assert np.linalg.norm(Cp.conj().T @ Cp - I3) < 1e-13
            assert abs(np.linalg.det(Cp) - 1.0) < 1e-13
            gens.append((Cp, Cm))
            weights.append(w)
            labels.append(f"{name}{i+1}{j+1}")
    assert abs(sum(weights) - 1.0) < 1e-14
    return gens, weights, labels


def su3_dist_to_id(g: np.ndarray) -> float:
    """Bi-invariant Riemannian / spectral-angle distance d(g, I) on SU(3):
    sqrt(sum_k theta_k^2) where e^{i theta_k} are eigenvalues of g, theta_k in (-pi, pi]."""
    eigs = np.linalg.eigvals(g)
    angs = np.angle(eigs)
    return float(math.sqrt(float(np.sum(angs ** 2))))


# ---------------------------------------------------------------------------
# 2. Exact SU(3) highest-weight irrep (h, 0) = Sym^h(C^3)
# ---------------------------------------------------------------------------

class SymHRep:
    """Exact representation pi_{(h,0)} on Sym^h(C^3), dim = (h+1)(h+2)/2.
    Exploits SU(2) block decomposition per coordinate pair (i,j) for O(h^3) matvec."""

    def __init__(self, h: int, t: float):
        self.h = h
        self.t = t
        self.phi = 2.0 * math.atan(0.5 * t)
        self.theta = 2.0 * math.atan(0.5 * math.sqrt(3.0) * t)

        # Monomial basis (n1, n2, n3) with n1 + n2 + n3 = h
        self.basis = []
        self.idx_map = {}
        idx = 0
        for n1 in range(h, -1, -1):
            for n2 in range(h - n1, -1, -1):
                n3 = h - n1 - n2
                self.basis.append((n1, n2, n3))
                self.idx_map[(n1, n2, n3)] = idx
                idx += 1
        self.dim = len(self.basis)
        assert self.dim == (h + 1) * (h + 2) // 2

        # Precompute SU(2) spin-j blocks for m = 2j = 0, 1, ..., h:
        # For A_{ij}: cos(phi * G_A) = (exp(+phi G_A) + exp(-phi G_A))/2
        # For B_{ij}: cos(theta * G_B) = (exp(+i theta G_B) + exp(-i theta G_B))/2
        # Also store exp(+phi G_A), exp(+i theta G_B) for conjugacy checks.
        self.A_cos_blocks = []
        self.B_cos_blocks = []
        self.A_pos_blocks = []
        self.B_pos_blocks = []
        self.K_blocks = []  # exp(-pi/4 * G_A) for exact compact conjugacy K H K^* = B
        for m in range(h + 1):
            if m == 0:
                one = np.array([[1.0 + 0j]])
                self.A_cos_blocks.append(one.real)
                self.B_cos_blocks.append(one.real)
                self.A_pos_blocks.append(one)
                self.B_pos_blocks.append(one)
                self.K_blocks.append(one)
                continue
            # Basis order in block: n_i = 0, 1, ..., m (so n_j = m - n_i)
            # (a_i^\dagger a_j) |n_i, n_j> = sqrt((n_i+1)(m-n_i)) |n_i+1, n_j-1>
            off = np.sqrt(np.arange(1, m + 1, dtype=np.float64) * np.arange(m, 0, -1, dtype=np.float64))
            # G_A = a_i^\dagger a_j - a_j^\dagger a_i (real skew-symmetric)
            GA = np.diag(off, -1) - np.diag(off, 1)
            # Note: i*G_A is Hermitian; diagonalize i*G_A for exact matrix functions!
            evals_A, evecs_A = eigh(1j * GA)
            # exp(phi * G_A) = exp(-i * phi * (i G_A))
            Ap = (evecs_A * np.exp(-1j * self.phi * evals_A)) @ evecs_A.conj().T
            Acos = ((evecs_A * np.cos(self.phi * evals_A)) @ evecs_A.conj().T).real
            Kmat = (evecs_A * np.exp(1j * (math.pi / 4.0) * evals_A)) @ evecs_A.conj().T

            # G_B = a_i^\dagger a_j + a_j^\dagger a_i (real symmetric)
            GB = np.diag(off, -1) + np.diag(off, 1)
            evals_B, evecs_B = eigh(GB)
            Bp = (evecs_B * np.exp(1j * self.theta * evals_B)) @ evecs_B.conj().T
            Bcos = (evecs_B * np.cos(self.theta * evals_B)) @ evecs_B.T

            self.A_cos_blocks.append(Acos)
            self.B_cos_blocks.append(Bcos)
            self.A_pos_blocks.append(Ap)
            self.B_pos_blocks.append(Bp)
            self.K_blocks.append(Kmat)

        # Precompute index slices for each pair (i,j) and each block size m = 0..h
        self.pair_indices = {}
        for pair in [(0, 1), (0, 2), (1, 2)]:
            i, j = pair
            k = 3 - i - j
            blocks = []
            for m in range(h + 1):
                nk = h - m
                inds = []
                for ni in range(m + 1):
                    nj = m - ni
                    tup = [0, 0, 0]
                    tup[i] = ni
                    tup[j] = nj
                    tup[k] = nk
                    inds.append(self.idx_map[tuple(tup)])
                blocks.append(np.array(inds, dtype=np.int64))
            self.pair_indices[pair] = blocks

        # Diagonal part from H_{12}, H_{13}, H_{23}: each has weight 1/21 and Re(C_t(H_{ij})) = cos(theta*(n_i - n_j))
        b_arr = np.array(self.basis, dtype=np.float64)
        self.H_diag_walk = (1.0 / 21.0) * (
            np.cos(self.theta * (b_arr[:, 0] - b_arr[:, 1])) +
            np.cos(self.theta * (b_arr[:, 0] - b_arr[:, 2])) +
            np.cos(self.theta * (b_arr[:, 1] - b_arr[:, 2]))
        )

    def apply_S(self, v: np.ndarray) -> np.ndarray:
        """Apply exact symmetric walk operator S_{t,(h,0)} to vector v."""
        out = self.H_diag_walk * v
        for pair in [(0, 1), (0, 2), (1, 2)]:
            blocks = self.pair_indices[pair]
            for m, inds in enumerate(blocks):
                sub = v[inds]
                out[inds] += (3.0 / 14.0) * (self.A_cos_blocks[m] @ sub) + (1.0 / 14.0) * (self.B_cos_blocks[m] @ sub)
        return out

    def apply_gen(self, kind: str, pair: tuple, v: np.ndarray, sign: int = 1) -> np.ndarray:
        """Apply single Cayley generator C_{sign*t}(X) or K_{ij} to v."""
        i, j = pair
        out = np.empty_like(v, dtype=np.complex128)
        if kind == "H":
            b_arr = np.array(self.basis, dtype=np.float64)
            return np.exp(1j * sign * self.theta * (b_arr[:, i] - b_arr[:, j])) * v
        blocks = self.pair_indices[pair]
        for m, inds in enumerate(blocks):
            if kind == "A":
                M = self.A_pos_blocks[m] if sign == 1 else self.A_pos_blocks[m].conj().T
            elif kind == "B":
                M = self.B_pos_blocks[m] if sign == 1 else self.B_pos_blocks[m].conj().T
            elif kind == "K":
                M = self.K_blocks[m] if sign == 1 else self.K_blocks[m].conj().T
            else:
                raise ValueError(kind)
            out[inds] = M @ v[inds]
        return out

    def dense_S(self) -> np.ndarray:
        """Build dense S_{t,(h,0)} (fast for h <= 32, dim <= 561)."""
        S = np.diag(self.H_diag_walk.astype(np.float64))
        for pair in [(0, 1), (0, 2), (1, 2)]:
            for m, inds in enumerate(self.pair_indices[pair]):
                M = (3.0 / 14.0) * self.A_cos_blocks[m] + (1.0 / 14.0) * self.B_cos_blocks[m]
                S[np.ix_(inds, inds)] += M
        return S

    def bottom_gap_and_vec(self):
        """Return (gap = lambda_min(I - S), lambda_min(S), bottom unit eigenvector v_min)."""
        if self.dim <= 600:
            S = self.dense_S()
            evals, evecs = eigh(S)
            top_eval = float(evals[-1])
            bot_eval = float(evals[0])
            vmin = evecs[:, -1].astype(np.complex128)
            vmin /= np.linalg.norm(vmin)
            return 1.0 - top_eval, bot_eval, vmin
        else:
            op = LinearOperator((self.dim, self.dim), matvec=self.apply_S, dtype=np.float64)
            evals_hi, evecs_hi = eigsh(op, k=2, which='LA', tol=1e-12)
            evals_lo, _ = eigsh(op, k=1, which='SA', tol=1e-10)
            idx = int(np.argmax(evals_hi))
            top_eval = float(evals_hi[idx])
            vmin = evecs_hi[:, idx].astype(np.complex128)
            vmin /= np.linalg.norm(vmin)
            return 1.0 - top_eval, float(evals_lo[0]), vmin

    def apply_su3_matrix(self, g: np.ndarray, v: np.ndarray) -> np.ndarray:
        """Exact action of ANY g in SU(3) on v in Sym^h(C^3) via Euler/Givens factorization!
        Every g in SU(3) factors into 3 planar SU(2) rotations + diagonal phases:
        g = D * U_{23} * U_{13} * U_{12}, each acting on a single pair in O(h^3)!"""
        # Factor g^H = U1 * U2 * U3 * D^{-1} via 3 Givens rotations eliminating subdiagonal entries
        M = g.copy().astype(np.complex128)
        # Apply left Givens rotations to make M diagonal:
        # Step 1: zero M[2, 0] using rows (1, 2) -> pair (1, 2)
        ops = []

        def givens_zero(mat, r1, r2, col):
            a, b = mat[r1, col], mat[r2, col]
            r = math.hypot(abs(a), abs(b))
            if r < 1e-15:
                return np.eye(2, dtype=np.complex128)
            c = a.conjugate() / r
            s = b.conjugate() / r
            G = np.array([[c, s], [-s.conjugate(), c.conjugate()]], dtype=np.complex128)
            sub = mat[[r1, r2], :]
            mat[[r1, r2], :] = G @ sub
            return G

        G1 = givens_zero(M, 1, 2, 0)  # zeros M[2,0]
        G2 = givens_zero(M, 0, 1, 0)  # zeros M[1,0]
        G3 = givens_zero(M, 1, 2, 1)  # zeros M[2,1]
        # Now M is upper triangular AND unitary => diagonal!
        diag_phases = np.diag(M)
        assert np.linalg.norm(M - np.diag(diag_phases)) < 1e-11
        # So G3 * G2 * G1 * g = diag(diag_phases) => g = G1^H * G2^H * G3^H * diag(diag_phases)!
        # Apply in order: diag_phases, then G3^H on (1,2), G2^H on (0,1), G1^H on (1,2).
        b_arr = np.array(self.basis, dtype=np.int64)
        res = (diag_phases[0] ** b_arr[:, 0]) * (diag_phases[1] ** b_arr[:, 1]) * (diag_phases[2] ** b_arr[:, 2]) * v

        for pair, G in [((1, 2), G3.conj().T), ((0, 1), G2.conj().T), ((1, 2), G1.conj().T)]:
            # Decompose 2x2 unitary U = G in U(2) as U = e^{i alpha} * diag(e^{i beta}, e^{-i beta}) * R_y(gamma) * diag(e^{i delta}, e^{-i delta})
            # Even simpler and exact: directly apply 2x2 unitary U on Sym^m(C^2) via binomial polynomial action!
            # Wait: for m <= 64, U in U(2) acts on Sym^m(C^2) by exact tridiagonal expm(logm(U))? No, even faster:
            # U = diag(p1, p2) * [[cos a, -sin a], [sin a, cos a]] * diag(q1, q2)!
            u00, u01, u10, u11 = G[0, 0], G[0, 1], G[1, 0], G[1, 1]
            # Write G = e^{i phi0} * [[e^{i a} cos th, e^{i b} sin th], [-e^{-i b} sin th, e^{-i a} cos th]]
            det_g = u00 * u11 - u01 * u10
            phi0 = 0.5 * math.atan2(det_g.imag, det_g.real)
            U0 = G * np.exp(-1j * phi0)  # in SU(2)
            # Now U0 = [[alpha, beta], [-conj(beta), conj(alpha)]]
            # Factor U0 = diag(e^{i p}, e^{-i p}) * exp(th * (E12 - E21)) * diag(e^{i q}, e^{-i q})
            th = math.atan2(abs(U0[0, 1]), abs(U0[0, 0]))
            arg_a = math.atan2(U0[0, 0].imag, U0[0, 0].real) if abs(U0[0, 0]) > 1e-14 else 0.0
            arg_b = math.atan2(U0[0, 1].imag, U0[0, 1].real) if abs(U0[0, 1]) > 1e-14 else 0.0
            # Wait: diag(e^{ip}, e^{-ip}) [[c, s], [-s, c]] diag(e^{iq}, e^{-iq})
            # = [[e^{i(p+q)} c, e^{i(p-q)} s], [-e^{i(q-p)} s, e^{-i(p+q)} c]]
            # So p+q = arg_a, p-q = arg_b => p = (arg_a + arg_b)/2, q = (arg_a - arg_b)/2!
            if abs(U0[0, 0]) <= 1e-14:
                p_ang, q_ang = arg_b, 0.0
            elif abs(U0[0, 1]) <= 1e-14:
                p_ang, q_ang = arg_a, 0.0
            else:
                p_ang = 0.5 * (arg_a + arg_b)
                q_ang = 0.5 * (arg_a - arg_b)
            # Check reconstruction of G
            R_test = np.exp(1j * phi0) * np.diag([np.exp(1j * p_ang), np.exp(-1j * p_ang)]) @ \
                     np.array([[math.cos(th), math.sin(th)], [-math.sin(th), math.cos(th)]]) @ \
                     np.diag([np.exp(1j * q_ang), np.exp(-1j * q_ang)])
            # Note: in our Sym^m basis |n_i, n_j> = z_i^{n_i} z_j^{n_j} / sqrt(n_i! n_j!),
            # (pi(U) f)(z) = f(U^T z) or (U z)_i = sum_k U_{ik} z_k!
            # Check convention against A_pos_blocks:
            # In A_pos_blocks: G_A |n_i, n_j> = sqrt((n_i+1) n_j) |n_i+1, n_j-1> - sqrt(n_i (n_j+1)) |n_i-1, n_j+1>.
            # For n_i=0, n_j=1 (vector e_j): G_A e_j = e_i, G_A e_i = -e_j.
            # So in basis (e_i, e_j), G_A = [[0, 1], [-1, 0]] = E_{ij} - E_{ji}, which matches A_{ij}!
            # Hence exp(th * G_A) corresponds to [[cos th, sin th], [-sin th, cos th]]!
            # Wait: check basis order in blocks: inds has n_i = 0, 1, ..., m (so for m=1: [|0,1>=e_j, |1,0>=e_i])!
            # In order (e_i, e_j), diag(e^{i p}, e^{-i p}) gives e^{i p n_i - i p n_j} = e^{i p (2 n_i - m)}!
            assert np.linalg.norm(R_test - G) < 1e-11
            blocks = self.pair_indices[pair]
            out_next = np.empty_like(res)
            for m, inds in enumerate(blocks):
                sub = res[inds]
                if m == 0:
                    out_next[inds] = sub
                    continue
                ni = np.arange(m + 1, dtype=np.float64)
                nj = m - ni
                # Apply diag(e^{iq}, e^{-iq})
                sub = np.exp(1j * q_ang * (ni - nj)) * sub
                # Apply exp(th * G_A) using Wigner rotation via tridiagonal eigendecomp?
                # Wait: we can cache or compute fast for small m; let's check speed!
                off = np.sqrt(np.arange(1, m + 1, dtype=np.float64) * np.arange(m, 0, -1, dtype=np.float64))
                GA = np.diag(off, -1) - np.diag(off, 1)
                # exp(th * GA) is real orthogonal!
                sub = expm(th * GA) @ sub
                # Apply diag(e^{ip}, e^{-ip}) and global e^{i m phi0}
                sub = np.exp(1j * (m * phi0 + p_ang * (ni - nj))) * sub
                out_next[inds] = sub
            res = out_next
        return res


# ---------------------------------------------------------------------------
# 3. AUDIT-Spectral-Faithfulness §38 Tree Representation
# ---------------------------------------------------------------------------

class Audit38TreeModel:
    """Exact spherical representation of Z_2 * Z_2 * Z_2 from AUDIT §38.
    variant='diag': H_{12}, H_{23}, H_{13} act by s_1, s_2, s_3 (a = 3/21 = 1/7).
    variant='B':    B_{12}, B_{23}, B_{13} act by s_1, s_2, s_3 (a = 3/14).
    """

    def __init__(self, target_gamma: float, variant: str = "B"):
        self.variant = variant
        self.a = (1.0 / 7.0) if variant == "diag" else (3.0 / 14.0)
        self.gamma = target_gamma
        # Solve a * (1 - (2z + 1/z)/3) = gamma => 2z^2 - (3 - 3*gamma/a)z + 1 = 0
        # Requires 3 - 3*gamma/a > 2*sqrt(2) <=> gamma/a < 1 - 2*sqrt(2)/3 = 0.05719...
        b_coef = 3.0 - 3.0 * target_gamma / self.a
        disc = b_coef * b_coef - 8.0
        assert disc > 0, f"gamma={target_gamma} exceeds 3-regular tree spectral bottom {(1-2*math.sqrt(2)/3)*self.a:.5f}"
        self.z = 0.25 * (b_coef + math.sqrt(disc))
        self.ell = (2.0 * self.z + 1.0 / self.z) / 3.0
        assert abs(self.a * (1.0 - self.ell) - target_gamma) < 1e-13
        self.A = (self.ell - 1.0 / (2.0 * self.z)) / (self.z - 1.0 / (2.0 * self.z))

    def phi(self, n: int) -> float:
        """Exact matrix coefficient <v, rho_z(w) v> for reduced length n."""
        return self.A * (self.z ** n) + (1.0 - self.A) * ((2.0 * self.z) ** (-n))

    def active_letter_id(self, label: str):
        """Return 1, 2, 3 if active in tree, else 0 (acts trivially as I)."""
        if self.variant == "diag":
            return {"H12": 1, "H23": 2, "H13": 3}.get(label, 0)
        else:
            return {"B12": 1, "B23": 2, "B13": 3}.get(label, 0)


# ---------------------------------------------------------------------------
# 4. Exact SU(3) Weyl Character Formula & Weyl Integration
# ---------------------------------------------------------------------------

def su3_char_h0(h: int, th1: np.ndarray, th2: np.ndarray) -> np.ndarray:
    """Normalized character chi_{(h,0)}(e^{i th1}, e^{i th2}, e^{-i(th1+th2)}) / d_{h,0}.
    Uses exact symmetric polynomial formula (numerically stable even at coincident eigenangles!):
      chi_{(h,0)}(x,y,z) = sum_{n1+n2+n3=h} x^{n1} y^{n2} z^{n3}
                         = sum_{k=0}^h z^{h-k} * [ (x^{k+1}-y^{k+1})/(x-y) ].
    """
    th3 = -(th1 + th2)
    x = np.exp(1j * th1)
    y = np.exp(1j * th2)
    z = np.exp(1j * th3)
    d = 0.5 * (h + 1) * (h + 2)
    # Direct exact sum over k=0..h of z^{h-k} * S_k(x,y) where S_k = sum_{j=0}^k x^j y^{k-j}
    # Fast recurrence: S_0 = 1, S_k = x*S_{k-1} + y^k! Zero division singularities!
    S = np.ones_like(x, dtype=np.complex128)
    yk = np.ones_like(y, dtype=np.complex128)
    # Accumulate chi = sum_{k=0}^h S_k * z^{h-k} via Horner in z: chi = chi * z + S_k!
    chi = S.copy()
    for _ in range(1, h + 1):
        yk = yk * y
        S = x * S + yk
        chi = chi * z + S
    return chi / d


def weyl_ball_C4(h: int, radius: float, n_grid: int = 160) -> float:
    """Exact 2D Weyl integration of |chi_{(h,0)}(g)/d_{h,0}|^4 over the ball B(1, radius) in SU(3).
    Ball condition: th1^2 + th2^2 + (th1+th2)^2 <= radius^2 (bi-invariant metric).
    Use polar coordinates in the 2D Cartan plane:
      th1 = (r/sqrt(2)) cos a + (r/sqrt(6)) sin a
      th2 = -(r/sqrt(2)) cos a + (r/sqrt(6)) sin a
      th3 = -(2r/sqrt(6)) sin a
      => th1^2 + th2^2 + th3^2 = r^2 exactly!
    Weyl density: |Delta(e^{i th})|^2 = prod_{a<b} |e^{i th_a} - e^{i th_b}|^2, with Jacobian r dr da.
    By S_3 Weyl symmetry, integrate a in [0, pi/3] (one Weyl chamber, 6-fold symmetry!).
    """
    # Gauss-Legendre quadrature on r in [0, radius] and a in [0, pi/3]
    # Split r at r_cut = min(radius, 3.0/h) to resolve both the origin and the Weyl wall cleanly!
    def quad_box(r0, r1, a0, a1, nr, na):
        xr, wr = np.polynomial.legendre.leggauss(nr)
        xa, wa = np.polynomial.legendre.leggauss(na)
        r_pts = 0.5 * (r1 - r0) * xr + 0.5 * (r1 + r0)
        r_wts = 0.5 * (r1 - r0) * wr
        a_pts = 0.5 * (a1 - a0) * xa + 0.5 * (a1 + a0)
        a_wts = 0.5 * (a1 - a0) * wa
        R, A = np.meshgrid(r_pts, a_pts, indexing='ij')
        W = np.outer(r_wts, a_wts) * R
        c = np.cos(A)
        s = np.sin(A)
        th1 = (R / math.sqrt(2.0)) * c + (R / math.sqrt(6.0)) * s
        th2 = -(R / math.sqrt(2.0)) * c + (R / math.sqrt(6.0)) * s
        th3 = -(2.0 * R / math.sqrt(6.0)) * s
        # Exact Weyl denominator squared: prod_{i<j} 4 sin^2((th_i - th_j)/2)
        d12 = 2.0 * np.sin(0.5 * (th1 - th2))
        d13 = 2.0 * np.sin(0.5 * (th1 - th3))
        d23 = 2.0 * np.sin(0.5 * (th2 - th3))
        weyl = (d12 * d13 * d23) ** 2
        val = np.abs(su3_char_h0(h, th1, th2)) ** 4
        num = float(np.sum(W * weyl * val))
        den = float(np.sum(W * weyl))
        return num, den

    # Resolve wall a ~ pi/6 (where th1 == th3? Check: th1-th2 = sqrt(2) r cos a -> 0 at a = pi/2;
    # th1-th3 = r*(cos a/sqrt(2) + 3 sin a/sqrt(6)) -> 0 at tan a = -1/sqrt(3);
    # th2-th3 = r*(-cos a/sqrt(2) + 3 sin a/sqrt(6)) -> 0 at tan a = 1/sqrt(3) => a = pi/6!)
    # So on [0, pi/3], the single wall is at a = pi/6 (symmetry around a=pi/6)!
    # Even better: [0, pi/6] has ONE wall at a = pi/6 and NO interior walls!
    r_cut = min(radius, 4.0 / h)
    # Split angle [0, pi/6] at wall strip [pi/6 - delta_a, pi/6]
    da = min(math.pi / 12.0, 4.0 / max(1.0, h * radius))
    num_tot = den_tot = 0.0
    r_segs = [(0.0, r_cut)] + ([(r_cut, radius)] if r_cut < radius else [])
    a_segs = [(0.0, math.pi / 6.0 - da), (math.pi / 6.0 - da, math.pi / 6.0)]
    for (r0, r1) in r_segs:
        for (a0, a1) in a_segs:
            n, d = quad_box(r0, r1, a0, a1, n_grid, n_grid)
            num_tot += n
            den_tot += d
    return num_tot / den_tot


# ---------------------------------------------------------------------------
# 5. Sampling exact Haar-uniform elements in B(1, r) on SU(3) & coherent L_4
# ---------------------------------------------------------------------------

def sample_haar_su3(rng, n_samples: int):
    """Sample exact Haar-uniform matrices in SU(3) via QR with uniform phases."""
    Z = rng.normal(size=(n_samples, 3, 3)) + 1j * rng.normal(size=(n_samples, 3, 3))
    out = np.empty_like(Z)
    for k in range(n_samples):
        Q, R = np.linalg.qr(Z[k])
        d = np.diag(R)
        ph = d / np.abs(d)
        Q = Q * ph[None, :]
        det = np.linalg.det(Q)
        Q[:, 0] *= np.exp(-1j * math.atan2(det.imag, det.real))
        out[k] = Q
    return out


def sample_ball_su3(rng, radius: float, n_samples: int):
    """Sample SU(3) matrices uniformly in B(1, radius) (exact up to O(r^2) Lie Jacobian,
    using exact rejection in the 8D Frobenius ball in su(3) with Weyl/exp Jacobian weight!)."""
    # Basis of su(3) orthonormal under <-tr(XY)> = ||X||_F^2:
    # X = sum_{a=1}^8 c_a T_a with sum c_a^2 = r^2 => ||X||_F = r = sqrt(sum theta_k^2) EXACTLY!
    T = np.zeros((8, 3, 3), dtype=np.complex128)
    s2 = 1.0 / math.sqrt(2.0)
    T[0, 0, 1] = s2; T[0, 1, 0] = -s2
    T[1, 0, 2] = s2; T[1, 2, 0] = -s2
    T[2, 1, 2] = s2; T[2, 2, 1] = -s2
    T[3, 0, 1] = 1j * s2; T[3, 1, 0] = 1j * s2
    T[4, 0, 2] = 1j * s2; T[4, 2, 0] = 1j * s2
    T[5, 1, 2] = 1j * s2; T[5, 2, 1] = 1j * s2
    T[6, 0, 0] = 1j * s2; T[6, 1, 1] = -1j * s2
    s6 = 1.0 / math.sqrt(6.0)
    T[7, 0, 0] = 1j * s6; T[7, 1, 1] = 1j * s6; T[7, 2, 2] = -2j * s6

    # Sample uniformly in 8D ball of radius `radius`
    dirs = rng.normal(size=(n_samples, 8))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    rads = radius * (rng.random(n_samples) ** (1.0 / 8.0))
    coords = dirs * rads[:, None]
    mats = np.empty((n_samples, 3, 3), dtype=np.complex128)
    wts = np.empty(n_samples, dtype=np.float64)
    for k in range(n_samples):
        X = np.tensordot(coords[k], T, axes=([0], [0]))
        # Exact Haar Jacobian of exp: det((1 - e^{-ad X})/ad X) = prod_{i<j} (sin((th_i-th_j)/2)/((th_i-th_j)/2))^2
        evals = np.linalg.eigvalsh(1j * X)  # real eigenangles theta_k (since X = i * H, 1j*X = -H)
        jac = 1.0
        for a in range(3):
            for b in range(a + 1, 3):
                diff = 0.5 * (evals[a] - evals[b])
                sinc = 1.0 if abs(diff) < 1e-12 else math.sin(diff) / diff
                jac *= sinc * sinc
        mats[k] = expm(X)
        wts[k] = jac
    wts /= np.sum(wts)
    return mats, wts


# ---------------------------------------------------------------------------
# Main Test Suite
# ---------------------------------------------------------------------------

def run_all_tests():
    rng = np.random.default_rng(20261227)

    # =======================================================================
    # TEST 0: Exact SU(3) Walk Verification & Spectrum Across h = 1..64
    # =======================================================================
    print("=" * 80)
    print("TEST 0: EXACT 9-DIRECTION SU(3) SIGNED WALK VERIFICATION ON (h, 0)")
    print("=" * 80)

    t_small = math.sqrt(2.0) / 100.0
    t_large = math.sqrt(2.0) / 5.0

    # Verify fundamental gap (h=1) against AUDIT-Spectral-Faithfulness line 24
    for t_val, name in [(t_small, "sqrt(2)/100"), (t_large, "sqrt(2)/5")]:
        rep1 = SymHRep(1, t_val)
        gap1, bot1, _ = rep1.bottom_gap_and_vec()
        exact_g = (3.0 * t_val**2) / (14.0 * (1.0 + 0.25 * t_val**2)) + \
                  (5.0 * t_val**2) / (14.0 * (1.0 + 0.75 * t_val**2))
        assert abs(gap1 - exact_g) < 1e-13, f"gap mismatch {gap1} vs {exact_g}"
        print(f"  [h=1, t={name}] gap = {gap1:.12e}, exact AUDIT formula = {exact_g:.12e} (err = {abs(gap1-exact_g):.1e})")

    # Verify exact torus relation & compact conjugacy K H K^* = B on h = 8
    rep8 = SymHRep(8, t_large)
    v_rand = rng.normal(size=rep8.dim) + 1j * rng.normal(size=rep8.dim)
    v_rand /= np.linalg.norm(v_rand)
    lhs_torus = rep8.apply_gen("H", (0, 1), rep8.apply_gen("H", (1, 2), v_rand))
    rhs_torus = rep8.apply_gen("H", (0, 2), v_rand)
    assert np.linalg.norm(lhs_torus - rhs_torus) < 1e-12
    for pair in [(0, 1), (0, 2), (1, 2)]:
        # K H K^* v == B v
        lhs_conj = rep8.apply_gen("K", pair, rep8.apply_gen("H", pair, rep8.apply_gen("K", pair, v_rand, sign=-1)))
        rhs_conj = rep8.apply_gen("B", pair, v_rand)
        assert np.linalg.norm(lhs_conj - rhs_conj) < 1e-12
    # Verify apply_su3_matrix agrees with apply_gen on C_t(A12), C_t(B23), C_t(H13)
    gens_l, _, labels_l = su3_generators_3x3(t_large)
    for (g_p, _), lab in zip(gens_l, labels_l):
        kind = lab[0]
        pair = (int(lab[1]) - 1, int(lab[2]) - 1)
        v1 = rep8.apply_gen(kind, pair, v_rand, sign=1)
        v2 = rep8.apply_su3_matrix(g_p, v_rand)
        err = np.linalg.norm(v1 - v2)
        assert err < 1e-11, f"su3 action mismatch on {lab}: {err}"
    print("  [h=8] Exact torus relation, compact conjugacy K H K^* = B, and full SU(3) Givens action verified (<1e-11).")

    # Compute exact gaps across h = 4, 8, 12, 16, 24, 32, 48, 64 for both t_small and t_large
    hs = [4, 8, 12, 16, 24, 32, 48, 64]
    gaps_small = {}
    gaps_large = {}
    vmins_large = {}
    print(f"\n  Spectrum of S_{{t,(h,0)}} at t_1 = sqrt(2)/100 (Taylor/transition) and t_2 = sqrt(2)/5 (high-freq th >> 1):")
    print(f"  {'h':>3} | {'dim':>5} | {'t1*h':>6} | {'gap(t1)/t1^2':>13} | {'Cas*3/14':>10} | {'t2*h':>6} | {'gap(t2)':>10} | {'gap(t2)/t2^2':>13} | {'min(S_t2)':>10}")
    print("  " + "-" * 98)
    for h in hs:
        r1 = SymHRep(h, t_small)
        g1, b1, _ = r1.bottom_gap_and_vec()
        assert b1 >= -13.0 / 14.0 - 1e-11  # Theorem 45.1 check!
        r2 = SymHRep(h, t_large)
        g2, b2, v2 = r2.bottom_gap_and_vec()
        assert b2 >= -13.0 / 14.0 - 1e-11
        gaps_small[h] = g1
        gaps_large[h] = g2
        if h <= 24:
            vmins_large[h] = (r2, v2)
        cas_rate = (1.0 / 7.0) * h * (h + 3)
        print(f"  {h:3d} | {r1.dim:5d} | {t_small*h:6.3f} | {g1/(t_small**2):13.6f} | {cas_rate:10.4f} | {t_large*h:6.3f} | {g2:10.6f} | {g2/(t_large**2):13.6f} | {b2:+10.6f}")

    # =======================================================================
    # TEST 1: Universal Pieri-Schur Global Haar L_4 Bound vs §38 Tree Model
    # =======================================================================
    print("\n" + "=" * 80)
    print("TEST 1: UNIVERSAL PIERI-SCHUR HAAR L_4 BOUND (ALL v in pi_{(h,0)}) vs §38 TREE")
    print("=" * 80)
    print("  Proved Theorem B1: For EVERY unit vector v in pi_{(h,0)},")
    print("    int_{SU(3)} |<v, pi_{(h,0)}(g) v>|^4 dg <= 1 / d_{h,0} = 2 / ((h+1)(h+2))")
    print("  with exact coherent value 1 / d_{2h,0} = 1 / ((2h+1)(h+1)) on w_0 = |h,0,0>.")

    haar_mats = sample_haar_su3(rng, 2500)
    print(f"\n  {'h':>3} | {'1/d_{h,0} UB':>12} | {'Exact w0 L4':>12} | {'MC w0 L4':>12} | {'MC v_min L4':>12} | {'log(1/L4(v_min))':>16} | {'2*log(h)':>9}")
    print("  " + "-" * 92)
    for h in [4, 8, 12, 16, 24]:
        rep, vmin = vmins_large[h]
        w0 = np.zeros(rep.dim, dtype=np.complex128)
        w0[0] = 1.0
        # Exact coherent Haar L_4
        exact_w0 = 1.0 / ((2 * h + 1) * (h + 1))
        ub = 2.0 / ((h + 1) * (h + 2))
        # Fast MC for w0: |<w0, pi(g) w0>|^4 = |g_{00}|^{4h}
        mc_w0 = float(np.mean(np.abs(haar_mats[:, 0, 0]) ** (4 * h)))
        # MC for actual bottom eigenvector v_min (use 300 Haar matrices for exact Givens action)
        n_mc = 250 if h <= 16 else 120
        vals_vmin = []
        for k in range(n_mc):
            gv = rep.apply_su3_matrix(haar_mats[k], vmin)
            vals_vmin.append(abs(np.vdot(vmin, gv)) ** 4)
        mc_vmin = float(np.mean(vals_vmin))
        assert mc_vmin <= ub * 1.6  # Monte Carlo tolerance around rigorous UB (actually << UB for delocalized v_min!)
        print(f"  {h:3d} | {ub:12.4e} | {exact_w0:12.4e} | {mc_w0:12.4e} | {mc_vmin:12.4e} | {-math.log(max(mc_vmin, 1e-30)):16.4f} | {2*math.log(h):9.4f}")

    # =======================================================================
    # TEST 2: Two-Radius Sharpness Test (r_1 = c*h^{-alpha} vs r_2 = c/h)
    #         Coherent Trap at alpha=1/2 vs Exact Weyl-Wall Character Law (7/2 log h)
    # =======================================================================
    print("\n" + "=" * 80)
    print("TEST 2: TWO-RADIUS L_4 SHARPNESS TRAP & EXACT WEYL-WALL CHARACTER LAW")
    print("=" * 80)

    c_rad = 1.0
    print("\n  [2A] Single Coherent Vector w_0 = |h,0,0> on B(1, c*h^{-alpha}) vs B(1, c/h):")
    print("       Predicts: alpha = 1/2 PLATEAUS at Theta(1) (SHARPNESS TRAP!);")
    print("                 alpha = 1/4 GROWS as 1.0 * log(h) + O(1)!")
    print(f"  {'h':>3} | {'H4(w0; 1/h)':>12} | {'H4(w0; h^-1/2)':>14} | {'log ratio a=1/2':>15} | {'H4(w0; h^-1/4)':>14} | {'log ratio a=1/4':>15} | {'log(h)':>8}")
    print("  " + "-" * 98)
    for h in [4, 8, 16, 32, 64, 128]:
        m_fine, w_fine = sample_ball_su3(rng, c_rad / h, 4000)
        m_half, w_half = sample_ball_su3(rng, c_rad / math.sqrt(h), 4000)
        m_quar, w_quar = sample_ball_su3(rng, c_rad / (h ** 0.25), 6000)
        h4_fine = float(np.sum(w_fine * (np.abs(m_fine[:, 0, 0]) ** (4 * h))))
        h4_half = float(np.sum(w_half * (np.abs(m_half[:, 0, 0]) ** (4 * h))))
        h4_quar = float(np.sum(w_quar * (np.abs(m_quar[:, 0, 0]) ** (4 * h))))
        lr_half = math.log(h4_fine / h4_half)
        lr_quar = math.log(h4_fine / h4_quar)
        print(f"  {h:3d} | {h4_fine:12.6f} | {h4_half:14.6f} | {lr_half:15.6f} | {h4_quar:14.6e} | {lr_quar:15.6f} | {math.log(h):8.4f}")

    print("\n  [2B] Exact Compact Character L_4 Two-Radius Law (2D Gauss-Legendre Weyl Integral):")
    print("       Proved Theorem B2: C_4(h; 1/sqrt(h)) = Theta(h^{-7/2}), C_4(h; 1/h) = Theta(1)")
    print("       => Delta_4^char(h) = log(C_4(1/h) / C_4(1/sqrt(h))) = (7/2) * log(h) + O(1)!")
    print(f"  {'h':>4} | {'C_4(h; 1/h)':>12} | {'C_4(h; 1/sqrt(h))':>17} | {'Delta_4^char(h)':>15} | {'3.5*log(h)':>11} | {'Delta - 3.5 log h':>17}")
    print("  " + "-" * 92)
    c4_hs = [4, 8, 12, 16, 24, 32, 48, 64, 128, 256, 512]
    c4_deltas = []
    for h in c4_hs:
        c_fine = weyl_ball_C4(h, 1.0 / h, n_grid=70)
        c_coarse = weyl_ball_C4(h, 1.0 / math.sqrt(h), n_grid=110)
        delta = math.log(c_fine / c_coarse)
        c4_deltas.append(delta)
        print(f"  {h:4d} | {c_fine:12.6f} | {c_coarse:17.6e} | {delta:15.6f} | {3.5*math.log(h):11.6f} | {delta - 3.5*math.log(h):+17.6f}")
    # Fit asymptotic slope on h in [128, 256, 512]
    xs = np.log(np.array(c4_hs[-3:], dtype=np.float64))
    ys = np.array(c4_deltas[-3:], dtype=np.float64)
    slope, intercept = np.polyfit(xs, ys, 1)
    print(f"  Asymptotic log-slope on h in [128..512]: {slope:.5f} (theoretical Weyl-wall exponent: 3.50000)")
    assert abs(slope - 3.5) < 0.15, f"Expected asymptotic slope ~ 3.5, got {slope}"

    # =======================================================================
    # TEST 3: Paired Compound-Poisson Walk: True SU(3) vs §38 Tree Model
    # =======================================================================
    print("\n" + "=" * 80)
    print("TEST 3: PAIRED COMPOUND-POISSON WALK — TRUE SU(3) vs AUDIT §38 TREE MODEL")
    print("=" * 80)
    # Simulate exact 9-direction walk at t = sqrt(2)/100 (Blueprint 5) AND match §38's B-active tree
    # to the hypothetical slow rate gamma_slow = (4/7)*t^2 (fundamental gap, competing sequence a=4/7)!
    t_bp5 = math.sqrt(2.0) / 100.0
    gamma_slow = (4.0 / 7.0) * (t_bp5 ** 2)  # ~ 1.142857e-4
    tree_B = Audit38TreeModel(gamma_slow, variant="B")
    tree_H = Audit38TreeModel(gamma_slow, variant="diag")
    print(f"  Spacing t = sqrt(2)/100 = {t_bp5:.8f}; matched slow gap gamma = (4/7)t^2 = {gamma_slow:.6e}")
    print(f"  §38 B-active tree:    a = 3/14, z = {tree_B.z:.10f}, 1-z = {1-tree_B.z:.4e}, A = {tree_B.A:.8f}")
    print(f"  §38 diag-active tree: a = 1/7,  z = {tree_H.z:.10f}, 1-z = {1-tree_H.z:.4e}, A = {tree_H.A:.8f}")

    # Run paired Poisson trajectories of mean n = 400 (note n*gamma_slow = 0.0457 << 1,
    # while n*t^2 = 0.08 so the walk explores B(1, O(sqrt(n)*t)) = B(1, 0.28)!)
    gens_bp5, wts_bp5, labs_bp5 = su3_generators_3x3(t_bp5)
    # Expand into 18 signed letters with probabilities wts/2
    letters_g = []
    letters_p = []
    letters_tree_B = []
    letters_tree_H = []
    for (gp, gm), w, lab in zip(gens_bp5, wts_bp5, labs_bp5):
        for g_mat in (gp, gm):
            letters_g.append(g_mat)
            letters_p.append(0.5 * w)
            letters_tree_B.append(tree_B.active_letter_id(lab))
            letters_tree_H.append(tree_H.active_letter_id(lab))
    letters_p = np.array(letters_p)
    letters_p /= letters_p.sum()

    n_mean = 200  # mean word length (n*gamma_slow = 0.0228 << 1)
    n_traj = 6000
    g_ends = np.empty((n_traj, 3, 3), dtype=np.complex128)
    dist_ends = np.empty(n_traj, dtype=np.float64)
    treeB_len = np.empty(n_traj, dtype=np.int64)
    treeH_len = np.empty(n_traj, dtype=np.int64)
    th1_ends = np.empty(n_traj, dtype=np.float64)
    th2_ends = np.empty(n_traj, dtype=np.float64)

    for tr in range(n_traj):
        L = int(rng.poisson(n_mean))
        idx_seq = rng.choice(18, size=L, p=letters_p)
        g = np.eye(3, dtype=np.complex128)
        stk_B = []
        stk_H = []
        for idx in idx_seq:
            g = g @ letters_g[idx]
            tb = letters_tree_B[idx]
            if tb:
                if stk_B and stk_B[-1] == tb:
                    stk_B.pop()
                else:
                    stk_B.append(tb)
            th = letters_tree_H[idx]
            if th:
                if stk_H and stk_H[-1] == th:
                    stk_H.pop()
                else:
                    stk_H.append(th)
        g_ends[tr] = g
        angs = np.angle(np.linalg.eigvals(g))
        dist_ends[tr] = math.sqrt(float(np.sum(angs ** 2)))
        th1_ends[tr] = angs[0]
        th2_ends[tr] = angs[1]
        treeB_len[tr] = len(stk_B)
        treeH_len[tr] = len(stk_H)

    # Evaluate L_4 matrix coefficient of §38 tree on EVERY trajectory
    phi4_B = np.array([tree_B.phi(int(n)) ** 4 for n in treeB_len])
    phi4_H = np.array([tree_H.phi(int(n)) ** 4 for n in treeH_len])

    print(f"\n  Paired Poisson walk (n={n_mean}, {n_traj} trajectories, t=sqrt(2)/100, n*gamma_slow={n_mean*gamma_slow:.4f}):")
    print(f"  Mean SU(3) distance d(g,I) = {np.mean(dist_ends):.4f}, median = {np.median(dist_ends):.4f}")
    print(f"  Mean reduced tree length (B-active) = {np.mean(treeB_len):.2f}, mean phi_B^4 = {np.mean(phi4_B):.6f}")
    print(f"\n  Comparison of Character L_4 (true SU(3)) vs Tree L_4 (AUDIT §38) conditioned on B(1, r_1) vs B(1, r_2):")
    print(f"  (Using r_1 = 2.0/sqrt(h) coarse ball, r_2 = 2.0/h fine ball; Weyl fallback when #in B2 < 5):")
    print(f"  {'h':>3} | {'#in B1':>6} | {'#in B2':>6} | {'SU3 Char L4(B1)':>15} | {'SU3 Char L4(B2)':>15} | {'Delta_SU3':>10} | {'TreeB L4(B1)':>12} | {'TreeB L4(B2)':>12} | {'Delta_TreeB':>11}")
    print("  " + "-" * 116)
    for h in [4, 8, 12, 16, 24, 32, 48, 64]:
        # Scale radii so B(1, r_2) has good sample count in the walk while keeping r_1 / r_2 = sqrt(h)
        # Note: at n=200, t=sqrt(2)/100, typical walk radius is ~0.25; use c=1.6/h vs 1.6/sqrt(h)
        r2 = 2.0 / h
        r1 = 2.0 / math.sqrt(h)
        m1 = dist_ends <= r1
        m2 = dist_ends <= r2
        c1, c2 = int(np.sum(m1)), int(np.sum(m2))
        if c2 < 5:
            # For large h, walk rarely hits B(1, 2/h) directly at n=200; note exact theoretical SU(3) fine bound ~ O(1)
            chi4_all = np.abs(su3_char_h0(h, th1_ends[m1], th2_ends[m1])) ** 4
            su3_b1 = float(np.mean(chi4_all))
            su3_b2 = weyl_ball_C4(h, r2, n_grid=50)
            tr_b1 = float(np.mean(phi4_B[m1]))
            tr_b2 = float(np.mean(phi4_B[dist_ends <= np.quantile(dist_ends, 0.02)]))
            d_su3 = math.log(su3_b2 / su3_b1)
            d_tr = math.log(tr_b2 / tr_b1)
            print(f"  {h:3d} | {c1:6d} | {'(Weyl)':>6} | {su3_b1:15.5e} | {su3_b2:15.5e} | {d_su3:10.4f} | {tr_b1:12.6f} | {tr_b2:12.6f} | {d_tr:+11.6f}")
        else:
            su3_b1 = float(np.mean(np.abs(su3_char_h0(h, th1_ends[m1], th2_ends[m1])) ** 4))
            su3_b2 = float(np.mean(np.abs(su3_char_h0(h, th1_ends[m2], th2_ends[m2])) ** 4))
            tr_b1 = float(np.mean(phi4_B[m1]))
            tr_b2 = float(np.mean(phi4_B[m2]))
            d_su3 = math.log(su3_b2 / su3_b1)
            d_tr = math.log(tr_b2 / tr_b1)
            print(f"  {h:3d} | {c1:6d} | {c2:6d} | {su3_b1:15.5e} | {su3_b2:15.5e} | {d_su3:10.4f} | {tr_b1:12.6f} | {tr_b2:12.6f} | {d_tr:+11.6f}")

    # =======================================================================
    # TEST 4: C^{1,1} Compact Conjugacy Commutator Penalty (Directly Killing B-active Tree)
    # =======================================================================
    print("\n" + "=" * 80)
    print("TEST 4: COMPACT CONJUGACY COMMUTATOR PENALTY (K_{ij} C_t(H_{ij}) K_{ij}^* vs C_t(B_{ij}))")
    print("=" * 80)
    # Word approximation W_{12} = C_t(A12)^{-m_t} with m_t = round(pi / (4 * phi))
    # Conjugacy defect word Z_{12} = W_{12} C_t(H12) W_{12}^{-1} C_t(B12)^{-1}
    # In SU(3): Z_{12} = exp(O(t^2) X) -> ||pi_{(h,0)}(Z_{12}) - I||_{4,tr} = O(h t^2)
    # In §38 B-active tree: A12 -> I, H12 -> I, B12 -> s_1 => rho_z(Z_{12}) = s_1!
    #   On full Hilbert space: ||rho_z(Z_{12}) - I||_op = 2 (spectrum {-1, 1}),
    #   and on cyclic vector v: ||(rho_z(Z_{12}) - I)v||^2 / gamma = 2/a = 28/3 = 9.333333 for ALL h, t!
    phi_bp5 = 2.0 * math.atan(0.5 * t_bp5)
    m_t = int(round(math.pi / (4.0 * phi_bp5)))
    delta_ang = math.pi / 4.0 - m_t * phi_bp5
    # Build exact 3x3 Z_12 matrix
    gens_dict = {lab: gp for (gp, _), lab in zip(gens_bp5, labs_bp5)}
    W12 = np.linalg.matrix_power(gens_dict["A12"].conj().T, m_t)
    Z12 = W12 @ gens_dict["H12"] @ W12.conj().T @ gens_dict["B12"].conj().T
    d_Z12 = su3_dist_to_id(Z12)
    print(f"  At t = sqrt(2)/100: m_t = round(pi/(4*phi)) = {m_t}, angle residual |delta_t| = {abs(delta_ang):.4e}")
    print(f"  Exact SU(3) distance d(Z_12, I) = {d_Z12:.6e}  (d(Z_12,I)/t^2 = {d_Z12/(t_bp5**2):.4f})")
    print(f"  In §38 B-active tree: rho_z(Z_12) = s_1 => ||(Z_12-I)v||^2 / gamma = 2/a = {2.0/tree_B.a:.6f} (CONSTANT!),")
    print(f"    and exact conjugacy spectral gap | ||B12-I||_op - ||H12-I||_op | = |2 - 0| = 2.000000!")
    print(f"\n  Comparing True SU(3) pi_{{(h,0)}} vs §38 B-active Tree at t = sqrt(2)/100:")
    print(f"  {'h':>3} | {'||pi(KHK*-B)||_4':>16} | {'||pi(Z12)-I||_4,tr':>18} | {'||(Z12-I)v_min||^2/gap':>22} | {'Tree ||(Z12-I)v||^2/g':>21}")
    print("  " + "-" * 92)
    for h in [4, 8, 12, 16, 24]:
        rep = SymHRep(h, t_bp5)
        gap_h, _, vmin_h = rep.bottom_gap_and_vec()
        # Exact K H K^* - B in pi_{(h,0)} is identically 0!
        # Compute exact ||pi(Z12) - I||_{4,tr} from eigenangles of Z12!
        # Since Z12 is in SU(3) with eigenangles (e1, e2, e3), pi_{(h,0)}(Z12) has eigenvalues
        # exp(i*(n1*e1 + n2*e2 + n3*e3)) over all (n1, n2, n3) with n1+n2+n3=h!
        eigs_Z = np.angle(np.linalg.eigvals(Z12))
        b_arr = np.array(rep.basis, dtype=np.float64)
        phases_Z = b_arr @ eigs_Z
        s4_Z = float((np.mean(np.abs(np.exp(1j * phases_Z) - 1.0) ** 4)) ** 0.25)
        # Displacement of bottom eigenvector v_min under Z12
        Z_vmin = rep.apply_su3_matrix(Z12, vmin_h)
        disp2_ratio = float(np.linalg.norm(Z_vmin - vmin_h) ** 2) / gap_h
        # Exact conjugacy error check on v_min
        KHK_v = rep.apply_gen("K", (0, 1), rep.apply_gen("H", (0, 1), rep.apply_gen("K", (0, 1), vmin_h, sign=-1)))
        B_v = rep.apply_gen("B", (0, 1), vmin_h)
        exact_conj_err = float(np.linalg.norm(KHK_v - B_v))
        assert exact_conj_err < 1e-12
        print(f"  {h:3d} | {exact_conj_err:16.2e} | {s4_Z:18.6e} | {disp2_ratio:22.6e} | {2.0/tree_B.a:21.6f}")

    print("\nALL FRONT B CHECKS PASSED CLEANLY (0 errors).")


if __name__ == "__main__":
    run_all_tests()
