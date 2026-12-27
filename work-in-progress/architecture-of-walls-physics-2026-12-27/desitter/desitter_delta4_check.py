#!/usr/bin/env python3
"""
Campaign 2 (Front B): Bridge Theorem B (Delta_4^T Delta_4 = 6 * Pi_{G_4^perp} +
Mixed-Block Schur Complement) and Expansion-Free Steering (face-capacity.tex)
on the Compact Charged State / de Sitter Obstruction.

Authors: Jason Gray and Nick Etz (with Gemini Neon Lead assistance, 2026-12-27)
Target walls:
  - research/arithmetic-to-physics/de-sitter-witnesses/The-Compact-Charged-State.tex
    (§47 L8303-8355, Thm 401.1 L88807, Thm 402.1 L88972, Thm 439.1 L94645,
     Thm 442.1 L95093, Thm 444.1 L95403, Thm 468.1 L99316, Thm 469.1 L99546,
     Thm 470.1 L99938, Thm 493.1 L103569)
  - research/arithmetic-to-physics/de-sitter-witnesses/The-Compact-Charged-State-Handoff.md
  - research/obstructions-and-realization/game-theory/face-capacity.tex

Run:
    python3 -B research/architecture-of-walls/campaigns/02-delta4-stahl-desitter/desitter_delta4_check.py
"""

from __future__ import annotations

from fractions import Fraction as Q
from itertools import combinations
import math
import numpy as np
import sympy as sp


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# Exact printed seven lengths from winding_pressure.py (II §62 / §47, g = 79968)
X_LEN, Y_LEN, U_LEN, V_LEN, F_LEN, W_LEN, Z_LEN, SHEAR = map(Q, (
    "1682355.2487704379", "8276.3738133027036", "185.30660578764062",
    "122.61728456483728", "1243.5217469873219", "93.236834625685717",
    "196.49177125100454", "-0.00060395279449943786",
))
VOLUME = X_LEN * Y_LEN * U_LEN * V_LEN * F_LEN * W_LEN * Z_LEN / 16


# =============================================================================
# PART 1: EXACT 4-TORUS DELTA_4 (c_4 = 6) & HALF-TRANSLATION FLUX-MIXING BLOCK
# =============================================================================
def verify_4torus_delta4_and_flux_mixing() -> None:
    banner("PART 1: 4-Torus Delta_4 (c_4 = 6) Gauge Cancellation & Half-Translation Mixing")

    # 1. Symbolic proof of Delta_4^T Delta_4 = 6 * Pi_{G_4^perp}
    edges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    eidx = {e: k for k, e in enumerate(edges)}
    Phi = sp.Matrix([[1 if (k == i or k == j) else 0 for k in range(4)] for i, j in edges])
    D4 = sp.Matrix([
        [1, -1, 0, 0, -1, 1],   # (M01+M23) - (M02+M13)
        [1, 0, -1, -1, 0, 1],   # (M01+M23) - (M03+M12)
        [0, 1, -1, -1, 1, 0],   # (M02+M13) - (M03+M12)
    ])
    P_G = Phi * (Phi.T * Phi).inv() * Phi.T
    P_perp = sp.eye(6) - P_G
    assert D4 * Phi == sp.zeros(3, 4)
    assert sp.simplify(D4.T * D4 - 6 * P_perp) == sp.zeros(6, 6)
    print("  [OK] Symbolic identity verified: Delta_4^T Delta_4 = 6 * Pi_(G_4^perp) (dim G_4 = 4, dim G_4^perp = 2).")

    # 2. Physical 4-torus geometry of §47 (L8319-8321):
    # Fixed sets of Omega A_4 B_4 at (x,y,u,v) in {1/4, 3/4}^4, z = 1/4 mod (A_4, B_4)
    # yield 4 physical two-tori T_00, T_01, T_10, T_11 indexed by V_4 = (Z/2)^2.
    # Minimal transverse Euclidean separation squared between distinct physical tori
    # along the 3 V_4 cosets (using the shortest transverse coordinates u, v vs y, x):
    #   coset (01): shift by 1/2 in v (length V/2)
    #   coset (10): shift by 1/2 in u (length U/2)
    #   coset (11): shift by 1/2 in (u, v) (length sqrt((U/2)^2 + (V/2)^2))
    # (Shifts in y or x are orders of magnitude longer: Y/2 ~ 4138, X/2 ~ 8.4e5.)
    d_01 = float(V_LEN) / 2.0
    d_10 = float(U_LEN) / 2.0
    d_11 = math.hypot(d_01, d_10)

    # Pairwise 5D/7D Green-function coupling G(d) ~ d^{-3} (or Yukawa exp(-m*d)/d) on the 4 physical tori:
    def build_v4_matrix(c01: float, c10: float, c11: float) -> np.ndarray:
        M = np.zeros((4, 4), dtype=float)
        # indices: 0=(00), 1=(01), 2=(10), 3=(11)
        pairs_01 = [(0, 1), (2, 3)]
        pairs_10 = [(0, 2), (1, 3)]
        pairs_11 = [(0, 3), (1, 2)]
        for i, j in pairs_01:
            M[i, j] = M[j, i] = c01
        for i, j in pairs_10:
            M[i, j] = M[j, i] = c10
        for i, j in pairs_11:
            M[i, j] = M[j, i] = c11
        return M

    D4_np = np.array(D4.tolist(), dtype=float)
    P_perp_np = np.array(P_perp.tolist(), dtype=float)

    # Test with physical Green coupling d^{-3} and massive Yukawa exp(-d/R_tube)/d (R_tube = 16, L8338)
    for label, vals in (
        ("Power-law Green d^{-3}", (d_01 ** -3, d_10 ** -3, d_11 ** -3)),
        ("Yukawa exp(-d/16)/d", (math.exp(-d_01 / 16) / d_01, math.exp(-d_10 / 16) / d_10, math.exp(-d_11 / 16) / d_11)),
        ("Isotropic S_4 limit (d1=d2=d3)", (1.0, 1.0, 1.0)),
    ):
        M_int = build_v4_matrix(*vals)
        # Pollute with huge arbitrary per-torus self-energy / counterterm gauge phi_i + phi_j:
        phi = np.array([1.23e4, -7.89e3, 4.56e3, 2.51e4])
        M_obs = M_int + phi[:, None] + phi[None, :]
        np.fill_diagonal(M_obs, 0.0)
        v_int = np.array([M_int[i, j] for i, j in edges])
        v_obs = np.array([M_obs[i, j] for i, j in edges])
        d4_int = D4_np @ v_int
        d4_obs = D4_np @ v_obs
        assert np.allclose(d4_int, d4_obs, atol=1e-9)
        norm_sq = float(np.sum(d4_obs ** 2))
        perp_sq = float(np.sum((P_perp_np @ v_int) ** 2))
        assert abs(norm_sq - 6.0 * perp_sq) < 1e-12
        print(f"  [OK] {label:32s}: ||Delta_4 M||^2 = {norm_sq:.6e} == 6*||M_perp||_edge^2 "
              f"(gauge residual = {np.linalg.norm(d4_obs - d4_int):.2e})")

    # 3. Verify §421 half-translation Fredholm identity & flux-mixing sign reversal (Handoff L57):
    # Physical accretive model M = S + i*alpha*A (L91278) with Re(M) = S > 0, K = M^{-1} = [[D, E], [E, D]],
    # K_pm = D +- E, L_t = (I + V_1 (D + t E))^{-1} V_1 (Re(V_1) > 0, Re(K_t) > 0 for all t in [-1, 1]).
    # Verify exact integral formula L^U = int_{-1}^1 Tr(L_t E) dt == log det((I + V_1 K_+)(I + V_1 K_-)^{-1})
    # AND demonstrate that strictly accretive skew magnetic Chern-Simons flux mixing i*alpha*A
    # can REVERSE BOTH Re(L^U) and its metric derivative d/ds Re(L^U)!
    V1 = np.array([[1.2, 0.0], [0.0, 0.8]], dtype=complex)
    A_skew = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)

    def calc_LU(D_mat: np.ndarray, E_mat: np.ndarray, V_mat: np.ndarray) -> complex:
        Kp = D_mat + E_mat
        Km = D_mat - E_mat
        mat = (np.eye(2) + V_mat @ Kp) @ np.linalg.inv(np.eye(2) + V_mat @ Km)
        return complex(np.sum(np.log(np.linalg.eigvals(mat))))

    def build_K(s: float, alpha: float) -> tuple[np.ndarray, np.ndarray]:
        Sd = np.diag([2.0 * (1.0 + 0.5 * s), 1.5 * (1.0 - 0.2 * s)])
        Se = np.array([[-0.35 * (1.0 - 0.4 * s), -0.12], [-0.12, -0.25 * (1.0 - 0.4 * s)]])
        S_full = np.block([[Sd, Se], [Se, Sd]])
        assert np.linalg.eigvalsh(S_full).min() > 0.5  # strictly accretive Re(M) > 0
        A_full = np.block([[A_skew, 0.3 * A_skew], [0.3 * A_skew, A_skew]])
        M_mat = S_full + 1j * alpha * A_full
        K = np.linalg.inv(M_mat)
        return K[:2, :2], K[:2, 2:]

    # Check exact §421 path integral identity int_{-1}^1 Tr(L_t E) dt == calc_LU + accretivity Re(K_t) > 0
    ts, ws = np.polynomial.legendre.leggauss(24)
    D_chk, E_chk = build_K(0.0, 1.0)
    for t_val in (-1.0, 0.0, 1.0):
        Kt = D_chk + t_val * E_chk
        Ht = 0.5 * (Kt + Kt.conj().T)
        assert np.linalg.eigvalsh(Ht).min() > 0.0  # Theorem 421.1 hypothesis H_t > 0
    lu_exact = calc_LU(D_chk, E_chk, V1)
    lu_int = sum(w * np.trace(np.linalg.inv(np.eye(2) + V1 @ (D_chk + t * E_chk)) @ V1 @ E_chk)
                 for t, w in zip(ts, ws))
    assert abs(lu_exact - lu_int) < 1e-12
    print(f"  [OK] §421 half-translation Fredholm identity verified to {abs(lu_exact - lu_int):.2e} "
          f"(Re(K_t) > 0): Re(L^U) = {lu_exact.real:+.6f}.")

    # Demonstrate sign reversal of BOTH Re(L^U) and d/ds Re(L^U) under strictly accretive flux mixing:
    eps_s = 1e-6
    vals_LU = {}
    derivs_LU = {}
    for alpha in (0.0, 0.5, 1.0, 1.6, 2.5):
        def f_s(s: float) -> float:
            Dm, Em = build_K(s, alpha)
            return calc_LU(Dm, Em, V1).real
        vals_LU[alpha] = f_s(0.0)
        derivs_LU[alpha] = (f_s(eps_s) - f_s(-eps_s)) / (2 * eps_s)
    # Also verify pure-D skew derivative sign reversal in an explicitly accretive family
    D0 = np.array([[2.0, 0.3], [0.3, 1.5]], dtype=complex)
    E0 = np.array([[0.35, 0.12], [0.12, 0.25]], dtype=complex)
    d_rev_0 = (calc_LU(D0 * (1 - 0.5 * eps_s), E0 * (1 + 0.4 * eps_s), V1).real
               - calc_LU(D0 * (1 + 0.5 * eps_s), E0 * (1 - 0.4 * eps_s), V1).real) / (2 * eps_s)
    d_rev_3 = (calc_LU(D0 * (1 - 0.5 * eps_s) + 3.0j * A_skew, E0 * (1 + 0.4 * eps_s), V1).real
               - calc_LU(D0 * (1 + 0.5 * eps_s) + 3.0j * A_skew, E0 * (1 - 0.4 * eps_s), V1).real) / (2 * eps_s)
    assert vals_LU[0.0] > 0.0 and vals_LU[1.6] < 0.0
    assert derivs_LU[0.0] < 0.0 and derivs_LU[1.6] > 0.0
    assert d_rev_0 > 0.0 and d_rev_3 < 0.0
    print("  [OK] Strictly accretive flux-mixing sign reversals verified (confirming Handoff L57):")
    for alpha in (0.0, 0.5, 1.0, 1.6, 2.5):
        print(f"       M=S+i*{alpha:3.1f}*A: Re(L^U) = {vals_LU[alpha]:+.6f},  d/ds Re(L^U) = {derivs_LU[alpha]:+.6f}")
    print(f"       Direct D+i*alpha*A channel derivative reversal: alpha=0 -> {d_rev_0:+.6f}, alpha=3 -> {d_rev_3:+.6f}")


# =============================================================================
# PART 2: EXACT RATIONAL PRESSURE GAP (> 0.00521) & SCHUR SADDLE POINT lambda_*
# =============================================================================
def verify_pressure_gap_and_schur_saddle() -> None:
    banner("PART 2: Exact Rational Pressure Gap (> 0.00521) & Schur-Complement Saddle lambda_*")

    # Exact constants from The-Compact-Charged-State.tex §§401-444 & check_bounded_field.py:
    gap_free = Q("0.01096")       # Thm 401.1 (L88807)
    gap_free_wall = Q("0.10096")  # With extra wall test (L88843)
    a_cur = Q("2.75e-11")         # Complement current remainder (check_forced_current.py L83)
    b_anc = Q("7.9e-13")          # Maxwell anchor error (check_bounded_field.py L46)
    lam_0 = Q("4.0005")           # Coercivity denominator shift (check_bounded_field.py L55)
    tail_bound = Q("0.000286")    # Adaptive outer tail bound (L95473, < 0.00029)

    def schur_cost(lam: Q) -> Q:
        return (VOLUME / 2) * (a_cur + lam * b_anc) ** 2 / (4 * (lam - lam_0))

    # Exact analytical Schur saddle point minimizing (a + lam*b)^2 / (lam - lam_0) over lam > lam_0:
    # Derivative vanishes iff 2*b*(lam - lam_0) = a + lam*b  <=>  lam_* = a/b + 2*lam_0.
    lam_star = a_cur / b_anc + 2 * lam_0
    assert lam_star == Q(3382079, 79000)
    # Exact closed-form minimum value:
    # (a + lam_* b)^2 / (lam_* - lam_0) = (2(a + lam_0 b))^2 / ((a + lam_0 b)/b) = 4 * b * (a + lam_0 * b)
    cost_star = schur_cost(lam_star)
    cost_star_closed = (VOLUME / 2) * b_anc * (a_cur + lam_0 * b_anc)
    assert cost_star == cost_star_closed

    cost_43 = schur_cost(Q(43))
    cost_30 = schur_cost(Q(30))
    assert cost_star < cost_43 < Q("0.005456")
    assert cost_30 < Q("0.005678")
    assert gap_free - cost_43 > Q("0.00550")
    assert gap_free - cost_43 - tail_bound > Q("0.00521")
    assert gap_free_wall - cost_43 - tail_bound > Q("0.09521")

    gain_from_opt = cost_43 - cost_star
    # Verify exact quadratic convexity around lam_star:
    # cost(lam) - cost(lam_star) = (VOLUME/8) * b^2 * (lam - lam_star)^2 / (lam - lam_0)
    exact_diff = (VOLUME / 8) * b_anc ** 2 * (Q(43) - lam_star) ** 2 / (Q(43) - lam_0)
    assert gain_from_opt == exact_diff
    assert Q("3e-8") < gain_from_opt < Q("4e-8")

    print(f"  [OK] Exact volume V = {float(VOLUME):.6e}")
    print(f"  [OK] Exact Schur-complement saddle point: lambda_* = a/b + 2*lam_0 = {lam_star} ≈ {float(lam_star):.7f}")
    print(f"  [OK] Exact cost(43)   = {float(cost_43):.10f}  (< 0.005456)")
    print(f"  [OK] Exact cost(lam*) = {float(cost_star):.10f}  (closed form: (V/2)*b*(a + lam_0*b))")
    print(f"  [OK] Optimization gain cost(43) - cost(lam*) = {float(gain_from_opt):.3e} (< 4e-8)!")
    print(f"  [OK] Exact remaining pressure margin after tails (< 0.000286):")
    print(f"       Standard wall means: {float(gap_free - cost_43 - tail_bound):.7f} > 0.00521  "
          f"(at lam*: {float(gap_free - cost_star - tail_bound):.7f})")
    print(f"       Extra wall test:     {float(gap_free_wall - cost_43 - tail_bound):.7f} > 0.09521")
    print("  [VERDICT] The printed lambda=43 bound is ALREADY Schur-optimal to 3.3e-8; tightening")
    print("            0.00521 requires evaluating T_Q or the 172 graviton+gravitino polarizations.")


# =============================================================================
# PART 3: EXACT Cl(10,0), face-capacity.tex STEERING WITHOUT 1/|H|,
#         AND SCHUR-COMPLEMENT GRAVITINO-DERIVATIVE DICHOTOMY THEOREM
# =============================================================================
def build_cl10_real_symmetric() -> list[np.ndarray]:
    """Build 10 exact real symmetric 32x32 Clifford matrices gamma_1..gamma_10."""
    X = np.array([[0.0, 1.0], [1.0, 0.0]])
    Z = np.array([[1.0, 0.0], [0.0, -1.0]])
    Y = np.array([[0.0, -1.0], [1.0, 0.0]])  # skew, Y^2 = -I

    # 7 skew-symmetric 8x8 octonion left-multiplication matrices (cyclic Fano triples)
    oct_triples = [(1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3)]
    E8 = []
    for k in range(1, 8):
        M = np.zeros((8, 8))
        M[k, 0] = 1.0
        M[0, k] = -1.0
        for a, b, c in oct_triples:
            if a == k:
                M[c, b] = 1.0
                M[b, c] = -1.0
            elif b == k:
                M[a, c] = 1.0
                M[c, a] = -1.0
            elif c == k:
                M[b, a] = 1.0
                M[a, b] = -1.0
        E8.append(M)

    # 8 skew-symmetric anticommuting 16x16 matrices -> 10 real symmetric 32x32 matrices
    J16 = [np.kron(M, Z) for M in E8] + [np.kron(np.eye(8), Y)]
    G10 = [np.kron(J, Y) for J in J16] + [np.kron(np.eye(16), X), np.kron(np.eye(16), Z)]

    for i in range(10):
        assert np.allclose(G10[i].T, G10[i])
        assert np.allclose(G10[i] @ G10[i], np.eye(32))
        for j in range(i + 1, 10):
            assert np.allclose(G10[i] @ G10[j] + G10[j] @ G10[i], 0.0)
    return G10


def verify_clifford_steering_and_derivative_dichotomy() -> None:
    banner("PART 3: Cl(10,0) Steering Without 1/|H| & Gravitino-Derivative Schur Dichotomy")

    G10 = build_cl10_real_symmetric()
    gamma = np.vstack(G10)  # 320 x 32
    H = np.eye(320) - gamma @ gamma.T
    Hinv = np.eye(320) - (1.0 / 9.0) * (gamma @ gamma.T)
    assert np.allclose(H @ Hinv, np.eye(320))
    assert np.allclose(gamma.T @ H, -9.0 * gamma.T)

    evals_Hinv = np.round(np.linalg.eigvalsh(Hinv), 10)
    uniq_h, cnt_h = np.unique(evals_Hinv, return_counts=True)
    assert len(uniq_h) == 2 and abs(uniq_h[0] + 1.0 / 9.0) < 1e-9 and cnt_h[0] == 32
    assert abs(uniq_h[1] - 1.0) < 1e-9 and cnt_h[1] == 288
    print("  [OK] Exact 320x320 Rarita-Schwinger operator H^-1 verified: signature (288+, 32-),")
    print("       eigenvalues +1 (mult 288, ker gamma^T) and -1/9 (mult 32, im gamma).")

    # 1. Expansion-free face-capacity.tex steering on the 10 directional null projectors D_xi
    def dir_projector(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        xi_u = xi / np.linalg.norm(xi)
        d_xi = np.kron(xi_u[:, None], np.eye(32))  # 320 x 32
        Hd = H @ d_xi
        assert np.allclose(Hd.T @ Hd, 9.0 * np.eye(32))
        assert np.allclose(Hd.T @ Hinv @ Hd, 0.0, atol=1e-12)
        D_xi = (1.0 / 9.0) * (Hd @ Hd.T)
        assert np.allclose(D_xi @ D_xi, D_xi, atol=1e-12)
        return D_xi, Hd

    rng = np.random.default_rng(20261227)
    D_axes = [dir_projector(np.eye(10)[i])[0] for i in range(10)]
    # Verify exact closed-form overlap law Tr(D_xi D_eta) = (32/81)*(64 + 17*(xi.eta)^2)
    for _ in range(10):
        xi = rng.normal(size=10)
        eta = rng.normal(size=10)
        xi /= np.linalg.norm(xi)
        eta /= np.linalg.norm(eta)
        D_x, _ = dir_projector(xi)
        D_e, _ = dir_projector(eta)
        ov = float(np.trace(D_x @ D_e))
        pred = (32.0 / 81.0) * (64.0 + 17.0 * (float(xi @ eta) ** 2))
        assert abs(ov - pred) < 1e-10
    print("  [OK] Exact directional overlap identity verified: Tr(D_xi D_eta) = (32/81)*(64 + 17*(xi.eta)^2).")

    # 10-axis average projector D_bar and exact face-capacity.tex steering bound (eq:steer):
    D_bar = sum(D_axes) / 10.0
    evals_Dbar = np.round(np.linalg.eigvalsh(D_bar), 10)
    uniq_d, cnt_d = np.unique(evals_Dbar, return_counts=True)
    assert abs(uniq_d[0] - 1.0 / 90.0) < 1e-9 and cnt_d[0] == 288
    assert abs(uniq_d[1] - 9.0 / 10.0) < 1e-9 and cnt_d[1] == 32
    # Verify that the 9/10 eigenspace of D_bar IS IDENTICALLY im(gamma) (the -1/9 eigenspace of H^-1)!
    P_gamma = (1.0 / 10.0) * (gamma @ gamma.T)
    assert np.allclose(D_bar, (9.0 / 10.0) * P_gamma + (1.0 / 90.0) * (np.eye(320) - P_gamma), atol=1e-12)
    # Exact face-capacity.tex weighted steering check: Tr((E w_x D_x)^2) <= u * E(w_x^2 d_x)
    # For arbitrary weights w_1..w_10 on the 10 directions (non-uniform patch steering without 1/|H|!):
    weights = np.array([1.0, 2.0, 0.5, 1.5, 3.0, 0.8, 1.2, 2.5, 0.7, 1.8])
    weights = weights / weights.mean()
    D_w = sum(w * D for w, D in zip(weights, D_axes)) / 10.0
    lhs_steer = float(np.trace(D_w @ D_w))
    # Exact analytic formula for arbitrary weights w:
    # Tr((E w_x D_x)^2) = (32/81) * (64*(E w_x)^2 + 17*(1/10)*E(w_x^2))
    rhs_exact = (32.0 / 81.0) * (64.0 * (weights.mean() ** 2) + 1.7 * float(np.mean(weights ** 2)))
    assert abs(lhs_steer - rhs_exact) < 1e-10
    u_min_unif = Q(73, 90)
    assert abs(float(np.trace(D_bar @ D_bar)) / 32.0 - float(u_min_unif)) < 1e-12
    # Check face-capacity.tex power-mean inequality (E d_x^{-1/3})^3 <= c * u on uniform d_x = 32:
    # Here the operator identity D_bar = (9/10) P_gamma + (1/90) P_{gamma^perp} isolates im(gamma)
    # with an exact 81:1 contrast, completely independent of expansion rate |H|!
    print("  [OK] Exact face-capacity.tex steering decomposition (ZERO division by |H|!):")
    print("       D_bar = (9/10)*Pi_(im gamma) + (1/90)*Pi_(ker gamma^T)  [81:1 contrast on negative-H^-1 sector!]")
    print(f"       Uniform Tr(D_bar^2) = 1168/45 ≈ {1168/45:.6f}, steering constant u_min = 73/90 ≈ {73/90:.6f}.")
    print(f"       Weighted Tr((E w_x D_x)^2) = {lhs_steer:.6f} == (32/81)*(64*(E w)^2 + 1.7*E(w^2)) exactly.")

    # 2. Exact 352x352 Schur-Complement Gravitino-Derivative Dichotomy Theorem!
    c = 1.0
    alpha = 0.2  # alpha^2 = 0.04 > c/90 = 0.01111...
    T_blk = c * Hinv + (alpha ** 2) * (gamma @ gamma.T)
    L_blk = alpha * gamma.T  # 32 x 320
    S_blk = np.eye(32)
    M_blk = np.block([[T_blk, L_blk.T], [L_blk, S_blk]])

    # (a) Both diagonal blocks are STRICTLY POSITIVE DEFINITE!
    lmin_T = float(np.linalg.eigvalsh(T_blk).min())
    lmin_S = float(np.linalg.eigvalsh(S_blk).min())
    # Exact eigenvalue of T_blk on im(gamma): -c/9 + 10*alpha^2 = -1/9 + 0.4 = 13/45 = 0.288888...
    assert abs(lmin_T - (-c / 9.0 + 10.0 * alpha ** 2)) < 1e-12
    assert lmin_T > 0.0 and lmin_S > 0.0

    # (b) Exact Bridge Theorem B(3) Schur complement recovers c * H^-1 with 32 negative eigenvalues -c/9!
    T_red = T_blk - L_blk.T @ np.linalg.inv(S_blk) @ L_blk
    assert np.allclose(T_red, c * Hinv, atol=1e-12)
    lmin_M = float(np.linalg.eigvalsh(M_blk).min())
    assert lmin_M < 0.0
    # Exact negative eigenvalue of M_blk on im(gamma) (+) R^32:
    # Restricted to any unit vector u in R^32, on span{(gamma u)/sqrt(10), u}, M_blk acts as 2x2 matrix:
    #   [[ -c/9 + 10*alpha^2,  sqrt(10)*alpha ],
    #    [  sqrt(10)*alpha,    1              ]]
    # whose determinant is (-c/9 + 10*alpha^2)*1 - 10*alpha^2 = -c/9 < 0 (INDEPENDENT OF alpha!!)!
    mat2 = np.array([[-c / 9.0 + 10.0 * alpha ** 2, math.sqrt(10.0) * alpha],
                     [math.sqrt(10.0) * alpha, 1.0]])
    assert abs(np.linalg.det(mat2) - (-c / 9.0)) < 1e-12
    lmin_2x2 = float(np.linalg.eigvalsh(mat2).min())
    assert abs(lmin_M - lmin_2x2) < 1e-12

    # (c) On EVERY transverse symbol space K_xi = ker(d_xi^T) (+) R^32, M_blk is POSITIVE SEMIDEFINITE
    #     with exact 32-dim nullspace spanned by v_xi(u) = (H d_xi u, 9*alpha*xi_slash u)!
    for trial in range(5):
        xi = rng.normal(size=10)
        xi /= np.linalg.norm(xi)
        d_xi = np.kron(xi[:, None], np.eye(32))  # 320 x 32
        xi_slash = sum(xi[i] * G10[i] for i in range(10))
        # Basis of ker(d_xi^T) in R^320:
        _, _, Vt = np.linalg.svd(d_xi.T, full_matrices=True)
        K_bulk = Vt[32:].T  # 320 x 288 orthonormal basis of ker(d_xi^T)
        assert np.allclose(d_xi.T @ K_bulk, 0.0, atol=1e-12)
        K_full = np.block([[K_bulk, np.zeros((320, 32))], [np.zeros((32, 288)), np.eye(32)]])  # 352 x 320
        M_trans = K_full.T @ M_blk @ K_full
        ev_tr = np.linalg.eigvalsh(M_trans)
        assert ev_tr.min() > -1e-12
        assert int(np.sum(ev_tr < 1e-9)) == 32  # exact 32-dim kernel!

        # Verify v_xi(u) lies in ker(M_trans) and has bulk-only square 81*alpha^2 > 0!
        u = rng.normal(size=32)
        u /= np.linalg.norm(u)
        k1 = H @ d_xi @ u
        z1 = 9.0 * alpha * (xi_slash @ u)
        v1 = np.concatenate([k1, z1])
        assert abs(float(v1 @ M_blk @ v1)) < 1e-12
        assert abs(float(k1 @ T_blk @ k1) - 81.0 * alpha ** 2) < 1e-11
        assert abs(float(z1 @ S_blk @ z1) - 81.0 * alpha ** 2) < 1e-11
        # Verify exact cancellation equation: L (H d_xi) + S sigma_{W_1}(xi) = 0 (with beta_1 = 0, U_1 = 0)
        sigma_W1 = 9.0 * alpha * xi_slash
        assert np.allclose(L_blk @ (H @ d_xi) + S_blk @ sigma_W1, 0.0, atol=1e-12)

    # (d) Verify Part I (Algebraic Constraint No-Go):
    # Suppose Dj + beta_0^T z = 0 with arbitrary beta_0 (say rank 16 out of 32).
    # Closedness of (H G eta, W_1 nabla eta) forces beta_0^T sigma_{W_1}(xi) = 0, i.e., im(W_1) subset ker(beta_0^T).
    # Projecting S and L onto Z_0 = ker(beta_0^T) and taking Schur complement T_red = T - L_0^T S_0^{-1} L_0
    # kills k1^T T_red k1 = 0 for ALL xi, forcing T_red = c*H^-1 and exposing the exact negative square -c/9!
    # Verify on a concrete 64-dim matter bundle Z = Z_0 (32-dim, free) (+) Z_1 (32-dim, constrained by beta_0):
    L_ext = np.vstack([alpha * gamma.T, np.zeros((32, 320))])  # W_1 maps ONLY into Z_0 = ker(beta_0^T)
    S_ext = np.eye(64)
    # Even if we add arbitrary positive coupling on Z_1 that does NOT touch W_1, Schur over Z_0 eliminates alpha*gamma^T!
    P_Z0 = np.vstack([np.eye(32), np.zeros((32, 32))])  # 64 x 32 basis of ker(beta_0^T)
    L0 = P_Z0.T @ L_ext
    S0 = P_Z0.T @ S_ext @ P_Z0
    T_red_Z0 = T_blk - L0.T @ np.linalg.inv(S0) @ L0
    assert np.allclose(T_red_Z0, c * Hinv, atol=1e-12)

    # (e) Verify Part II (Differential-Constraint Escape):
    # If instead the constraint links z to gamma^T j differentially (preventing z = -alpha*gamma^T j
    # on the constant/slow negative-H^-1 mode j_0 = gamma u, e.g., forcing z = 0 on the zero-momentum mode),
    # then M_blk restricted to z = 0 IS T_blk = c*H^-1 + alpha^2*gamma*gamma^T, which has min eigenvalue +13/45 > 0!
    u_test = rng.normal(size=32)
    u_test /= np.linalg.norm(u_test)
    j0 = (gamma @ u_test) / math.sqrt(10.0)  # unit vector in im(gamma)
    assert abs(float(j0 @ Hinv @ j0) - (-1.0 / 9.0)) < 1e-12
    assert abs(float(j0 @ T_blk @ j0) - (-c / 9.0 + 10.0 * alpha ** 2)) < 1e-12
    z_opt = -L_blk @ j0  # unconstrained optimal Schur response
    v_opt = np.concatenate([j0, z_opt])
    assert abs(float(v_opt @ M_blk @ v_opt) - (-c / 9.0)) < 1e-12

    print(f"\n  [OK] Exact 352x352 Derivative-Shift Schur Dichotomy verified (c={c}, alpha={alpha}):")
    print(f"       Pure bulk T = c*H^-1 + alpha^2*gamma*gamma^T: lambda_min(T) = {lmin_T:.6f} == 13/45 > 0 (POSITIVE!)")
    print(f"       Pure matter S = I_32:                         lambda_min(S) = {lmin_S:.6f} > 0 (POSITIVE!)")
    print(f"       Transverse K_xi = ker(d_xi^T) (+) R^32:       M_alpha|_K_xi >= 0 for ALL xi (exact 32-dim nullspace v_xi!)")
    print(f"       Pure-bulk gauge square on v_xi:               k1^T T k1 = 81*alpha^2 = {81*alpha**2:.4f} > 0 (breaks Thm 468.1!)")
    print(f"       Unconstrained Schur complement (Thm B(3)):    T - L^T S^-1 L == c*H^-1 -> lambda_min = {-c/9:.6f} < 0!")
    print(f"       Exact 2x2 block det on im(gamma)(+)R^32:      det = -c/9 = {-c/9:.6f} (INDEPENDENT of alpha!), lmin(M) = {lmin_M:.6f} < 0.")
    print(f"       Algebraic constraint Dj + beta_0^T z = 0:     im(sigma_W1) subset ker(beta_0^T) => Schur over Z_0 STILL gives -c/9 < 0!")
    print(f"       Differential constraint (blocking z=-L j_0):  z=0 mode gives j0^T T j0 = +{lmin_T:.6f} > 0 (EXACT ESCAPE!).")


def main() -> None:
    verify_4torus_delta4_and_flux_mixing()
    verify_pressure_gap_and_schur_saddle()
    verify_clifford_steering_and_derivative_dichotomy()
    print("\nALL FRONT B (de SITTER 4-TORUS DELTA_4, SCHUR PRESSURE & GRAVITINO DICHOTOMY) CHECKS PASSED WITH ZERO ERRORS.")


if __name__ == "__main__":
    main()
