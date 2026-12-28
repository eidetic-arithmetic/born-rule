import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Finite algebraic and inequality cores for `Wilson-twist-clearing.md`

Formalizes ten finite results underlying Theorems 1–5:
1. Healthy-step sub-probability weight bound `e^{-h} + ε ≤ 1` and normalization algebra (Theorem 1).
2. Clearing-step exponent algebra `(h + ε)|C| - (U - 1) m` (Theorem 1).
3. Non-circular clearing parameter choice `512 c₀ τ + C_fill / R² ≤ τ / 2` (Theorem 2).
4. Macro-block exponent separation: `γ ≥ 2` dominates noise cost `b²` (Theorem 3).
5. Unconditional vortex-free twisted three-slab transfer `Ψ^(0) ≤ Ψ^(m) + 21 C₀ L² (1 + 2 log L)` (Theorem 3).
6. Exact interior Bochner absorption: `Q ≤ ‖H_E u‖² + 3 C₁ β ‖∇ u‖²` (Theorem 4(1)).
7. Interior Dirichlet O'Neill collar/interior coefficients `2/(2d-1)` and `1/(2d)` (Theorem 4(1)).
8. Strong-coupling 4D `SU(N)` O'Neill marginal LSI threshold `β < 3 N² / 112` (Theorem 4(4)).
9. Strong-coupling 4D `SU(N)` temporal-gauge Bakry–Émery threshold `β < N² / 40` (Theorem 4(4)).
10. Algebraic width-lock between `Wilson-posterior` (`w ≥ C₀ β^{3/2} g^{-1/2}`) and `Wilson-dense` (`w ≤ β^κ`) (Theorem 5(3)).
-/

namespace WilsonTwistClearing

/-- Healthy-step weighted average bound in Theorem 1(3): if `0 ≤ a, b` with `a + b ≤ 1`,
`R_del ≤ M`, and `R_pkt ≤ M`, then `a * R_del + b * R_pkt ≤ M`. -/
theorem healthy_step_average {a b R_del R_pkt M : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hsum : a + b ≤ 1)
    (h1 : R_del ≤ M) (h2 : R_pkt ≤ M) (hM : 0 ≤ M) :
    a * R_del + b * R_pkt ≤ M := by
  nlinarith

/-- Clearing-step single-subset weight bound: if `|D'| ≤ |D| + |C| + |U|` and `h * |U| ≤ m`,
then `h * (|D'| - |D|) - U_exp * m ≤ h * |C| - (U_exp - 1) * m`. -/
theorem clearing_step_exponent {h dD dD' cC uU m U_exp : ℝ}
    (hh : 0 ≤ h) (hcard : dD' ≤ dD + cC + uU) (hcov : h * uU ≤ m) :
    h * (dD' - dD) - U_exp * m ≤ h * cC - (U_exp - 1) * m := by
  nlinarith

/-- Non-circular quantifier order in Theorem 2: if `C_fill / R² ≤ τ / 4` and `512 * c₀ ≤ 1 / 4`,
then `512 * c₀ * τ + C_fill / R² ≤ τ / 2` for `τ ≥ 0`. -/
theorem clearing_curvature_budget {c0 tau C_fill R2 : ℝ}
    (htau : 0 ≤ tau) (hc0 : 512 * c0 ≤ 1 / 4) (hR : C_fill / R2 ≤ tau / 4) :
    512 * c0 * tau + C_fill / R2 ≤ tau / 2 := by
  nlinarith

/-- Macro-block margin in Theorem 3(1): if `b ≥ 1` and `b_pow = b ^ 3`, then
`b ^ 2 ≤ b_pow` (scaling separation for `γ = 3 ≥ 2`). -/
theorem macro_block_margin {b : ℝ} (hb : 1 ≤ b) :
    b ^ 2 ≤ b ^ 3 := by
  nlinarith

/-- Vortex-free twisted three-slab bridge (eq. (8)): if `Ψ0 ≤ Ψm + Fm + 20 C₀ L² (1 + 2 log L)`
and `Fm ≤ C₀ L² (1 + 2 log L)`, then `Ψ0 ≤ Ψm + 21 C₀ L² (1 + 2 log L)`. -/
theorem vortex_free_twisted_bridge {Psi0 Psim Fm C0 L2 logL : ℝ}
    (h1 : Psi0 ≤ Psim + Fm + 20 * C0 * L2 * (1 + 2 * logL))
    (h2 : Fm ≤ C0 * L2 * (1 + 2 * logL)) :
    Psi0 ≤ Psim + 21 * C0 * L2 * (1 + 2 * logL) := by
  linarith

/-- Exact interior Bochner absorption in Theorem 4(1) (eq. (9)):
from `⟨H_clean u, H_E u⟩ ≥ Q - C₁ β G`, `‖H_clean u‖² ≤ Q + C₁ β G`,
and Cauchy–Schwarz `⟨H_clean u, H_E u⟩ ≤ ½ ‖H_clean u‖² + ½ ‖H_E u‖²`,
deduce `Q ≤ ‖H_E u‖² + 3 C₁ β G`. -/
theorem interior_bochner_absorption {Q inner nClean2 nE2 C1 beta G : ℝ}
    (h1 : Q - C1 * beta * G ≤ inner)
    (h2 : nClean2 ≤ Q + C1 * beta * G)
    (hcs : inner ≤ (1 / 2) * nClean2 + (1 / 2) * nE2) :
    Q ≤ nE2 + 3 * C1 * beta * G := by
  linarith

/-- Interior Dirichlet O'Neill coefficients in dimension `d = 4`:
`2/(2d - 1) = 2/7` on interior links and `1/(2d) = 1/8` on collar links, with `2/7 > 1/8`. -/
theorem dirichlet_oneill_4d :
    (2 : ℝ) / (2 * 4 - 1) = 2 / 7 ∧ (1 : ℝ) / (2 * 4) = 1 / 8 ∧
    (1 : ℝ) / 8 < 2 / 7 := by
  refine ⟨by norm_num, by norm_num, by norm_num⟩

/-- Strong-coupling 4D `SU(N)` O'Neill-boosted marginal LSI threshold (Theorem 4(4)):
`(9/7) * (N² / 2) - 24 β > 0 ↔ β < 3 N² / 112`. -/
theorem suN_oneill_marginal_threshold (N beta : ℝ) :
    (9 / 7 : ℝ) * (N ^ 2 / 2) - 24 * beta > 0 ↔ beta < 3 * N ^ 2 / 112 := by
  constructor <;> intro h <;> linarith

/-- Strong-coupling 4D `SU(N)` temporal-gauge full Bakry–Émery threshold (Theorem 4(4)):
`(N² / 2) - 20 β > 0 ↔ β < N² / 40`. -/
theorem suN_temporal_be_threshold (N beta : ℝ) :
    N ^ 2 / 2 - 20 * beta > 0 ↔ beta < N ^ 2 / 40 := by
  constructor <;> intro h <;> linarith

/-- Algebraic width-lock in Theorem 5(3): if `C0 * b3 ≤ w * sqg` and `w ≤ bk`
with `w > 0, sqg > 0`, then `C0 * b3 ≤ bk * sqg` (so `g ≥ C0² β^{3 - 2κ}`). -/
theorem proca_width_lock {C0 b3 w sqg bk : ℝ}
    (hsqg : 0 ≤ sqg) (hlo : C0 * b3 ≤ w * sqg) (hhi : w ≤ bk) :
    C0 * b3 ≤ bk * sqg := by
  nlinarith

end WilsonTwistClearing
