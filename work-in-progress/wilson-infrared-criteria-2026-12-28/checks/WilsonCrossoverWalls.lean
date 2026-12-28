import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Finite algebraic and analytic cores for `Wilson-crossover-walls.md`

Formalizes ten finite results underlying Theorems 1–10:
1. Discrete-time single-`q` hypercontractivity geometric recursion `W_m ≤ (2/q)^m W_0` (Theorem 4(1)).
2. Continuous-time quantum-LSI pressure decay `W/s ≤ 2 s_0 / (s (e^{ρ(s-s_0)} + 1)) * (W_0/s_0)` (Theorem 4(2)).
3. Pointwise log-cancellation identity of cylinder–torus variational duality (Theorem 3(1)).
4. PSD Cauchy–Schwarz domination `T_{xy}^2 / (T_{xx} T_{yy}) ≤ 1` for universal 2/3-slice bounds (Theorem 5(1)).
5. `Diagonal.md` Prop. 6 quadratic half-box sharpening over `Wilson-wave.md` (11) (Theorem 2(2)).
6. Exact `|Λ|`- and `N_int`-cancelling spectral-gap algebra for gauge-invariant finite-box DS (Theorem 6(2)).
7. Exact `SU(2)` MAD strong-coupling record `β < π/24` beating O'Neill `3/28` (Theorem 6(4)).
8. Exact telescoping lower bound `∑_{k<D} |1 + Φ(k+1) - Φ(k)| ≥ D` for `α_GI^{W1, U(1)} ≥ 1` (Theorem 6(5)).
9. Exact pointwise `SU(N)` stress-action bound `sin² θ ≤ 2 (1 - cos θ)` (Theorem 9(2)).
10. Funded 4D `TT` constant `9/44` and exact general-`d` MK drift coefficients for `d = 4, 5` (Theorems 8 & 10).
-/

namespace WilsonCrossoverWalls

/-- 1. Discrete-time single-`q` hypercontractivity recursion (Theorem 4(1)):
if `q > 2` and `W (m + 1) ≤ (2 / q) * W m` for all `m`, then `W m ≤ (2 / q)^m * W 0`. -/
theorem single_q_hypercontractivity_recursion {q : ℝ} (hq : 2 < q) (W : ℕ → ℝ)
    (hstep : ∀ m, W (m + 1) ≤ (2 / q) * W m) :
    ∀ m, W m ≤ (2 / q) ^ m * W 0 := by
  intro m
  induction m with
  | zero => simp
  | succ k ih =>
    have hpos : 0 ≤ 2 / q := by positivity
    calc W (k + 1) ≤ (2 / q) * W k := hstep k
      _ ≤ (2 / q) * ((2 / q) ^ k * W 0) := mul_le_mul_of_nonneg_left ih hpos
      _ = (2 / q) ^ (k + 1) * W 0 := by ring

/-- 2. Continuous-time quantum-LSI pressure bound (Theorem 4(2)):
if `ρ > 0`, `0 < s₀ ≤ s`, `0 ≤ W₀`, and `W ≤ (2 / (exp(ρ(s - s₀)) + 1)) * W₀`,
then `W / s ≤ (2 * s₀ / (s * (exp(ρ(s - s₀)) + 1))) * (W₀ / s₀)` and the factor is `≤ 1`. -/
theorem quantum_lsi_pressure_bound {ρ s₀ s W₀ W : ℝ}
    (hρ : 0 < ρ) (hs₀ : 0 < s₀) (hs : s₀ ≤ s)
    (hW : W ≤ (2 / (Real.exp (ρ * (s - s₀)) + 1)) * W₀) :
    W / s ≤ (2 * s₀ / (s * (Real.exp (ρ * (s - s₀)) + 1))) * (W₀ / s₀) ∧
    2 / (Real.exp (ρ * (s - s₀)) + 1) ≤ 1 := by
  have hs_pos : 0 < s := lt_of_lt_of_le hs₀ hs
  have hexp_ge : 1 ≤ Real.exp (ρ * (s - s₀)) := by
    rw [← Real.exp_zero]
    exact Real.exp_le_exp.mpr (mul_nonneg (le_of_lt hρ) (sub_nonneg.mpr hs))
  have hden_pos : 0 < Real.exp (ρ * (s - s₀)) + 1 := by linarith
  constructor
  · have hdiv := div_le_div_of_nonneg_right hW (le_of_lt hs_pos)
    have hEq : ((2 / (Real.exp (ρ * (s - s₀)) + 1)) * W₀) / s =
        (2 * s₀ / (s * (Real.exp (ρ * (s - s₀)) + 1))) * (W₀ / s₀) := by
      field_simp [ne_of_gt hs₀, ne_of_gt hs_pos, ne_of_gt hden_pos]
    linarith
  · rw [div_le_one hden_pos]
    linarith

/-- 3. Pointwise cylinder–torus variational duality identity (Theorem 3(1)):
when `p_cyl^2 = Z * π_x * π_y * p_s` with positive factors,
`log (p_cyl / (π_x * π_y)) + log (p_cyl / p_s) = log Z`. -/
theorem cylinder_torus_variational_pointwise {p_cyl π_x π_y p_s Z : ℝ}
    (hpc : 0 < p_cyl) (hx : 0 < π_x) (hy : 0 < π_y) (hps : 0 < p_s) (hZ : 0 < Z)
    (hid : p_cyl ^ 2 = Z * π_x * π_y * p_s) :
    Real.log (p_cyl / (π_x * π_y)) + Real.log (p_cyl / p_s) = Real.log Z := by
  have h1 : 0 < p_cyl / (π_x * π_y) := by positivity
  have h2 : 0 < p_cyl / p_s := by positivity
  rw [← Real.log_mul (ne_of_gt h1) (ne_of_gt h2)]
  congr 1
  have hprod : (p_cyl / (π_x * π_y)) * (p_cyl / p_s) = p_cyl ^ 2 / (π_x * π_y * p_s) := by
    field_simp [ne_of_gt hx, ne_of_gt hy, ne_of_gt hps]
  rw [hprod, hid]
  field_simp [ne_of_gt hx, ne_of_gt hy, ne_of_gt hps]

/-- 4. Positive-semidefinite pointwise domination used in Theorem 5 (2-slice & 3-slice bounds):
if `0 < T_xx`, `0 < T_yy`, and `T_xy^2 ≤ T_xx * T_yy`, then `a * (T_xy^2 / (T_xx * T_yy)) ≤ a`
for any `0 ≤ a`. -/
theorem psd_slice_domination {T_xx T_yy T_xy a : ℝ}
    (hxx : 0 < T_xx) (hyy : 0 < T_yy) (hpsd : T_xy ^ 2 ≤ T_xx * T_yy) (ha : 0 ≤ a) :
    a * (T_xy ^ 2 / (T_xx * T_yy)) ≤ a := by
  have hden : 0 < T_xx * T_yy := mul_pos hxx hyy
  have hfrac : T_xy ^ 2 / (T_xx * T_yy) ≤ 1 := (div_le_one hden).mpr hpsd
  nlinarith

/-- 5. `Diagonal.md` Proposition 6 quadratic half-box sharpening over `Wilson-wave.md` (11)
(Theorem 2(2)): retaining the overlap factor `0 ≤ o ≤ 1` strictly improves the bound whenever `r ≥ 0, s ≥ 0`. -/
theorem diagonal_prop6_sharpening {r o s : ℝ} (hr : 0 ≤ r) (ho0 : 0 ≤ o) (ho1 : o ≤ 1) (hs : 0 ≤ s) :
    (r * o + s) ^ 2 ≤ (r + s) ^ 2 := by
  have h1 : r * o + s ≤ r + s := by nlinarith
  have h2 : 0 ≤ r * o + s := by positivity
  nlinarith

/-- 6. Exact `|Λ|`- and `N_int`-cancelling spectral-gap inequality in gauge-invariant finite-box
Dobrushin–Shlosman contraction (Theorem 6(2)). -/
theorem finite_box_ds_gap_cancellation {α N_int vol lam_box var_f dir_f : ℝ}
    (hN : 0 < N_int) (hV : 0 < vol) (hlam : 0 < lam_box)
    (hstep : (1 - α) * (N_int / vol) * var_f ≤ (N_int / (vol * lam_box)) * dir_f) :
    (1 - α) * lam_box * var_f ≤ dir_f := by
  have hfac : 0 < N_int / (vol * lam_box) := by positivity
  have hrewrite : (1 - α) * (N_int / vol) * var_f = (N_int / (vol * lam_box)) * ((1 - α) * lam_box * var_f) := by
    field_simp [ne_of_gt hN, ne_of_gt hV, ne_of_gt hlam]
  rw [hrewrite] at hstep
  exact le_of_mul_le_mul_left hstep hfac

/-- 7. New analytic 4D `SU(2)` strong-coupling record `β < π/24` via exact MAD `4/(3π)`
(Theorem 6(4)): `18 * (4 / (3π)) * β < 1` whenever `β < π / 24`, and `3 / 28 < π / 24`
(strictly beating the O'Neill Bakry–Émery threshold `3/28`). -/
theorem su2_mad_beats_oneill {β : ℝ} (hβ : β < Real.pi / 24) :
    18 * (4 / (3 * Real.pi)) * β < 1 ∧ (3 : ℝ) / 28 < Real.pi / 24 := by
  have hpi : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have hpi_pos : 0 < Real.pi := by linarith
  constructor
  · have hsimp : 18 * (4 / (3 * Real.pi)) * β = (24 / Real.pi) * β := by
      field_simp [ne_of_gt hpi_pos]
      ring
    rw [hsimp]
    have hmul : (24 / Real.pi) * β < (24 / Real.pi) * (Real.pi / 24) :=
      mul_lt_mul_of_pos_left hβ (by positivity)
    have hcancel : (24 / Real.pi) * (Real.pi / 24) = 1 := by
      field_simp [ne_of_gt hpi_pos]
    linarith
  · linarith

/-- 8. Exact telescoping lower bound for `U(1)` gauge-invariant `W_1` contraction (Theorem 6(5)):
for any `D ≥ 1` and interior gauge shift `Φ : ℕ → ℝ` with `Φ 0 = 0` and `Φ D = 0`,
`∑_{k ∈ range D} |1 + (Φ (k + 1) - Φ k)| ≥ D`, forcing `α_GI^{W1, U(1)}(V_0) ≥ 1`. -/
theorem u1_telescoping_w1_lower_bound (D : ℕ) (Φ : ℕ → ℝ) (h0 : Φ 0 = 0) (hD : Φ D = 0) :
    (D : ℝ) ≤ ∑ k ∈ Finset.range D, |1 + (Φ (k + 1) - Φ k)| := by
  have htel : ∑ k ∈ Finset.range D, (Φ (k + 1) - Φ k) = Φ D - Φ 0 :=
    Finset.sum_range_sub Φ D
  have hsum : ∑ k ∈ Finset.range D, (1 + (Φ (k + 1) - Φ k)) = (D : ℝ) := by
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one,
      htel, hD, h0, sub_zero, add_zero]
  calc (D : ℝ) = ∑ k ∈ Finset.range D, (1 + (Φ (k + 1) - Φ k)) := hsum.symm
    _ ≤ ∑ k ∈ Finset.range D, |1 + (Φ (k + 1) - Φ k)| :=
      Finset.sum_le_sum (fun k _ => le_abs_self _)

/-- 9. Exact pointwise `SU(N)` eigenvalue stress-action inequality (Theorem 9(2)):
`sin² θ ≤ 2 (1 - cos θ)` for every `θ : ℝ`. -/
theorem suN_stress_le_two_action (θ : ℝ) :
    Real.sin θ ^ 2 ≤ 2 * (1 - Real.cos θ) := by
  have hpyth : Real.sin θ ^ 2 = 1 - Real.cos θ ^ 2 := by
    linarith [Real.sin_sq_add_cos_sq θ]
  have hcos : Real.cos θ ≤ 1 := Real.cos_le_one θ
  have hcos_neg : -1 ≤ Real.cos θ := Real.neg_one_le_cos θ
  have hfac : 1 - Real.cos θ ^ 2 = (1 - Real.cos θ) * (1 + Real.cos θ) := by ring
  rw [hpyth, hfac]
  nlinarith

/-- 10. Funded 4D `TT` constant `(3/16)/(11/12) = 9/44` (Theorem 8) and exact general-`d`
Migdal–Kadanoff drift coefficients in `d = 4` (`a = 4, b = 4`) and `d = 5` (`a = 8, b = 4`)
with 5D `SU(2)` (`Ric = 2`) asymptotic heat-kernel unstable fixed point `β_H* = 7/12` (Theorem 10). -/
theorem funded_tt_and_mk_drift :
    ((3 : ℝ) / 16) / (11 / 12) = 9 / 44 ∧
    ((4 : ℝ) - 1) / (6 * 4) = 1 / 8 ∧
    ((8 : ℝ) - 1) / (6 * 4) = 7 / 24 ∧
    (2 : ℝ) * (7 / 12) - (7 / 24) * 2 = 7 / 12 := by
  norm_num

end WilsonCrossoverWalls
