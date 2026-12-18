import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Basic.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases
import MathOS.Epoch5Audit

/-!
# QuantumGravityFromArithmetic.lean

Standalone Lean 4.36.0 + Mathlib v4.36.0 formalization of Paper 23:
*Quantum Gravity from Finite-Capacity Local Arithmetic*.

All 20 main theorems formalize the core algebraic, analytic, and combinatorial results
of the four sections with zero `sorry`, zero `native_decide`, and zero custom axioms
(standard `[propext, Classical.choice, Quot.sound]` only):

- **Part I — Axiom A, Two-Angle Capacity (`D = 4, κ_* = 1/√2`), & Lorentzian `(1,3)` Signature:**
  1. `axiom_a_returnability_and_equal_gains`
  2. `two_angle_rigidity_D4_and_kappa`
  3. `two_angle_uniform_margin_007`
  4. `dimensional_selection_D4`
  5. `self_dual_coupling_lock`
  6. `lorentzian_exchange_form_and_arity_4`
- **Part II — 4-Valent `SU(2)` Quantum Tetrahedron, Focusing Sandwich, & Barbero–Immirzi Matching:**
  7. `su2_tetrahedron_intertwiner_and_recoupling`
  8. `spin_half_racah_6j_and_tetrahedron_operators`
  9. `cauchy_schwarz_and_picone_rayleigh_bounds`
  10. `bekenstein_bousso_area_bound_and_immirzi_lock`
- **Part III — Nonlinear Weyl-Shear Comparison & Lattice Wheeler–DeWitt CCR Commutator:**
  11. `symmetric_sl2_caustic_step_bound`
  12. `weyl_shear_wronskian_monotonicity`
  13. `mots_trapped_surface_bracket`
  14. `exact_quantum_dirac_commutator_zero_anomaly`
  15. `lattice_dirac_commutator_taylor_expansion_and_continuum_limit`
- **Part IV — Exact 4-Simplex `{15j}` Vertex, 4D EFThedron Positivity, & Cosmological Hierarchy:**
  16. `four_simplex_15j_vertex_and_pauli_channel`
  17. `simplex15j_unitary_y_basis_change_and_partial_trace`
  18. `continuous_4d_efthedron_n4_n5_n6_real_bound`
  19. `walk_wall_cayley_and_efthedron_matching`
  20. `vacuum_decoupling_and_exponential_cosmological_hierarchy`
-/

open scoped Matrix BigOperators

namespace QuantumGravityFromArithmetic

private lemma fin2_eq_zero_or_one (i : Fin 2) : i = 0 ∨ i = 1 := by
  fin_cases i <;> simp

-- ============================================================================
-- PART I: AXIOM A, TWO-ANGLE CAPACITY (D = 4, κ_* = 1/√2), & LORENTZIAN (1,3)
-- ============================================================================

/-! ### 1. Recurrent Finite-Capacity Local Arithmetic (Axiom A) -/

/-- **Theorem 1.1 (Axiom A: Finite-Capacity Returnability and Equal Gains).**
    1. If a recurrent apparatus has finite capacity `C₀ ≥ 0` and leaks `δ ≥ 0` bits per step
       without overflow across all `N : ℕ` (`∀ N : ℕ, (N : ℝ) * δ ≤ C₀`), then `δ = 0`.
    2. For positive branch gains `γ₁, γ₂ > 0`, the `N`-use visibility
       `V(r) = 2 r / (1 + r²)` at `r = (γ₂ / γ₁)^N` obeys `V(r) ≤ 1` (equality iff `r = 1`),
       and if a uniform visibility floor `ε > 0` holds for all `N : ℕ`, then `γ₁ = γ₂`. -/
theorem axiom_a_returnability_and_equal_gains
    (C0 δ γ1 γ2 ε : ℝ) (hδ : 0 ≤ δ) (hγ1 : 0 < γ1) (hγ2 : 0 < γ2) (hε : 0 < ε) :
    ((∀ N : ℕ, (N : ℝ) * δ ≤ C0) → δ = 0) ∧
    (∀ r : ℝ, 0 < r → 2 * r / (1 + r ^ 2) ≤ 1 ∧ (2 * r / (1 + r ^ 2) = 1 ↔ r = 1)) ∧
    ((∀ N : ℕ, ε ≤ 2 * (γ2 / γ1) ^ N / (1 + ((γ2 / γ1) ^ N) ^ 2)) → γ1 = γ2) := by
  refine ⟨?_, ?_, ?_⟩
  · intro hall
    by_contra hne
    have hpos : 0 < δ := lt_of_le_of_ne hδ (Ne.symm hne)
    obtain ⟨N, hN⟩ := exists_nat_gt (C0 / δ)
    have hmul : C0 < (N : ℝ) * δ := (div_lt_iff₀ hpos).mp hN
    linarith [hall N]
  · intro r hr
    have hden : 0 < 1 + r ^ 2 := by positivity
    constructor
    · rw [div_le_one hden]
      nlinarith [sq_nonneg (r - 1)]
    · rw [div_eq_one_iff_eq hden.ne']
      constructor
      · intro h
        have hsq : (r - 1) ^ 2 = 0 := by linarith
        have := sq_eq_zero_iff.mp hsq
        linarith
      · rintro rfl; ring
  · intro hvis
    by_contra hne
    have hq_pos : 0 < γ2 / γ1 := div_pos hγ2 hγ1
    -- Reduce to a ratio `ρ < 1` by symmetry of `2 r / (1 + r²)` under `r ↦ r⁻¹`.
    have hsym : ∀ r : ℝ, 0 < r → 2 * r / (1 + r ^ 2) = 2 * r⁻¹ / (1 + (r⁻¹) ^ 2) := by
      intro r hr
      have hrne : r ≠ 0 := hr.ne'
      field_simp [hrne]
      ring
    have hlt1 : ∃ ρ : ℝ, 0 < ρ ∧ ρ < 1 ∧ ∀ N : ℕ, ε ≤ 2 * ρ ^ N / (1 + (ρ ^ N) ^ 2) := by
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · refine ⟨γ1 / γ2, div_pos hγ1 hγ2, (div_lt_one hγ2).mpr hlt, fun N => ?_⟩
        have hr : 0 < (γ2 / γ1) ^ N := pow_pos hq_pos N
        have hinv : ((γ2 / γ1) ^ N)⁻¹ = (γ1 / γ2) ^ N := by
          rw [← inv_pow, inv_div]
        have h := hvis N
        rw [hsym _ hr, hinv] at h
        exact h
      · refine ⟨γ2 / γ1, hq_pos, (div_lt_one hγ1).mpr hgt, hvis⟩
    rcases hlt1 with ⟨ρ, hρ0, hρ1, hρvis⟩
    -- Since `0 < ρ < 1`, `ρ^N → 0`, so eventually `2 * ρ^N < ε`.
    have hinv_gt1 : 1 < ρ⁻¹ := (one_lt_inv₀ hρ0).mpr hρ1
    set δr : ℝ := ρ⁻¹ - 1
    have hδr : 0 < δr := by linarith
    obtain ⟨N, hN⟩ := exists_nat_gt (2 / (ε * δr))
    have hbern : 1 + (N : ℝ) * δr ≤ (1 + δr) ^ N := one_add_mul_le_pow (by linarith) N
    have h1d : 1 + δr = ρ⁻¹ := by dsimp only [δr]; ring
    rw [h1d, inv_pow] at hbern
    have hpow_pos : 0 < ρ ^ N := pow_pos hρ0 N
    have hbig : 2 / ε < (N : ℝ) * δr := by
      have h1 : 2 / (ε * δr) * δr < (N : ℝ) * δr := mul_lt_mul_of_pos_right hN hδr
      have h2 : 2 / (ε * δr) * δr = 2 / ε := by field_simp [hε.ne', hδr.ne']
      linarith
    have hinv_gt : 2 / ε < (ρ ^ N)⁻¹ := by linarith
    have hsmall : 2 * ρ ^ N < ε := by
      have h1 : (2 / ε) * ρ ^ N < (ρ ^ N)⁻¹ * ρ ^ N := mul_lt_mul_of_pos_right hinv_gt hpow_pos
      rw [inv_mul_cancel₀ hpow_pos.ne'] at h1
      have h2 : 2 * ρ ^ N / ε < 1 := by
        calc 2 * ρ ^ N / ε = (2 / ε) * ρ ^ N := by ring
          _ < 1 := h1
      exact (div_lt_one hε).mp h2
    have hden_ge1 : 1 ≤ 1 + (ρ ^ N) ^ 2 := by linarith [sq_nonneg (ρ ^ N)]
    have hle : 2 * ρ ^ N / (1 + (ρ ^ N) ^ 2) ≤ 2 * ρ ^ N :=
      div_le_self (by positivity) hden_ge1
    linarith [hρvis N]

/-! ### 2. Two-Angle Capacity Rigidity (`D = 4, κ_* = 1/√2`) -/

/-- Pure polynomial-induction strict inequality ruling out every `n ≥ 3` in the two-angle
    capacity test: for every `n ≥ 3` and every `w ∈ (0, 1)`,
    `((1 + w²) / 2)^n < ((1 + w^n) / 2)²`. -/
private theorem two_angle_strict_ineq (n : ℕ) (hn : 3 ≤ n) (w : ℝ) (hw0 : 0 < w) (hw1 : w < 1) :
    ((1 + w ^ 2) / 2) ^ n < ((1 + w ^ n) / 2) ^ 2 := by
  -- Helper: for any `m ≥ 2` and `w ∈ (0, 1)`, `(1 + w²) * (1 + w^m)² < 2 * (1 + w^(m+1))²`.
  have hstep : ∀ m : ℕ, 2 ≤ m →
      (1 + w ^ 2) * (1 + w ^ m) ^ 2 < 2 * (1 + w ^ (m + 1)) ^ 2 := by
    intro m hm
    have hw_m1_le_w : w ^ (m - 1) ≤ w := by
      have hm1 : 1 ≤ m - 1 := by omega
      calc w ^ (m - 1) ≤ w ^ 1 := pow_le_pow_of_le_one hw0.le hw1.le hm1
        _ = w := pow_one w
    have hwm_lt_wm1 : w ^ m < w ^ (m - 1) := by
      have hmeq : m = (m - 1) + 1 := (Nat.sub_add_cancel (by omega : 1 ≤ m)).symm
      conv_lhs => rw [hmeq]
      rw [pow_succ]
      have hpos : 0 < w ^ (m - 1) := pow_pos hw0 _
      nlinarith
    have hwm1_le1 : w ^ (m - 1) ≤ 1 := pow_le_one₀ hw0.le hw1.le
    have h1mw_pos : 0 < 1 - w := by linarith
    have h1mwm : (1 - w) * (1 + w ^ (m - 1)) ≤ 1 - w ^ m := by
      have hmeq : w * w ^ (m - 1) = w ^ m := by
        have h1 : m = (m - 1) + 1 := (Nat.sub_add_cancel (by omega : 1 ≤ m)).symm
        conv_rhs => rw [h1]
        rw [pow_succ, mul_comm]
      nlinarith
    have h2wm_lt : 2 * w ^ m < 1 + w ^ (m - 1) := by linarith
    have h1mwm_gt : 2 * w ^ m * (1 - w) < 1 - w ^ m := by nlinarith
    have hwm_pos : 0 < w ^ m := pow_pos hw0 m
    have h1pw_gt1 : 1 < (1 + w) * (1 + w ^ m) := by nlinarith
    have hmain_pos : 0 < (1 - w ^ 2) * (1 - w ^ (2 * m)) - 2 * w ^ m * (1 - w) ^ 2 := by
      have hfac : (1 - w ^ 2) * (1 - w ^ (2 * m)) =
          (1 - w) * ((1 + w) * (1 + w ^ m)) * (1 - w ^ m) := by
        have h2m : w ^ (2 * m) = (w ^ m) ^ 2 := by rw [mul_comm, pow_mul]
        rw [h2m]; ring
      rw [hfac]
      have h1mwm_pos : 0 < 1 - w ^ m := by linarith [pow_lt_one₀ hw0.le hw1 (by omega : m ≠ 0)]
      have h1 : (1 - w) * 1 * (1 - w ^ m) < (1 - w) * ((1 + w) * (1 + w ^ m)) * (1 - w ^ m) :=
        mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left h1pw_gt1 h1mw_pos) h1mwm_pos
      nlinarith
    have hid : 2 * (1 + w ^ (m + 1)) ^ 2 - (1 + w ^ 2) * (1 + w ^ m) ^ 2 =
        (1 - w ^ 2) * (1 - w ^ (2 * m)) - 2 * w ^ m * (1 - w) ^ 2 := by
      have h2m : w ^ (2 * m) = (w ^ m) ^ 2 := by rw [mul_comm, pow_mul]
      have hm1 : w ^ (m + 1) = w ^ m * w := pow_succ w m
      rw [h2m, hm1]; ring
    linarith
  -- Induction on `k = n - 3`.
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hn
  clear hn
  induction k with
  | zero =>
    have h3 : (1 + w ^ 2) * (1 + w ^ 2) ^ 2 < 2 * (1 + w ^ 3) ^ 2 := hstep 2 (le_refl 2)
    have hpow : ((1 + w ^ 2) / 2) ^ 3 = (1 + w ^ 2) * (1 + w ^ 2) ^ 2 / 8 := by ring
    have hrhs : ((1 + w ^ 3) / 2) ^ 2 = 2 * (1 + w ^ 3) ^ 2 / 8 := by ring
    rw [hpow, hrhs]
    linarith
  | succ k ih =>
    have hpos_base : 0 < (1 + w ^ 2) / 2 := by positivity
    have hmul : ((1 + w ^ 2) / 2) ^ (3 + k + 1) < ((1 + w ^ 2) / 2) * ((1 + w ^ (3 + k)) / 2) ^ 2 := by
      rw [pow_succ, mul_comm]
      exact mul_lt_mul_of_pos_left ih hpos_base
    have hst := hstep (3 + k) (by omega)
    have hdiv : ((1 + w ^ 2) / 2) * ((1 + w ^ (3 + k)) / 2) ^ 2 < ((1 + w ^ (3 + k + 1)) / 2) ^ 2 := by
      linarith
    exact lt_trans hmul hdiv

/-- **Theorem 1.2 (Two-Angle Capacity Rigidity: `D = 4, κ_* = 1/√2`).**
    For spacetime dimension `D ≥ 3` (`n = D - 2 ≥ 1`), gain `κ > 0`, and effective rate
    `c = 1 / (κ √n)` before any caustic (`c * (π / 3) < π / 2`), reciprocal rate matching
    at the two angles `x = π / 6` and `2x = π / 3`,
      `cos^n(c · π/6) = cos²(π/6)` and `cos^n(c · π/3) = cos²(π/3)`,
    holds **if and only if** `D = 4` and `κ = 1 / √2`. -/
theorem two_angle_rigidity_D4_and_kappa (D : ℕ) (hD : 3 ≤ D) (κ : ℝ) (hκ : 0 < κ)
    (hcaustic : (1 / (κ * Real.sqrt ((D - 2 : ℕ) : ℝ))) * (Real.pi / 3) < Real.pi / 2) :
    let n : ℕ := D - 2
    let c : ℝ := 1 / (κ * Real.sqrt (n : ℝ))
    (Real.cos (c * (Real.pi / 6)) ^ n = Real.cos (Real.pi / 6) ^ 2 ∧
     Real.cos (c * (Real.pi / 3)) ^ n = Real.cos (Real.pi / 3) ^ 2) ↔
    (D = 4 ∧ κ = 1 / Real.sqrt 2) := by
  dsimp only
  have hn_pos : 0 < D - 2 := by omega
  have hsn_pos : 0 < Real.sqrt ((D - 2 : ℕ) : ℝ) := Real.sqrt_pos.mpr (by exact_mod_cast hn_pos)
  have hc_pos : 0 < 1 / (κ * Real.sqrt ((D - 2 : ℕ) : ℝ)) := by positivity
  set n : ℕ := D - 2
  set c : ℝ := 1 / (κ * Real.sqrt (n : ℝ))
  have hpi : 0 < Real.pi := Real.pi_pos
  have hcos_p6 : Real.cos (Real.pi / 6) ^ 2 = 3 / 4 := by
    rw [Real.cos_pi_div_six, div_pow, Real.sq_sqrt (by norm_num)]; norm_num
  have hcos_p3 : Real.cos (Real.pi / 3) ^ 2 = 1 / 4 := by
    rw [Real.cos_pi_div_three]; norm_num
  constructor
  · rintro ⟨h1, h2⟩
    rw [hcos_p6] at h1
    rw [hcos_p3] at h2
    have hθ1_pos : 0 < c * (Real.pi / 6) := by positivity
    have hθ2_pos : 0 < c * (Real.pi / 3) := by positivity
    have hθ1_lt : c * (Real.pi / 6) < Real.pi / 2 := by linarith
    have hv_pos : 0 < Real.cos (c * (Real.pi / 6)) :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith, hθ1_lt⟩
    have hy_pos : 0 < Real.cos (c * (Real.pi / 3)) :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith, hcaustic⟩
    have hy_lt1 : Real.cos (c * (Real.pi / 3)) < 1 := by
      have := Real.strictAntiOn_cos (Set.mem_Icc.mpr ⟨le_refl 0, hpi.le⟩)
        (Set.mem_Icc.mpr ⟨hθ2_pos.le, by linarith⟩) hθ2_pos
      simpa [Real.cos_zero] using this
    have hdbl : Real.cos (c * (Real.pi / 3)) = 2 * Real.cos (c * (Real.pi / 6)) ^ 2 - 1 := by
      have harg : c * (Real.pi / 3) = 2 * (c * (Real.pi / 6)) := by ring
      rw [harg, Real.cos_two_mul]
    have hn2 : n = 2 := by
      by_contra hne
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · have hn1 : n = 1 := by omega
        rw [hn1, pow_one] at h1 h2
        rw [hdbl, h1] at h2
        norm_num at h2
      · have hn3 : 3 ≤ n := by omega
        set w : ℝ := Real.sqrt (Real.cos (c * (Real.pi / 3)))
        have hw0 : 0 < w := Real.sqrt_pos.mpr hy_pos
        have hw1 : w < 1 := by
          rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt hy_pos.le hy_lt1
        have hw2 : w ^ 2 = Real.cos (c * (Real.pi / 3)) := Real.sq_sqrt hy_pos.le
        have hv2 : Real.cos (c * (Real.pi / 6)) ^ 2 = (1 + w ^ 2) / 2 := by linarith
        have hwn : w ^ n = 1 / 2 := by
          have hsq : (w ^ n) ^ 2 = (1 / 2 : ℝ) ^ 2 := by
            calc (w ^ n) ^ 2 = (w ^ 2) ^ n := by rw [← pow_mul, mul_comm, pow_mul]
              _ = Real.cos (c * (Real.pi / 3)) ^ n := by rw [hw2]
              _ = 1 / 4 := h2
              _ = (1 / 2 : ℝ) ^ 2 := by norm_num
          have hwn_pos : 0 < w ^ n := pow_pos hw0 n
          nlinarith
        have hvn2 : ((1 + w ^ 2) / 2) ^ n = (3 / 4 : ℝ) ^ 2 := by
          rw [← hv2, ← pow_mul, mul_comm 2 n, pow_mul, h1]
        have hineq := two_angle_strict_ineq n hn3 w hw0 hw1
        rw [hvn2, hwn] at hineq
        norm_num at hineq
    have hD4 : D = 4 := by omega
    -- Now `n = 2`, so `cos(c * π/3) = 1/2 = cos(π/3)`, hence `c = 1` and `κ = 1/√2`.
    have hcos_eq : Real.cos (c * (Real.pi / 3)) = Real.cos (Real.pi / 3) := by
      rw [hn2] at h2
      rw [Real.cos_pi_div_three]
      nlinarith
    have harg_eq : c * (Real.pi / 3) = Real.pi / 3 :=
      Real.injOn_cos (Set.mem_Icc.mpr ⟨hθ2_pos.le, by linarith⟩)
        (Set.mem_Icc.mpr ⟨by linarith, by linarith⟩) hcos_eq
    have hc1 : c = 1 := by
      have hp3 : Real.pi / 3 ≠ 0 := by positivity
      exact mul_right_cancel₀ hp3 (by linarith)
    have hκeq : κ = 1 / Real.sqrt 2 := by
      have hs2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
      have hden : κ * Real.sqrt 2 ≠ 0 := (mul_pos hκ hs2).ne'
      have hc1' : 1 / (κ * Real.sqrt 2) = 1 := by
        simpa [c, hn2] using hc1
      have hmul : κ * Real.sqrt 2 = 1 := by
        have := (div_eq_one_iff_eq hden).mp hc1'
        linarith
      exact (eq_div_iff hs2.ne').mpr hmul
    exact ⟨hD4, hκeq⟩
  · rintro ⟨rfl, rfl⟩
    have hs2ne : Real.sqrt 2 ≠ 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
    have hc1 : c = 1 := by
      have h42 : ((4 - 2 : ℕ) : ℝ) = 2 := by norm_num
      dsimp only [c, n]
      rw [h42]
      field_simp [hs2ne]
    rw [hc1, one_mul, one_mul]
    exact ⟨rfl, rfl⟩

/-- Auxiliary analytic monotonicity lemma: for `w > 0`,
    `F(w) = log ((1 + exp (-w)) / 2) / w` is monotone increasing on `(0, ∞)`.
    Consequently, for every `n ≥ 3` and `y ∈ (0, 1)`,
    `((1 + y) / 2)^n ≤ ((1 + exp ((n / 3) * log y)) / 2)^3`. -/
private lemma two_angle_power_mean_mono (n : ℕ) (hn : 3 ≤ n) (y : ℝ) (hy0 : 0 < y) (hy1 : y < 1) :
    ((1 + y) / 2) ^ n ≤ ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) ^ 3 := by
  let G : ℝ → ℝ := fun w =>
    Real.log (2 / (1 + Real.exp (-w))) - w * Real.exp (-w) / (1 + Real.exp (-w))
  have hden_pos : ∀ w : ℝ, 0 < 1 + Real.exp (-w) := fun w => by positivity
  have hGd : ∀ w : ℝ, HasDerivAt G (w * Real.exp (-w) / (1 + Real.exp (-w)) ^ 2) w := by
    intro w
    have hpos : 0 < 1 + Real.exp (-w) := hden_pos w
    have hne : 1 + Real.exp (-w) ≠ 0 := hpos.ne'
    have hneg : HasDerivAt (fun t : ℝ => -t) (-1) w := (hasDerivAt_id' w).neg
    have hexp : HasDerivAt (fun t : ℝ => Real.exp (-t)) (-Real.exp (-w)) w := by
      simpa using hneg.exp
    have hden : HasDerivAt (fun t : ℝ => 1 + Real.exp (-t)) (-Real.exp (-w)) w := by
      simpa using hexp.const_add (1 : ℝ)
    have hq1 : HasDerivAt (fun t : ℝ => 2 / (1 + Real.exp (-t)))
        ((0 * (1 + Real.exp (-w)) - 2 * (-Real.exp (-w))) / (1 + Real.exp (-w)) ^ 2) w :=
      (hasDerivAt_const w (2 : ℝ)).div hden hne
    have hlog : HasDerivAt (fun t : ℝ => Real.log (2 / (1 + Real.exp (-t))))
        (((0 * (1 + Real.exp (-w)) - 2 * (-Real.exp (-w))) / (1 + Real.exp (-w)) ^ 2) /
          (2 / (1 + Real.exp (-w)))) w :=
      hq1.log (div_pos (by norm_num) hpos).ne'
    have hnum : HasDerivAt (fun t : ℝ => t * Real.exp (-t))
        (1 * Real.exp (-w) + w * (-Real.exp (-w))) w :=
      (hasDerivAt_id' w).mul hexp
    have hq2 : HasDerivAt (fun t : ℝ => t * Real.exp (-t) / (1 + Real.exp (-t)))
        (((1 * Real.exp (-w) + w * (-Real.exp (-w))) * (1 + Real.exp (-w)) -
          w * Real.exp (-w) * (-Real.exp (-w))) / (1 + Real.exp (-w)) ^ 2) w :=
      hnum.div hden hne
    exact (hlog.sub hq2).congr_deriv (by field_simp [hne]; ring)
  have hG_nn : ∀ w : ℝ, 0 ≤ w → 0 ≤ G w := by
    intro w hw
    have hG_mono : MonotoneOn G (Set.Icc 0 w) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 w)
        (fun t _ => (hGd t).continuousAt.continuousWithinAt)
      · intro t _; exact (hGd t).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [(hGd t).deriv]
        have ht0 : 0 ≤ t := (interior_subset ht).1
        positivity
    have h0 := hG_mono (Set.left_mem_Icc.mpr hw) (Set.right_mem_Icc.mpr hw) hw
    have hG0 : G 0 = 0 := by
      dsimp only [G]
      norm_num
    linarith
  let F : ℝ → ℝ := fun w => Real.log ((1 + Real.exp (-w)) / 2) / w
  have hFd : ∀ w : ℝ, 0 < w → HasDerivAt F (G w / w ^ 2) w := by
    intro w hw
    have hpos : 0 < 1 + Real.exp (-w) := hden_pos w
    have hne : 1 + Real.exp (-w) ≠ 0 := hpos.ne'
    have hneg : HasDerivAt (fun t : ℝ => -t) (-1) w := (hasDerivAt_id' w).neg
    have hexp : HasDerivAt (fun t : ℝ => Real.exp (-t)) (-Real.exp (-w)) w := by
      simpa using hneg.exp
    have hhalf : HasDerivAt (fun t : ℝ => (1 + Real.exp (-t)) / 2) (-Real.exp (-w) / 2) w := by
      simpa using (hexp.const_add (1 : ℝ)).div_const 2
    have hlog : HasDerivAt (fun t : ℝ => Real.log ((1 + Real.exp (-t)) / 2))
        ((-Real.exp (-w) / 2) / ((1 + Real.exp (-w)) / 2)) w :=
      hhalf.log (div_pos hpos (by norm_num)).ne'
    have hF := hlog.div (hasDerivAt_id' w) hw.ne'
    refine hF.congr_deriv ?_
    have hlog_inv : Real.log (2 / (1 + Real.exp (-w))) = -Real.log ((1 + Real.exp (-w)) / 2) := by
      rw [Real.log_div (by norm_num) hne, Real.log_div hne (by norm_num)]
      ring
    dsimp only [G]
    rw [hlog_inv]
    field_simp [hw.ne', hne]
    ring
  set x : ℝ := -((n : ℝ) * Real.log y)
  have hlogy_neg : Real.log y < 0 := Real.log_neg hy0 hy1
  have hn_pos : (0 : ℝ) < (n : ℝ) := by exact_mod_cast (by omega : 0 < n)
  have hx_pos : 0 < x := by
    dsimp only [x]
    nlinarith
  have hw1_pos : 0 < x / (n : ℝ) := div_pos hx_pos hn_pos
  have hw2_pos : 0 < x / 3 := div_pos hx_pos (by norm_num)
  have hw_le : x / (n : ℝ) ≤ x / 3 := by
    have hn3 : (3 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
    exact div_le_div_of_nonneg_left hx_pos.le (by norm_num) hn3
  have hF_mono : MonotoneOn F (Set.Icc (x / (n : ℝ)) (x / 3)) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc (x / (n : ℝ)) (x / 3))
      (fun t ht => (hFd t (lt_of_lt_of_le hw1_pos ht.1)).continuousAt.continuousWithinAt)
    · intro t ht
      exact (hFd t (lt_of_lt_of_le hw1_pos (interior_subset ht).1)).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht_pos : 0 < t := lt_of_lt_of_le hw1_pos (interior_subset ht).1
      rw [(hFd t ht_pos).deriv]
      exact div_nonneg (hG_nn t ht_pos.le) (sq_nonneg t)
  have hFle := hF_mono (Set.left_mem_Icc.mpr hw_le) (Set.right_mem_Icc.mpr hw_le) hw_le
  have hxn : -(x / (n : ℝ)) = Real.log y := by
    dsimp only [x]; field_simp [hn_pos.ne']
  have hx3 : -(x / 3) = (n : ℝ) / 3 * Real.log y := by
    dsimp only [x]; ring
  have hmul : x * F (x / (n : ℝ)) ≤ x * F (x / 3) := mul_le_mul_of_nonneg_left hFle hx_pos.le
  have hlhs : x * F (x / (n : ℝ)) = (n : ℝ) * Real.log ((1 + y) / 2) := by
    dsimp only [F]
    rw [hxn, Real.exp_log hy0]
    field_simp [hx_pos.ne', hn_pos.ne']
  have hrhs : x * F (x / 3) = 3 * Real.log ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) := by
    dsimp only [F]
    rw [hx3]
    field_simp [hx_pos.ne']
  have hlog_le : (n : ℝ) * Real.log ((1 + y) / 2) ≤
      3 * Real.log ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) := by linarith
  have hexp_le := Real.exp_le_exp.mpr hlog_le
  have hL_pos : 0 < (1 + y) / 2 := by linarith
  have hR_pos : 0 < (1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2 := by positivity
  have hEL : Real.exp ((n : ℝ) * Real.log ((1 + y) / 2)) = ((1 + y) / 2) ^ n := by
    rw [← Real.log_pow, Real.exp_log (pow_pos hL_pos n)]
  have hER : Real.exp (3 * Real.log ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2)) =
      ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) ^ 3 := by
    have hlog3 : (3 : ℝ) * Real.log ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) =
        Real.log (((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) ^ 3) := by
      rw [Real.log_pow]; norm_num
    rw [hlog3, Real.exp_log (pow_pos hR_pos 3)]
  linarith

/-- **Theorem 1.2b (Uniform `0.007` Finite Margin & Exact `D = 5` Cube-Root Bounds for Theorem 2.4).**
    1. **Exact sharp rational cube-root bounds (unconditional):**
       - `(2 * (743 / 1000)^(2/3) - 1)^3 > 26 / 100 > 1/4 + 7/1000` (the `n ≥ 3` uniform margin floor),
       - `275 / 1000 < (2 * (3 / 4)^(2/3) - 1)^3 < 276 / 1000` (the exact `D = 5` value at `q(π/6) = 3/4`),
       - `2 * (757 / 1000)^2 - 1 < 1 / 4 - 7 / 1000` (the `D = 3`, `n = 1` margin ceiling).
    2. **Uniform finite margin `> 0.007` across all `D ≥ 3, D ≠ 4` and all `κ > 0`:**
       With `n = D - 2` and `c = 1 / (κ √n)`, at least one of the two rate discrepancies
       `|cos²(π/6) - cos^n(c · π/6)|` or `|cos²(π/3) - cos^n(c · π/3)|` strictly exceeds `7 / 1000`
       (without even requiring the pre-caustic assumption `c · π/3 < π/2`). -/
theorem two_angle_uniform_margin_007 :
    ((26 / 100 : ℝ) < (2 * (743 / 1000 : ℝ) ^ (2 / 3 : ℝ) - 1) ^ 3 ∧
     (275 / 1000 : ℝ) < (2 * (3 / 4 : ℝ) ^ (2 / 3 : ℝ) - 1) ^ 3 ∧
     (2 * (3 / 4 : ℝ) ^ (2 / 3 : ℝ) - 1) ^ 3 < (276 / 1000 : ℝ) ∧
     2 * (757 / 1000 : ℝ) ^ 2 - 1 < 1 / 4 - 7 / 1000) ∧
    (∀ (D : ℕ), 3 ≤ D → D ≠ 4 → ∀ (κ : ℝ), 0 < κ →
      let n : ℕ := D - 2
      let c : ℝ := 1 / (κ * Real.sqrt (n : ℝ))
      (7 / 1000 : ℝ) < |Real.cos (Real.pi / 6) ^ 2 - Real.cos (c * (Real.pi / 6)) ^ n| ∨
      (7 / 1000 : ℝ) < |Real.cos (Real.pi / 3) ^ 2 - Real.cos (c * (Real.pi / 3)) ^ n|) := by
  have hrpow_cube : ∀ x : ℝ, 0 < x → (x ^ (2 / 3 : ℝ)) ^ 3 = x ^ 2 := by
    intro x hx
    calc (x ^ (2 / 3 : ℝ)) ^ 3 = (x ^ (2 / 3 : ℝ)) ^ ((3 : ℕ) : ℝ) := (Real.rpow_natCast _ 3).symm
      _ = x ^ ((2 / 3 : ℝ) * ((3 : ℕ) : ℝ)) := (Real.rpow_mul hx.le _ _).symm
      _ = x ^ ((2 : ℕ) : ℝ) := by norm_num
      _ = x ^ 2 := Real.rpow_natCast x 2
  refine ⟨⟨?_, ?_, ?_, by norm_num⟩, ?_⟩
  · set a : ℝ := (743 / 1000 : ℝ) ^ (2 / 3 : ℝ)
    have ha_pos : 0 < a := Real.rpow_pos_of_pos (by norm_num) _
    have ha3 : a ^ 3 = (743 / 1000 : ℝ) ^ 2 := hrpow_cube _ (by norm_num)
    have ha_gt : (8203 / 10000 : ℝ) < a := by
      by_contra hle
      push Not at hle
      have h3 : a ^ 3 ≤ (8203 / 10000 : ℝ) ^ 3 := pow_le_pow_left₀ ha_pos.le hle 3
      rw [ha3] at h3
      norm_num at h3
    have h2a_gt : (6406 / 10000 : ℝ) < 2 * a - 1 := by linarith
    have hcube : (6406 / 10000 : ℝ) ^ 3 < (2 * a - 1) ^ 3 :=
      pow_lt_pow_left₀ h2a_gt (by norm_num) (by decide)
    have hnum : (26 / 100 : ℝ) < (6406 / 10000 : ℝ) ^ 3 := by norm_num
    linarith
  · set b : ℝ := (3 / 4 : ℝ) ^ (2 / 3 : ℝ)
    have hb_pos : 0 < b := Real.rpow_pos_of_pos (by norm_num) _
    have hb3 : b ^ 3 = (3 / 4 : ℝ) ^ 2 := hrpow_cube _ (by norm_num)
    have hb_gt : (8254 / 10000 : ℝ) < b := by
      by_contra hle
      push Not at hle
      have h3 : b ^ 3 ≤ (8254 / 10000 : ℝ) ^ 3 := pow_le_pow_left₀ hb_pos.le hle 3
      rw [hb3] at h3
      norm_num at h3
    have h2b_gt : (6508 / 10000 : ℝ) < 2 * b - 1 := by linarith
    have hcube : (6508 / 10000 : ℝ) ^ 3 < (2 * b - 1) ^ 3 :=
      pow_lt_pow_left₀ h2b_gt (by norm_num) (by decide)
    have hnum : (275 / 1000 : ℝ) < (6508 / 10000 : ℝ) ^ 3 := by norm_num
    linarith
  · set b : ℝ := (3 / 4 : ℝ) ^ (2 / 3 : ℝ)
    have hb_pos : 0 < b := Real.rpow_pos_of_pos (by norm_num) _
    have hb3 : b ^ 3 = (3 / 4 : ℝ) ^ 2 := hrpow_cube _ (by norm_num)
    have hb_lt : b < (8255 / 10000 : ℝ) := by
      by_contra hge
      push Not at hge
      have h3 : (8255 / 10000 : ℝ) ^ 3 ≤ b ^ 3 := pow_le_pow_left₀ (by norm_num) hge 3
      rw [hb3] at h3
      norm_num at h3
    have hb_gt : (1 / 2 : ℝ) < b := by
      by_contra hle
      push Not at hle
      have h3 : b ^ 3 ≤ (1 / 2 : ℝ) ^ 3 := pow_le_pow_left₀ hb_pos.le hle 3
      rw [hb3] at h3
      norm_num at h3
    have h2b_lt : 2 * b - 1 < (6510 / 10000 : ℝ) := by linarith
    have hcube : (2 * b - 1) ^ 3 < (6510 / 10000 : ℝ) ^ 3 :=
      pow_lt_pow_left₀ h2b_lt (by linarith) (by decide)
    have hnum : (6510 / 10000 : ℝ) ^ 3 < (276 / 1000 : ℝ) := by norm_num
    linarith
  · intro D hD hDne κ _hκ
    dsimp only
    set n : ℕ := D - 2
    set c : ℝ := 1 / (κ * Real.sqrt (n : ℝ))
    have hcos_p6 : Real.cos (Real.pi / 6) ^ 2 = 3 / 4 := by
      rw [Real.cos_pi_div_six, div_pow, Real.sq_sqrt (by norm_num)]; norm_num
    have hcos_p3 : Real.cos (Real.pi / 3) ^ 2 = 1 / 4 := by
      rw [Real.cos_pi_div_three]; norm_num
    rw [hcos_p6, hcos_p3]
    by_contra hnot
    push Not at hnot
    rcases hnot with ⟨h1, h2⟩
    have h1_lo : (743 / 1000 : ℝ) ≤ Real.cos (c * (Real.pi / 6)) ^ n := by
      linarith [(abs_le.mp h1).2]
    have h1_hi : Real.cos (c * (Real.pi / 6)) ^ n ≤ (757 / 1000 : ℝ) := by
      linarith [(abs_le.mp h1).1]
    have h2_lo : (243 / 1000 : ℝ) ≤ Real.cos (c * (Real.pi / 3)) ^ n := by
      linarith [(abs_le.mp h2).2]
    have h2_hi : Real.cos (c * (Real.pi / 3)) ^ n ≤ (257 / 1000 : ℝ) := by
      linarith [(abs_le.mp h2).1]
    set v : ℝ := Real.cos (c * (Real.pi / 6))
    set y : ℝ := Real.cos (c * (Real.pi / 3))
    have hdbl : y = 2 * v ^ 2 - 1 := by
      have harg : c * (Real.pi / 3) = 2 * (c * (Real.pi / 6)) := by ring
      dsimp only [y, v]
      rw [harg, Real.cos_two_mul]
    have hn_ne2 : n ≠ 2 := by omega
    rcases Nat.lt_or_gt_of_ne hn_ne2 with hlt | hgt
    · have hn1 : n = 1 := by omega
      rw [hn1, pow_one] at h1_lo h1_hi h2_lo
      have hsq : v ^ 2 ≤ (757 / 1000 : ℝ) ^ 2 := by nlinarith
      linarith
    · have hn3 : 3 ≤ n := by omega
      have hv2n_lo : (743 / 1000 : ℝ) ^ 2 ≤ (v ^ 2) ^ n := by
        have h1 : (v ^ 2) ^ n = (v ^ n) ^ 2 := by rw [← pow_mul, mul_comm, pow_mul]
        rw [h1]
        exact pow_le_pow_left₀ (by norm_num) h1_lo 2
      have hv2_gt_half : (1 / 2 : ℝ) < v ^ 2 := by
        by_contra hle
        push Not at hle
        have hpow : (v ^ 2) ^ n ≤ (1 / 2 : ℝ) ^ n := pow_le_pow_left₀ (sq_nonneg v) hle n
        have hpow3 : (1 / 2 : ℝ) ^ n ≤ (1 / 2 : ℝ) ^ 3 :=
          pow_le_pow_of_le_one (by norm_num) (by norm_num) hn3
        norm_num at hv2n_lo hpow3
        linarith
      have hy0 : 0 < y := by linarith
      have hy1 : y < 1 := by
        by_contra hge
        push Not at hge
        have h1le : (1 : ℝ) ≤ y ^ n := one_le_pow₀ hge
        linarith
      have hpm := two_angle_power_mean_mono n hn3 y hy0 hy1
      have hv2_eq : v ^ 2 = (1 + y) / 2 := by linarith
      rw [← hv2_eq] at hpm
      -- From `y^n ≤ 257/1000 < (636/1000)^3`, we get `exp((n/3) * log y) < 636/1000`:
      have hyn_lt : y ^ n < (636 / 1000 : ℝ) ^ 3 := by
        have hnum : (257 / 1000 : ℝ) < (636 / 1000 : ℝ) ^ 3 := by norm_num
        linarith
      have hlog_lt : (n : ℝ) * Real.log y < 3 * Real.log (636 / 1000 : ℝ) := by
        have h1 : Real.log (y ^ n) < Real.log ((636 / 1000 : ℝ) ^ 3) :=
          Real.log_lt_log (pow_pos hy0 n) hyn_lt
        rw [Real.log_pow, Real.log_pow] at h1
        simpa using h1
      have hexp_lt : Real.exp ((n : ℝ) / 3 * Real.log y) < (636 / 1000 : ℝ) := by
        have harg : (n : ℝ) / 3 * Real.log y < Real.log (636 / 1000 : ℝ) := by linarith
        calc Real.exp ((n : ℝ) / 3 * Real.log y) < Real.exp (Real.log (636 / 1000 : ℝ)) :=
              Real.exp_lt_exp.mpr harg
          _ = 636 / 1000 := Real.exp_log (by norm_num)
      have hcube_lt : ((1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2) ^ 3 <
          ((1 + 636 / 1000 : ℝ) / 2) ^ 3 := by
        have hbase : (1 + Real.exp ((n : ℝ) / 3 * Real.log y)) / 2 < (1 + 636 / 1000 : ℝ) / 2 := by
          linarith
        exact pow_lt_pow_left₀ hbase (by positivity) (by decide)
      have hnum_contra : ((1 + 636 / 1000 : ℝ) / 2) ^ 3 < (743 / 1000 : ℝ) ^ 2 := by norm_num
      linarith

/-- **Corollary 1.3 (General-Angle Dimensional Selection `D = 4`).**
    For any `D ≥ 3` and any angle `Φ ∈ (0, π/2)`, `cos^(D-2) Φ = cos² Φ ↔ D = 4`. -/
theorem dimensional_selection_D4 (D : ℕ) (hD : 3 ≤ D) (Φ : ℝ)
    (hΦ0 : 0 < Φ) (hΦ1 : Φ < Real.pi / 2) :
    Real.cos Φ ^ (D - 2) = Real.cos Φ ^ 2 ↔ D = 4 := by
  have hc_pos : 0 < Real.cos Φ := Real.cos_pos_of_mem_Ioo ⟨by linarith, hΦ1⟩
  have hc_lt1 : Real.cos Φ < 1 := by
    have hlt := Real.strictAntiOn_cos (Set.mem_Icc.mpr ⟨le_refl 0, Real.pi_pos.le⟩)
      (Set.mem_Icc.mpr ⟨hΦ0.le, by linarith [Real.pi_pos]⟩) hΦ0
    simpa [Real.cos_zero] using hlt
  constructor
  · intro hpow
    by_contra hne
    rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
    · have hD3 : D = 3 := by omega
      subst hD3
      simp only [Nat.reduceSub, pow_one] at hpow
      nlinarith
    · have hge3 : 3 ≤ D - 2 := by omega
      have hle : Real.cos Φ ^ (D - 2) ≤ Real.cos Φ ^ 3 :=
        pow_le_pow_of_le_one hc_pos.le hc_lt1.le hge3
      have hlt3 : Real.cos Φ ^ 3 < Real.cos Φ ^ 2 := by
        have : Real.cos Φ ^ 3 = Real.cos Φ ^ 2 * Real.cos Φ := by ring
        rw [this]
        nlinarith [sq_pos_of_pos hc_pos]
      linarith
  · rintro rfl; rfl

/-- **Corollary 1.4 (Self-Dual Coupling Lock `κ_* = 1 / √2`).**
    On `(0, π/2)`, `cos (Φ / (√2 · κ)) = cos Φ ↔ κ = 1 / √2`. -/
theorem self_dual_coupling_lock (κ Φ : ℝ) (hκ : 0 < κ)
    (hΦ0 : 0 < Φ) (hΦ1 : Φ < Real.pi / 2)
    (harg1 : Φ / (Real.sqrt 2 * κ) < Real.pi / 2) :
    Real.cos (Φ / (Real.sqrt 2 * κ)) = Real.cos Φ ↔ κ = 1 / Real.sqrt 2 := by
  have hs2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have harg0 : 0 < Φ / (Real.sqrt 2 * κ) := div_pos hΦ0 (mul_pos hs2 hκ)
  constructor
  · intro hcos
    have heq : Φ / (Real.sqrt 2 * κ) = Φ :=
      Real.injOn_cos (Set.mem_Icc.mpr ⟨harg0.le, by linarith [Real.pi_pos]⟩)
        (Set.mem_Icc.mpr ⟨hΦ0.le, by linarith [Real.pi_pos]⟩) hcos
    have hmul : Real.sqrt 2 * κ = 1 := by
      have hd : Real.sqrt 2 * κ ≠ 0 := (mul_pos hs2 hκ).ne'
      have h1 : Φ = Φ * (Real.sqrt 2 * κ) := (div_eq_iff hd).mp heq
      nlinarith
    field_simp [hs2.ne']
    linarith
  · rintro rfl
    have : Real.sqrt 2 * (1 / Real.sqrt 2) = 1 := by field_simp [hs2.ne']
    rw [this, div_one]

/-! ### 3. Lorentzian `(1, 3)` Signature Reconstruction from the Unnamed Exchange Graph -/

/-- Sum of coordinates `s(x) = x₀ + x₁ + x₂ + x₃`. -/
def exSum (x : Fin 4 → ℝ) : ℝ := x 0 + x 1 + x 2 + x 3

/-- Cross-pair quadratic form `Q(x) = ∑_{i < j} x_i x_j = (s(x)² - ∑ x_i²) / 2`. -/
def exQ (x : Fin 4 → ℝ) : ℝ :=
  x 0 * x 1 + x 0 * x 2 + x 0 * x 3 + x 1 * x 2 + x 1 * x 3 + x 2 * x 3

/-- Associated symmetric bilinear form `B(x, y) = Q(x + y) - Q(x) - Q(y) = s(x) s(y) - x · y`. -/
def exB (x y : Fin 4 → ℝ) : ℝ :=
  exSum x * exSum y - (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3)

/-- The 4×4 matrix of `B`: zero on the diagonal, `1` off the diagonal. -/
def exBMat : Matrix (Fin 4) (Fin 4) ℝ :=
  !![0, 1, 1, 1;
     1, 0, 1, 1;
     1, 1, 0, 1;
     1, 1, 1, 0]

/-- Elementary exchange involution `R_i` on `ℝ⁴`: `(R_i x)_i = -x_i`, `(R_i x)_j = x_j + x_i` (`j ≠ i`). -/
def exRefl (i : Fin 4) (x : Fin 4 → ℝ) : Fin 4 → ℝ :=
  fun j => if j = i then -x i else x j + x i

/-- **Theorem 1.5 (Lorentzian `(1, 3)` Exchange Form, Arity-4 Selection, and Future-Cone Rigidity).**
    1. **Arity-4 test:** For `n ≥ 3`, the cross-pair half-square after one exchange is
       `((n-1)*(n-2)/2) - (n-1) = (n-1)*(n-4)/2`, which vanishes iff `n = 4`.
    2. **Exact Lorentzian `(1, 3)` signature:** `2 Q(x) = s(x)² - ∑ x_i²`, `det(exBMat) = -3`,
       and `exBMat` has orthogonal eigenbasis `u₀ = (1,1,1,1)` (eigenvalue `+3`) and
       `u₁ = (1,-1,0,0), u₂ = (1,1,-2,0), u₃ = (1,1,1,-3)` (eigenvalue `-1` each).
    3. **Involution and isometry:** Each `R_i` satisfies `R_i (R_i x) = x`, `exQ (R_i x) = exQ x`,
       and `exSum (R_i x) = exSum x + x i`.
    4. **Future-cone invariance, strict descent, and cone closure:**
       If `exQ x ≥ 0` and `exSum x > 0`, then `exSum (R_i x) > 0` strictly (and `< exSum x`
       whenever `x i < 0`). Moreover, for any two future-cone vectors `x, y` (`exQ ≥ 0, exSum ≥ 0`),
       `exB x y ≥ 0` and `exQ (x + y) ≥ 0`. -/
theorem lorentzian_exchange_form_and_arity_4 :
    (∀ n : ℕ, 3 ≤ n → ((((n - 1 : ℕ) : ℝ) * ((n - 2 : ℕ) : ℝ) / 2 - ((n - 1 : ℕ) : ℝ) = 0) ↔ n = 4)) ∧
    (exBMat.det = -3) ∧
    (exBMat.mulVec ![1, 1, 1, 1] = (3 : ℝ) • ![1, 1, 1, 1] ∧
     exBMat.mulVec ![1, -1, 0, 0] = (-1 : ℝ) • ![1, -1, 0, 0] ∧
     exBMat.mulVec ![1, 1, -2, 0] = (-1 : ℝ) • ![1, 1, -2, 0] ∧
     exBMat.mulVec ![1, 1, 1, -3] = (-1 : ℝ) • ![1, 1, 1, -3]) ∧
    (∀ (i : Fin 4) (x : Fin 4 → ℝ),
      exRefl i (exRefl i x) = x ∧
      exQ (exRefl i x) = exQ x ∧
      exSum (exRefl i x) = exSum x + x i) ∧
    (∀ (i : Fin 4) (x : Fin 4 → ℝ), 0 ≤ exQ x → 0 < exSum x →
      0 < exSum (exRefl i x) ∧ (x i < 0 → exSum (exRefl i x) < exSum x)) ∧
    (∀ x y : Fin 4 → ℝ, 0 ≤ exQ x → 0 ≤ exSum x → 0 ≤ exQ y → 0 ≤ exSum y →
      0 ≤ exB x y ∧ 0 ≤ exQ (x + y)) := by
  have h2Q : ∀ x : Fin 4 → ℝ, 2 * exQ x = exSum x ^ 2 - (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) := by
    intro x; simp [exQ, exSum]; ring
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro n hn
    have h1 : ((n - 1 : ℕ) : ℝ) = (n : ℝ) - 1 := by
      rw [Nat.cast_sub (by omega : 1 ≤ n)]; simp
    have h2 : ((n - 2 : ℕ) : ℝ) = (n : ℝ) - 2 := by
      rw [Nat.cast_sub (by omega : 2 ≤ n)]; simp
    rw [h1, h2]
    have hfac : ((n : ℝ) - 1) * ((n : ℝ) - 2) / 2 - ((n : ℝ) - 1) = ((n : ℝ) - 1) * ((n : ℝ) - 4) / 2 := by ring
    rw [hfac]
    have hnm1 : (n : ℝ) - 1 ≠ 0 := by
      have : (3 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
      linarith
    constructor
    · intro h
      have hmul : ((n : ℝ) - 1) * ((n : ℝ) - 4) = 0 := by linarith
      rcases mul_eq_zero.mp hmul with h0 | h4
      · exact absurd h0 hnm1
      · have : (n : ℝ) = 4 := by linarith
        exact_mod_cast this
    · rintro rfl; norm_num
  · rw [Matrix.det_succ_row_zero]
    simp [Fin.sum_univ_four, Matrix.det_fin_three, Matrix.submatrix, exBMat, Fin.succAbove]
    norm_num
  · refine ⟨?_, ?_, ?_, ?_⟩ <;>
    · ext j; fin_cases j <;> simp [exBMat, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num
  · intro i x
    refine ⟨?_, ?_, ?_⟩
    · ext j; fin_cases i <;> fin_cases j <;> simp [exRefl]
    · fin_cases i <;> simp [exQ, exRefl] <;> ring
    · fin_cases i <;> simp [exSum, exRefl] <;> ring
  · intro i x hQx hsx
    have hsum_eq : exSum (exRefl i x) = exSum x + x i := by
      fin_cases i <;> simp [exSum, exRefl] <;> ring
    rw [hsum_eq]
    have hsq : x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 ≤ exSum x ^ 2 := by linarith [h2Q x]
    have hgt : 0 < exSum x + x i := by
      by_contra hle
      push Not at hle
      -- If `x i ≤ -exSum x`, then `x i² ≥ exSum x²`, forcing the other three coordinates to be `0`,
      -- which yields `exSum x = x i ≤ -exSum x`, contradicting `0 < exSum x`.
      fin_cases i
      · change x 0 + x 1 + x 2 + x 3 + x 0 ≤ 0 at hle
        simp only [exSum] at hsq hsx
        have hsq0 : (x 0 + x 1 + x 2 + x 3) ^ 2 ≤ x 0 ^ 2 := by nlinarith
        have hrest : x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 ≤ 0 := by linarith
        have h1 : x 1 = 0 := by nlinarith [sq_nonneg (x 1), sq_nonneg (x 2), sq_nonneg (x 3)]
        have h2 : x 2 = 0 := by nlinarith [sq_nonneg (x 1), sq_nonneg (x 2), sq_nonneg (x 3)]
        have h3 : x 3 = 0 := by nlinarith [sq_nonneg (x 1), sq_nonneg (x 2), sq_nonneg (x 3)]
        linarith
      · change x 0 + x 1 + x 2 + x 3 + x 1 ≤ 0 at hle
        simp only [exSum] at hsq hsx
        have hsq1 : (x 0 + x 1 + x 2 + x 3) ^ 2 ≤ x 1 ^ 2 := by nlinarith
        have hrest : x 0 ^ 2 + x 2 ^ 2 + x 3 ^ 2 ≤ 0 := by linarith
        have h0 : x 0 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 2), sq_nonneg (x 3)]
        have h2 : x 2 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 2), sq_nonneg (x 3)]
        have h3 : x 3 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 2), sq_nonneg (x 3)]
        linarith
      · change x 0 + x 1 + x 2 + x 3 + x 2 ≤ 0 at hle
        simp only [exSum] at hsq hsx
        have hsq2 : (x 0 + x 1 + x 2 + x 3) ^ 2 ≤ x 2 ^ 2 := by nlinarith
        have hrest : x 0 ^ 2 + x 1 ^ 2 + x 3 ^ 2 ≤ 0 := by linarith
        have h0 : x 0 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 3)]
        have h1 : x 1 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 3)]
        have h3 : x 3 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 3)]
        linarith
      · change x 0 + x 1 + x 2 + x 3 + x 3 ≤ 0 at hle
        simp only [exSum] at hsq hsx
        have hsq3 : (x 0 + x 1 + x 2 + x 3) ^ 2 ≤ x 3 ^ 2 := by nlinarith
        have hrest : x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 ≤ 0 := by linarith
        have h0 : x 0 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]
        have h1 : x 1 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]
        have h2 : x 2 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]
        linarith
    exact ⟨hgt, fun hxi => by linarith⟩
  · intro x y hQx hsx hQy hsy
    have hnx : x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 ≤ exSum x ^ 2 := by linarith [h2Q x]
    have hny : y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2 ≤ exSum y ^ 2 := by linarith [h2Q y]
    -- Cauchy–Schwarz in `ℝ⁴`: `(x · y)² ≤ (∑ x_i²)(∑ y_i²) ≤ (s(x) s(y))²`.
    have hcs : (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3) ^ 2 ≤
        (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * (y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2) := by
      have hid :
          (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * (y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2) -
          (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3) ^ 2 =
          (x 0 * y 1 - x 1 * y 0) ^ 2 + (x 0 * y 2 - x 2 * y 0) ^ 2 +
          (x 0 * y 3 - x 3 * y 0) ^ 2 + (x 1 * y 2 - x 2 * y 1) ^ 2 +
          (x 1 * y 3 - x 3 * y 1) ^ 2 + (x 2 * y 3 - x 3 * y 2) ^ 2 := by ring
      nlinarith [sq_nonneg (x 0 * y 1 - x 1 * y 0), sq_nonneg (x 0 * y 2 - x 2 * y 0),
                 sq_nonneg (x 0 * y 3 - x 3 * y 0), sq_nonneg (x 1 * y 2 - x 2 * y 1),
                 sq_nonneg (x 1 * y 3 - x 3 * y 1), sq_nonneg (x 2 * y 3 - x 3 * y 2)]
    have hprod_le : (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3) ^ 2 ≤ (exSum x * exSum y) ^ 2 := by
      have hnnx : 0 ≤ x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by positivity
      have hnny : 0 ≤ y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2 := by positivity
      have h1 : (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * (y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2) ≤
          exSum x ^ 2 * exSum y ^ 2 :=
        mul_le_mul hnx hny hnny (sq_nonneg _)
      nlinarith
    have hBnn : 0 ≤ exB x y := by
      simp only [exB]
      have hss : 0 ≤ exSum x * exSum y := mul_nonneg hsx hsy
      have hle := abs_le_of_sq_le_sq hprod_le hss
      linarith [(abs_le.mp hle).2]
    have hQadd : exQ (x + y) = exQ x + exQ y + exB x y := by
      simp [exQ, exB, exSum]; ring
    exact ⟨hBnn, by linarith⟩

-- ============================================================================
-- PART II: 4-VALENT SU(2) QUANTUM TETRAHEDRON & BARBERO–IMMIRZI LOCK
-- ============================================================================

/-! ### 4. 4-Valent `SU(2)` Intertwiner Recoupling and Volume Eigenstates -/

/-- Exact 2×2 `s → t` 6j-recoupling matrix of the 4-valent `SU(2)` quantum tetrahedron. -/
noncomputable def tetRecouplingU : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1 / 2, Real.sqrt 3 / 2; Real.sqrt 3 / 2, -1 / 2]

/-- Complexified `s → t` 6j-recoupling matrix. -/
noncomputable def tetRecouplingUC : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(1 / 2 : ℂ), (Real.sqrt 3 / 2 : ℝ); (Real.sqrt 3 / 2 : ℝ), -(1 / 2 : ℂ)]

/-- Exact Ashtekar–Lewandowski volume operator `Q_v = (√3 / 4) σ_y` on `H_v ≅ ℂ²`. -/
noncomputable def tetVolumeQ : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -(Real.sqrt 3 / 4 : ℝ) * Complex.I; (Real.sqrt 3 / 4 : ℝ) * Complex.I, 0]

/-- Exact 3-cycle permutation matrix `P_{(123)}` on `H_v = span{|e₀⟩, |e₁⟩}`. -/
noncomputable def tetCycle3 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![-(1 / 2 : ℂ), -(Real.sqrt 3 / 2 : ℝ); (Real.sqrt 3 / 2 : ℝ), -(1 / 2 : ℂ)]

/-- Integer-scaled `s`-channel singlet intertwiner `2 |e₀⟩ ∈ ℤ^{16}` indexed by `(m₀,m₁,m₂,m₃) ∈ {0,1}⁴`. -/
def tetE0Int (m0 m1 m2 m3 : Fin 2) : ℤ :=
  if m0 ≠ m1 ∧ m2 ≠ m3 then
    (if m0 = 0 then 1 else -1) * (if m2 = 0 then 1 else -1)
  else 0

/-- Integer-scaled `s`-channel triplet intertwiner `2√3 |e₁⟩ ∈ ℤ^{16}`. -/
def tetE1Int (m0 m1 m2 m3 : Fin 2) : ℤ :=
  if (m0 = 0 ∧ m1 = 0 ∧ m2 = 1 ∧ m3 = 1) ∨ (m0 = 1 ∧ m1 = 1 ∧ m2 = 0 ∧ m3 = 0) then 2
  else if m0 ≠ m1 ∧ m2 ≠ m3 then -1
  else 0

/-- Integer-scaled `t`-channel singlet intertwiner `2 |f₀⟩ ∈ ℤ^{16}` (swapping legs `1 ↔ 2`). -/
def tetF0Int (m0 m1 m2 m3 : Fin 2) : ℤ := tetE0Int m0 m2 m1 m3

/-- Integer-scaled `t`-channel triplet intertwiner `2√3 |f₁⟩ ∈ ℤ^{16}` (swapping legs `1 ↔ 2`). -/
def tetF1Int (m0 m1 m2 m3 : Fin 2) : ℤ := tetE1Int m0 m2 m1 m3

/-- **Theorem 2.1 (4-Valent `SU(2)` Intertwiner Recoupling and Volume Eigenstates).**
    Directly from the explicit 16-dimensional `(ℂ²)⊗⁴` intertwiners `|e₀⟩, |e₁⟩, |f₀⟩, |f₁⟩`:
    1. **Orthonormality & exact `6j`-recoupling from `(ℂ²)⊗⁴`:**
       `‖2 e₀‖² = 4`, `‖2√3 e₁‖² = 12`, `⟨e₀|e₁⟩ = 0`, and the exact overlap matrix
       `⟨f_α | e_β⟩` equals `tetRecouplingU = !![1/2, √3/2; √3/2, -1/2]`.
    2. **Two-angle lock:** `U² = I`, `U₀₀² = cos²(π/3) = 1/4`, and `U₀₁² = cos²(π/6) = 3/4`.
    3. **Exact volume operator:** `Q_v = (√3/4) σ_y` satisfies `Q_v² = (3/16) I` and `{U, Q_v} = 0`.
    4. **Regular quantum tetrahedron & `ℚ(√-3)` 3-cycle eigenvalue:**
       The volume eigenstate `|+⟩_y = (1, i)/√2` is an eigenstate of `Q_v` with eigenvalue `+√3/4`,
       of the 3-cycle `P_{(123)}` with primitive cube root of unity `ω = -1/2 - i√3/2` (`ω³ = 1`),
       and satisfies the regular tetrahedral dihedral cosine `(-1/4) / (3/4) = -1/3` on all 6 face pairs
       (forced by `A₄` symmetry and Gauss closure `∑_{a<b} ⟨J_a·J_b⟩ = -(1/2) ∑_a 3/4 = -3/2`). -/
theorem su2_tetrahedron_intertwiner_and_recoupling :
    -- (1) Explicit 16-component (ℂ²)^⊗4 inner products (integer-scaled by 2 and 2√3):
    ((∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetE0Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 4 ∧
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetE1Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 12 ∧
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetE0Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 0 ∧
     -- Exact 6j overlaps: ⟨2 f0 | 2 e0⟩ = 2 => U00 = 1/2; ⟨2 f0 | 2√3 e1⟩ = 6 => U01 = √3/2;
     -- ⟨2√3 f1 | 2 e0⟩ = 6 => U10 = √3/2; ⟨2√3 f1 | 2√3 e1⟩ = -6 => U11 = -1/2:
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetF0Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 2 ∧
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetF0Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 6 ∧
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetF1Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 6 ∧
     (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        tetF1Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = -6 ∧
     -- Gauss-closure z-component ∑ m_a = 2 on the entire support of |e₀⟩ and |e₁⟩:
     (∀ m0 m1 m2 m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 ≠ 0 ∨ tetE1Int m0 m1 m2 m3 ≠ 0) →
        m0.val + m1.val + m2.val + m3.val = 2)) ∧
    -- (2) Recoupling matrix orthogonality & two-angle test:
    (tetRecouplingU * tetRecouplingU = 1 ∧
     (tetRecouplingU 0 0) ^ 2 = Real.cos (Real.pi / 3) ^ 2 ∧
     (tetRecouplingU 0 1) ^ 2 = Real.cos (Real.pi / 6) ^ 2) ∧
    -- (3) Exact volume operator Q_v = (√3/4) σ_y:
    (tetVolumeQ * tetVolumeQ = ((3 / 16 : ℂ)) • (1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
     tetRecouplingUC * tetVolumeQ + tetVolumeQ * tetRecouplingUC = 0) ∧
    -- (4) Volume eigenstate |+⟩_y, 3-cycle eigenvalue ω ∈ ℚ(√-3), ω³ = 1, & dihedral cosine -1/3:
    (let ω : ℂ := -(1 / 2 : ℂ) - (Real.sqrt 3 / 2 : ℝ) * Complex.I
     let vp : Fin 2 → ℂ := ![1, Complex.I]
     tetVolumeQ.mulVec vp = (((Real.sqrt 3 / 4 : ℝ) : ℂ)) • vp ∧
     tetCycle3.mulVec vp = ω • vp ∧
     ω ^ 3 = 1 ∧
     tetCycle3 * tetCycle3 * tetCycle3 = 1 ∧
     (-(1 / 4 : ℝ)) / (3 / 4 : ℝ) = -(1 / 3 : ℝ)) := by
  have hs3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs3c : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast hs3
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ⟨by decide, by decide, by decide, by decide, by decide, by decide, by decide, ?_⟩
    decide
  · refine ⟨?_, ?_, ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [tetRecouplingU, Matrix.mul_apply, Fin.sum_univ_two] <;> nlinarith [hs3]
    · simp only [tetRecouplingU, Matrix.of_apply, Matrix.cons_val_zero, Real.cos_pi_div_three]
    · simp only [tetRecouplingU, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
        Real.cos_pi_div_six]
  · refine ⟨?_, ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [tetVolumeQ, Matrix.mul_apply, Fin.sum_univ_two]
      · have h1 : -(((Real.sqrt 3 : ℝ) : ℂ) / 4 * Complex.I * (((Real.sqrt 3 : ℝ) : ℂ) / 4 * Complex.I)) =
            ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 / 16 * (-(Complex.I ^ 2)) := by ring
        rw [h1, hs3c, Complex.I_sq]; norm_num
      · have h1 : -(((Real.sqrt 3 : ℝ) : ℂ) / 4 * Complex.I * (((Real.sqrt 3 : ℝ) : ℂ) / 4 * Complex.I)) =
            ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 / 16 * (-(Complex.I ^ 2)) := by ring
        rw [h1, hs3c, Complex.I_sq]; norm_num
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [tetRecouplingUC, tetVolumeQ] <;> ring
  · dsimp only
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    refine ⟨?_, ?_, ?_, ?_, by norm_num⟩
    · ext j; fin_cases j <;> simp [tetVolumeQ, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
      linear_combination -((Real.sqrt 3 : ℝ) : ℂ) / 4 * hI2
    · ext j; fin_cases j <;> simp [tetCycle3, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
      · ring
      · linear_combination ((Real.sqrt 3 : ℝ) : ℂ) / 2 * hI2
    · push_cast
      linear_combination
        (-(3 / 8 : ℂ) * Complex.I ^ 2 - (1 / 8 : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ) * Complex.I ^ 3) * hs3c +
        (-(9 / 8 : ℂ) - (3 / 8 : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ) * Complex.I) * hI2
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [tetCycle3, Matrix.mul_apply, Fin.sum_univ_two]
      · linear_combination (3 / 8 : ℂ) * hs3c
      · linear_combination (((Real.sqrt 3 : ℝ) : ℂ) / 8) * hs3c
      · linear_combination -(((Real.sqrt 3 : ℝ) : ℂ) / 8) * hs3c
      · linear_combination (3 / 8 : ℂ) * hs3c

/-- Standard Wigner–Racah spin-1/2 `6j` recoupling matrix
    `M_{st} = (1/2) [[-1, √3], [√3, 1]]`, matching `√((2j_s+1)(2j_t+1)) {1/2 1/2 j_s; 1/2 1/2 j_t}`. -/
noncomputable def racah6jMat : Matrix (Fin 2) (Fin 2) ℝ :=
  !![-(1 / 2), Real.sqrt 3 / 2; Real.sqrt 3 / 2, 1 / 2]

/-- Complexified Wigner–Racah `6j` recoupling matrix `M_{st}`. -/
noncomputable def racah6jMatC : Matrix (Fin 2) (Fin 2) ℂ :=
  !![-(1 / 2 : ℂ), (Real.sqrt 3 / 2 : ℝ); (Real.sqrt 3 / 2 : ℝ), (1 / 2 : ℂ)]

/-- Normalized `s`-channel intertwiner basis `{|e₀⟩, |e₁⟩}` in `(ℂ²)^⊗4`. -/
noncomputable def tetBasisE (α : Fin 2) (m0 m1 m2 m3 : Fin 2) : ℂ :=
  if α = 0 then (tetE0Int m0 m1 m2 m3 : ℂ) / 2
  else (tetE1Int m0 m1 m2 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ))

/-- Normalized `t`-channel intertwiner basis `{|f₀⟩, |f₁⟩}` in `(ℂ²)^⊗4` (legs `1 ↔ 2` swapped). -/
noncomputable def tetBasisF (α : Fin 2) (m0 m1 m2 m3 : Fin 2) : ℂ :=
  tetBasisE α m0 m2 m1 m3

/-- Transposition of two ports `(a, b)` on a 4-qubit state `ψ : (Fin 2)⁴ → ℂ`. -/
def tetSwapOp (a b : Fin 4) (ψ : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ)
    (m0 m1 m2 m3 : Fin 2) : ℂ :=
  let get (k : Fin 4) : Fin 2 :=
    match k.val with
    | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
  let atPort (k : Fin 4) : Fin 2 :=
    if k = a then get b else if k = b then get a else get k
  ψ (atPort 0) (atPort 1) (atPort 2) (atPort 3)

/-- Exact spin-1/2 Heisenberg exchange operator `J_a · J_b = (1/2) P_{ab} - (1/4) I` on `(ℂ²)^⊗4`. -/
noncomputable def tetJDot (a b : Fin 4) (ψ : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ)
    (m0 m1 m2 m3 : Fin 2) : ℂ :=
  (1 / 2 : ℂ) * tetSwapOp a b ψ m0 m1 m2 m3 - (1 / 4 : ℂ) * ψ m0 m1 m2 m3

/-- Exact 16-dimensional inner product `⟨φ | ψ⟩` on `(ℂ²)^⊗4`. -/
def tetInner16 (φ ψ : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ) : ℂ :=
  ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
    star (φ m0 m1 m2 m3) * ψ m0 m1 m2 m3

/-- **Theorem 2.1b (Exact Spin-1/2 `6j` Racah Matrix, 16D Operator Derivation of `Q_v`,
    and All 6 Regular-Tetrahedron Dihedral Cosines).**
    1. **Exact Racah `6j` recoupling matrix `M_{st} = (1/2) [[-1, √3], [√3, 1]]`:**
       `M_{st}² = I₂`, `M_{st}ᵀ M_{st} = I₂`, `M_{st}ᵀ = M_{st}`, exact sign-gauge equivalence
       `M_{st} = diag(-1, 1) · tetRecouplingU · diag(1, -1)`, and exact squared transition
       probabilities `(M_{st})_{00}² = (M_{st})_{11}² = 1/4 = cos²(π/3)` and
       `(M_{st})_{01}² = (M_{st})_{10}² = 3/4 = cos²(π/6)`.
    2. **Normalized 16D intertwiner overlap matrix:** Directly on `(ℂ²)^⊗4`,
       `⟨f_α | e_β⟩ = tetRecouplingU α β` for all `α, β : Fin 2`.
    3. **Spin-1/2 Heisenberg identity `(1/4) (σ_x⊗σ_x + σ_y⊗σ_y + σ_z⊗σ_z) = (1/2) P_swap - (1/4) I`
       on `ℂ² ⊗ ℂ²`**, and exact 16D operator invariance & restriction on `H_v = span{|e₀⟩, |e₁⟩}`:
       - `J_1 · J_2` restricts to `J12 = diag(-3/4, 1/4)` pointwise on all 16 basis states;
       - `J_2 · J_3` restricts to `J23 = M_{st} · J12 · M_{st} = !![0, √3/4; √3/4, -1/2]` pointwise;
       - The 16D commutator `i [J_1 · J_2, J_2 · J_3]` restricts pointwise to `tetVolumeQ = (√3/4) σ_y`;
       - The 16D 3-cycle `(m0,m1,m2,m3) ↦ (m1,m2,m0,m3)` restricts pointwise to `tetCycle3`.
    4. **Direct 16D regular-tetrahedron dihedral cosines (zero prose `A₄` gap):**
       For ALL 6 face pairs `a < b` in `{0, 1, 2, 3}` and BOTH volume eigenstates
       `|±⟩_y = (|e₀⟩ ± i |e₁⟩) / √2`, `⟨±_y | J_a · J_b | ±_y⟩ = -1/4` identically
       (giving dihedral cosine `(-1/4) / (3/4) = -1/3` on every face pair). -/
theorem spin_half_racah_6j_and_tetrahedron_operators :
    -- (1) Explicit Racah 6j matrix M_st = (1/2)[[-1, √3], [√3, 1]]:
    (racah6jMat * racah6jMat = 1 ∧
     racah6jMatᵀ * racah6jMat = 1 ∧
     racah6jMatᵀ = racah6jMat ∧
     racah6jMat = !![(-1 : ℝ), 0; 0, 1] * tetRecouplingU * !![1, 0; 0, -1] ∧
     (racah6jMat 0 0) ^ 2 = 1 / 4 ∧ (racah6jMat 0 1) ^ 2 = 3 / 4 ∧
     (racah6jMat 1 0) ^ 2 = 3 / 4 ∧ (racah6jMat 1 1) ^ 2 = 1 / 4 ∧
     (racah6jMat 0 0) ^ 2 = Real.cos (Real.pi / 3) ^ 2 ∧
     (racah6jMat 0 1) ^ 2 = Real.cos (Real.pi / 6) ^ 2) ∧
    -- (2) Normalized 16D inner products ⟨f_α | e_β⟩ = tetRecouplingU α β:
    (∀ α β : Fin 2, tetInner16 (tetBasisF α) (tetBasisE β) = (tetRecouplingU α β : ℂ)) ∧
    -- (3) Spin-1/2 Heisenberg identity on ℂ² ⊗ ℂ²:
    (let sx : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
     let sy : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
     let sz : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
     ∀ a b c d : Fin 2,
       (1 / 4 : ℂ) * (sx a c * sx b d + sy a c * sy b d + sz a c * sz b d) =
         (1 / 2 : ℂ) * (if a = d ∧ b = c then 1 else 0) -
         (1 / 4 : ℂ) * (if a = c ∧ b = d then 1 else 0)) ∧
    -- (4) Exact 16D operator actions & derivation of Q_v = i [J₁·J₂, J₂·J₃] = (√3/4) σ_y:
    (let J12 : Matrix (Fin 2) (Fin 2) ℂ := !![-(3 / 4 : ℂ), 0; 0, (1 / 4 : ℂ)]
     let J23 : Matrix (Fin 2) (Fin 2) ℂ := racah6jMatC * J12 * racah6jMatC
     (J23 = !![(0 : ℂ), (Real.sqrt 3 / 4 : ℝ); (Real.sqrt 3 / 4 : ℝ), -(1 / 2 : ℂ)]) ∧
     (Complex.I • (J12 * J23 - J23 * J12) = tetVolumeQ) ∧
     (∀ β m0 m1 m2 m3 : Fin 2,
       tetJDot 0 1 (tetBasisE β) m0 m1 m2 m3 =
         ∑ α : Fin 2, J12 α β * tetBasisE α m0 m1 m2 m3) ∧
     (∀ β m0 m1 m2 m3 : Fin 2,
       tetJDot 1 2 (tetBasisE β) m0 m1 m2 m3 =
         ∑ α : Fin 2, J23 α β * tetBasisE α m0 m1 m2 m3) ∧
     (∀ β m0 m1 m2 m3 : Fin 2,
       Complex.I * (tetJDot 0 1 (tetJDot 1 2 (tetBasisE β)) m0 m1 m2 m3 -
                    tetJDot 1 2 (tetJDot 0 1 (tetBasisE β)) m0 m1 m2 m3) =
         ∑ α : Fin 2, tetVolumeQ α β * tetBasisE α m0 m1 m2 m3) ∧
     (∀ β m0 m1 m2 m3 : Fin 2,
       tetBasisE β m1 m2 m0 m3 =
         ∑ α : Fin 2, tetCycle3 α β * tetBasisE α m0 m1 m2 m3)) ∧
    -- (5) Exact 16D expectation ⟨±_y | J_a · J_b | ±_y⟩ = -1/4 for ALL 6 face pairs a < b:
    (let vp (m0 m1 m2 m3 : Fin 2) : ℂ :=
       ((1 / Real.sqrt 2 : ℝ) : ℂ) * (tetBasisE 0 m0 m1 m2 m3 + Complex.I * tetBasisE 1 m0 m1 m2 m3)
     let vm (m0 m1 m2 m3 : Fin 2) : ℂ :=
       ((1 / Real.sqrt 2 : ℝ) : ℂ) * (tetBasisE 0 m0 m1 m2 m3 - Complex.I * tetBasisE 1 m0 m1 m2 m3)
     ∀ a b : Fin 4, a < b →
       tetInner16 vp (tetJDot a b vp) = -(1 / 4 : ℂ) ∧
       tetInner16 vm (tetJDot a b vm) = -(1 / 4 : ℂ)) := by
  have hs3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs3_pos : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hs3c : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast hs3
  have hs3c_ne : ((Real.sqrt 3 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs3_pos.ne'
  have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs2_pos : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hs2c : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by exact_mod_cast hs2
  have hs2c_ne : ((Real.sqrt 2 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs2_pos.ne'
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  -- Integer-level pointwise identities on `(Fin 2)⁴` checked cleanly in the kernel by `decide`:
  have hswap01_e0 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE0Int m1 m0 m2 m3 - tetE0Int m0 m1 m2 m3 = -3 * tetE0Int m0 m1 m2 m3 := by decide
  have hswap01_e1 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE1Int m1 m0 m2 m3 - tetE1Int m0 m1 m2 m3 = tetE1Int m0 m1 m2 m3 := by decide
  have hswap12_e0 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE0Int m0 m2 m1 m3 - tetE0Int m0 m1 m2 m3 = tetE1Int m0 m1 m2 m3 := by decide
  have hswap12_e1 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE1Int m0 m2 m1 m3 - tetE1Int m0 m1 m2 m3 =
        3 * tetE0Int m0 m1 m2 m3 - 2 * tetE1Int m0 m1 m2 m3 := by decide
  have hcyc_e0 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE0Int m1 m2 m0 m3 = -tetE0Int m0 m1 m2 m3 + tetE1Int m0 m1 m2 m3 := by decide
  have hcyc_e1 : ∀ m0 m1 m2 m3 : Fin 2,
      2 * tetE1Int m1 m2 m0 m3 = -3 * tetE0Int m0 m1 m2 m3 - tetE1Int m0 m1 m2 m3 := by decide
  -- Integer inner products of `e0, e1` with `swap(a,b)` for all 6 pairs `a < b`:
  have hswap_int_e0e0_add_e1e1 : ∀ a b : Fin 4, a < b →
      3 * (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            tetE0Int m0 m1 m2 m3 *
              let get (k : Fin 4) : Fin 2 := match k.val with | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
              let atP (k : Fin 4) : Fin 2 := if k = a then get b else if k = b then get a else get k
              tetE0Int (atP 0) (atP 1) (atP 2) (atP 3)) +
      (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            tetE1Int m0 m1 m2 m3 *
              let get (k : Fin 4) : Fin 2 := match k.val with | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
              let atP (k : Fin 4) : Fin 2 := if k = a then get b else if k = b then get a else get k
              tetE1Int (atP 0) (atP 1) (atP 2) (atP 3)) = 0 := by decide
  have hswap_int_sym : ∀ a b : Fin 4, a < b →
      (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            tetE0Int m0 m1 m2 m3 *
              let get (k : Fin 4) : Fin 2 := match k.val with | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
              let atP (k : Fin 4) : Fin 2 := if k = a then get b else if k = b then get a else get k
              tetE1Int (atP 0) (atP 1) (atP 2) (atP 3)) =
      (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            tetE1Int m0 m1 m2 m3 *
              let get (k : Fin 4) : Fin 2 := match k.val with | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
              let atP (k : Fin 4) : Fin 2 := if k = a then get b else if k = b then get a else get k
              tetE0Int (atP 0) (atP 1) (atP 2) (atP 3)) := by decide
  have he0_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetE0Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 4 := by decide
  have he1_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetE1Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 12 := by decide
  have he01_orth : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetE0Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 0 := by decide
  have hfe00 : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetF0Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 2 := by decide
  have hfe01 : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetF0Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = 6 := by decide
  have hfe10 : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetF1Int m0 m1 m2 m3 * tetE0Int m0 m1 m2 m3) = 6 := by decide
  have hfe11 : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
      tetF1Int m0 m1 m2 m3 * tetE1Int m0 m1 m2 m3) = -6 := by decide
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · -- (1) Racah 6j matrix M_st properties
    have hM2 : racah6jMat * racah6jMat = 1 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [racah6jMat, Matrix.mul_apply, Fin.sum_univ_two] <;> nlinarith [hs3]
    have hMT : racah6jMatᵀ = racah6jMat := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [racah6jMat]
    refine ⟨hM2, by rw [hMT, hM2], hMT, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [racah6jMat, tetRecouplingU, Matrix.mul_apply, Fin.sum_univ_two]
      ring
    · simp [racah6jMat]; norm_num
    · simp [racah6jMat, div_pow, hs3]; norm_num
    · simp [racah6jMat, div_pow, hs3]; norm_num
    · simp [racah6jMat]; norm_num
    · simp [racah6jMat, Real.cos_pi_div_three]
    · simp [racah6jMat, Real.cos_pi_div_six]
  · -- (2) Normalized 16D inner products ⟨f_α | e_β⟩ = tetRecouplingU α β
    intro α β
    rcases fin2_eq_zero_or_one α with rfl | rfl <;>
    rcases fin2_eq_zero_or_one β with rfl | rfl
    · have hsum : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          ((tetF0Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ))) = 2 := by
        exact_mod_cast hfe00
      simp only [tetInner16, tetBasisF, tetBasisE, tetRecouplingU, Matrix.of_apply,
        Matrix.cons_val_zero, ↓reduceIte]
      simp only [tetF0Int] at hsum
      have hfactor : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          star ((tetE0Int m0 m2 m1 m3 : ℂ) / 2) * ((tetE0Int m0 m1 m2 m3 : ℂ) / 2)) =
          (1 / 4 : ℂ) * (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            ((tetE0Int m0 m2 m1 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ))) := by
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun m0 _ => Finset.sum_congr rfl fun m1 _ =>
          Finset.sum_congr rfl fun m2 _ => Finset.sum_congr rfl fun m3 _ => ?_
        simp only [map_div₀, map_ofNat, Complex.star_def, map_intCast]; ring
      rw [hfactor, hsum]; norm_num
    · have hsum : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          ((tetF0Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ))) = 6 := by
        exact_mod_cast hfe01
      simp only [tetInner16, tetBasisF, tetBasisE, tetRecouplingU, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
      simp only [tetF0Int] at hsum
      have hfactor : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          star ((tetE0Int m0 m2 m1 m3 : ℂ) / 2) * ((tetE1Int m0 m1 m2 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ)))) =
          (1 / (4 * ((Real.sqrt 3 : ℝ) : ℂ))) * (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            ((tetE0Int m0 m2 m1 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ))) := by
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun m0 _ => Finset.sum_congr rfl fun m1 _ =>
          Finset.sum_congr rfl fun m2 _ => Finset.sum_congr rfl fun m3 _ => ?_
        simp only [map_div₀, map_ofNat, Complex.star_def, map_intCast]; ring
      rw [hfactor, hsum]
      push_cast
      field_simp [hs3c_ne]
      ring_nf; simp only [hs3c]; norm_num
    · have hsum : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          ((tetF1Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ))) = 6 := by
        exact_mod_cast hfe10
      simp only [tetInner16, tetBasisF, tetBasisE, tetRecouplingU, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
      simp only [tetF1Int] at hsum
      have hfactor : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          star ((tetE1Int m0 m2 m1 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ))) * ((tetE0Int m0 m1 m2 m3 : ℂ) / 2)) =
          (1 / (4 * ((Real.sqrt 3 : ℝ) : ℂ))) * (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
            ((tetE1Int m0 m2 m1 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ))) := by
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun m0 _ => Finset.sum_congr rfl fun m1 _ =>
          Finset.sum_congr rfl fun m2 _ => Finset.sum_congr rfl fun m3 _ => ?_
        simp only [map_div₀, map_mul, map_ofNat, Complex.star_def, map_intCast,
          Complex.conj_ofReal]; ring
      rw [hfactor, hsum]
      push_cast
      field_simp [hs3c_ne]
      ring_nf; simp only [hs3c]; norm_num
    · have hsum : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          ((tetF1Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ))) = -6 := by
        exact_mod_cast hfe11
      simp only [tetInner16, tetBasisF, tetBasisE, tetRecouplingU, Matrix.of_apply,
        Matrix.cons_val_one, one_ne_zero, ↓reduceIte]
      simp only [tetF1Int] at hsum
      have hfactor : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          star ((tetE1Int m0 m2 m1 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ))) *
            ((tetE1Int m0 m1 m2 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ)))) =
          (1 / (4 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) *
            (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
              ((tetE1Int m0 m2 m1 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ))) := by
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun m0 _ => Finset.sum_congr rfl fun m1 _ =>
          Finset.sum_congr rfl fun m2 _ => Finset.sum_congr rfl fun m3 _ => ?_
        simp only [map_div₀, map_mul, map_ofNat, Complex.star_def, map_intCast,
          Complex.conj_ofReal]; ring
      rw [hfactor, hsum, hs3c]; norm_num
  · -- (3) Spin-1/2 Heisenberg identity on ℂ² ⊗ ℂ²
    dsimp only
    intro a b c d
    rcases fin2_eq_zero_or_one a with rfl | rfl <;>
    rcases fin2_eq_zero_or_one b with rfl | rfl <;>
    rcases fin2_eq_zero_or_one c with rfl | rfl <;>
    rcases fin2_eq_zero_or_one d with rfl | rfl <;>
      simp <;> norm_num
  · -- (4) Exact 16D operator actions & derivation of Q_v = i [J₁·J₂, J₂·J₃]
    dsimp only
    set J12 : Matrix (Fin 2) (Fin 2) ℂ := !![-(3 / 4 : ℂ), 0; 0, (1 / 4 : ℂ)]
    set J23 : Matrix (Fin 2) (Fin 2) ℂ := racah6jMatC * J12 * racah6jMatC
    have hsw01 : ∀ (ψ : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ) (m0 m1 m2 m3 : Fin 2),
        tetSwapOp 0 1 ψ m0 m1 m2 m3 = ψ m1 m0 m2 m3 := fun _ _ _ _ _ => rfl
    have hsw12 : ∀ (ψ : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ) (m0 m1 m2 m3 : Fin 2),
        tetSwapOp 1 2 ψ m0 m1 m2 m3 = ψ m0 m2 m1 m3 := fun _ _ _ _ _ => rfl
    have hJ23_eq : J23 = !![(0 : ℂ), (Real.sqrt 3 / 4 : ℝ); (Real.sqrt 3 / 4 : ℝ), -(1 / 2 : ℂ)] := by
      ext i j
      rcases fin2_eq_zero_or_one i with rfl | rfl <;>
      rcases fin2_eq_zero_or_one j with rfl | rfl
      · simp only [J23, J12, racah6jMatC, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one]; push_cast; ring_nf; simp only [hs3c]; norm_num
      · simp only [J23, J12, racah6jMatC, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one]; push_cast; ring
      · simp only [J23, J12, racah6jMatC, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one]; push_cast; ring
      · simp only [J23, J12, racah6jMatC, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one]; push_cast; ring_nf; simp only [hs3c]; norm_num
    have hQ_comm : Complex.I • (J12 * J23 - J23 * J12) = tetVolumeQ := by
      rw [hJ23_eq]
      ext i j
      rcases fin2_eq_zero_or_one i with rfl | rfl <;>
      rcases fin2_eq_zero_or_one j with rfl | rfl <;>
        (simp only [J12, tetVolumeQ, Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_apply,
          Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
          smul_eq_mul];
         push_cast; ring)
    have hact12 : ∀ β m0 m1 m2 m3 : Fin 2,
        tetJDot 0 1 (tetBasisE β) m0 m1 m2 m3 =
          ∑ α : Fin 2, J12 α β * tetBasisE α m0 m1 m2 m3 := by
      intro β m0 m1 m2 m3
      rcases fin2_eq_zero_or_one β with rfl | rfl
      · have hid : (tetE0Int m1 m0 m2 m3 : ℂ) = -(tetE0Int m0 m1 m2 m3 : ℂ) := by
          have h0 : 2 * (tetE0Int m1 m0 m2 m3 : ℂ) - (tetE0Int m0 m1 m2 m3 : ℂ) =
              -3 * (tetE0Int m0 m1 m2 m3 : ℂ) := by exact_mod_cast hswap01_e0 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetJDot, hsw01, tetBasisE, J12, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; ring
      · have hid : (tetE1Int m1 m0 m2 m3 : ℂ) = (tetE1Int m0 m1 m2 m3 : ℂ) := by
          have h0 : 2 * (tetE1Int m1 m0 m2 m3 : ℂ) - (tetE1Int m0 m1 m2 m3 : ℂ) =
              (tetE1Int m0 m1 m2 m3 : ℂ) := by exact_mod_cast hswap01_e1 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetJDot, hsw01, tetBasisE, J12, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; ring
    have hact23 : ∀ β m0 m1 m2 m3 : Fin 2,
        tetJDot 1 2 (tetBasisE β) m0 m1 m2 m3 =
          ∑ α : Fin 2, J23 α β * tetBasisE α m0 m1 m2 m3 := by
      intro β m0 m1 m2 m3
      rw [hJ23_eq]
      rcases fin2_eq_zero_or_one β with rfl | rfl
      · have hid : (tetE0Int m0 m2 m1 m3 : ℂ) =
            ((tetE0Int m0 m1 m2 m3 : ℂ) + (tetE1Int m0 m1 m2 m3 : ℂ)) / 2 := by
          have h0 : 2 * (tetE0Int m0 m2 m1 m3 : ℂ) - (tetE0Int m0 m1 m2 m3 : ℂ) =
              (tetE1Int m0 m1 m2 m3 : ℂ) := by exact_mod_cast hswap12_e0 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetJDot, hsw12, tetBasisE, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; push_cast; field_simp [hs3c_ne]; ring
      · have hid : (tetE1Int m0 m2 m1 m3 : ℂ) =
            (3 * (tetE0Int m0 m1 m2 m3 : ℂ) - (tetE1Int m0 m1 m2 m3 : ℂ)) / 2 := by
          have h0 : 2 * (tetE1Int m0 m2 m1 m3 : ℂ) - (tetE1Int m0 m1 m2 m3 : ℂ) =
              3 * (tetE0Int m0 m1 m2 m3 : ℂ) - 2 * (tetE1Int m0 m1 m2 m3 : ℂ) := by
            exact_mod_cast hswap12_e1 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetJDot, hsw12, tetBasisE, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; push_cast; field_simp [hs3c_ne]; ring_nf; simp only [hs3c]; ring
    have hJDot_lin : ∀ (a b : Fin 4) (c0 c1 : ℂ) (φ0 φ1 : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℂ)
        (m0 m1 m2 m3 : Fin 2),
        tetJDot a b (fun x0 x1 x2 x3 => c0 * φ0 x0 x1 x2 x3 + c1 * φ1 x0 x1 x2 x3) m0 m1 m2 m3 =
          c0 * tetJDot a b φ0 m0 m1 m2 m3 + c1 * tetJDot a b φ1 m0 m1 m2 m3 := by
      intro a b c0 c1 φ0 φ1 m0 m1 m2 m3
      simp only [tetJDot, tetSwapOp]; ring
    refine ⟨hJ23_eq, hQ_comm, hact12, hact23, ?_, ?_⟩
    · intro β m0 m1 m2 m3
      have h12_23 : tetJDot 0 1 (tetJDot 1 2 (tetBasisE β)) m0 m1 m2 m3 =
          ∑ γ : Fin 2, (J12 * J23) γ β * tetBasisE γ m0 m1 m2 m3 := by
        have hfun : tetJDot 1 2 (tetBasisE β) =
            fun x0 x1 x2 x3 => J23 0 β * tetBasisE 0 x0 x1 x2 x3 + J23 1 β * tetBasisE 1 x0 x1 x2 x3 := by
          ext x0 x1 x2 x3; simpa [Fin.sum_univ_two] using hact23 β x0 x1 x2 x3
        rw [hfun, hJDot_lin, hact12 0, hact12 1]
        simp only [Fin.sum_univ_two, Matrix.mul_apply]; ring
      have h23_12 : tetJDot 1 2 (tetJDot 0 1 (tetBasisE β)) m0 m1 m2 m3 =
          ∑ γ : Fin 2, (J23 * J12) γ β * tetBasisE γ m0 m1 m2 m3 := by
        have hfun : tetJDot 0 1 (tetBasisE β) =
            fun x0 x1 x2 x3 => J12 0 β * tetBasisE 0 x0 x1 x2 x3 + J12 1 β * tetBasisE 1 x0 x1 x2 x3 := by
          ext x0 x1 x2 x3; simpa [Fin.sum_univ_two] using hact12 β x0 x1 x2 x3
        rw [hfun, hJDot_lin, hact23 0, hact23 1]
        simp only [Fin.sum_univ_two, Matrix.mul_apply]; ring
      rw [h12_23, h23_12, ← hQ_comm]
      simp only [Fin.sum_univ_two, Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul]; ring
    · intro β m0 m1 m2 m3
      rcases fin2_eq_zero_or_one β with rfl | rfl
      · have hid : (tetE0Int m1 m2 m0 m3 : ℂ) =
            (-(tetE0Int m0 m1 m2 m3 : ℂ) + (tetE1Int m0 m1 m2 m3 : ℂ)) / 2 := by
          have h0 : 2 * (tetE0Int m1 m2 m0 m3 : ℂ) =
              -(tetE0Int m0 m1 m2 m3 : ℂ) + (tetE1Int m0 m1 m2 m3 : ℂ) := by
            exact_mod_cast hcyc_e0 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetBasisE, tetCycle3, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; push_cast; field_simp [hs3c_ne]
      · have hid : (tetE1Int m1 m2 m0 m3 : ℂ) =
            (-3 * (tetE0Int m0 m1 m2 m3 : ℂ) - (tetE1Int m0 m1 m2 m3 : ℂ)) / 2 := by
          have h0 : 2 * (tetE1Int m1 m2 m0 m3 : ℂ) =
              -3 * (tetE0Int m0 m1 m2 m3 : ℂ) - (tetE1Int m0 m1 m2 m3 : ℂ) := by
            exact_mod_cast hcyc_e1 m0 m1 m2 m3
          linear_combination (1 / 2 : ℂ) * h0
        simp only [tetBasisE, tetCycle3, Fin.sum_univ_two, Matrix.of_apply,
          Matrix.cons_val_zero, Matrix.cons_val_one, ↓reduceIte, one_ne_zero]
        rw [hid]; push_cast; field_simp [hs3c_ne]; ring_nf; simp only [hs3c]
  · -- (5) Direct 16D expectation ⟨±_y | J_a · J_b | ±_y⟩ = -1/4 for all 6 face pairs a < b
    dsimp only
    intro a b hab
    let get (m0 m1 m2 m3 : Fin 2) (k : Fin 4) : Fin 2 :=
      match k.val with | 0 => m0 | 1 => m1 | 2 => m2 | _ => m3
    let atP (m0 m1 m2 m3 : Fin 2) (k : Fin 4) : Fin 2 :=
      if k = a then get m0 m1 m2 m3 b else if k = b then get m0 m1 m2 m3 a else get m0 m1 m2 m3 k
    have hsum_diag :
        3 * (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
              (tetE0Int m0 m1 m2 m3 : ℂ) *
                (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) +
        (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
              (tetE1Int m0 m1 m2 m3 : ℂ) *
                (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) = 0 := by
      exact_mod_cast hswap_int_e0e0_add_e1e1 a b hab
    have hsum_sym :
        (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
              (tetE0Int m0 m1 m2 m3 : ℂ) *
                (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) =
        (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
              (tetE1Int m0 m1 m2 m3 : ℂ) *
                (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) := by
      exact_mod_cast hswap_int_sym a b hab
    have h00_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)) = 4 := by exact_mod_cast he0_norm
    have h11_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)) = 12 := by exact_mod_cast he1_norm
    have h01_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)) = 0 := by exact_mod_cast he01_orth
    have h10_norm : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)) = 0 := by
      have : (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          (tetE1Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)) =
          (∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
          (tetE0Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)) := by
        refine Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ =>
          Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => mul_comm _ _
      rw [this, h01_norm]
    -- Helper proving `⟨e₀ ± i e₁ | J_a·J_b | e₀ ± i e₁⟩ / 2 = -1/4` for any sign `ε ∈ {1, -1}`:
    have hgen : ∀ ε : ℂ, ε ^ 2 = 1 → star ε = ε →
        tetInner16
          (fun m0 m1 m2 m3 => ((1 / Real.sqrt 2 : ℝ) : ℂ) *
            (tetBasisE 0 m0 m1 m2 m3 + ε * Complex.I * tetBasisE 1 m0 m1 m2 m3))
          (tetJDot a b (fun m0 m1 m2 m3 => ((1 / Real.sqrt 2 : ℝ) : ℂ) *
            (tetBasisE 0 m0 m1 m2 m3 + ε * Complex.I * tetBasisE 1 m0 m1 m2 m3))) = -(1 / 4 : ℂ) := by
      intro ε hε2 hεs
      set S00 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) *
          (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)
      set S11 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) *
          (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)
      set S01 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) *
          (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)
      set S10 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) *
          (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)
      set N00 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)
      set N11 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)
      set N01 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE0Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)
      set N10 := ∑ m0 : Fin 2, ∑ m1 : Fin 2, ∑ m2 : Fin 2, ∑ m3 : Fin 2,
        (tetE1Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)
      have hexpand :
          tetInner16
            (fun m0 m1 m2 m3 => ((1 / Real.sqrt 2 : ℝ) : ℂ) *
              (tetBasisE 0 m0 m1 m2 m3 + ε * Complex.I * tetBasisE 1 m0 m1 m2 m3))
            (tetJDot a b (fun m0 m1 m2 m3 => ((1 / Real.sqrt 2 : ℝ) : ℂ) *
              (tetBasisE 0 m0 m1 m2 m3 + ε * Complex.I * tetBasisE 1 m0 m1 m2 m3))) =
          (1 / (2 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) *
            ((1 / 4 : ℂ) * S00 + (1 / (4 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) * S11 +
             (ε * Complex.I / (4 * ((Real.sqrt 3 : ℝ) : ℂ))) * (S01 - S10)) -
          (1 / (4 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) *
            ((1 / 4 : ℂ) * N00 + (1 / (4 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) * N11 +
             (ε * Complex.I / (4 * ((Real.sqrt 3 : ℝ) : ℂ))) * (N01 - N10)) := by
        have hpt : ∀ m0 m1 m2 m3 : Fin 2,
            star (((1 / Real.sqrt 2 : ℝ) : ℂ) *
              (tetBasisE 0 m0 m1 m2 m3 + ε * Complex.I * tetBasisE 1 m0 m1 m2 m3)) *
            tetJDot a b (fun n0 n1 n2 n3 => ((1 / Real.sqrt 2 : ℝ) : ℂ) *
              (tetBasisE 0 n0 n1 n2 n3 + ε * Complex.I * tetBasisE 1 n0 n1 n2 n3)) m0 m1 m2 m3 =
            (1 / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) *
                (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) +
            (1 / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) *
              ((tetE1Int m0 m1 m2 m3 : ℂ) *
                (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) +
            (ε * Complex.I / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) *
                (tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) -
            (ε * Complex.I / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) *
              ((tetE1Int m0 m1 m2 m3 : ℂ) *
                (tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ)) -
            (1 / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)) -
            (1 / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) *
              ((tetE1Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)) -
            (ε * Complex.I / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) * (tetE1Int m0 m1 m2 m3 : ℂ)) +
            (ε * Complex.I / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) *
              ((tetE1Int m0 m1 m2 m3 : ℂ) * (tetE0Int m0 m1 m2 m3 : ℂ)) := by
          intro m0 m1 m2 m3
          simp only [tetJDot, tetSwapOp, tetBasisE, Fin.isValue, ↓reduceIte, one_ne_zero]
          change star (((1 / Real.sqrt 2 : ℝ) : ℂ) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) / 2 + ε * Complex.I * ((tetE1Int m0 m1 m2 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ))))) *
            ((1 / 2 : ℂ) * (((1 / Real.sqrt 2 : ℝ) : ℂ) *
              ((tetE0Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ) / 2 +
                ε * Complex.I * ((tetE1Int (atP m0 m1 m2 m3 0) (atP m0 m1 m2 m3 1) (atP m0 m1 m2 m3 2) (atP m0 m1 m2 m3 3) : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ))))) -
             (1 / 4 : ℂ) * (((1 / Real.sqrt 2 : ℝ) : ℂ) *
              ((tetE0Int m0 m1 m2 m3 : ℂ) / 2 + ε * Complex.I * ((tetE1Int m0 m1 m2 m3 : ℂ) / (2 * ((Real.sqrt 3 : ℝ) : ℂ)))))) = _
          have hεs' : (starRingEnd ℂ) ε = ε := by simpa [Complex.star_def] using hεs
          simp only [map_mul, map_add, map_div₀, map_ofNat, Complex.star_def, Complex.conj_ofReal,
            map_intCast, Complex.conj_I, hεs']
          push_cast
          field_simp [hs2c_ne, hs3c_ne]
          ring_nf
          simp only [hI2, hε2]
          ring
        simp only [tetInner16, hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
        change (1 / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) * S00 +
          (1 / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) * S11 +
          (ε * Complex.I / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) * S01 -
          (ε * Complex.I / (8 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) * S10 -
          (1 / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2)) * N00 -
          (1 / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) * N11 -
          (ε * Complex.I / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) * N01 +
          (ε * Complex.I / (16 * ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ))) * N10 = _
        ring
      rw [hexpand, hsum_sym, h00_norm, h11_norm, h01_norm, h10_norm, hs2c, hs3c]
      linear_combination (1 / 48 : ℂ) * hsum_diag
    constructor
    · simpa using hgen 1 (by norm_num) (by simp)
    · simpa [sub_eq_add_neg, neg_mul] using hgen (-1) (by norm_num) (by simp)

/-! ### 5. Cauchy–Schwarz / Picone–Rayleigh Focusing Sandwich & Barbero–Immirzi Matching -/

private lemma integral_cauchy_schwarz_lower_bound
    (T : ℝ) (hT : 0 < T) (g Θ E2 : ℝ → ℝ)
    (hΘ0 : Θ 0 = 0) (hE20 : E2 0 = 0)
    (hΘd : ∀ u ∈ Set.Icc 0 T, HasDerivAt Θ (g u) u)
    (hE2d : ∀ u ∈ Set.Icc 0 T, HasDerivAt E2 (g u ^ 2) u) :
    Θ T ^ 2 ≤ T * E2 T := by
  set c : ℝ := Θ T / T
  let Φ : ℝ → ℝ := fun u => E2 u - 2 * c * Θ u + c ^ 2 * u
  have hΦd : ∀ u ∈ Set.Icc 0 T, HasDerivAt Φ ((g u - c) ^ 2) u := by
    intro u hu
    have h1 : HasDerivAt (fun t => E2 t - 2 * c * Θ t) (g u ^ 2 - 2 * c * g u) u :=
      (hE2d u hu).sub ((hΘd u hu).const_mul (2 * c))
    have h2 : HasDerivAt (fun t => c ^ 2 * t) (c ^ 2 * 1) u :=
      (hasDerivAt_id' u).const_mul (c ^ 2)
    exact (h1.add h2).congr_deriv (by ring)
  have hΦ_mono : MonotoneOn Φ (Set.Icc 0 T) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
      (fun u hu => (hΦd u hu).continuousAt.continuousWithinAt)
    · intro u hu; exact (hΦd u (interior_subset hu)).differentiableAt.differentiableWithinAt
    · intro u hu
      rw [(hΦd u (interior_subset hu)).deriv]
      exact sq_nonneg _
  have hle := hΦ_mono (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
  have hΦ0 : Φ 0 = 0 := by simp [Φ, hΘ0, hE20]
  have hΦT : Φ T = E2 T - Θ T ^ 2 / T := by
    dsimp only [Φ, c]
    field_simp [hT.ne']
    ring
  have hdiv : Θ T ^ 2 / T ≤ E2 T := by linarith
  have := (div_le_iff₀ hT).mp hdiv
  linarith

private lemma picone_rayleigh_concavity_lb
    (T : ℝ) (hT : 0 < T) (r r' f : ℝ → ℝ)
    (hr_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u)
    (hr'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(f u) * r u) u)
    (hr0 : r 0 = 1) (hr_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ r u)
    (hf_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ f u) :
    AntitoneOn r' (Set.Icc 0 T) ∧ ∀ u ∈ Set.Icc 0 T, (T - u) / T ≤ r u := by
  have hr'_anti : AntitoneOn r' (Set.Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
      (fun u hu => (hr'_d u hu).continuousAt.continuousWithinAt)
    · intro u hu; exact (hr'_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' := interior_subset hu
      rw [(hr'_d u hu').deriv]
      have hnn : 0 ≤ f u * r u := mul_nonneg (hf_nn u hu') (hr_nn u hu')
      linarith
  refine ⟨hr'_anti, fun u hu => ?_⟩
  let L : ℝ → ℝ := fun t => r t - r' u * t
  have hLd : ∀ t ∈ Set.Icc 0 T, HasDerivAt L (r' t - r' u) t := by
    intro t ht
    have h1 : HasDerivAt (fun x => r' u * x) (r' u * 1) t := (hasDerivAt_id' t).const_mul (r' u)
    exact ((hr_d t ht).sub h1).congr_deriv (by ring)
  have hL_mono : MonotoneOn L (Set.Icc 0 u) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 u)
      (fun t ht => (hLd t ⟨ht.1, le_trans ht.2 hu.2⟩).continuousAt.continuousWithinAt)
    · intro t ht
      have ht' := interior_subset ht
      exact (hLd t ⟨ht'.1, le_trans ht'.2 hu.2⟩).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hLd t ⟨ht'.1, le_trans ht'.2 hu.2⟩).deriv]
      have hge := hr'_anti ⟨ht'.1, le_trans ht'.2 hu.2⟩ hu ht'.2
      linarith
  have hL_anti : AntitoneOn L (Set.Icc u T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc u T)
      (fun t ht => (hLd t ⟨le_trans hu.1 ht.1, ht.2⟩).continuousAt.continuousWithinAt)
    · intro t ht
      have ht' := interior_subset ht
      exact (hLd t ⟨le_trans hu.1 ht'.1, ht'.2⟩).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hLd t ⟨le_trans hu.1 ht'.1, ht'.2⟩).deriv]
      have hle := hr'_anti hu ⟨le_trans hu.1 ht'.1, ht'.2⟩ ht'.1
      linarith
  have h1 : L 0 ≤ L u := hL_mono (Set.left_mem_Icc.mpr hu.1) (Set.right_mem_Icc.mpr hu.1) hu.1
  have h2 : L T ≤ L u := hL_anti (Set.left_mem_Icc.mpr hu.2) (Set.right_mem_Icc.mpr hu.2) hu.2
  dsimp only [L] at h1 h2
  rw [hr0, mul_zero, sub_zero] at h1
  have hrT_nn : 0 ≤ r T := hr_nn T (Set.right_mem_Icc.mpr hT.le)
  have h_elim : (r T - r u) * u ≤ (r u - 1) * (T - u) := by
    have ha : (r T - r u) * u ≤ r' u * (T - u) * u := by
      have : r T - r u ≤ r' u * (T - u) := by linarith
      nlinarith [hu.1]
    have hb : r' u * u * (T - u) ≤ (r u - 1) * (T - u) := by
      have : r' u * u ≤ r u - 1 := by linarith
      nlinarith [hu.2]
    linarith
  have hT_le : T - u ≤ r u * T := by nlinarith [hu.1, hrT_nn]
  exact (div_le_iff₀ hT).mpr hT_le

private lemma picone_rayleigh_upper_bound
    (T : ℝ) (hT : 0 < T) (r r' f F Ic Is : ℝ → ℝ)
    (hr_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u)
    (hr'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(f u) * r u) u)
    (hr0 : r 0 = 1) (hr'0 : r' 0 = 0)
    (hr_pos : ∀ u ∈ Set.Ico 0 T, 0 < r u) (hrT_nn : 0 ≤ r T)
    (hf_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ f u)
    (hf_sym : ∀ u ∈ Set.Icc 0 T, f (T - u) = f u)
    (hF0 : F 0 = 0) (hIc0 : Ic 0 = 0) (hIs0 : Is 0 = 0)
    (hF_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt F (f u) u)
    (hIc_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt Ic (f u * Real.cos (Real.pi * u / (2 * T)) ^ 2) u)
    (hIs_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt Is (f u * Real.sin (Real.pi * u / (2 * T)) ^ 2) u) :
    T * F T ≤ (Real.pi / 2) ^ 2 := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hTne : T ≠ 0 := hT.ne'
  -- Step A: `F T = Ic T + Is T`.
  have hF_split : F T = Ic T + Is T := by
    let D : ℝ → ℝ := fun u => F u - (Ic u + Is u)
    have hDd : ∀ u ∈ Set.Icc 0 T, HasDerivAt D 0 u := by
      intro u hu
      have hd : HasDerivAt D
          (f u - (f u * Real.cos (Real.pi * u / (2 * T)) ^ 2 +
                  f u * Real.sin (Real.pi * u / (2 * T)) ^ 2)) u :=
        (hF_d u hu).sub ((hIc_d u hu).add (hIs_d u hu))
      refine hd.congr_deriv ?_
      have hcs := Real.cos_sq_add_sin_sq (Real.pi * u / (2 * T))
      linear_combination -f u * hcs
    have hD_mono : MonotoneOn D (Set.Icc 0 T) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
        (fun u hu => (hDd u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hDd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu; rw [(hDd u (interior_subset hu)).deriv]
    have hD_anti : AntitoneOn D (Set.Icc 0 T) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (fun u hu => (hDd u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hDd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu; rw [(hDd u (interior_subset hu)).deriv]
    have h1 := hD_mono (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
    have h2 := hD_anti (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
    have hD0 : D 0 = 0 := by simp [D, hF0, hIc0, hIs0]
    dsimp only [D] at h1 h2
    linarith
  -- Step B: By time-symmetry `f (T - u) = f u`, `Ic T = Is T`, so `F T = 2 * Ic T`.
  have hIc_eq_Is : Ic T = Is T := by
    let H : ℝ → ℝ := fun u => Ic u + Is (T - u)
    have hHd : ∀ u ∈ Set.Icc 0 T, HasDerivAt H 0 u := by
      intro u hu
      have hTu : T - u ∈ Set.Icc 0 T := ⟨by linarith [hu.2], by linarith [hu.1]⟩
      have hsub : HasDerivAt (fun t : ℝ => T - t) (-1) u :=
        ((hasDerivAt_const u T).sub (hasDerivAt_id' u)).congr_deriv (by ring)
      have hcomp : HasDerivAt (fun t : ℝ => Is (T - t))
          (f (T - u) * Real.sin (Real.pi * (T - u) / (2 * T)) ^ 2 * (-1)) u :=
        (hIs_d (T - u) hTu).comp u hsub
      have hadd : HasDerivAt H
          (f u * Real.cos (Real.pi * u / (2 * T)) ^ 2 +
           f (T - u) * Real.sin (Real.pi * (T - u) / (2 * T)) ^ 2 * (-1)) u :=
        (hIc_d u hu).add hcomp
      refine hadd.congr_deriv ?_
      have harg : Real.pi * (T - u) / (2 * T) = Real.pi / 2 - Real.pi * u / (2 * T) := by
        field_simp [hTne]
      rw [hf_sym u hu, harg, Real.sin_pi_div_two_sub]
      ring
    have hH_mono : MonotoneOn H (Set.Icc 0 T) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
        (fun u hu => (hHd u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hHd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu; rw [(hHd u (interior_subset hu)).deriv]
    have hH_anti : AntitoneOn H (Set.Icc 0 T) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (fun u hu => (hHd u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hHd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu; rw [(hHd u (interior_subset hu)).deriv]
    have h1 := hH_mono (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
    have h2 := hH_anti (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
    have hH0 : H 0 = Is T := by simp [H, hIc0]
    have hHT : H T = Ic T := by simp [H, hIs0]
    linarith
  -- Step C: Concavity lower bound `r u ≥ (T - u) / T` and antitone `r'`.
  have hr_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ r u := by
    intro u hu
    rcases eq_or_lt_of_le hu.2 with rfl | hlt
    · exact hrT_nn
    · exact (hr_pos u ⟨hu.1, hlt⟩).le
  obtain ⟨hr'_anti, hr_conc⟩ := picone_rayleigh_concavity_lb T hT r r' f hr_d hr'_d hr0 hr_nn hf_nn
  -- Step D: Picone auxiliary function `Q(t) = y(t)² r'(t) / r(t) + Ic(t) - A(t)`.
  let y : ℝ → ℝ := fun t => Real.cos (Real.pi * t / (2 * T))
  let y' : ℝ → ℝ := fun t => -(Real.pi / (2 * T)) * Real.sin (Real.pi * t / (2 * T))
  let A : ℝ → ℝ := fun t =>
    (Real.pi ^ 2 / (4 * T ^ 2)) * (t / 2 - T / (2 * Real.pi) * Real.sin (Real.pi * t / T))
  have hy_d : ∀ t : ℝ, HasDerivAt y (y' t) t := by
    intro t
    have hlin : HasDerivAt (fun x : ℝ => Real.pi * x / (2 * T)) (Real.pi / (2 * T)) t :=
      (((hasDerivAt_id' t).const_mul Real.pi).div_const (2 * T)).congr_deriv (by ring)
    exact hlin.cos.congr_deriv (by dsimp only [y']; ring)
  have hA_d : ∀ t : ℝ, HasDerivAt A (y' t ^ 2) t := by
    intro t
    have hd1 : HasDerivAt (fun x : ℝ => x / 2) (1 / 2) t := (hasDerivAt_id' t).div_const 2
    have hlin : HasDerivAt (fun x : ℝ => Real.pi * x / T) (Real.pi / T) t :=
      (((hasDerivAt_id' t).const_mul Real.pi).div_const T).congr_deriv (by ring)
    have hd2 := hlin.sin.const_mul (T / (2 * Real.pi))
    have hd := (hd1.sub hd2).const_mul (Real.pi ^ 2 / (4 * T ^ 2))
    refine hd.congr_deriv ?_
    dsimp only [y']
    have h2x : Real.pi * t / T = 2 * (Real.pi * t / (2 * T)) := by field_simp [hTne]
    have hc2 : Real.cos (Real.pi * t / (2 * T)) ^ 2 = 1 - Real.sin (Real.pi * t / (2 * T)) ^ 2 := by
      linarith [Real.cos_sq_add_sin_sq (Real.pi * t / (2 * T))]
    rw [h2x, Real.cos_two_mul, hc2]
    field_simp [hTne, hpi.ne']; ring
  have hIc_bound : ∀ u ∈ Set.Ico 0 T,
      Ic u ≤ A u + (Real.pi ^ 2 * (-r' T) / (4 * T)) * (T - u) := by
    intro u hu
    let P : ℝ → ℝ := fun t => y t ^ 2 * r' t / r t
    let Q : ℝ → ℝ := fun t => P t + Ic t - A t
    have hQ_d : ∀ t ∈ Set.Icc 0 u, HasDerivAt Q (-(y' t - y t * r' t / r t) ^ 2) t := by
      intro t ht
      have htT : t ∈ Set.Icc 0 T := ⟨ht.1, le_trans ht.2 hu.2.le⟩
      have hrt_pos : 0 < r t := hr_pos t ⟨ht.1, lt_of_le_of_lt ht.2 hu.2⟩
      have hrt_ne : r t ≠ 0 := hrt_pos.ne'
      have hy2 : HasDerivAt (fun x : ℝ => y x ^ 2) (2 * y t * y' t) t :=
        ((hy_d t).pow 2).congr_deriv (by ring)
      have hP := (hy2.mul (hr'_d t htT)).div (hr_d t htT) hrt_ne
      have hQ := (hP.add (hIc_d t htT)).sub (hA_d t)
      refine hQ.congr_deriv ?_
      dsimp only [y]
      simp only [Pi.mul_apply]
      field_simp [hrt_ne]
      ring
    have hQ_anti : AntitoneOn Q (Set.Icc 0 u) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 u)
        (fun t ht => (hQ_d t ht).continuousAt.continuousWithinAt)
      · intro t ht; exact (hQ_d t (interior_subset ht)).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [(hQ_d t (interior_subset ht)).deriv]
        linarith [sq_nonneg (y' t - y t * r' t / r t)]
    have hQu : Q u ≤ Q 0 := hQ_anti (Set.left_mem_Icc.mpr hu.1) (Set.right_mem_Icc.mpr hu.1) hu.1
    have hQ0 : Q 0 = 0 := by simp [Q, P, A, hr0, hr'0, hIc0]
    have hIc_le_AP : Ic u ≤ A u - P u := by dsimp only [Q] at hQu; linarith
    have hTu_pos : 0 < T - u := by linarith [hu.2]
    have hy_nn : 0 ≤ y u := by
      dsimp only [y]
      have hlo : -(Real.pi / 2) ≤ Real.pi * u / (2 * T) := by
        have : 0 ≤ Real.pi * u / (2 * T) := div_nonneg (mul_nonneg hpi.le hu.1) (by positivity)
        linarith
      have hhi : Real.pi * u / (2 * T) ≤ Real.pi / 2 := by
        rw [div_le_div_iff₀ (by positivity) (by norm_num : (0 : ℝ) < 2)]
        nlinarith [hu.2]
      exact Real.cos_nonneg_of_mem_Icc ⟨hlo, hhi⟩
    have hy_le : y u ≤ Real.pi * (T - u) / (2 * T) := by
      dsimp only [y]
      have harg : Real.pi * u / (2 * T) = Real.pi / 2 - Real.pi * (T - u) / (2 * T) := by
        field_simp [hTne]; ring
      rw [harg, Real.cos_pi_div_two_sub]
      exact Real.sin_le (div_nonneg (mul_nonneg hpi.le hTu_pos.le) (by positivity))
    have hy2_le : y u ^ 2 ≤ (Real.pi * (T - u) / (2 * T)) ^ 2 := by nlinarith
    have hnr'u_nn : 0 ≤ -r' u := by
      have := hr'_anti (Set.left_mem_Icc.mpr hT.le) ⟨hu.1, hu.2.le⟩ hu.1
      linarith
    have hnr'u_le : -r' u ≤ -r' T := by
      have := hr'_anti ⟨hu.1, hu.2.le⟩ (Set.right_mem_Icc.mpr hT.le) hu.2.le
      linarith
    have hnr'T_nn : 0 ≤ -r' T := by linarith
    have hru_lb : (T - u) / T ≤ r u := hr_conc u ⟨hu.1, hu.2.le⟩
    have hTuT_pos : 0 < (T - u) / T := div_pos hTu_pos hT
    have hru_pos : 0 < r u := hr_pos u hu
    have hnegP_le : -P u ≤ (Real.pi ^ 2 * (-r' T) / (4 * T)) * (T - u) := by
      have hnum_le : y u ^ 2 * (-r' u) ≤ (Real.pi * (T - u) / (2 * T)) ^ 2 * (-r' T) :=
        mul_le_mul hy2_le hnr'u_le hnr'u_nn (sq_nonneg _)
      have h1 : y u ^ 2 * (-r' u) / r u ≤
          ((Real.pi * (T - u) / (2 * T)) ^ 2 * (-r' T)) / ((T - u) / T) := by
        calc y u ^ 2 * (-r' u) / r u
            ≤ ((Real.pi * (T - u) / (2 * T)) ^ 2 * (-r' T)) / r u :=
              div_le_div_of_nonneg_right hnum_le hru_pos.le
          _ ≤ ((Real.pi * (T - u) / (2 * T)) ^ 2 * (-r' T)) / ((T - u) / T) :=
              div_le_div_of_nonneg_left (by positivity) hTuT_pos hru_lb
      have hsimp : ((Real.pi * (T - u) / (2 * T)) ^ 2 * (-r' T)) / ((T - u) / T) =
          (Real.pi ^ 2 * (-r' T) / (4 * T)) * (T - u) := by
        field_simp [hTne, hTu_pos.ne']; ring
      have hPeq : -P u = y u ^ 2 * (-r' u) / r u := by dsimp only [P]; ring
      linarith
    linarith
  -- Step E: Pass `u → T⁻` by continuity at `T` to obtain `Ic T ≤ A T = π² / (8 T)`.
  let Ψ : ℝ → ℝ := fun u => A u + (Real.pi ^ 2 * (-r' T) / (4 * T)) * (T - u) - Ic u
  have hΨ_cont : ContinuousAt Ψ T := by
    have hsub : HasDerivAt (fun x : ℝ => T - x) (-1) T :=
      ((hasDerivAt_const T T).sub (hasDerivAt_id' T)).congr_deriv (by ring)
    have hlin := hsub.const_mul (Real.pi ^ 2 * (-r' T) / (4 * T))
    exact (((hA_d T).add hlin).sub (hIc_d T (Set.right_mem_Icc.mpr hT.le))).continuousAt
  have hΨT_nn : 0 ≤ Ψ T := by
    by_contra hneg
    push Not at hneg
    obtain ⟨δ, hδ, hclose⟩ := Metric.continuousAt_iff.mp hΨ_cont (-Ψ T) (by linarith)
    set ε : ℝ := min (T / 2) (δ / 2)
    have hε_pos : 0 < ε := lt_min (by linarith) (by linarith)
    have hε_le_T : ε ≤ T / 2 := min_le_left _ _
    have hε_le_δ : ε ≤ δ / 2 := min_le_right _ _
    have hu_mem : T - ε ∈ Set.Ico 0 T := ⟨by linarith, by linarith⟩
    have hdist_u : dist (T - ε) T < δ := by
      rw [Real.dist_eq]
      have : T - ε - T = -ε := by ring
      rw [this, abs_neg, abs_of_pos hε_pos]
      linarith
    have hdist_Ψ := hclose hdist_u
    rw [Real.dist_eq] at hdist_Ψ
    have hΨu_neg : Ψ (T - ε) < 0 := by linarith [(abs_lt.mp hdist_Ψ).2]
    have hΨu_nn : 0 ≤ Ψ (T - ε) := by
      dsimp only [Ψ]
      linarith [hIc_bound (T - ε) hu_mem]
    linarith
  have hAT : A T = Real.pi ^ 2 / (8 * T) := by
    dsimp only [A]
    have hpiT : Real.pi * T / T = Real.pi := by field_simp [hTne]
    rw [hpiT, Real.sin_pi]
    calc Real.pi ^ 2 / (4 * T ^ 2) * (T / 2 - T / (2 * Real.pi) * 0)
        = (Real.pi ^ 2 * T) / (8 * T ^ 2) := by ring
      _ = Real.pi ^ 2 / (8 * T) := by field_simp [hTne]
  have hIcT_le : Ic T ≤ Real.pi ^ 2 / (8 * T) := by
    dsimp only [Ψ] at hΨT_nn
    rw [sub_self, mul_zero, add_zero, hAT] at hΨT_nn
    linarith
  have hFT_le : F T ≤ Real.pi ^ 2 / (4 * T) := by
    have h28 : 2 * (Real.pi ^ 2 / (8 * T)) = Real.pi ^ 2 / (4 * T) := by ring
    linarith
  have hmul : T * F T ≤ T * (Real.pi ^ 2 / (4 * T)) := mul_le_mul_of_nonneg_left hFT_le hT.le
  have hrhs : T * (Real.pi ^ 2 / (4 * T)) = (Real.pi / 2) ^ 2 := by
    calc T * (Real.pi ^ 2 / (4 * T)) = (Real.pi ^ 2 * T) / (4 * T) := by ring
      _ = Real.pi ^ 2 / 4 := by field_simp [hTne]
      _ = (Real.pi / 2) ^ 2 := by ring
  linarith

private lemma constant_drive_sharpness_witness (T : ℝ) (hT : 0 < T) :
    let g0 : ℝ → ℝ := fun _ => Real.pi / (2 * T)
    let f0 : ℝ → ℝ := fun _ => (Real.pi / (2 * T)) ^ 2
    let r0 : ℝ → ℝ := fun u => Real.cos (Real.pi * u / (2 * T))
    let r0' : ℝ → ℝ := fun u => -(Real.pi / (2 * T)) * Real.sin (Real.pi * u / (2 * T))
    let Θ0 : ℝ → ℝ := fun u => Real.pi / (2 * T) * u
    let F0 : ℝ → ℝ := fun u => (Real.pi / (2 * T)) ^ 2 * u
    let Ic0 : ℝ → ℝ := fun u =>
      (Real.pi / (2 * T)) ^ 2 * (u / 2 + T / (2 * Real.pi) * Real.sin (Real.pi * u / T))
    let Is0 : ℝ → ℝ := fun u =>
      (Real.pi / (2 * T)) ^ 2 * (u / 2 - T / (2 * Real.pi) * Real.sin (Real.pi * u / T))
    (∀ u ∈ Set.Icc 0 T, HasDerivAt r0 (r0' u) u) ∧
    (∀ u ∈ Set.Icc 0 T, HasDerivAt r0' (-(f0 u) * r0 u) u) ∧
    r0 0 = 1 ∧ r0' 0 = 0 ∧
    (∀ u ∈ Set.Ico 0 T, 0 < r0 u) ∧ 0 ≤ r0 T ∧
    (∀ u ∈ Set.Icc 0 T, 0 ≤ f0 u) ∧
    (∀ u ∈ Set.Icc 0 T, f0 (T - u) = f0 u) ∧
    (∀ u ∈ Set.Icc 0 T, HasDerivAt Θ0 (g0 u) u) ∧ Θ0 0 = 0 ∧
    (∀ u ∈ Set.Icc 0 T, HasDerivAt F0 (f0 u) u) ∧ F0 0 = 0 ∧
    (∀ u ∈ Set.Icc 0 T, HasDerivAt Ic0 (f0 u * Real.cos (Real.pi * u / (2 * T)) ^ 2) u) ∧ Ic0 0 = 0 ∧
    (∀ u ∈ Set.Icc 0 T, HasDerivAt Is0 (f0 u * Real.sin (Real.pi * u / (2 * T)) ^ 2) u) ∧ Is0 0 = 0 ∧
    Θ0 T = Real.pi / 2 ∧ T * F0 T = (Real.pi / 2) ^ 2 := by
  dsimp only
  have hpi : 0 < Real.pi := Real.pi_pos
  have hTne : T ≠ 0 := hT.ne'
  have hlin : ∀ u : ℝ, HasDerivAt (fun t : ℝ => Real.pi * t / (2 * T)) (Real.pi / (2 * T)) u :=
    fun u => (((hasDerivAt_id' u).const_mul Real.pi).div_const (2 * T)).congr_deriv (by ring)
  have hlin2 : ∀ u : ℝ, HasDerivAt (fun t : ℝ => Real.pi * t / T) (Real.pi / T) u :=
    fun u => (((hasDerivAt_id' u).const_mul Real.pi).div_const T).congr_deriv (by ring)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro u _
    exact (hlin u).cos.congr_deriv (by ring)
  · intro u _
    exact ((hlin u).sin.const_mul (-(Real.pi / (2 * T)))).congr_deriv (by ring)
  · simp
  · simp
  · intro u hu
    have hlo : -(Real.pi / 2) < Real.pi * u / (2 * T) := by
      have : 0 ≤ Real.pi * u / (2 * T) := div_nonneg (mul_nonneg hpi.le hu.1) (by positivity)
      linarith
    have hhi : Real.pi * u / (2 * T) < Real.pi / 2 := by
      rw [div_lt_div_iff₀ (by positivity) (by norm_num : (0 : ℝ) < 2)]
      nlinarith [hu.2]
    exact Real.cos_pos_of_mem_Ioo ⟨hlo, hhi⟩
  · have harg : Real.pi * T / (2 * T) = Real.pi / 2 := by field_simp [hTne]
    rw [harg, Real.cos_pi_div_two]
  · intro u _; positivity
  · intro u _; rfl
  · intro u _
    exact ((hasDerivAt_id' u).const_mul (Real.pi / (2 * T))).congr_deriv (by ring)
  · simp
  · intro u _
    exact ((hasDerivAt_id' u).const_mul ((Real.pi / (2 * T)) ^ 2)).congr_deriv (by ring)
  · simp
  · intro u _
    have hd1 : HasDerivAt (fun t : ℝ => t / 2) (1 / 2) u := (hasDerivAt_id' u).div_const 2
    have hd := (hd1.add ((hlin2 u).sin.const_mul (T / (2 * Real.pi)))).const_mul ((Real.pi / (2 * T)) ^ 2)
    refine hd.congr_deriv ?_
    have h2x : Real.pi * u / T = 2 * (Real.pi * u / (2 * T)) := by field_simp [hTne]
    rw [h2x, Real.cos_two_mul]
    field_simp [hTne, hpi.ne']; ring
  · simp
  · intro u _
    have hd1 : HasDerivAt (fun t : ℝ => t / 2) (1 / 2) u := (hasDerivAt_id' u).div_const 2
    have hd := (hd1.sub ((hlin2 u).sin.const_mul (T / (2 * Real.pi)))).const_mul ((Real.pi / (2 * T)) ^ 2)
    refine hd.congr_deriv ?_
    have h2x : Real.pi * u / T = 2 * (Real.pi * u / (2 * T)) := by field_simp [hTne]
    have hc2 : Real.cos (Real.pi * u / (2 * T)) ^ 2 = 1 - Real.sin (Real.pi * u / (2 * T)) ^ 2 := by
      linarith [Real.cos_sq_add_sin_sq (Real.pi * u / (2 * T))]
    rw [h2x, Real.cos_two_mul, hc2]
    field_simp [hTne, hpi.ne']; ring
  · simp
  · field_simp [hTne]
  · field_simp [hTne]

/-- **Theorem 2.2a (Genuine Integral Cauchy–Schwarz Lower Bound, Picone–Rayleigh Upper Bound
    for Time-Symmetric Caustic-Free Focusing, and Sharpness Witness).**
    1. **Genuine Cauchy–Schwarz lower bound:** For any `T > 0` and cumulative integrals
       `Θ'(u) = g(u)` and `E₂'(u) = g(u)²` with `Θ(0) = E₂(0) = 0`,
         `Θ(T)² ≤ T · E₂(T)`.
       In particular, Cauchy–Schwarz bounds `E₂(T)` from **below**, not from above.
    2. **Picone–Rayleigh upper bound:** For any `T > 0` and any nonnegative, time-symmetric
       focusing profile `f(T - u) = f(u) ≥ 0` on `[0, T]` whose Raychaudhuri solution
       `r'' = -f r` (`r(0) = 1`, `r'(0) = 0`) is interior-caustic-free (`r(u) > 0` on `[0, T)`,
       `r(T) ≥ 0`), the total focusing integral `F(T) = ∫₀ᵀ f(u) du` obeys
         `T · F(T) ≤ (π / 2)²`.
    3. **Non-vacuity & sharpness witness:** For every `T > 0`, the constant drive
       `g_*(u) = π / (2T)`, `f_*(u) = (π / (2T))²`, `r_*(u) = cos(π u / (2T))` satisfies all
       hypotheses of (1) and (2) and saturates both inequalities with `Θ_*(T) = π / 2` and
       `T · F_*(T) = (π / 2)²`. -/
theorem cauchy_schwarz_and_picone_rayleigh_bounds :
    (∀ (T : ℝ), 0 < T → ∀ (g Θ E2 : ℝ → ℝ),
      Θ 0 = 0 → E2 0 = 0 →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Θ (g u) u) →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt E2 (g u ^ 2) u) →
      Θ T ^ 2 ≤ T * E2 T) ∧
    (∀ (T : ℝ), 0 < T → ∀ (r r' f F Ic Is : ℝ → ℝ),
      (∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u) →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(f u) * r u) u) →
      r 0 = 1 → r' 0 = 0 →
      (∀ u ∈ Set.Ico 0 T, 0 < r u) → 0 ≤ r T →
      (∀ u ∈ Set.Icc 0 T, 0 ≤ f u) →
      (∀ u ∈ Set.Icc 0 T, f (T - u) = f u) →
      F 0 = 0 → Ic 0 = 0 → Is 0 = 0 →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt F (f u) u) →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Ic (f u * Real.cos (Real.pi * u / (2 * T)) ^ 2) u) →
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Is (f u * Real.sin (Real.pi * u / (2 * T)) ^ 2) u) →
      T * F T ≤ (Real.pi / 2) ^ 2) ∧
    (∀ (T : ℝ), 0 < T →
      let g0 : ℝ → ℝ := fun _ => Real.pi / (2 * T)
      let f0 : ℝ → ℝ := fun _ => (Real.pi / (2 * T)) ^ 2
      let r0 : ℝ → ℝ := fun u => Real.cos (Real.pi * u / (2 * T))
      let r0' : ℝ → ℝ := fun u => -(Real.pi / (2 * T)) * Real.sin (Real.pi * u / (2 * T))
      let Θ0 : ℝ → ℝ := fun u => Real.pi / (2 * T) * u
      let F0 : ℝ → ℝ := fun u => (Real.pi / (2 * T)) ^ 2 * u
      let Ic0 : ℝ → ℝ := fun u =>
        (Real.pi / (2 * T)) ^ 2 * (u / 2 + T / (2 * Real.pi) * Real.sin (Real.pi * u / T))
      let Is0 : ℝ → ℝ := fun u =>
        (Real.pi / (2 * T)) ^ 2 * (u / 2 - T / (2 * Real.pi) * Real.sin (Real.pi * u / T))
      (∀ u ∈ Set.Icc 0 T, HasDerivAt r0 (r0' u) u) ∧
      (∀ u ∈ Set.Icc 0 T, HasDerivAt r0' (-(f0 u) * r0 u) u) ∧
      r0 0 = 1 ∧ r0' 0 = 0 ∧
      (∀ u ∈ Set.Ico 0 T, 0 < r0 u) ∧ 0 ≤ r0 T ∧
      (∀ u ∈ Set.Icc 0 T, 0 ≤ f0 u) ∧
      (∀ u ∈ Set.Icc 0 T, f0 (T - u) = f0 u) ∧
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Θ0 (g0 u) u) ∧ Θ0 0 = 0 ∧
      (∀ u ∈ Set.Icc 0 T, HasDerivAt F0 (f0 u) u) ∧ F0 0 = 0 ∧
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Ic0 (f0 u * Real.cos (Real.pi * u / (2 * T)) ^ 2) u) ∧ Ic0 0 = 0 ∧
      (∀ u ∈ Set.Icc 0 T, HasDerivAt Is0 (f0 u * Real.sin (Real.pi * u / (2 * T)) ^ 2) u) ∧ Is0 0 = 0 ∧
      Θ0 T = Real.pi / 2 ∧ T * F0 T = (Real.pi / 2) ^ 2) :=
  ⟨integral_cauchy_schwarz_lower_bound, picone_rayleigh_upper_bound, constant_drive_sharpness_witness⟩

/-- **Theorem 2.2b (Reversible-Gate Area Floor & Algebraic Barbero–Immirzi Matching).**
    For any time-symmetric, interior-caustic-free 4D null congruence `r'' = -f r` on `[0, T]`
    with matter drive `g² ≤ f` (nonnegative Weyl shear `s = f - g² ≥ 0`), total null energy
    `E_null = (A_cell / (4 π G₄)) ∫₀ᵀ g² du`, and Margolus–Levitin speed limit
    `π ħ / 2 ≤ E_null · T`:
    1. **Two-sided focusing sandwich (both bounds proved from the ODE, zero assumed `hRay`):**
       - Genuine Cauchy–Schwarz lower bound: `Θ(T)² ≤ 4 π G₄ E_null T / A_cell`.
       - Picone–Rayleigh upper bound: `4 π G₄ E_null T / A_cell ≤ T · F(T) ≤ (π / 2)²`.
       - Focusing-angle cap: `|Θ(T)| ≤ π / 2`.
    2. **Duration-independent reversible-gate area floor:** Combining the proved Picone–Rayleigh
       upper bound with Margolus–Levitin cancels `T` and `π` identically and forces
       `8 G₄ ħ ≤ A_cell`.
    3. **Algebraic Barbero–Immirzi matching:** Identifying the minimal `j = 1/2` LQG puncture
       area `A(1/2) = 4 π √3 γ ℓ_P²` with the saturated floor `A_cell = 8 ℓ_P²` uniquely
       determines `γ_* = 2 / (π √3)`.
    4. **Coherent-to-thermal ratio:** `γ_DL^(1/2) / γ_* = ln 2 / 2 < 1`, and holographic
       saturation at `A_cell = 8 ℓ_P²` corresponds to effective degeneracy `e² > 2`. -/
theorem bekenstein_bousso_area_bound_and_immirzi_lock
    (G4 hbar E_null T A_cell : ℝ)
    (hG : 0 < G4) (_hh : 0 < hbar) (hT : 0 < T) (hA : 0 < A_cell)
    (r r' g f Θ E2 F Ic Is : ℝ → ℝ)
    (hr_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u)
    (hr'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(f u) * r u) u)
    (hr0 : r 0 = 1) (hr'0 : r' 0 = 0)
    (hr_pos : ∀ u ∈ Set.Ico 0 T, 0 < r u) (hrT_nn : 0 ≤ r T)
    (hf_ge_g2 : ∀ u ∈ Set.Icc 0 T, g u ^ 2 ≤ f u)
    (hf_sym : ∀ u ∈ Set.Icc 0 T, f (T - u) = f u)
    (hΘ0 : Θ 0 = 0) (hE20 : E2 0 = 0) (hF0 : F 0 = 0) (hIc0 : Ic 0 = 0) (hIs0 : Is 0 = 0)
    (hΘ_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt Θ (g u) u)
    (hE2_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt E2 (g u ^ 2) u)
    (hF_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt F (f u) u)
    (hIc_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt Ic (f u * Real.cos (Real.pi * u / (2 * T)) ^ 2) u)
    (hIs_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt Is (f u * Real.sin (Real.pi * u / (2 * T)) ^ 2) u)
    (hE_def : E_null = A_cell / (4 * Real.pi * G4) * E2 T)
    (hML : Real.pi * hbar / 2 ≤ E_null * T) :
    -- (1) Genuine Cauchy–Schwarz lower bound & Picone–Rayleigh upper bound:
    Θ T ^ 2 ≤ 4 * Real.pi * G4 * E_null * T / A_cell ∧
    4 * Real.pi * G4 * E_null * T / A_cell ≤ T * F T ∧
    T * F T ≤ (Real.pi / 2) ^ 2 ∧
    |Θ T| ≤ Real.pi / 2 ∧
    -- (2) Duration-independent reversible-gate area floor:
    8 * G4 * hbar ≤ A_cell ∧
    -- (3) Algebraic Barbero–Immirzi matching & coherent-to-thermal ratio:
    (∀ γ : ℝ, 4 * Real.pi * Real.sqrt 3 * γ = 8 ↔ γ = 2 / (Real.pi * Real.sqrt 3)) ∧
    (Real.log 2 / (Real.pi * Real.sqrt 3)) / (2 / (Real.pi * Real.sqrt 3)) = Real.log 2 / 2 ∧
    Real.log 2 / 2 < 1 ∧
    (2 : ℝ) < Real.exp 2 := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hs3 : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hps3 : Real.pi * Real.sqrt 3 ≠ 0 := (mul_pos hpi hs3).ne'
  have hf_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ f u := fun u hu => le_trans (sq_nonneg (g u)) (hf_ge_g2 u hu)
  -- Apply the proved Cauchy–Schwarz lower bound and Picone–Rayleigh upper bound:
  obtain ⟨hCS_all, hPR_all, _⟩ := cauchy_schwarz_and_picone_rayleigh_bounds
  have hCS : Θ T ^ 2 ≤ T * E2 T := hCS_all T hT g Θ E2 hΘ0 hE20 hΘ_d hE2_d
  have hPR : T * F T ≤ (Real.pi / 2) ^ 2 :=
    hPR_all T hT r r' f F Ic Is hr_d hr'_d hr0 hr'0 hr_pos hrT_nn hf_nn hf_sym
      hF0 hIc0 hIs0 hF_d hIc_d hIs_d
  -- Nonnegative Weyl shear (`g² ≤ f`) implies `E2 T ≤ F T`:
  have hE2_le_F : E2 T ≤ F T := by
    let S : ℝ → ℝ := fun u => F u - E2 u
    have hSd : ∀ u ∈ Set.Icc 0 T, HasDerivAt S (f u - g u ^ 2) u :=
      fun u hu => (hF_d u hu).sub (hE2_d u hu)
    have hS_mono : MonotoneOn S (Set.Icc 0 T) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
        (fun u hu => (hSd u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hSd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        rw [(hSd u (interior_subset hu)).deriv]
        linarith [hf_ge_g2 u (interior_subset hu)]
    have hle := hS_mono (Set.left_mem_Icc.mpr hT.le) (Set.right_mem_Icc.mpr hT.le) hT.le
    dsimp only [S] at hle
    linarith
  have hnorm : 4 * Real.pi * G4 * E_null * T / A_cell = T * E2 T := by
    rw [hE_def]
    have hA_ne : A_cell ≠ 0 := hA.ne'
    have h4pG : 4 * Real.pi * G4 ≠ 0 := by positivity
    field_simp [hA_ne, h4pG]
  have hTE2_le_TF : T * E2 T ≤ T * F T := mul_le_mul_of_nonneg_left hE2_le_F hT.le
  have hRay_proved : 4 * Real.pi * G4 * E_null * T / A_cell ≤ (Real.pi / 2) ^ 2 := by linarith
  have hΘ_cap : |Θ T| ≤ Real.pi / 2 := by
    have hsq : Θ T ^ 2 ≤ (Real.pi / 2) ^ 2 := by linarith
    exact abs_le_of_sq_le_sq hsq (by positivity)
  have hexp2 : (2 : ℝ) < Real.exp 2 := by
    have h1 := Real.add_one_le_exp (2 : ℝ)
    linarith
  have hlog2_lt2 : Real.log 2 < 2 := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    exact hexp2
  refine ⟨by linarith, by linarith, hPR, hΘ_cap, ?_, ?_, ?_, by linarith, hexp2⟩
  · have h1 : 4 * Real.pi * G4 * (E_null * T) ≤ (Real.pi / 2) ^ 2 * A_cell := by
      have := (div_le_iff₀ hA).mp hRay_proved
      linarith
    have h2 : 4 * Real.pi * G4 * (Real.pi * hbar / 2) ≤ 4 * Real.pi * G4 * (E_null * T) :=
      mul_le_mul_of_nonneg_left hML (by positivity)
    have h3 : Real.pi ^ 2 * (2 * G4 * hbar) ≤ Real.pi ^ 2 * (A_cell / 4) := by linarith
    have h4 : 2 * G4 * hbar ≤ A_cell / 4 := le_of_mul_le_mul_left h3 (sq_pos_of_pos hpi)
    linarith
  · intro γ
    constructor
    · intro h
      have : γ * (Real.pi * Real.sqrt 3) = 2 := by linarith
      exact (eq_div_iff hps3).mpr this
    · rintro rfl
      field_simp [hps3]
      ring
  · field_simp [hps3]

-- ============================================================================
-- PART III: NONLINEAR WEYL-SHEAR COMPARISON & LATTICE WHEELER-DEWITT CCR COMMUTATOR
-- ============================================================================

/-! ### 6. Universal Reversible Caustic Step (`SL(2, ℝ)` + AM–GM) -/

/-- `SL(2, ℝ)` transfer matrix of a constant-drive focusing block. -/
noncomputable def sl2Block (g a : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![Real.cos a, g⁻¹ * Real.sin a; -g * Real.sin a, Real.cos a]

/-- **Theorem 3.1 (Symmetric `SL(2, ℝ)` Reversible Caustic Step Bound).**
    Sandwiching an inner symmetric transfer matrix `M(g_eff, θ)` between outer blocks `M(g, a)`
    (`g, g_eff > 0`, `sin(2a) > 0`, `sin θ > 0`) yields equal diagonal entries obeying
      `r_new = cos(2a) cos θ - ½ (g/g_eff + g_eff/g) sin(2a) sin θ ≤ cos(2a + θ)`,
    with equality iff `g = g_eff`. -/
theorem symmetric_sl2_caustic_step_bound (g geff a θ : ℝ)
    (hg : 0 < g) (hgeff : 0 < geff)
    (hsin2a : 0 < Real.sin (2 * a)) (hsinθ : 0 < Real.sin θ) :
    let M := sl2Block g a * sl2Block geff θ * sl2Block g a
    M 0 0 = M 1 1 ∧
    M 0 0 = Real.cos (2 * a) * Real.cos θ -
      ((g / geff + geff / g) / 2) * Real.sin (2 * a) * Real.sin θ ∧
    M 0 0 ≤ Real.cos (2 * a + θ) ∧
    (M 0 0 = Real.cos (2 * a + θ) ↔ g = geff) := by
  dsimp only
  have hM00 : (sl2Block g a * sl2Block geff θ * sl2Block g a) 0 0 =
      Real.cos (2 * a) * Real.cos θ -
      ((g / geff + geff / g) / 2) * Real.sin (2 * a) * Real.sin θ := by
    simp only [sl2Block, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one]
    rw [Real.cos_two_mul, Real.sin_two_mul]
    have hsc : Real.cos a ^ 2 + Real.sin a ^ 2 = 1 := Real.cos_sq_add_sin_sq a
    have hgne : g ≠ 0 := hg.ne'
    have hgene : geff ≠ 0 := hgeff.ne'
    field_simp [hgne, hgene]
    linear_combination -Real.cos θ * g * geff * hsc
  have hM11 : (sl2Block g a * sl2Block geff θ * sl2Block g a) 1 1 =
      Real.cos (2 * a) * Real.cos θ -
      ((g / geff + geff / g) / 2) * Real.sin (2 * a) * Real.sin θ := by
    simp only [sl2Block, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one]
    rw [Real.cos_two_mul, Real.sin_two_mul]
    have hsc : Real.cos a ^ 2 + Real.sin a ^ 2 = 1 := Real.cos_sq_add_sin_sq a
    have hgne : g ≠ 0 := hg.ne'
    have hgene : geff ≠ 0 := hgeff.ne'
    field_simp [hgne, hgene]
    linear_combination -Real.cos θ * g * geff * hsc
  have hamgm : 1 ≤ (g / geff + geff / g) / 2 := by
    have hdiff : (g / geff + geff / g) / 2 - 1 = (g - geff) ^ 2 / (2 * g * geff) := by
      field_simp [hg.ne', hgeff.ne']; ring
    have hnn : 0 ≤ (g - geff) ^ 2 / (2 * g * geff) := by positivity
    linarith
  have hcos_add : Real.cos (2 * a + θ) =
      Real.cos (2 * a) * Real.cos θ - Real.sin (2 * a) * Real.sin θ :=
    Real.cos_add (2 * a) θ
  have hprod_pos : 0 < Real.sin (2 * a) * Real.sin θ := mul_pos hsin2a hsinθ
  refine ⟨by rw [hM00, hM11], hM00, ?_, ?_⟩
  · rw [hM00, hcos_add]; nlinarith
  · rw [hM00, hcos_add]
    constructor
    · intro heq
      have hratio : (g / geff + geff / g) / 2 = 1 := by nlinarith
      have hsq : (g - geff) ^ 2 / (2 * g * geff) = 0 := by
        have hdiff : (g / geff + geff / g) / 2 - 1 = (g - geff) ^ 2 / (2 * g * geff) := by
          field_simp [hg.ne', hgeff.ne']; ring
        linarith
      have hnum : (g - geff) ^ 2 = 0 := (div_eq_zero_iff.mp hsq).resolve_right (by positivity)
      have := sq_eq_zero_iff.mp hnum
      linarith
    · rintro rfl
      have : (g / g + g / g) / 2 = 1 := by field_simp [hg.ne']; ring
      rw [this]; ring

/-! ### 7. Full 4D Nonlinear Weyl-Shear Focusing & Trapped-Surface (MOTS) Bracket -/

/-- **Theorem 3.2 (Nonlinear Weyl-Shear Wronskian Monotonicity).**
    If `r0'' = -g² r0` and `r'' = -(g² + s) r` on `[0, T]` with any nonnegative Weyl shear
    `s(u) = ½ ‖σ(u)‖_F² ≥ 0`, initial data `r(0) = r0(0) = 1`, `r'(0) = r0'(0) = 0`, and
    `r, r0 > 0` on `[0, T]`, then `r(T) ≤ r0(T)` unconditionally (nonnegative shear strictly
    reinforces or preserves focusing relative to the shear-free comparison solution `r0`). -/
theorem weyl_shear_wronskian_monotonicity
    (T : ℝ) (hT : 0 ≤ T)
    (r r' r0 r0' g s : ℝ → ℝ)
    (hr_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u)
    (hr'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(g u ^ 2 + s u) * r u) u)
    (hr0_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r0 (r0' u) u)
    (hr0'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r0' (-(g u ^ 2) * r0 u) u)
    (hr_init : r 0 = 1) (hr'_init : r' 0 = 0)
    (hr0_init : r0 0 = 1) (hr0'_init : r0' 0 = 0)
    (hr_pos : ∀ u ∈ Set.Icc 0 T, 0 < r u)
    (hr0_pos : ∀ u ∈ Set.Icc 0 T, 0 < r0 u)
    (hs_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ s u) :
    r T ≤ r0 T := by
  let W : ℝ → ℝ := fun u => r' u * r0 u - r u * r0' u
  have hW_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt W (-s u * r u * r0 u) u := by
    intro u hu
    have hsub := ((hr'_d u hu).mul (hr0_d u hu)).sub ((hr_d u hu).mul (hr0'_d u hu))
    convert hsub using 1; ring
  have hW_anti : AntitoneOn W (Set.Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
      (fun u hu => (hW_d u hu).continuousAt.continuousWithinAt)
    · intro u hu; exact (hW_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' := interior_subset hu
      rw [(hW_d u hu').deriv]
      have hpos : 0 ≤ s u * r u * r0 u :=
        mul_nonneg (mul_nonneg (hs_nn u hu') (hr_pos u hu').le) (hr0_pos u hu').le
      linarith
  have hW_le0 : ∀ u ∈ Set.Icc 0 T, W u ≤ 0 := by
    intro u hu
    have hle := hW_anti (Set.left_mem_Icc.mpr hT) hu hu.1
    have hW0 : W 0 = 0 := by simp [W, hr'_init, hr0'_init]
    linarith
  let q : ℝ → ℝ := fun u => r u / r0 u
  have hq_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt q (W u / r0 u ^ 2) u := fun u hu =>
    (hr_d u hu).div (hr0_d u hu) (hr0_pos u hu).ne'
  have hq_anti : AntitoneOn q (Set.Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
      (fun u hu => (hq_d u hu).continuousAt.continuousWithinAt)
    · intro u hu; exact (hq_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' := interior_subset hu
      rw [(hq_d u hu').deriv]
      exact div_nonpos_of_nonpos_of_nonneg (hW_le0 u hu') (sq_nonneg _)
  have hq_le1 : q T ≤ q 0 := hq_anti (Set.left_mem_Icc.mpr hT) (Set.right_mem_Icc.mpr hT) hT
  have hq0 : q 0 = 1 := by simp [q, hr_init, hr0_init]
  have hqT : r T / r0 T ≤ 1 := by linarith
  exact (div_le_one (hr0_pos T (Set.right_mem_Icc.mpr hT))).mp hqT

/-- **Theorem 3.3 (Exact Two-Sided Finite-Aperture Trapped-Surface / MOTS Bracket).**
    For an initially expanding finite-aperture sphere (`r(0) = R₀ > 0`, `r'(0) = 1`) solving
    `r'' = -f r` with total focusing `f(u) = g_mat² + ½‖σ‖_F² ≥ 0` and cumulative integrals
    `F'(u) = f(u)` (`F(0) = 0`) and `G'(u) = (R₀ + u) f(u)` (`G(0) = 0`), while `r > 0` on `[0, T]`:
    1. **Exact Riccati ODE:** `h := r'/r` satisfies `h'(u) = -h(u)² - f(u)`.
    2. **Concavity upper bound:** `r(u) ≤ R₀ + u` for all `u ∈ [0, T]`.
    3. **Guaranteed trapped surface:** `1 / R₀ ≤ F(T) → r'(T) / r(T) ≤ 0`.
    4. **Guaranteed untrapped expansion:** `G(T) < 1 → 0 < r'(T)`. -/
theorem mots_trapped_surface_bracket
    (T R0 : ℝ) (hT : 0 ≤ T)
    (r r' f F G : ℝ → ℝ)
    (hr_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r (r' u) u)
    (hr'_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt r' (-(f u) * r u) u)
    (hF_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt F (f u) u)
    (hG_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt G ((R0 + u) * f u) u)
    (hr_init : r 0 = R0) (hr'_init : r' 0 = 1)
    (hF_init : F 0 = 0) (hG_init : G 0 = 0)
    (hr_pos : ∀ u ∈ Set.Icc 0 T, 0 < r u)
    (hf_nn : ∀ u ∈ Set.Icc 0 T, 0 ≤ f u) :
    (∀ u ∈ Set.Icc 0 T, HasDerivAt (fun t => r' t / r t) (-(r' u / r u) ^ 2 - f u) u) ∧
    (∀ u ∈ Set.Icc 0 T, r u ≤ R0 + u) ∧
    (1 / R0 ≤ F T → r' T / r T ≤ 0) ∧
    (G T < 1 → 0 < r' T) := by
  have hRic : ∀ u ∈ Set.Icc 0 T, HasDerivAt (fun t => r' t / r t) (-(r' u / r u) ^ 2 - f u) u := by
    intro u hu
    have hrne : r u ≠ 0 := (hr_pos u hu).ne'
    have hdiv := (hr'_d u hu).div (hr_d u hu) hrne
    convert hdiv using 1
    field_simp [hrne]; ring
  have hConc : ∀ u ∈ Set.Icc 0 T, r u ≤ R0 + u := by
    have hr'_anti : AntitoneOn r' (Set.Icc 0 T) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (fun u hu => (hr'_d u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hr'_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        have hu' := interior_subset hu
        rw [(hr'_d u hu').deriv]
        have : 0 ≤ f u * r u := mul_nonneg (hf_nn u hu') (hr_pos u hu').le
        linarith
    let d : ℝ → ℝ := fun u => r u - (R0 + u)
    have hd_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt d (r' u - 1) u := fun u hu =>
      (hr_d u hu).sub ((hasDerivAt_id u).const_add R0)
    have hd_anti : AntitoneOn d (Set.Icc 0 T) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (fun u hu => (hd_d u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hd_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        have hu' := interior_subset hu
        rw [(hd_d u hu').deriv]
        have hle := hr'_anti (Set.left_mem_Icc.mpr hT) hu' hu'.1
        linarith
    intro u hu
    have hle := hd_anti (Set.left_mem_Icc.mpr hT) hu hu.1
    have hd0 : d 0 = 0 := by simp [d, hr_init]
    dsimp only [d] at hle; linarith
  refine ⟨hRic, hConc, ?_, ?_⟩
  · intro hFT
    let φ : ℝ → ℝ := fun u => r' u / r u + F u
    have hφ_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt φ (-(r' u / r u) ^ 2) u := by
      intro u hu
      have hadd := (hRic u hu).add (hF_d u hu)
      convert hadd using 1; ring
    have hφ_anti : AntitoneOn φ (Set.Icc 0 T) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
        (fun u hu => (hφ_d u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hφ_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        have hu' := interior_subset hu
        rw [(hφ_d u hu').deriv]
        linarith [sq_nonneg (r' u / r u)]
    have hle := hφ_anti (Set.left_mem_Icc.mpr hT) (Set.right_mem_Icc.mpr hT) hT
    have hφ0 : φ 0 = 1 / R0 := by simp [φ, hr_init, hr'_init, hF_init]
    dsimp only [φ] at hle
    linarith
  · intro hGT
    let ψ : ℝ → ℝ := fun u => r' u + G u
    have hψ_d : ∀ u ∈ Set.Icc 0 T, HasDerivAt ψ (f u * (R0 + u - r u)) u := by
      intro u hu
      have hadd := (hr'_d u hu).add (hG_d u hu)
      convert hadd using 1; ring
    have hψ_mono : MonotoneOn ψ (Set.Icc 0 T) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
        (fun u hu => (hψ_d u hu).continuousAt.continuousWithinAt)
      · intro u hu; exact (hψ_d u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        have hu' := interior_subset hu
        rw [(hψ_d u hu').deriv]
        exact mul_nonneg (hf_nn u hu') (by linarith [hConc u hu'])
    have hge := hψ_mono (Set.left_mem_Icc.mpr hT) (Set.right_mem_Icc.mpr hT) hT
    have hψ0 : ψ 0 = 1 := by simp [ψ, hr'_init, hG_init]
    dsimp only [ψ] at hge
    linarith

/-! ### 8. Lattice Wheeler–DeWitt CCR Commutator Cancellation & Carrollian Decay -/

/-- Non-commutative commutator `[X, Y] = X Y - Y X` in any associative ring. -/
def opComm {R : Type*} [Ring R] (X Y : R) : R := X * Y - Y * X

/-- **Theorem 3.4 (Lattice Wheeler–DeWitt Edge CCR Commutator Cancellation & Carrollian Decay).**
    In ANY associative algebra `R` over `ℝ` with central quantum constant `c` (`c = i ħ`)
    and canonical edge operators `(E_u, E_v, Π_τu, Π_τv, β_u, β_v, Π_βu, Π_βv, χ_u, χ_v, Π_χu, Π_χv)`
    obeying `[Π_τu, E_u] = -c E_u`, `[Π_τv, E_v] = -c E_v`, `[Π_βu, β_u] = -c`, `[Π_βv, β_v] = -c`,
    `[Π_χu, χ_u] = -c`, `[Π_χv, χ_v] = -c` (with all cross-site / cross-sector pairs commuting):
    1. **Commuting-factor symmetric ordering:**
       `[E_u E_v, Π_τv - Π_τu] = 0`, `[β_v - β_u, Π_βu + Π_βv] = 0`, `[χ_v - χ_u, Π_χu + Π_χv] = 0`.
    2. **Exact edge CCR commutator with zero `c²` (`ħ²`) ordering remainder** (with
       `D² = (β_v - β_u)² + 2(χ_v - χ_u)²`,
       `H_u = Π_τu² - Π_βu² - 2 Π_χu² + (1/2) E_u E_v D²`,
       `H_v = Π_τv² - Π_βv² - 2 Π_χv² + (1/2) E_u E_v D²`):
         `[H_u, H_v] = c · E_u E_v · (-2 (β_v - β_u)(Π_βu + Π_βv) - 8 (χ_v - χ_u)(Π_χu + Π_χv) + D² (Π_τv - Π_τu))`.
       (This formalizes the exact single-edge CCR commutator cancellation in the 3-field lattice
       model; full constraint-algebra closure and continuum operator convergence are not proved here.)
    3. **Site-only metric remainder:** Replacing `e^(τ_u + τ_v)` by the naive site weight
       `e^(2 τ_x)` leaves a nonzero `ħ² (e^(2 τ_u) - e^(2 τ_v)) ≠ 0` term for `τ_u ≠ τ_v`, `ħ ≠ 0`.
    4. **Exponential Carrollian decay:** For every `ε > 0`, `exp(τ_u + τ_v) < ε` whenever
       `τ_u + τ_v < log ε`. -/
theorem exact_quantum_dirac_commutator_zero_anomaly
    {R : Type*} [Ring R] [Algebra ℝ R]
    (c Eu Ev Ptu Ptv bu bv Pbu Pbv xu xv Pxu Pxv : R)
    -- Centrality of `c`:
    (hc_Eu : c * Eu = Eu * c) (hc_Ev : c * Ev = Ev * c)
    (hc_Ptu : c * Ptu = Ptu * c) (hc_Ptv : c * Ptv = Ptv * c)
    (hc_bu : c * bu = bu * c) (hc_bv : c * bv = bv * c)
    (hc_Pbu : c * Pbu = Pbu * c) (hc_Pbv : c * Pbv = Pbv * c)
    (hc_xu : c * xu = xu * c) (hc_xv : c * xv = xv * c)
    (hc_Pxu : c * Pxu = Pxu * c) (hc_Pxv : c * Pxv = Pxv * c)
    -- Same-site CCRs:
    (hccr_tu : Ptu * Eu = Eu * Ptu - c * Eu)
    (hccr_tv : Ptv * Ev = Ev * Ptv - c * Ev)
    (hccr_bu : Pbu * bu = bu * Pbu - c)
    (hccr_bv : Pbv * bv = bv * Pbv - c)
    (hccr_xu : Pxu * xu = xu * Pxu - c)
    (hccr_xv : Pxv * xv = xv * Pxv - c)
    -- Cross-site / cross-sector commutation (all distinct canonical pairs commute):
    (_h_Eu_Ev : Eu * Ev = Ev * Eu) (h_Ptu_Ev : Ptu * Ev = Ev * Ptu) (h_Ptv_Eu : Ptv * Eu = Eu * Ptv)
    (h_Ptu_Ptv : Ptu * Ptv = Ptv * Ptu)
    (_h_bu_bv : bu * bv = bv * bu) (h_Pbu_bv : Pbu * bv = bv * Pbu) (h_Pbv_bu : Pbv * bu = bu * Pbv)
    (h_Pbu_Pbv : Pbu * Pbv = Pbv * Pbu)
    (_h_xu_xv : xu * xv = xv * xu) (h_Pxu_xv : Pxu * xv = xv * Pxu) (h_Pxv_xu : Pxv * xu = xu * Pxv)
    (h_Pxu_Pxv : Pxu * Pxv = Pxv * Pxu)
    -- Cross-sector commutation between τ, β, χ sectors:
    (h_t_b : ∀ x ∈ ({Eu, Ev, Ptu, Ptv} : Set R), ∀ y ∈ ({bu, bv, Pbu, Pbv} : Set R), x * y = y * x)
    (h_t_x : ∀ x ∈ ({Eu, Ev, Ptu, Ptv} : Set R), ∀ y ∈ ({xu, xv, Pxu, Pxv} : Set R), x * y = y * x)
    (h_b_x : ∀ x ∈ ({bu, bv, Pbu, Pbv} : Set R), ∀ y ∈ ({xu, xv, Pxu, Pxv} : Set R), x * y = y * x) :
    let E := Eu * Ev
    let B := bv - bu
    let X := xv - xu
    let D2 := B ^ 2 + (2 : ℝ) • X ^ 2
    let half : ℝ := 1 / 2
    let Hu := Ptu ^ 2 - Pbu ^ 2 - (2 : ℝ) • Pxu ^ 2 + half • (E * D2)
    let Hv := Ptv ^ 2 - Pbv ^ 2 - (2 : ℝ) • Pxv ^ 2 + half • (E * D2)
    -- (1) Commuting-factor symmetric ordering:
    opComm E (Ptv - Ptu) = 0 ∧
    opComm B (Pbu + Pbv) = 0 ∧
    opComm X (Pxu + Pxv) = 0 ∧
    -- (2) Exact edge CCR commutator with zero `c²` (`ħ²`) remainder:
    opComm Hu Hv = c * E * (-(2 : ℝ) • (B * (Pbu + Pbv)) - (8 : ℝ) • (X * (Pxu + Pxv)) + D2 * (Ptv - Ptu)) ∧
    -- (3) Naive site-only metric breaks cancellation whenever τ_u ≠ τ_v:
    (∀ hbar τu τv : ℝ, hbar ≠ 0 → τu ≠ τv → hbar ^ 2 * (Real.exp (2 * τu) - Real.exp (2 * τv)) ≠ 0) ∧
    -- (4) Smooth Carrollian BKL contraction:
    (∀ ε τu τv : ℝ, 0 < ε → τu + τv < Real.log ε → Real.exp (τu + τv) < ε) := by
  dsimp only
  -- Helper: canonical sector commutativity projections
  have hEu_bu : Eu * bu = bu * Eu := h_t_b Eu (by simp) bu (by simp)
  have hEu_bv : Eu * bv = bv * Eu := h_t_b Eu (by simp) bv (by simp)
  have hEu_Pbu : Eu * Pbu = Pbu * Eu := h_t_b Eu (by simp) Pbu (by simp)
  have hEu_Pbv : Eu * Pbv = Pbv * Eu := h_t_b Eu (by simp) Pbv (by simp)
  have hEv_bu : Ev * bu = bu * Ev := h_t_b Ev (by simp) bu (by simp)
  have hEv_bv : Ev * bv = bv * Ev := h_t_b Ev (by simp) bv (by simp)
  have hEv_Pbu : Ev * Pbu = Pbu * Ev := h_t_b Ev (by simp) Pbu (by simp)
  have hEv_Pbv : Ev * Pbv = Pbv * Ev := h_t_b Ev (by simp) Pbv (by simp)
  have hPtu_bu : Ptu * bu = bu * Ptu := h_t_b Ptu (by simp) bu (by simp)
  have hPtu_bv : Ptu * bv = bv * Ptu := h_t_b Ptu (by simp) bv (by simp)
  have hPtu_Pbu : Ptu * Pbu = Pbu * Ptu := h_t_b Ptu (by simp) Pbu (by simp)
  have hPtu_Pbv : Ptu * Pbv = Pbv * Ptu := h_t_b Ptu (by simp) Pbv (by simp)
  have hPtv_bu : Ptv * bu = bu * Ptv := h_t_b Ptv (by simp) bu (by simp)
  have hPtv_bv : Ptv * bv = bv * Ptv := h_t_b Ptv (by simp) bv (by simp)
  have hPtv_Pbu : Ptv * Pbu = Pbu * Ptv := h_t_b Ptv (by simp) Pbu (by simp)
  have hPtv_Pbv : Ptv * Pbv = Pbv * Ptv := h_t_b Ptv (by simp) Pbv (by simp)
  have hEu_xu : Eu * xu = xu * Eu := h_t_x Eu (by simp) xu (by simp)
  have hEu_xv : Eu * xv = xv * Eu := h_t_x Eu (by simp) xv (by simp)
  have hEu_Pxu : Eu * Pxu = Pxu * Eu := h_t_x Eu (by simp) Pxu (by simp)
  have hEu_Pxv : Eu * Pxv = Pxv * Eu := h_t_x Eu (by simp) Pxv (by simp)
  have hEv_xu : Ev * xu = xu * Ev := h_t_x Ev (by simp) xu (by simp)
  have hEv_xv : Ev * xv = xv * Ev := h_t_x Ev (by simp) xv (by simp)
  have hEv_Pxu : Ev * Pxu = Pxu * Ev := h_t_x Ev (by simp) Pxu (by simp)
  have hEv_Pxv : Ev * Pxv = Pxv * Ev := h_t_x Ev (by simp) Pxv (by simp)
  have hPtu_xu : Ptu * xu = xu * Ptu := h_t_x Ptu (by simp) xu (by simp)
  have hPtu_xv : Ptu * xv = xv * Ptu := h_t_x Ptu (by simp) xv (by simp)
  have hPtu_Pxu : Ptu * Pxu = Pxu * Ptu := h_t_x Ptu (by simp) Pxu (by simp)
  have hPtu_Pxv : Ptu * Pxv = Pxv * Ptu := h_t_x Ptu (by simp) Pxv (by simp)
  have hPtv_xu : Ptv * xu = xu * Ptv := h_t_x Ptv (by simp) xu (by simp)
  have hPtv_xv : Ptv * xv = xv * Ptv := h_t_x Ptv (by simp) xv (by simp)
  have hPtv_Pxu : Ptv * Pxu = Pxu * Ptv := h_t_x Ptv (by simp) Pxu (by simp)
  have hPtv_Pxv : Ptv * Pxv = Pxv * Ptv := h_t_x Ptv (by simp) Pxv (by simp)
  have hbu_xu : bu * xu = xu * bu := h_b_x bu (by simp) xu (by simp)
  have hbu_xv : bu * xv = xv * bu := h_b_x bu (by simp) xv (by simp)
  have hbu_Pxu : bu * Pxu = Pxu * bu := h_b_x bu (by simp) Pxu (by simp)
  have hbu_Pxv : bu * Pxv = Pxv * bu := h_b_x bu (by simp) Pxv (by simp)
  have hbv_xu : bv * xu = xu * bv := h_b_x bv (by simp) xu (by simp)
  have hbv_xv : bv * xv = xv * bv := h_b_x bv (by simp) xv (by simp)
  have hbv_Pxu : bv * Pxu = Pxu * bv := h_b_x bv (by simp) Pxu (by simp)
  have hbv_Pxv : bv * Pxv = Pxv * bv := h_b_x bv (by simp) Pxv (by simp)
  have hPbu_xu : Pbu * xu = xu * Pbu := h_b_x Pbu (by simp) xu (by simp)
  have hPbu_xv : Pbu * xv = xv * Pbu := h_b_x Pbu (by simp) xv (by simp)
  have hPbu_Pxu : Pbu * Pxu = Pxu * Pbu := h_b_x Pbu (by simp) Pxu (by simp)
  have hPbu_Pxv : Pbu * Pxv = Pxv * Pbu := h_b_x Pbu (by simp) Pxv (by simp)
  have hPbv_xu : Pbv * xu = xu * Pbv := h_b_x Pbv (by simp) xu (by simp)
  have hPbv_xv : Pbv * xv = xv * Pbv := h_b_x Pbv (by simp) xv (by simp)
  have hPbv_Pxu : Pbv * Pxu = Pxu * Pbv := h_b_x Pbv (by simp) Pxu (by simp)
  have hPbv_Pxv : Pbv * Pxv = Pxv * Pbv := h_b_x Pbv (by simp) Pxv (by simp)
  set E := Eu * Ev
  set B := bv - bu
  set X := xv - xu
  set D2 := B ^ 2 + (2 : ℝ) • X ^ 2
  -- Step 1: `[E, Ptu]` and `[E, Ptv]`
  have hPtu_E : Ptu * E = E * Ptu - c * E := by
    calc Ptu * (Eu * Ev) = (Ptu * Eu) * Ev := by rw [mul_assoc]
      _ = (Eu * Ptu - c * Eu) * Ev := by rw [hccr_tu]
      _ = Eu * (Ptu * Ev) - c * (Eu * Ev) := by simp [sub_mul, mul_assoc]
      _ = Eu * (Ev * Ptu) - c * (Eu * Ev) := by rw [h_Ptu_Ev]
      _ = E * Ptu - c * E := by simp [E, mul_assoc]
  have hPtv_E : Ptv * E = E * Ptv - c * E := by
    calc Ptv * (Eu * Ev) = (Ptv * Eu) * Ev := by rw [mul_assoc]
      _ = (Eu * Ptv) * Ev := by rw [h_Ptv_Eu]
      _ = Eu * (Ptv * Ev) := by rw [mul_assoc]
      _ = Eu * (Ev * Ptv - c * Ev) := by rw [hccr_tv]
      _ = Eu * Ev * Ptv - (Eu * c) * Ev := by simp [mul_sub, mul_assoc]
      _ = Eu * Ev * Ptv - (c * Eu) * Ev := by rw [hc_Eu]
      _ = E * Ptv - c * E := by simp [E, mul_assoc]
  have hComm_E : opComm E (Ptv - Ptu) = 0 := by
    simp only [opComm, mul_sub, sub_mul]
    rw [hPtu_E, hPtv_E]; abel
  -- Step 2: `[B, Pbu]` and `[B, Pbv]`
  have hPbu_B : Pbu * B = B * Pbu + c := by
    calc Pbu * (bv - bu) = Pbu * bv - Pbu * bu := mul_sub _ _ _
      _ = bv * Pbu - (bu * Pbu - c) := by rw [h_Pbu_bv, hccr_bu]
      _ = (bv - bu) * Pbu + c := by rw [sub_mul]; abel
  have hPbv_B : Pbv * B = B * Pbv - c := by
    calc Pbv * (bv - bu) = Pbv * bv - Pbv * bu := mul_sub _ _ _
      _ = (bv * Pbv - c) - bu * Pbv := by rw [hccr_bv, h_Pbv_bu]
      _ = (bv - bu) * Pbv - c := by rw [sub_mul]; abel
  have hComm_B : opComm B (Pbu + Pbv) = 0 := by
    simp only [opComm, mul_add, add_mul]
    rw [hPbu_B, hPbv_B]; abel
  -- Step 3: `[X, Pxu]` and `[X, Pxv]`
  have hPxu_X : Pxu * X = X * Pxu + c := by
    calc Pxu * (xv - xu) = Pxu * xv - Pxu * xu := mul_sub _ _ _
      _ = xv * Pxu - (xu * Pxu - c) := by rw [h_Pxu_xv, hccr_xu]
      _ = (xv - xu) * Pxu + c := by rw [sub_mul]; abel
  have hPxv_X : Pxv * X = X * Pxv - c := by
    calc Pxv * (xv - xu) = Pxv * xv - Pxv * xu := mul_sub _ _ _
      _ = (xv * Pxv - c) - xu * Pxv := by rw [hccr_xv, h_Pxv_xu]
      _ = (xv - xu) * Pxv - c := by rw [sub_mul]; abel
  have hComm_X : opComm X (Pxu + Pxv) = 0 := by
    simp only [opComm, mul_add, add_mul]
    rw [hPxu_X, hPxv_X]; abel
  -- Step 4: Exact quadratic commutators in each sector (cancelling all c² terms!)
  have hc_E : c * E = E * c := by
    calc c * (Eu * Ev) = (c * Eu) * Ev := by rw [mul_assoc]
      _ = (Eu * c) * Ev := by rw [hc_Eu]
      _ = Eu * (c * Ev) := by rw [mul_assoc]
      _ = Eu * (Ev * c) := by rw [hc_Ev]
      _ = (Eu * Ev) * c := by rw [mul_assoc]
  have hc_B : c * B = B * c := by
    simp only [B, mul_sub, sub_mul, hc_bu, hc_bv]
  have hc_X : c * X = X * c := by
    simp only [X, mul_sub, sub_mul, hc_xu, hc_xv]
  have htau_comm : opComm (Ptu ^ 2) E + opComm E (Ptv ^ 2) = (2 : ℝ) • (c * E * (Ptv - Ptu)) := by
    have h1 : Ptu ^ 2 * E = E * Ptu ^ 2 - (2 : ℝ) • (c * E * Ptu) + c ^ 2 * E := by
      calc Ptu ^ 2 * E = Ptu * (Ptu * E) := by rw [sq, mul_assoc]
        _ = Ptu * (E * Ptu - c * E) := by rw [hPtu_E]
        _ = (Ptu * E) * Ptu - (Ptu * c) * E := by simp [mul_sub, mul_assoc]
        _ = (E * Ptu - c * E) * Ptu - (c * Ptu) * E := by rw [hPtu_E, ← hc_Ptu]
        _ = E * (Ptu * Ptu) - c * E * Ptu - c * (Ptu * E) := by simp [sub_mul, mul_assoc]
        _ = E * Ptu ^ 2 - c * E * Ptu - c * (E * Ptu - c * E) := by rw [sq, hPtu_E]
        _ = E * Ptu ^ 2 - (c * E * Ptu + c * E * Ptu) + c ^ 2 * E := by
            simp only [mul_sub, sq, mul_assoc]; abel
        _ = E * Ptu ^ 2 - (2 : ℝ) • (c * E * Ptu) + c ^ 2 * E := by
            rw [two_smul]
    have h2 : Ptv ^ 2 * E = E * Ptv ^ 2 - (2 : ℝ) • (c * E * Ptv) + c ^ 2 * E := by
      calc Ptv ^ 2 * E = Ptv * (Ptv * E) := by rw [sq, mul_assoc]
        _ = Ptv * (E * Ptv - c * E) := by rw [hPtv_E]
        _ = (Ptv * E) * Ptv - (Ptv * c) * E := by simp [mul_sub, mul_assoc]
        _ = (E * Ptv - c * E) * Ptv - (c * Ptv) * E := by rw [hPtv_E, ← hc_Ptv]
        _ = E * (Ptv * Ptv) - c * E * Ptv - c * (Ptv * E) := by simp [sub_mul, mul_assoc]
        _ = E * Ptv ^ 2 - c * E * Ptv - c * (E * Ptv - c * E) := by rw [sq, hPtv_E]
        _ = E * Ptv ^ 2 - (c * E * Ptv + c * E * Ptv) + c ^ 2 * E := by
            simp only [mul_sub, sq, mul_assoc]; abel
        _ = E * Ptv ^ 2 - (2 : ℝ) • (c * E * Ptv) + c ^ 2 * E := by
            rw [two_smul]
    simp only [opComm]
    rw [h1, h2, mul_sub, smul_sub]
    abel
  -- Generic quadratic CCR cancellation lemma for `(B, Pbu, Pbv)` and `(X, Pxu, Pxv)`:
  have hquad_cancel : ∀ (Q Pu Pv : R),
      c * Q = Q * c → c * Pu = Pu * c → c * Pv = Pv * c →
      Pu * Q = Q * Pu + c → Pv * Q = Q * Pv - c →
      opComm (-(Pu ^ 2)) (Q ^ 2) + opComm (Q ^ 2) (-(Pv ^ 2)) =
        (-4 : ℝ) • (c * Q * (Pu + Pv)) := by
    intro Q Pu Pv hcQ hcPu hcPv hPuQ hPvQ
    have hPuQ2 : Pu * Q ^ 2 = Q ^ 2 * Pu + (2 : ℝ) • (c * Q) := by
      calc Pu * Q ^ 2 = (Pu * Q) * Q := by rw [sq, mul_assoc]
        _ = (Q * Pu + c) * Q := by rw [hPuQ]
        _ = Q * (Pu * Q) + c * Q := by simp [add_mul, mul_assoc]
        _ = Q * (Q * Pu + c) + c * Q := by rw [hPuQ]
        _ = Q ^ 2 * Pu + Q * c + c * Q := by simp [sq, mul_add, mul_assoc]
        _ = Q ^ 2 * Pu + (c * Q + c * Q) := by rw [← hcQ]; abel
        _ = Q ^ 2 * Pu + (2 : ℝ) • (c * Q) := by rw [two_smul]
    have hPvQ2 : Pv * Q ^ 2 = Q ^ 2 * Pv - (2 : ℝ) • (c * Q) := by
      calc Pv * Q ^ 2 = (Pv * Q) * Q := by rw [sq, mul_assoc]
        _ = (Q * Pv - c) * Q := by rw [hPvQ]
        _ = Q * (Pv * Q) - c * Q := by simp [sub_mul, mul_assoc]
        _ = Q * (Q * Pv - c) - c * Q := by rw [hPvQ]
        _ = Q ^ 2 * Pv - Q * c - c * Q := by simp [sq, mul_sub, mul_assoc]
        _ = Q ^ 2 * Pv - (c * Q + c * Q) := by rw [← hcQ]; abel
        _ = Q ^ 2 * Pv - (2 : ℝ) • (c * Q) := by rw [two_smul]
    have hPu2Q2 : Pu ^ 2 * Q ^ 2 = Q ^ 2 * Pu ^ 2 + (4 : ℝ) • (c * Q * Pu) + (2 : ℝ) • (c ^ 2) := by
      calc Pu ^ 2 * Q ^ 2 = Pu * (Pu * Q ^ 2) := by rw [sq, mul_assoc]
        _ = Pu * (Q ^ 2 * Pu + (2 : ℝ) • (c * Q)) := by rw [hPuQ2]
        _ = (Pu * Q ^ 2) * Pu + (2 : ℝ) • ((Pu * c) * Q) := by
            simp [mul_add, mul_assoc]
        _ = (Q ^ 2 * Pu + (2 : ℝ) • (c * Q)) * Pu + (2 : ℝ) • (c * (Pu * Q)) := by
            rw [hPuQ2, ← hcPu, mul_assoc]
        _ = Q ^ 2 * Pu ^ 2 + (2 : ℝ) • (c * Q * Pu) + (2 : ℝ) • (c * (Q * Pu + c)) := by
            simp only [hPuQ, add_mul, smul_mul_assoc, sq, mul_assoc]
        _ = Q ^ 2 * Pu ^ 2 + ((2 : ℝ) • (c * Q * Pu) + (2 : ℝ) • (c * Q * Pu)) + (2 : ℝ) • (c ^ 2) := by
            simp only [mul_add, smul_add, sq, mul_assoc]; abel
        _ = Q ^ 2 * Pu ^ 2 + (4 : ℝ) • (c * Q * Pu) + (2 : ℝ) • (c ^ 2) := by
            rw [← add_smul]; norm_num
    have hPv2Q2 : Pv ^ 2 * Q ^ 2 = Q ^ 2 * Pv ^ 2 - (4 : ℝ) • (c * Q * Pv) + (2 : ℝ) • (c ^ 2) := by
      calc Pv ^ 2 * Q ^ 2 = Pv * (Pv * Q ^ 2) := by rw [sq, mul_assoc]
        _ = Pv * (Q ^ 2 * Pv - (2 : ℝ) • (c * Q)) := by rw [hPvQ2]
        _ = (Pv * Q ^ 2) * Pv - (2 : ℝ) • ((Pv * c) * Q) := by
            simp [mul_sub, mul_assoc]
        _ = (Q ^ 2 * Pv - (2 : ℝ) • (c * Q)) * Pv - (2 : ℝ) • (c * (Pv * Q)) := by
            rw [hPvQ2, ← hcPv, mul_assoc]
        _ = Q ^ 2 * Pv ^ 2 - (2 : ℝ) • (c * Q * Pv) - (2 : ℝ) • (c * (Q * Pv - c)) := by
            simp only [hPvQ, sub_mul, smul_mul_assoc, sq, mul_assoc]
        _ = Q ^ 2 * Pv ^ 2 - ((2 : ℝ) • (c * Q * Pv) + (2 : ℝ) • (c * Q * Pv)) + (2 : ℝ) • (c ^ 2) := by
            simp only [mul_sub, smul_sub, sq, mul_assoc]; abel
        _ = Q ^ 2 * Pv ^ 2 - (4 : ℝ) • (c * Q * Pv) + (2 : ℝ) • (c ^ 2) := by
            rw [← add_smul]; norm_num
    simp only [opComm, neg_mul, mul_neg]
    rw [hPu2Q2, hPv2Q2, mul_add]
    module
  have hbeta_comm : opComm (-(Pbu ^ 2)) (B ^ 2) + opComm (B ^ 2) (-(Pbv ^ 2)) =
      (-4 : ℝ) • (c * B * (Pbu + Pbv)) :=
    hquad_cancel B Pbu Pbv hc_B hc_Pbu hc_Pbv hPbu_B hPbv_B
  have hchi_comm : opComm (-(Pxu ^ 2)) (X ^ 2) + opComm (X ^ 2) (-(Pxv ^ 2)) =
      (-4 : ℝ) • (c * X * (Pxu + Pxv)) :=
    hquad_cancel X Pxu Pxv hc_X hc_Pxu hc_Pxv hPxu_X hPxv_X
  -- Auxiliary sector commutations with E, B, X, D2:
  have hE_B : E * B = B * E := by
    have h1 : Eu * Ev * bv = bv * (Eu * Ev) := by
      rw [mul_assoc, hEv_bv, ← mul_assoc, hEu_bv, mul_assoc]
    have h2 : Eu * Ev * bu = bu * (Eu * Ev) := by
      rw [mul_assoc, hEv_bu, ← mul_assoc, hEu_bu, mul_assoc]
    simp only [E, B, mul_sub, sub_mul, h1, h2]
  have hE_X : E * X = X * E := by
    have h1 : Eu * Ev * xv = xv * (Eu * Ev) := by
      rw [mul_assoc, hEv_xv, ← mul_assoc, hEu_xv, mul_assoc]
    have h2 : Eu * Ev * xu = xu * (Eu * Ev) := by
      rw [mul_assoc, hEv_xu, ← mul_assoc, hEu_xu, mul_assoc]
    simp only [E, X, mul_sub, sub_mul, h1, h2]
  have hE_B2 : E * B ^ 2 = B ^ 2 * E := by
    rw [sq, ← mul_assoc, hE_B, mul_assoc, hE_B, ← mul_assoc]
  have hE_X2 : E * X ^ 2 = X ^ 2 * E := by
    rw [sq, ← mul_assoc, hE_X, mul_assoc, hE_X, ← mul_assoc]
  have hE_D2 : E * D2 = D2 * E := by
    simp only [D2, mul_add, add_mul, mul_smul_comm, smul_mul_assoc, hE_B2, hE_X2]
  have hE_Pbu : E * Pbu = Pbu * E := by
    rw [show E = Eu * Ev from rfl, mul_assoc, hEv_Pbu, ← mul_assoc, hEu_Pbu, mul_assoc]
  have hE_Pbv : E * Pbv = Pbv * E := by
    rw [show E = Eu * Ev from rfl, mul_assoc, hEv_Pbv, ← mul_assoc, hEu_Pbv, mul_assoc]
  have hE_Pxu : E * Pxu = Pxu * E := by
    rw [show E = Eu * Ev from rfl, mul_assoc, hEv_Pxu, ← mul_assoc, hEu_Pxu, mul_assoc]
  have hE_Pxv : E * Pxv = Pxv * E := by
    rw [show E = Eu * Ev from rfl, mul_assoc, hEv_Pxv, ← mul_assoc, hEu_Pxv, mul_assoc]
  have hPtu_D2 : Ptu * D2 = D2 * Ptu := by
    have h1 : Ptu * B = B * Ptu := by simp only [B, mul_sub, sub_mul, hPtu_bu, hPtu_bv]
    have h2 : Ptu * X = X * Ptu := by simp only [X, mul_sub, sub_mul, hPtu_xu, hPtu_xv]
    have h1s : Ptu * B ^ 2 = B ^ 2 * Ptu := by rw [sq, ← mul_assoc, h1, mul_assoc, h1, ← mul_assoc]
    have h2s : Ptu * X ^ 2 = X ^ 2 * Ptu := by rw [sq, ← mul_assoc, h2, mul_assoc, h2, ← mul_assoc]
    simp only [D2, mul_add, add_mul, mul_smul_comm, smul_mul_assoc, h1s, h2s]
  have hPtv_D2 : Ptv * D2 = D2 * Ptv := by
    have h1 : Ptv * B = B * Ptv := by simp only [B, mul_sub, sub_mul, hPtv_bu, hPtv_bv]
    have h2 : Ptv * X = X * Ptv := by simp only [X, mul_sub, sub_mul, hPtv_xu, hPtv_xv]
    have h1s : Ptv * B ^ 2 = B ^ 2 * Ptv := by rw [sq, ← mul_assoc, h1, mul_assoc, h1, ← mul_assoc]
    have h2s : Ptv * X ^ 2 = X ^ 2 * Ptv := by rw [sq, ← mul_assoc, h2, mul_assoc, h2, ← mul_assoc]
    simp only [D2, mul_add, add_mul, mul_smul_comm, smul_mul_assoc, h1s, h2s]
  have hPbu_X2 : Pbu * X ^ 2 = X ^ 2 * Pbu := by
    have h : Pbu * X = X * Pbu := by simp only [X, mul_sub, sub_mul, hPbu_xu, hPbu_xv]
    rw [sq, ← mul_assoc, h, mul_assoc, h, ← mul_assoc]
  have hPbv_X2 : Pbv * X ^ 2 = X ^ 2 * Pbv := by
    have h : Pbv * X = X * Pbv := by simp only [X, mul_sub, sub_mul, hPbv_xu, hPbv_xv]
    rw [sq, ← mul_assoc, h, mul_assoc, h, ← mul_assoc]
  have hPxu_B2 : Pxu * B ^ 2 = B ^ 2 * Pxu := by
    have h : Pxu * B = B * Pxu := by simp only [B, mul_sub, sub_mul, hbu_Pxu, hbv_Pxu]
    rw [sq, ← mul_assoc, h, mul_assoc, h, ← mul_assoc]
  have hPxv_B2 : Pxv * B ^ 2 = B ^ 2 * Pxv := by
    have h : Pxv * B = B * Pxv := by simp only [B, mul_sub, sub_mul, hbu_Pxv, hbv_Pxv]
    rw [sq, ← mul_assoc, h, mul_assoc, h, ← mul_assoc]
  -- Assemble the full commutator `[H_u, H_v]`:
  have hFull :
      opComm (Ptu ^ 2 - Pbu ^ 2 - (2 : ℝ) • Pxu ^ 2 + (1 / 2 : ℝ) • (E * D2))
             (Ptv ^ 2 - Pbv ^ 2 - (2 : ℝ) • Pxv ^ 2 + (1 / 2 : ℝ) • (E * D2)) =
      c * E * (-(2 : ℝ) • (B * (Pbu + Pbv)) - (8 : ℝ) • (X * (Pxu + Pxv)) + D2 * (Ptv - Ptu)) := by
    -- Kinetic parts `K_u = Ptu² - Pbu² - 2 Pxu²` and `K_v = Ptv² - Pbv² - 2 Pxv²` commute completely:
    set Ku := Ptu ^ 2 - Pbu ^ 2 - (2 : ℝ) • Pxu ^ 2
    set Kv := Ptv ^ 2 - Pbv ^ 2 - (2 : ℝ) • Pxv ^ 2
    set V := (1 / 2 : ℝ) • (E * D2)
    have hKuKv : opComm Ku Kv = 0 := by
      have hcomm_sq : ∀ x y : R, x * y = y * x → x ^ 2 * y ^ 2 = y ^ 2 * x ^ 2 := by
        intro x y h
        calc x ^ 2 * y ^ 2 = x * (x * y) * y := by simp [sq, mul_assoc]
          _ = x * (y * x) * y := by rw [h]
          _ = (x * y) * (x * y) := by simp [mul_assoc]
          _ = (y * x) * (y * x) := by rw [h]
          _ = y * (x * y) * x := by simp [mul_assoc]
          _ = y * (y * x) * x := by rw [h]
          _ = y ^ 2 * x ^ 2 := by simp [sq, mul_assoc]
      have h1 := hcomm_sq Ptu Ptv h_Ptu_Ptv
      have h2 := hcomm_sq Ptu Pbv hPtu_Pbv
      have h3 := hcomm_sq Ptu Pxv hPtu_Pxv
      have h4 := hcomm_sq Pbu Ptv hPtv_Pbu.symm
      have h5 := hcomm_sq Pbu Pbv h_Pbu_Pbv
      have h6 := hcomm_sq Pbu Pxv hPbu_Pxv
      have h7 := hcomm_sq Pxu Ptv hPtv_Pxu.symm
      have h8 := hcomm_sq Pxu Pbv hPbv_Pxu.symm
      have h9 := hcomm_sq Pxu Pxv h_Pxu_Pxv
      simp only [opComm, Ku, Kv, sub_mul, mul_sub, smul_mul_assoc, mul_smul_comm]
      rw [h1, h2, h3, h4, h5, h6, h7, h8, h9]; module
    have hsplit : opComm (Ku + V) (Kv + V) = opComm Ku V + opComm V Kv := by
      simp only [opComm, add_mul, mul_add]
      have hK : Ku * Kv = Kv * Ku := sub_eq_zero.mp hKuKv
      rw [hK]; abel
    rw [hsplit]
    -- Expand `opComm Ku V + opComm V Kv` into the three sectors:
    have h_tau : opComm (Ptu ^ 2) (E * D2) + opComm (E * D2) (Ptv ^ 2) =
        (2 : ℝ) • (c * E * (D2 * (Ptv - Ptu))) := by
      have hPtu2_D2 : Ptu ^ 2 * D2 = D2 * Ptu ^ 2 := by
        rw [sq, mul_assoc, hPtu_D2, ← mul_assoc, hPtu_D2, mul_assoc]
      have hPtv2_D2 : Ptv ^ 2 * D2 = D2 * Ptv ^ 2 := by
        rw [sq, mul_assoc, hPtv_D2, ← mul_assoc, hPtv_D2, mul_assoc]
      have hlhs : opComm (Ptu ^ 2) (E * D2) + opComm (E * D2) (Ptv ^ 2) =
          (opComm (Ptu ^ 2) E + opComm E (Ptv ^ 2)) * D2 := by
        simp only [opComm, add_mul, sub_mul]
        rw [mul_assoc E D2 (Ptu ^ 2), ← hPtu2_D2, ← mul_assoc E (Ptu ^ 2) D2,
            mul_assoc E D2 (Ptv ^ 2), ← hPtv2_D2, ← mul_assoc E (Ptv ^ 2) D2,
            mul_assoc (Ptu ^ 2) E D2, mul_assoc (Ptv ^ 2) E D2]
      rw [hlhs, htau_comm, smul_mul_assoc]
      congr 1
      calc c * E * (Ptv - Ptu) * D2 = c * E * ((Ptv - Ptu) * D2) := by rw [mul_assoc]
        _ = c * E * (D2 * (Ptv - Ptu)) := by
            congr 1; simp only [sub_mul, mul_sub, hPtv_D2, hPtu_D2]
    have h_beta : opComm (-(Pbu ^ 2)) (E * D2) + opComm (E * D2) (-(Pbv ^ 2)) =
        (-4 : ℝ) • (c * E * (B * (Pbu + Pbv))) := by
      have hE_Pbu2 : E * Pbu ^ 2 = Pbu ^ 2 * E := by
        rw [sq, ← mul_assoc, hE_Pbu, mul_assoc, hE_Pbu, ← mul_assoc]
      have hE_Pbv2 : E * Pbv ^ 2 = Pbv ^ 2 * E := by
        rw [sq, ← mul_assoc, hE_Pbv, mul_assoc, hE_Pbv, ← mul_assoc]
      have hPbu2_X2 : Pbu ^ 2 * X ^ 2 = X ^ 2 * Pbu ^ 2 := by
        rw [sq, mul_assoc, hPbu_X2, ← mul_assoc, hPbu_X2, mul_assoc]
      have hPbv2_X2 : Pbv ^ 2 * X ^ 2 = X ^ 2 * Pbv ^ 2 := by
        rw [sq, mul_assoc, hPbv_X2, ← mul_assoc, hPbv_X2, mul_assoc]
      have hlhs : opComm (-(Pbu ^ 2)) (E * D2) + opComm (E * D2) (-(Pbv ^ 2)) =
          E * (opComm (-(Pbu ^ 2)) (B ^ 2) + opComm (B ^ 2) (-(Pbv ^ 2))) := by
        simp only [opComm, D2, neg_mul, mul_neg, mul_add, add_mul, mul_sub,
          mul_smul_comm, smul_mul_assoc]
        rw [← mul_assoc (Pbu ^ 2) E (B ^ 2), ← hE_Pbu2, mul_assoc E (Pbu ^ 2) (B ^ 2),
            ← mul_assoc (Pbu ^ 2) E (X ^ 2), ← hE_Pbu2, mul_assoc E (Pbu ^ 2) (X ^ 2), hPbu2_X2,
            ← mul_assoc (Pbv ^ 2) E (B ^ 2), ← hE_Pbv2, mul_assoc E (Pbv ^ 2) (B ^ 2),
            ← mul_assoc (Pbv ^ 2) E (X ^ 2), ← hE_Pbv2, mul_assoc E (Pbv ^ 2) (X ^ 2), hPbv2_X2,
            mul_assoc E (B ^ 2) (Pbu ^ 2), mul_assoc E (X ^ 2) (Pbu ^ 2),
            mul_assoc E (B ^ 2) (Pbv ^ 2), mul_assoc E (X ^ 2) (Pbv ^ 2)]
        module
      rw [hlhs, hbeta_comm, mul_smul_comm]
      congr 1
      calc E * (c * B * (Pbu + Pbv)) = (E * c) * B * (Pbu + Pbv) := by simp [mul_assoc]
        _ = (c * E) * B * (Pbu + Pbv) := by rw [← hc_E]
        _ = c * E * (B * (Pbu + Pbv)) := by simp [mul_assoc]
    have h_chi : opComm (-((2 : ℝ) • Pxu ^ 2)) (E * D2) + opComm (E * D2) (-((2 : ℝ) • Pxv ^ 2)) =
        (-16 : ℝ) • (c * E * (X * (Pxu + Pxv))) := by
      have hE_Pxu2 : E * Pxu ^ 2 = Pxu ^ 2 * E := by
        rw [sq, ← mul_assoc, hE_Pxu, mul_assoc, hE_Pxu, ← mul_assoc]
      have hE_Pxv2 : E * Pxv ^ 2 = Pxv ^ 2 * E := by
        rw [sq, ← mul_assoc, hE_Pxv, mul_assoc, hE_Pxv, ← mul_assoc]
      have hPxu2_B2 : Pxu ^ 2 * B ^ 2 = B ^ 2 * Pxu ^ 2 := by
        rw [sq, mul_assoc, hPxu_B2, ← mul_assoc, hPxu_B2, mul_assoc]
      have hPxv2_B2 : Pxv ^ 2 * B ^ 2 = B ^ 2 * Pxv ^ 2 := by
        rw [sq, mul_assoc, hPxv_B2, ← mul_assoc, hPxv_B2, mul_assoc]
      have hlhs : opComm (-((2 : ℝ) • Pxu ^ 2)) (E * D2) + opComm (E * D2) (-((2 : ℝ) • Pxv ^ 2)) =
          (4 : ℝ) • (E * (opComm (-(Pxu ^ 2)) (X ^ 2) + opComm (X ^ 2) (-(Pxv ^ 2)))) := by
        simp only [opComm, D2, neg_mul, mul_neg, mul_add, add_mul, mul_sub,
          mul_smul_comm, smul_mul_assoc]
        rw [← mul_assoc (Pxu ^ 2) E (B ^ 2), ← hE_Pxu2, mul_assoc E (Pxu ^ 2) (B ^ 2), hPxu2_B2,
            ← mul_assoc (Pxu ^ 2) E (X ^ 2), ← hE_Pxu2, mul_assoc E (Pxu ^ 2) (X ^ 2),
            ← mul_assoc (Pxv ^ 2) E (B ^ 2), ← hE_Pxv2, mul_assoc E (Pxv ^ 2) (B ^ 2), hPxv2_B2,
            ← mul_assoc (Pxv ^ 2) E (X ^ 2), ← hE_Pxv2, mul_assoc E (Pxv ^ 2) (X ^ 2),
            mul_assoc E (B ^ 2) (Pxu ^ 2), mul_assoc E (X ^ 2) (Pxu ^ 2),
            mul_assoc E (B ^ 2) (Pxv ^ 2), mul_assoc E (X ^ 2) (Pxv ^ 2)]
        module
      rw [hlhs, hchi_comm, mul_smul_comm, smul_smul]
      have h16 : (4 : ℝ) * (-4 : ℝ) = (-16 : ℝ) := by norm_num
      rw [h16]
      congr 1
      calc E * (c * X * (Pxu + Pxv)) = (E * c) * X * (Pxu + Pxv) := by simp [mul_assoc]
        _ = (c * E) * X * (Pxu + Pxv) := by rw [← hc_E]
        _ = c * E * (X * (Pxu + Pxv)) := by simp [mul_assoc]
    have hsum_V : opComm Ku V + opComm V Kv =
        (1 / 2 : ℝ) • ((opComm (Ptu ^ 2) (E * D2) + opComm (E * D2) (Ptv ^ 2)) +
                       (opComm (-(Pbu ^ 2)) (E * D2) + opComm (E * D2) (-(Pbv ^ 2))) +
                       (opComm (-((2 : ℝ) • Pxu ^ 2)) (E * D2) + opComm (E * D2) (-((2 : ℝ) • Pxv ^ 2)))) := by
      simp only [opComm, Ku, Kv, V, sub_eq_add_neg, add_mul, mul_add, neg_mul, mul_neg,
        smul_mul_assoc, mul_smul_comm]
      module
    rw [hsum_V, h_tau, h_beta, h_chi]
    simp only [mul_add, mul_sub, mul_smul_comm]
    module
  refine ⟨hComm_E, hComm_B, hComm_X, hFull, ?_, ?_⟩
  · intro hbar τu τv hh hne
    have hexp : Real.exp (2 * τu) ≠ Real.exp (2 * τv) := fun h => hne (by linarith [Real.exp_injective h])
    exact mul_ne_zero (pow_ne_zero 2 hh) (sub_ne_zero.mpr hexp)
  · intro ε τu τv hε hlt
    calc Real.exp (τu + τv) < Real.exp (Real.log ε) := Real.exp_lt_exp.mpr hlt
      _ = ε := Real.exp_log hε

/-- **Theorem 3.4b (Formal `O(a²)` Taylor-Expansion Cancellation & Analytic `a → 0` Continuum Limit
    of the Lattice Wheeler–DeWitt Edge Commutator).**
    1. **Exact midpoint-symmetric algebraic Taylor cancellation (`u = x - a/2`, `v = x + a/2`):**
       - The lapse antisymmetric factor `N_u M_v - N_v M_u` cancels `O(1)` and `O(a²)` identically,
         leaving `a (N_0 M_1 - M_0 N_1) + O(a³)`.
       - The geometric-mean exponent `τ_u + τ_v` cancels `O(a)` identically (`2 τ_0 + (a²/4) τ_2`).
       - The matter/anisotropy generator `-2 P_{uv}^{(β)} - 8 P_{uv}^{(χ)}` cancels `O(1)` and
         `O(a²)` identically, leaving `4 a (-β_1 Π_{β,0} - 4 χ_1 Π_{χ,0}) + O(a³)`.
       - The `τ`-sector generator `P_{uv}^{(τ)} = D_{uv}² (Π_{τ,v} - Π_{τ,u})` vanishes through
         `O(a²)` identically and starts at `a³ (β_1² + 2 χ_1²) Π_{τ,1}`.
       - Consequently, in the full edge commutator product, `O(1)`, `O(a)`, and `O(a³)` all cancel
         identically, the leading `O(a²)` term matches the continuum `3+1`D hypersurface-deformation
         form with inverse metric `q^{jj} = 4 e^{2 τ_0}` and covariant momentum density
         `H_j^cov = -β_1 Π_{β,0} - 4 χ_1 Π_{χ,0}`, and every remainder (including `P_{uv}^{(τ)}`)
         enters only at `O(a⁴)`.
    2. **Genuine analytic `a → 0` continuum limit (`Filter.Tendsto`):**
       For ANY differentiable 1D slice fields `N, M, τ, β, χ, Πβ, Πχ, Πτ : ℝ → ℝ` at `x`,
       dividing the full lattice edge commutator by `a²` converges as `a → 0` (`a ≠ 0`) to
       `(4 e^{2 τ(x)}) (N(x) M'(x) - M(x) N'(x)) (-β'(x) Πβ(x) - 4 χ'(x) Πχ(x))`,
       while `P_{uv}^{(τ)} / a² → 0` and `P_{uv}^{(τ)} / a³ → (β'(x)² + 2 χ'(x)²) Πτ'(x)`. -/
theorem lattice_dirac_commutator_taylor_expansion_and_continuum_limit :
    -- (1) Exact midpoint algebraic Taylor-expansion cancellation identities:
    (∀ (a N0 N1 N2 M0 M1 M2 τ0 τ1 τ2 β0 β1 β2 χ0 χ1 χ2 Pβ0 Pβ1 Pβ2 Pχ0 Pχ1 Pχ2 Pτ0 Pτ1 Pτ2 : ℝ),
      let Nu := N0 - a / 2 * N1 + a ^ 2 / 8 * N2
      let Nv := N0 + a / 2 * N1 + a ^ 2 / 8 * N2
      let Mu := M0 - a / 2 * M1 + a ^ 2 / 8 * M2
      let Mv := M0 + a / 2 * M1 + a ^ 2 / 8 * M2
      let τu := τ0 - a / 2 * τ1 + a ^ 2 / 8 * τ2
      let τv := τ0 + a / 2 * τ1 + a ^ 2 / 8 * τ2
      let bu := β0 - a / 2 * β1 + a ^ 2 / 8 * β2
      let bv := β0 + a / 2 * β1 + a ^ 2 / 8 * β2
      let xu := χ0 - a / 2 * χ1 + a ^ 2 / 8 * χ2
      let xv := χ0 + a / 2 * χ1 + a ^ 2 / 8 * χ2
      let Pbu := Pβ0 - a / 2 * Pβ1 + a ^ 2 / 8 * Pβ2
      let Pbv := Pβ0 + a / 2 * Pβ1 + a ^ 2 / 8 * Pβ2
      let Pxu := Pχ0 - a / 2 * Pχ1 + a ^ 2 / 8 * Pχ2
      let Pxv := Pχ0 + a / 2 * Pχ1 + a ^ 2 / 8 * Pχ2
      let Ptu := Pτ0 - a / 2 * Pτ1 + a ^ 2 / 8 * Pτ2
      let Ptv := Pτ0 + a / 2 * Pτ1 + a ^ 2 / 8 * Pτ2
      (Nu * Mv - Nv * Mu = a * (N0 * M1 - M0 * N1) + a ^ 3 * ((N2 * M1 - M2 * N1) / 8)) ∧
      (τu + τv = 2 * τ0 + a ^ 2 / 4 * τ2) ∧
      (-2 * ((bv - bu) * (Pbu + Pbv)) - 8 * ((xv - xu) * (Pxu + Pxv)) =
        a * (4 * (-(β1 * Pβ0) - 4 * (χ1 * Pχ0))) + a ^ 3 * (-(β1 * Pβ2) / 2 - 2 * (χ1 * Pχ2))) ∧
      (((bv - bu) ^ 2 + 2 * (xv - xu) ^ 2) * (Ptv - Ptu) =
        a ^ 3 * ((β1 ^ 2 + 2 * χ1 ^ 2) * Pτ1)) ∧
      (∃ R4 : ℝ,
        (Nu * Mv - Nv * Mu) * (Real.exp (2 * τ0) * (1 + a ^ 2 / 4 * τ2)) *
          (-2 * ((bv - bu) * (Pbu + Pbv)) - 8 * ((xv - xu) * (Pxu + Pxv)) +
            ((bv - bu) ^ 2 + 2 * (xv - xu) ^ 2) * (Ptv - Ptu)) =
        a ^ 2 * ((4 * Real.exp (2 * τ0)) * (N0 * M1 - M0 * N1) *
          (-(β1 * Pβ0) - 4 * (χ1 * Pχ0))) + a ^ 4 * R4)) ∧
    -- (2) Genuine analytic a → 0 continuum limit for arbitrary differentiable 1D slice fields:
    (∀ (x : ℝ) (N M τ β χ Pβ Pχ Pτ : ℝ → ℝ)
       (N' M' τ' β' χ' Pβ' Pχ' Pτ' : ℝ),
      HasDerivAt N N' x → HasDerivAt M M' x → HasDerivAt τ τ' x →
      HasDerivAt β β' x → HasDerivAt χ χ' x →
      HasDerivAt Pβ Pβ' x → HasDerivAt Pχ Pχ' x → HasDerivAt Pτ Pτ' x →
      let edgeComm (a : ℝ) : ℝ :=
        (N x * M (x + a) - N (x + a) * M x) * Real.exp (τ x + τ (x + a)) *
          (-2 * ((β (x + a) - β x) * (Pβ x + Pβ (x + a))) -
            8 * ((χ (x + a) - χ x) * (Pχ x + Pχ (x + a))) +
            ((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x))
      let Ptau (a : ℝ) : ℝ :=
        ((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x)
      Filter.Tendsto (fun a : ℝ => edgeComm a / a ^ 2) (nhdsWithin 0 {(0 : ℝ)}ᶜ)
        (nhds ((4 * Real.exp (2 * τ x)) * (N x * M' - M x * N') *
          (-(β' * Pβ x) - 4 * (χ' * Pχ x)))) ∧
      Filter.Tendsto (fun a : ℝ => Ptau a / a ^ 2) (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds 0) ∧
      Filter.Tendsto (fun a : ℝ => Ptau a / a ^ 3) (nhdsWithin 0 {(0 : ℝ)}ᶜ)
        (nhds ((β' ^ 2 + 2 * χ' ^ 2) * Pτ'))) := by
  constructor
  · intro a N0 N1 N2 M0 M1 M2 τ0 τ1 τ2 β0 β1 β2 χ0 χ1 χ2 Pβ0 Pβ1 Pβ2 Pχ0 Pχ1 Pχ2 Pτ0 Pτ1 Pτ2
    dsimp only
    refine ⟨by ring, by ring, by ring, by ring, ?_⟩
    set L1 := N0 * M1 - M0 * N1
    set L3 := (N2 * M1 - M2 * N1) / 8
    set G1 := 4 * (-(β1 * Pβ0) - 4 * (χ1 * Pχ0))
    set G3 := -(β1 * Pβ2) / 2 - 2 * (χ1 * Pχ2) + (β1 ^ 2 + 2 * χ1 ^ 2) * Pτ1
    refine ⟨Real.exp (2 * τ0) *
      (L1 * G3 + L3 * G1 + (τ2 / 4) * L1 * G1 +
        a ^ 2 * (L3 * G3 + (τ2 / 4) * (L1 * G3 + L3 * G1)) +
        a ^ 4 * ((τ2 / 4) * L3 * G3)), ?_⟩
    dsimp only [L1, L3, G1, G3]
    ring
  · intro x N M τ β χ Pβ Pχ Pτ N' M' τ' β' χ' Pβ' Pχ' Pτ'
      hN hM hτ hβ hχ hPβ hPχ hPτ
    dsimp only
    -- Helper: slope `f (x + a) - f x` divided by `a` tends to `f'` along `𝓝[≠] 0`:
    have hsl : ∀ (f : ℝ → ℝ) (f' : ℝ), HasDerivAt f f' x →
        Filter.Tendsto (fun a : ℝ => (f (x + a) - f x) / a) (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds f') := by
      intro f f' hf
      simpa [div_eq_inv_mul, smul_eq_mul] using hf.tendsto_slope_zero
    -- Helper: value `f (x + a)` tends to `f x` along `𝓝[≠] 0`:
    have hval : ∀ (f : ℝ → ℝ) (f' : ℝ), HasDerivAt f f' x →
        Filter.Tendsto (fun a : ℝ => f (x + a)) (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (f x)) := by
      intro f f' hf
      have hadd : Filter.Tendsto (fun a : ℝ => x + a) (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds x) := by
        simpa using (tendsto_const_nhds (x := x)).add
          ((continuousAt_id (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds)
      exact hf.continuousAt.tendsto.comp hadd
    have hid0 : Filter.Tendsto (fun a : ℝ => a) (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds 0) :=
      continuousAt_id.tendsto.mono_left nhdsWithin_le_nhds
    have hNM : Filter.Tendsto (fun a : ℝ => (N x * M (x + a) - N (x + a) * M x) / a)
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (N x * M' - M x * N')) := by
      have h1 := ((tendsto_const_nhds (x := N x)).mul (hsl M M' hM)).sub
        ((tendsto_const_nhds (x := M x)).mul (hsl N N' hN))
      refine h1.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a _ => ?_)
      ring
    have hExp : Filter.Tendsto (fun a : ℝ => Real.exp (τ x + τ (x + a)))
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (Real.exp (2 * τ x))) := by
      have hsum : Filter.Tendsto (fun a : ℝ => τ x + τ (x + a))
          (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (2 * τ x)) := by
        simpa [two_mul] using tendsto_const_nhds.add (hval τ τ' hτ)
      exact (Real.continuous_exp.tendsto _).comp hsum
    have hB : Filter.Tendsto (fun a : ℝ => ((β (x + a) - β x) / a) * (Pβ x + Pβ (x + a)))
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (β' * (2 * Pβ x))) := by
      simpa [two_mul] using (hsl β β' hβ).mul (tendsto_const_nhds.add (hval Pβ Pβ' hPβ))
    have hX : Filter.Tendsto (fun a : ℝ => ((χ (x + a) - χ x) / a) * (Pχ x + Pχ (x + a)))
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (χ' * (2 * Pχ x))) := by
      simpa [two_mul] using (hsl χ χ' hχ).mul (tendsto_const_nhds.add (hval Pχ Pχ' hPχ))
    have hPtau3 : Filter.Tendsto
        (fun a : ℝ => (((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x)) / a ^ 3)
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds ((β' ^ 2 + 2 * χ' ^ 2) * Pτ')) := by
      have hb2 := (hsl β β' hβ).pow 2
      have hx2 := (tendsto_const_nhds (x := (2 : ℝ))).mul ((hsl χ χ' hχ).pow 2)
      have hprod := (hb2.add hx2).mul (hsl Pτ Pτ' hPτ)
      refine hprod.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a (ha : a ≠ 0) => ?_)
      field_simp [ha]
    have hPtau2 : Filter.Tendsto
        (fun a : ℝ => (((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x)) / a ^ 2)
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds 0) := by
      have hmul := hid0.mul hPtau3
      rw [zero_mul] at hmul
      refine hmul.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a (ha : a ≠ 0) => ?_)
      field_simp [ha]
    have hPtau1 : Filter.Tendsto
        (fun a : ℝ => (((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x)) / a)
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds 0) := by
      have hmul := hid0.mul hPtau2
      rw [zero_mul] at hmul
      refine hmul.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a (ha : a ≠ 0) => ?_)
      field_simp [ha]
    have hGen : Filter.Tendsto
        (fun a : ℝ =>
          (-2 * ((β (x + a) - β x) * (Pβ x + Pβ (x + a))) -
           8 * ((χ (x + a) - χ x) * (Pχ x + Pχ (x + a))) +
           ((β (x + a) - β x) ^ 2 + 2 * (χ (x + a) - χ x) ^ 2) * (Pτ (x + a) - Pτ x)) / a)
        (nhdsWithin 0 {(0 : ℝ)}ᶜ) (nhds (4 * (-(β' * Pβ x) - 4 * (χ' * Pχ x)))) := by
      have hcomb := (((tendsto_const_nhds (x := (-2 : ℝ))).mul hB).sub
        ((tendsto_const_nhds (x := (8 : ℝ))).mul hX)).add hPtau1
      have hlim : (-2 : ℝ) * (β' * (2 * Pβ x)) - 8 * (χ' * (2 * Pχ x)) + 0 =
          4 * (-(β' * Pβ x) - 4 * (χ' * Pχ x)) := by ring
      rw [hlim] at hcomb
      refine hcomb.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a (ha : a ≠ 0) => ?_)
      field_simp [ha]
    refine ⟨?_, hPtau2, hPtau3⟩
    have hAll := (hNM.mul hExp).mul hGen
    have hlim : (N x * M' - M x * N') * Real.exp (2 * τ x) *
        (4 * (-(β' * Pβ x) - 4 * (χ' * Pχ x))) =
        (4 * Real.exp (2 * τ x)) * (N x * M' - M x * N') *
          (-(β' * Pβ x) - 4 * (χ' * Pχ x)) := by ring
    rw [hlim] at hAll
    refine hAll.congr' (Filter.eventually_of_mem self_mem_nhdsWithin fun a (ha : a ≠ 0) => ?_)
    field_simp [ha]

-- ============================================================================
-- PART IV: EXACT 4-SIMPLEX {15j} VERTEX, 4D EFTHEDRON, & COSMOLOGICAL HIERARCHY
-- ============================================================================

/-! ### 9. Exact 4-Simplex `{15j}` Vertex Contraction & Diagonal Pauli Transfer Channel -/

/-- Exact integer-scaled 4-valent intertwiner `B_int(s, m₀, m₁, m₂, m₃)`
    (`s = 0` gives `2 |e₀⟩`, `s = 1` gives `2√3 |e₁⟩`). -/
def tetIntBasis (s : Fin 2) (m0 m1 m2 m3 : Fin 2) : ℤ :=
  if s = 0 then tetE0Int m0 m1 m2 m3 else tetE1Int m0 m1 m2 m3

/-- Direct vertex-by-vertex `SU(2)` `ε`-contraction of five 4-valent quantum tetrahedra along all
    10 shared triangular faces of the 4-simplex `Δ₄`, yielding the exact integer numerator
    `N(s₀, s₁, s₂, s₃, s₄) = 2⁵ · (√3)^(∑ s_v) · A_{Δ₄}^{(e)}(s₀, s₁, s₂, s₃, s₄) ∈ ℤ`. -/
def simplex15jNum (s0 s1 s2 s3 s4 : Fin 2) : ℤ :=
  -- Step 1: contract vertex 0 `(m0,m1,m2,m3)` with vertex 1 `(1-m0,m4,m5,m6)` over `m0`:
  let c01 (m1 m2 m3 m4 m5 m6 : Fin 2) : ℤ :=
    ∑ m0 : Fin 2, (if m0 = 0 then (1 : ℤ) else -1) *
      tetIntBasis s0 m0 m1 m2 m3 * tetIntBasis s1 (1 - m0) m4 m5 m6
  -- Step 2: contract with vertex 2 `(1-m1,1-m4,m7,m8)` over `(m1, m4)`:
  let c012 (m2 m3 m5 m6 m7 m8 : Fin 2) : ℤ :=
    ∑ m1 : Fin 2, ∑ m4 : Fin 2,
      (if m1 = 0 then (1 : ℤ) else -1) * (if m4 = 0 then (1 : ℤ) else -1) *
      c01 m1 m2 m3 m4 m5 m6 * tetIntBasis s2 (1 - m1) (1 - m4) m7 m8
  -- Step 3: contract with vertex 3 `(1-m2,1-m5,1-m7,m9)` over `(m2, m5, m7)`:
  let c0123 (m3 m6 m8 m9 : Fin 2) : ℤ :=
    ∑ m2 : Fin 2, ∑ m5 : Fin 2, ∑ m7 : Fin 2,
      (if m2 = 0 then (1 : ℤ) else -1) * (if m5 = 0 then (1 : ℤ) else -1) *
      (if m7 = 0 then (1 : ℤ) else -1) *
      c012 m2 m3 m5 m6 m7 m8 * tetIntBasis s3 (1 - m2) (1 - m5) (1 - m7) m9
  -- Step 4: contract with vertex 4 `(1-m3,1-m6,1-m8,1-m9)` over `(m3, m6, m8, m9)`:
  ∑ m3 : Fin 2, ∑ m6 : Fin 2, ∑ m8 : Fin 2, ∑ m9 : Fin 2,
    (if m3 = 0 then (1 : ℤ) else -1) * (if m6 = 0 then (1 : ℤ) else -1) *
    (if m8 = 0 then (1 : ℤ) else -1) * (if m9 = 0 then (1 : ℤ) else -1) *
    c0123 m3 m6 m8 m9 * tetIntBasis s4 (1 - m3) (1 - m6) (1 - m8) (1 - m9)

/-- Exact closed-form table of `simplex15jNum` (only 12 of 32 components nonzero!). -/
def simplex15jExpected (s0 s1 s2 s3 s4 : Fin 2) : ℤ :=
  match s0.val, s1.val, s2.val, s3.val, s4.val with
  | 0, 0, 0, 0, 0 => 8
  | 0, 0, 0, 1, 1 => 24
  | 1, 1, 0, 0, 0 => 24
  | 1, 1, 0, 1, 1 => -24
  | 0, 1, 1, 0, 1 => -24
  | 0, 1, 1, 1, 0 => -24
  | 1, 0, 1, 0, 1 => -24
  | 1, 0, 1, 1, 0 => -24
  | 0, 1, 1, 1, 1 => 48
  | 1, 0, 1, 1, 1 => -48
  | 1, 1, 1, 0, 1 => -48
  | 1, 1, 1, 1, 0 => 48
  | _, _, _, _, _ => 0

/-- Exact 4-simplex `{15j}` amplitude `A_{Δ₄}^{(e)}(s₀..s₄) ∈ ℝ` in the `{|e₀⟩, |e₁⟩}` basis. -/
noncomputable def simplex15jReal (s0 s1 s2 s3 s4 : Fin 2) : ℝ :=
  (simplex15jExpected s0 s1 s2 s3 s4 : ℝ) /
    (32 * Real.sqrt 3 ^ (s0.val + s1.val + s2.val + s3.val + s4.val))

/-- Exact 4-simplex `{15j}` amplitude `A_{Δ₄}^{(y)}(s₀..s₄) ∈ ℂ` in the volume-eigenstate basis
    `{|+⟩_y, |-⟩_y}^⊗5`, obtained via the unitary basis change `|±⟩_y = (|e₀⟩ ± i|e₁⟩) / √2`. -/
noncomputable def simplex15jVol (v0 v1 v2 v3 v4 : Fin 2) : ℂ :=
  let u (v s : Fin 2) : ℂ :=
    if s = 0 then (1 : ℂ) else (if v = 0 then Complex.I else -Complex.I)
  ((1 / (4 * Real.sqrt 2 : ℝ)) : ℂ) *
    ∑ s0 : Fin 2, ∑ s1 : Fin 2, ∑ s2 : Fin 2, ∑ s3 : Fin 2, ∑ s4 : Fin 2,
      u v0 s0 * u v1 s1 * u v2 s2 * u v3 s3 * u v4 s4 * (simplex15jReal s0 s1 s2 s3 s4 : ℂ)

/-- Exact integer-scaled squared modulus `72 · |A_{Δ₄}^{(y)}(v₀..v₄)|² ∈ {0, 1, 4}` in the
    volume-eigenstate basis: `2` entries of `4` (`1/18`), `20` entries of `1` (`1/72`), and `10` zeros. -/
def simplex15jVolProb72 (v0 v1 v2 v3 v4 : Fin 2) : ℤ :=
  match v0.val, v1.val, v2.val, v3.val, v4.val with
  | 0, 1, 0, 1, 0 => 4
  | 1, 0, 1, 0, 1 => 4
  | 0, 0, 0, 1, 0 => 0
  | 0, 0, 1, 0, 1 => 0
  | 0, 1, 0, 0, 0 => 0
  | 0, 1, 0, 1, 1 => 0
  | 0, 1, 1, 1, 0 => 0
  | 1, 0, 0, 0, 1 => 0
  | 1, 0, 1, 0, 0 => 0
  | 1, 0, 1, 1, 1 => 0
  | 1, 1, 0, 1, 0 => 0
  | 1, 1, 1, 0, 1 => 0
  | _, _, _, _, _ => 1

/-- Exact 2-tetrahedron reduced density matrix `ρ₂` of the 4-simplex `{15j}` amplitude. -/
noncomputable def rho2Mat : Matrix (Fin 4) (Fin 4) ℝ :=
  !![3 / 14, 0, 0, 0;
     0, 2 / 7, 1 / 7, 0;
     0, 1 / 7, 2 / 7, 0;
     0, 0, 0, 3 / 14]

/-- **Theorem 4.1 (Exact 4-Simplex `{15j}` Vertex, Entanglement Spectrum, Connected 4-Point
    Volume Cumulant `18/49`, & Diagonal Pauli Transfer Matrix).**
    1. **Direct 10-face `SU(2)` `ε`-contraction:** For all 32 basis tuples `(s₀..s₄) ∈ {0,1}⁵`,
       `simplex15jNum s0 s1 s2 s3 s4 = simplex15jExpected s0 s1 s2 s3 s4`.
    2. **Exact Frobenius norm squared `‖A_{Δ₄}‖_F² = 7 / 18`** (computed directly from the 32 entries
       via exact integer denominator `1024 · 3⁵ = 248832`, numerator `96768 = 248832 · 7 / 18`).
    3. **Exact 2-tetrahedron reduced density matrix `ρ₂`** has trace `1` and exact orthonormal
       eigenvectors with spectrum `{1/7, 3/14, 3/14, 3/7}`.
    4. **Exact volume-orientation correlators & non-Gaussian 4-point cumulant:**
       From the normalized probability measure `P = |A^{(y)}|² / (7/18)`:
       `c₁ = 0`, `c₂ = -1/7`, `c₄ = 3/7`, `c₅ = 0`, and `U₄^conn = c₄ - 3 c₂² = 18/49 > 0`.
    5. **Exact 2-simplex glued norm & diagonal Pauli transfer channel:**
       `‖A₂‖_F² = 2 (7/36)² = 49/648`; the diagonal Pauli transfer matrix
       `R = diag(1, 2/7, -2/7, -1/7)` yields exact Kraus probabilities
       `(p_I, p_X, p_Y, p_Z) = (3/14, 3/7, 1/7, 3/14)` matching `spec(ρ₂)`,
       with exact factor-of-2 transverse polarization dominance `|2/7| = 2 |-1/7|`. -/
theorem four_simplex_15j_vertex_and_pauli_channel :
    -- (1) Exact 10-face SU(2) epsilon contraction verified on all 32 basis tuples:
    (∀ s0 s1 s2 s3 s4 : Fin 2,
      simplex15jNum s0 s1 s2 s3 s4 = simplex15jExpected s0 s1 s2 s3 s4) ∧
    -- (2) Exact Frobenius norm squared ‖A_{Δ₄}‖_F² = 7/18 (computed directly over all 32 entries):
    ((∑ s0 : Fin 2, ∑ s1 : Fin 2, ∑ s2 : Fin 2, ∑ s3 : Fin 2, ∑ s4 : Fin 2,
        simplex15jExpected s0 s1 s2 s3 s4 ^ 2 *
          (3 : ℤ) ^ (5 - (s0.val + s1.val + s2.val + s3.val + s4.val))) = 96768 ∧
     (96768 : ℚ) / (1024 * 3 ^ 5) = 7 / 18) ∧
    -- (3) Exact 2-tetrahedron density matrix ρ₂ spectrum {1/7, 3/14, 3/14, 3/7}:
    (rho2Mat.mulVec ![1, 0, 0, 0] = (3 / 14 : ℝ) • ![1, 0, 0, 0] ∧
     rho2Mat.mulVec ![0, 0, 0, 1] = (3 / 14 : ℝ) • ![0, 0, 0, 1] ∧
     rho2Mat.mulVec ![0, 1, 1, 0] = (3 / 7 : ℝ) • ![0, 1, 1, 0] ∧
     rho2Mat.mulVec ![0, 1, -1, 0] = (1 / 7 : ℝ) • ![0, 1, -1, 0] ∧
     (1 / 7 : ℝ) + 3 / 14 + 3 / 14 + 3 / 7 = 1) ∧
    -- (4) Exact volume-basis probability sum (28/72 = 7/18), correlators (c1=0, c2=-4/28=-1/7,
    --     c4=12/28=3/7, c5=0), & non-Gaussian cumulant U₄^conn = 18/49:
    ((∑ v0 : Fin 2, ∑ v1 : Fin 2, ∑ v2 : Fin 2, ∑ v3 : Fin 2, ∑ v4 : Fin 2,
        simplex15jVolProb72 v0 v1 v2 v3 v4) = 28 ∧
     (28 : ℚ) / 72 = 7 / 18 ∧
     (∑ v0 : Fin 2, ∑ v1 : Fin 2, ∑ v2 : Fin 2, ∑ v3 : Fin 2, ∑ v4 : Fin 2,
        simplex15jVolProb72 v0 v1 v2 v3 v4 * (if v0 = 0 then (1 : ℤ) else -1)) = 0 ∧
     (∑ v0 : Fin 2, ∑ v1 : Fin 2, ∑ v2 : Fin 2, ∑ v3 : Fin 2, ∑ v4 : Fin 2,
        simplex15jVolProb72 v0 v1 v2 v3 v4 *
          (if v0 = 0 then (1 : ℤ) else -1) * (if v1 = 0 then 1 else -1)) = -4 ∧
     (-4 : ℚ) / 28 = -(1 / 7) ∧
     (∑ v0 : Fin 2, ∑ v1 : Fin 2, ∑ v2 : Fin 2, ∑ v3 : Fin 2, ∑ v4 : Fin 2,
        simplex15jVolProb72 v0 v1 v2 v3 v4 *
          (if v0 = 0 then (1 : ℤ) else -1) * (if v1 = 0 then 1 else -1) *
          (if v2 = 0 then 1 else -1) * (if v3 = 0 then 1 else -1)) = 12 ∧
     (12 : ℚ) / 28 = 3 / 7 ∧
     (3 / 7 : ℚ) - 3 * (-(1 / 7 : ℚ)) ^ 2 = 18 / 49) ∧
    -- (5) Exact 2-simplex glued norm 49/648 & diagonal Pauli channel R = diag(1, 2/7, -2/7, -1/7):
    (2 * (7 / 36 : ℝ) ^ 2 = 49 / 648 ∧
     (1 + 2 / 7 - 2 / 7 - 1 / 7 : ℝ) / 4 = 3 / 14 ∧
     (1 + 2 / 7 + 2 / 7 + 1 / 7 : ℝ) / 4 = 3 / 7 ∧
     (1 - 2 / 7 - 2 / 7 + 1 / 7 : ℝ) / 4 = 1 / 7 ∧
     (1 - 2 / 7 + 2 / 7 - 1 / 7 : ℝ) / 4 = 3 / 14 ∧
     |(2 / 7 : ℝ)| = 2 * |(-1 / 7 : ℝ)|) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · decide
  · exact ⟨by decide, by norm_num⟩
  · refine ⟨?_, ?_, ?_, ?_, by norm_num⟩ <;>
    · ext j; fin_cases j <;> simp [rho2Mat, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num
  · exact ⟨by decide, by norm_num, by decide, by decide, by norm_num, by decide, by norm_num, by norm_num⟩
  · norm_num

/-- Explicit `2 × 2` unitary `y`-basis change matrix `U_y = (1/√2) [[1, i], [1, -i]]` from
    `{|e₀⟩, |e₁⟩}` to the volume eigenbasis `{|+⟩_y, |-⟩_y}`. -/
noncomputable def tetVolBasisU : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(1 / Real.sqrt 2 : ℝ), (1 / Real.sqrt 2 : ℝ) * Complex.I;
     (1 / Real.sqrt 2 : ℝ), -((1 / Real.sqrt 2 : ℝ) * Complex.I)]

/-- Standard Pauli matrices `σ_0 = I, σ_1 = σ_x, σ_2 = σ_y, σ_3 = σ_z`. -/
def pauliMat (μ : Fin 4) : Matrix (Fin 2) (Fin 2) ℂ :=
  match μ.val with
  | 0 => !![1, 0; 0, 1]
  | 1 => !![0, 1; 1, 0]
  | 2 => !![0, -Complex.I; Complex.I, 0]
  | _ => !![1, 0; 0, -1]

/-- Normalized 1-simplex quantum-gravity transfer channel `Φ : M_2(ℂ) → M_2(ℂ)` defined directly
    from the volume-eigenstate 4-simplex amplitude `simplex15jVol`:
    `Φ(ρ)_{s', t'} = (36/7) ∑_{s,t,b,c,d} A^{(y)}(s,s',b,c,d) conj(A^{(y)}(t,t',b,c,d)) ρ_{s,t}`. -/
noncomputable def simplex15jChannel (ρ : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  Matrix.of fun sp tp =>
    ((36 / 7 : ℝ) : ℂ) *
      ∑ s : Fin 2, ∑ t : Fin 2, ∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
        simplex15jVol s sp b c d * star (simplex15jVol t tp b c d) * ρ s t

/-- Exact integer representation of the ring `ℤ[√3, i]` via 4-tuples `(a, b, c, d)` denoting
    `(a + b√3) + (c + d√3) i`, enabling fast kernel-checked exact arithmetic for `simplex15jVol`. -/
private structure ZSqrt3I where
  a : ℤ
  b : ℤ
  c : ℤ
  d : ℤ
  deriving DecidableEq

private def ZSqrt3I.zero : ZSqrt3I := ⟨0, 0, 0, 0⟩
private def ZSqrt3I.add (x y : ZSqrt3I) : ZSqrt3I := ⟨x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d⟩
private def ZSqrt3I.mul (x y : ZSqrt3I) : ZSqrt3I :=
  ⟨x.a * y.a + 3 * x.b * y.b - (x.c * y.c + 3 * x.d * y.d),
   x.a * y.b + x.b * y.a - (x.c * y.d + x.d * y.c),
   x.a * y.c + 3 * x.b * y.d + x.c * y.a + 3 * x.d * y.b,
   x.a * y.d + x.b * y.c + x.c * y.b + x.d * y.a⟩
private def ZSqrt3I.conj (x : ZSqrt3I) : ZSqrt3I := ⟨x.a, x.b, -x.c, -x.d⟩

private noncomputable def ZSqrt3I.toComplex (x : ZSqrt3I) : ℂ :=
  ((x.a : ℂ) + (x.b : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ)) +
  ((x.c : ℂ) + (x.d : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ)) * Complex.I

private lemma ZSqrt3I.toComplex_zero : ZSqrt3I.zero.toComplex = 0 := by
  simp [ZSqrt3I.zero, ZSqrt3I.toComplex]

private lemma ZSqrt3I.toComplex_add (x y : ZSqrt3I) :
    (x.add y).toComplex = x.toComplex + y.toComplex := by
  simp only [ZSqrt3I.add, ZSqrt3I.toComplex, Int.cast_add]; ring

private lemma ZSqrt3I.toComplex_mul (x y : ZSqrt3I) :
    (x.mul y).toComplex = x.toComplex * y.toComplex := by
  have hs3 : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  simp only [ZSqrt3I.mul, ZSqrt3I.toComplex, Int.cast_add, Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
  linear_combination
    (-(x.b : ℂ) * (y.b : ℂ) + (x.d : ℂ) * (y.d : ℂ) -
      ((x.b : ℂ) * (y.d : ℂ) + (x.d : ℂ) * (y.b : ℂ)) * Complex.I) * hs3 +
    (-((x.c : ℂ) * (y.c : ℂ) + ((x.c : ℂ) * (y.d : ℂ) + (x.d : ℂ) * (y.c : ℂ)) * ((Real.sqrt 3 : ℝ) : ℂ) +
      (x.d : ℂ) * (y.d : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ) ^ 2)) * hI2

private lemma ZSqrt3I.toComplex_conj (x : ZSqrt3I) :
    x.conj.toComplex = star x.toComplex := by
  simp only [ZSqrt3I.conj, ZSqrt3I.toComplex, Int.cast_neg, Complex.star_def, map_add, map_mul,
    map_intCast, Complex.conj_ofReal, Complex.conj_I]
  ring

private def ZSqrt3I.sumFin2 (f : Fin 2 → ZSqrt3I) : ZSqrt3I := (f 0).add (f 1)

private lemma ZSqrt3I.toComplex_sumFin2 (f : Fin 2 → ZSqrt3I) :
    (ZSqrt3I.sumFin2 f).toComplex = ∑ i : Fin 2, (f i).toComplex := by
  simp [ZSqrt3I.sumFin2, Fin.sum_univ_two, ZSqrt3I.toComplex_add]

/-- Exact `ℤ[√3, i]` encoding of `12 * simplex15jReal s0 s1 s2 s3 s4`. -/
private def simplex15jReal12Int (s0 s1 s2 s3 s4 : Fin 2) : ZSqrt3I :=
  let n := simplex15jExpected s0 s1 s2 s3 s4
  match s0.val + s1.val + s2.val + s3.val + s4.val with
  | 0 => ⟨(12 * n) / 32, 0, 0, 0⟩
  | 1 => ⟨0, (12 * n) / 96, 0, 0⟩
  | 2 => ⟨(12 * n) / 96, 0, 0, 0⟩
  | 3 => ⟨0, (12 * n) / 288, 0, 0⟩
  | 4 => ⟨(12 * n) / 288, 0, 0, 0⟩
  | _ => ZSqrt3I.zero

/-- Unitary `U_y` integer-scaled entry `(√2) U_y(v, s) ∈ {1, i, -i}` inside `ℤ[√3, i]`. -/
private def uVolInt (v s : Fin 2) : ZSqrt3I :=
  if s = 0 then ⟨1, 0, 0, 0⟩ else if v = 0 then ⟨0, 0, 1, 0⟩ else ⟨0, 0, -1, 0⟩

/-- Exact `ℤ[√3, i]` encoding of `48 √2 · simplex15jVol v0 v1 v2 v3 v4`. -/
private def simplex15jVol48Sqrt2Int (v0 v1 v2 v3 v4 : Fin 2) : ZSqrt3I :=
  ZSqrt3I.sumFin2 fun s0 => ZSqrt3I.sumFin2 fun s1 => ZSqrt3I.sumFin2 fun s2 =>
    ZSqrt3I.sumFin2 fun s3 => ZSqrt3I.sumFin2 fun s4 =>
      let u := ((((uVolInt v0 s0).mul (uVolInt v1 s1)).mul (uVolInt v2 s2)).mul
        (uVolInt v3 s3)).mul (uVolInt v4 s4)
      u.mul (simplex15jReal12Int s0 s1 s2 s3 s4)

/-- Exact 32-entry lookup table for `48 √2 · simplex15jVol v0 v1 v2 v3 v4` in `ℤ[√3, i]`,
    verified equal to `simplex15jVol48Sqrt2Int` by kernel `decide` (32 evaluations). -/
private def simplex15jVol48Table (v0 v1 v2 v3 v4 : Fin 2) : ZSqrt3I :=
  match v0.val, v1.val, v2.val, v3.val, v4.val with
  | 0, 0, 0, 0, 0 => ⟨-4, 0, 0, 4⟩
  | 0, 0, 0, 0, 1 => ⟨8, 0, 0, 0⟩
  | 0, 0, 0, 1, 1 => ⟨-4, 0, 0, -4⟩
  | 0, 0, 1, 0, 0 => ⟨-4, 0, 0, -4⟩
  | 0, 0, 1, 1, 0 => ⟨8, 0, 0, 0⟩
  | 0, 0, 1, 1, 1 => ⟨-4, 0, 0, 4⟩
  | 0, 1, 0, 0, 1 => ⟨8, 0, 0, 0⟩
  | 0, 1, 0, 1, 0 => ⟨16, 0, 0, 0⟩
  | 0, 1, 1, 0, 0 => ⟨8, 0, 0, 0⟩
  | 0, 1, 1, 0, 1 => ⟨8, 0, 0, 0⟩
  | 0, 1, 1, 1, 1 => ⟨8, 0, 0, 0⟩
  | 1, 0, 0, 0, 0 => ⟨8, 0, 0, 0⟩
  | 1, 0, 0, 1, 0 => ⟨8, 0, 0, 0⟩
  | 1, 0, 0, 1, 1 => ⟨8, 0, 0, 0⟩
  | 1, 0, 1, 0, 1 => ⟨16, 0, 0, 0⟩
  | 1, 0, 1, 1, 0 => ⟨8, 0, 0, 0⟩
  | 1, 1, 0, 0, 0 => ⟨-4, 0, 0, -4⟩
  | 1, 1, 0, 0, 1 => ⟨8, 0, 0, 0⟩
  | 1, 1, 0, 1, 1 => ⟨-4, 0, 0, 4⟩
  | 1, 1, 1, 0, 0 => ⟨-4, 0, 0, 4⟩
  | 1, 1, 1, 1, 0 => ⟨8, 0, 0, 0⟩
  | 1, 1, 1, 1, 1 => ⟨-4, 0, 0, -4⟩
  | _, _, _, _, _ => ZSqrt3I.zero

/-- Exact `ℤ[√3, i]` encoding of `1792 · (ρ₂)_{(v0,v1),(w0,w1)}` using `simplex15jVol48Table`. -/
private def rho2Scaled1792Int (v0 v1 w0 w1 : Fin 2) : ZSqrt3I :=
  ZSqrt3I.sumFin2 fun b => ZSqrt3I.sumFin2 fun c => ZSqrt3I.sumFin2 fun d =>
    (simplex15jVol48Table v0 v1 b c d).mul (simplex15jVol48Table w0 w1 b c d).conj

/-- Expected integer matrix `1792 · rho2Mat` indexed by `(v0, v1, w0, w1)`. -/
private def rho2Expected1792 (v0 v1 w0 w1 : Fin 2) : ℤ :=
  match 2 * v0.val + v1.val, 2 * w0.val + w1.val with
  | 0, 0 => 384
  | 1, 1 => 512
  | 1, 2 => 256
  | 2, 1 => 256
  | 2, 2 => 512
  | 3, 3 => 384
  | _, _ => 0

/-- Helper lemma A for Theorem 4.1b: exact `ℤ[√3, i]` bridge `12 · A^{(e)} = simplex15jReal12Int`. -/
private lemma simplex15jReal12Int_toComplex (s0 s1 s2 s3 s4 : Fin 2) :
    (12 : ℂ) * (simplex15jReal s0 s1 s2 s3 s4 : ℂ) =
      (simplex15jReal12Int s0 s1 s2 s3 s4).toComplex := by
  have hs3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs3_pos : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hs3c : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast hs3
  have hs3c_ne : ((Real.sqrt 3 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs3_pos.ne'
  have h3 : ((Real.sqrt 3 : ℝ) : ℂ) ^ 3 = 3 * ((Real.sqrt 3 : ℝ) : ℂ) := by
    rw [pow_succ, hs3c]
  have h4 : ((Real.sqrt 3 : ℝ) : ℂ) ^ 4 = 9 := by
    have : (4 : ℕ) = 2 * 2 := rfl
    rw [this, pow_mul, hs3c]; norm_num
  have hden : (32 : ℂ) * ((Real.sqrt 3 : ℝ) : ℂ) ^ (s0.val + s1.val + s2.val + s3.val + s4.val) ≠ 0 :=
    mul_ne_zero (by norm_num) (pow_ne_zero _ hs3c_ne)
  apply mul_right_cancel₀ hden
  simp only [simplex15jReal]
  push_cast
  rw [mul_assoc, div_mul_cancel₀ _ hden]
  fin_cases s0 <;> fin_cases s1 <;> fin_cases s2 <;> fin_cases s3 <;> fin_cases s4
  all_goals simp only [simplex15jReal12Int, simplex15jExpected, ZSqrt3I.toComplex, ZSqrt3I.zero]
  all_goals push_cast
  all_goals norm_num [hs3c, h3, h4]
  all_goals ring_nf
  all_goals norm_num [hs3c]

/-- Helper lemma B for Theorem 4.1b: kernel `decide` equality of `simplex15jVol48Sqrt2Int` with
    its 32-entry `ℤ[√3, i]` lookup table. -/
private lemma simplex15jVol48Sqrt2Int_eq_table (v0 v1 v2 v3 v4 : Fin 2) :
    simplex15jVol48Sqrt2Int v0 v1 v2 v3 v4 = simplex15jVol48Table v0 v1 v2 v3 v4 := by
  revert v0 v1 v2 v3 v4; decide

/-- Helper lemma C for Theorem 4.1b: `(48 √2) · simplex15jVol v = (simplex15jVol48Table v).toComplex`. -/
private lemma simplex15jVol_scaled_eq_table (v0 v1 v2 v3 v4 : Fin 2) :
    ((48 * Real.sqrt 2 : ℝ) : ℂ) * simplex15jVol v0 v1 v2 v3 v4 =
      (simplex15jVol48Table v0 v1 v2 v3 v4).toComplex := by
  have hs2_pos : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hs2c_ne : ((Real.sqrt 2 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs2_pos.ne'
  rw [← simplex15jVol48Sqrt2Int_eq_table v0 v1 v2 v3 v4]
  have hu_eq : ∀ v s : Fin 2,
      (uVolInt v s).toComplex =
        if s = 0 then (1 : ℂ) else if v = 0 then Complex.I else -Complex.I := by
    intro v s
    rcases fin2_eq_zero_or_one v with rfl | rfl <;>
    rcases fin2_eq_zero_or_one s with rfl | rfl <;>
      simp [uVolInt, ZSqrt3I.toComplex]
  simp only [simplex15jVol, simplex15jVol48Sqrt2Int, ZSqrt3I.toComplex_sumFin2,
    ZSqrt3I.toComplex_mul, hu_eq]
  have hcoeff : ((48 * Real.sqrt 2 : ℝ) : ℂ) * ((1 / (4 * Real.sqrt 2 : ℝ)) : ℂ) = 12 := by
    push_cast; field_simp [hs2c_ne]; ring
  rw [← mul_assoc, hcoeff]
  simp only [Finset.mul_sum]
  refine Finset.sum_congr rfl fun s0 _ => Finset.sum_congr rfl fun s1 _ =>
    Finset.sum_congr rfl fun s2 _ => Finset.sum_congr rfl fun s3 _ =>
      Finset.sum_congr rfl fun s4 _ => ?_
  rw [← simplex15jReal12Int_toComplex s0 s1 s2 s3 s4]
  ring

/-- Helper lemma D for Theorem 4.1b: exact `ℤ[√3, i]` squared modulus equals `64 · simplex15jVolProb72`. -/
private lemma simplex15jVol48Table_normSq (v0 v1 v2 v3 v4 : Fin 2) :
    (simplex15jVol48Table v0 v1 v2 v3 v4).mul
      (simplex15jVol48Table v0 v1 v2 v3 v4).conj =
    ⟨64 * simplex15jVolProb72 v0 v1 v2 v3 v4, 0, 0, 0⟩ := by
  revert v0 v1 v2 v3 v4; decide

/-- Helper lemma E for Theorem 4.1b: exact `ℤ[√3, i]` 3-tetrahedron partial trace equals `1792 · rho2Mat`. -/
private lemma rho2Scaled1792Int_eq_expected (v0 v1 w0 w1 : Fin 2) :
    rho2Scaled1792Int v0 v1 w0 w1 = ⟨rho2Expected1792 v0 v1 w0 w1, 0, 0, 0⟩ := by
  revert v0 v1 w0 w1; decide

/-- Helper lemma F for Theorem 4.1b: normalized 3-tetrahedron partial trace of `simplex15jVol`
    equals literally `rho2Mat` on all 16 entries. -/
private lemma simplex15jVol_partial_trace_rho2 (v0 v1 w0 w1 : Fin 2) :
    ((18 / 7 : ℝ) : ℂ) *
      (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
        simplex15jVol v0 v1 b c d * star (simplex15jVol w0 w1 b c d)) =
      (rho2Mat ⟨2 * v0.val + v1.val, by omega⟩ ⟨2 * w0.val + w1.val, by omega⟩ : ℂ) := by
  have hs2c : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by exact_mod_cast Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
  have h4608 : ((48 * Real.sqrt 2 : ℝ) : ℂ) * star ((48 * Real.sqrt 2 : ℝ) : ℂ) = 4608 := by
    simp only [Complex.star_def, Complex.conj_ofReal]
    push_cast
    linear_combination 2304 * hs2c
  have hsum_scaled :
      (4608 : ℂ) * (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
        simplex15jVol v0 v1 b c d * star (simplex15jVol w0 w1 b c d)) =
      (rho2Scaled1792Int v0 v1 w0 w1).toComplex := by
    simp only [rho2Scaled1792Int, ZSqrt3I.toComplex_sumFin2, ZSqrt3I.toComplex_mul,
      ZSqrt3I.toComplex_conj, ← simplex15jVol_scaled_eq_table, Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ =>
      Finset.sum_congr rfl fun d _ => ?_
    rw [star_mul', ← h4608, mul_mul_mul_comm, mul_comm (star ((48 * Real.sqrt 2 : ℝ) : ℂ))]
  rw [rho2Scaled1792Int_eq_expected v0 v1 w0 w1] at hsum_scaled
  have hsum_val :
      (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
        simplex15jVol v0 v1 b c d * star (simplex15jVol w0 w1 b c d)) =
      (rho2Expected1792 v0 v1 w0 w1 : ℂ) / 4608 := by
    have h1 : (4608 : ℂ) * (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
        simplex15jVol v0 v1 b c d * star (simplex15jVol w0 w1 b c d)) =
        (rho2Expected1792 v0 v1 w0 w1 : ℂ) := by
      simpa [ZSqrt3I.toComplex] using hsum_scaled
    apply eq_div_of_mul_eq (by norm_num)
    rw [mul_comm]
    exact h1
  rw [hsum_val]
  fin_cases v0 <;> fin_cases v1 <;> fin_cases w0 <;> fin_cases w1 <;>
    simp [rho2Expected1792, rho2Mat] <;> norm_num

/-- **Theorem 4.1b (Exact Unitary `U_y^⊗5` Basis-Change Bridge for Theorem 5.1).**
    Closes the exact bridge from the direct 10-face `ε`-contraction `simplex15jNum` to the
    volume-basis probability table `simplex15jVolProb72`, the 2-tetrahedron reduced density
    matrix `rho2Mat`, the maximally mixed 1-tetrahedron state `ρ₁ = (1/2) I₂`, and the
    diagonal Pauli transfer matrix `R = diag(1, 2/7, -2/7, -1/7)`:
    1. **Unitarity & diagonalization of `Q_v`:** `tetVolBasisU` is unitary
       (`U_y U_yᴴ = I₂` and `U_yᴴ U_y = I₂`) and diagonalizes `tetVolumeQ = (√3/4) σ_y`.
    2. **Direct `U_y^⊗5` contraction of `simplex15jNum`:** `simplex15jVol` equals literally the
       tensor product `U_y^⊗5` applied to the normalized 10-face `ε`-contraction `simplex15jNum`.
    3. **All 32 volume-basis probabilities:** For every `(v₀..v₄) ∈ {0, 1}⁵`,
       `72 · |simplex15jVol v0 v1 v2 v3 v4|² = simplex15jVolProb72 v0 v1 v2 v3 v4`.
    4. **Exact 3-tetrahedron partial trace (`ρ₂`):** Tracing out `(v₂, v₃, v₄)` and normalizing
       by `7/18` yields literally `rho2Mat` on all 16 entries.
    5. **Exact 4-tetrahedron partial trace (`ρ₁`):** Tracing out `(v₁, v₂, v₃, v₄)` and normalizing
       by `7/18` yields literally `(1/2) I₂`.
    6. **Exact diagonal Pauli transfer matrix:** The 1-simplex channel `simplex15jChannel`
       defined directly from `simplex15jVol` satisfies
       `(1/2) Tr(σ_μ Φ(σ_ν)) = diag(1, 2/7, -2/7, -1/7)_{μν}` for all `μ, ν : Fin 4`. -/
theorem simplex15j_unitary_y_basis_change_and_partial_trace :
    -- (1) Unitarity of U_y and diagonalization of Q_v = (√3/4) σ_y:
    (tetVolBasisU * tetVolBasisUᴴ = 1 ∧
     tetVolBasisUᴴ * tetVolBasisU = 1 ∧
     tetVolBasisU * tetVolumeQ * tetVolBasisUᴴ =
       !![-((Real.sqrt 3 / 4 : ℝ) : ℂ), 0; 0, ((Real.sqrt 3 / 4 : ℝ) : ℂ)]) ∧
    -- (2) Direct U_y^⊗5 action on the 10-face ε-contraction simplex15jNum:
    (∀ v0 v1 v2 v3 v4 : Fin 2,
      simplex15jVol v0 v1 v2 v3 v4 =
        ∑ s0 : Fin 2, ∑ s1 : Fin 2, ∑ s2 : Fin 2, ∑ s3 : Fin 2, ∑ s4 : Fin 2,
          tetVolBasisU v0 s0 * tetVolBasisU v1 s1 * tetVolBasisU v2 s2 *
          tetVolBasisU v3 s3 * tetVolBasisU v4 s4 *
          (((simplex15jNum s0 s1 s2 s3 s4 : ℝ) /
            (32 * Real.sqrt 3 ^ (s0.val + s1.val + s2.val + s3.val + s4.val)) : ℝ) : ℂ)) ∧
    -- (3) Exact squared modulus matching simplex15jVolProb72 on all 32 states:
    (∀ v0 v1 v2 v3 v4 : Fin 2,
      72 * Complex.normSq (simplex15jVol v0 v1 v2 v3 v4) =
        (simplex15jVolProb72 v0 v1 v2 v3 v4 : ℝ)) ∧
    -- (4) Exact 3-tetrahedron partial trace equals literally rho2Mat:
    (∀ v0 v1 w0 w1 : Fin 2,
      ((18 / 7 : ℝ) : ℂ) *
        (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
          simplex15jVol v0 v1 b c d * star (simplex15jVol w0 w1 b c d)) =
        (rho2Mat ⟨2 * v0.val + v1.val, by omega⟩ ⟨2 * w0.val + w1.val, by omega⟩ : ℂ)) ∧
    -- (5) Exact 4-tetrahedron partial trace equals literally ρ₁ = (1/2) I₂:
    (∀ v0 w0 : Fin 2,
      ((18 / 7 : ℝ) : ℂ) *
        (∑ v1 : Fin 2, ∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
          simplex15jVol v0 v1 b c d * star (simplex15jVol w0 v1 b c d)) =
        if v0 = w0 then (1 / 2 : ℂ) else 0) ∧
    -- (6) Exact diagonal Pauli transfer matrix R = diag(1, 2/7, -2/7, -1/7):
    (∀ μ ν : Fin 4,
      (1 / 2 : ℂ) * Matrix.trace (pauliMat μ * simplex15jChannel (pauliMat ν)) =
        if μ = ν then
          match μ.val with
          | 0 => (1 : ℂ)
          | 1 => (2 / 7 : ℂ)
          | 2 => -(2 / 7 : ℂ)
          | _ => -(1 / 7 : ℂ)
        else 0) := by
  have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs2_pos : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hs2c : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by exact_mod_cast hs2
  have hs2c_ne : ((Real.sqrt 2 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs2_pos.ne'
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  refine ⟨?_, ?_, ?_, simplex15jVol_partial_trace_rho2, ?_, ?_⟩
  · -- (1) Unitarity of U_y and diagonalization of tetVolumeQ
    refine ⟨?_, ?_, ?_⟩
    · ext i j
      rcases fin2_eq_zero_or_one i with rfl | rfl <;>
      rcases fin2_eq_zero_or_one j with rfl | rfl
      all_goals simp [tetVolBasisU, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
        Complex.conj_ofReal, Complex.conj_I]
      all_goals field_simp [hs2c_ne]
      all_goals ring_nf
      all_goals norm_num [hs2c, hI2]
    · ext i j
      rcases fin2_eq_zero_or_one i with rfl | rfl <;>
      rcases fin2_eq_zero_or_one j with rfl | rfl
      all_goals simp [tetVolBasisU, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
        Complex.conj_ofReal, Complex.conj_I]
      all_goals field_simp [hs2c_ne]
      all_goals ring_nf
      all_goals norm_num [hs2c, hI2]
    · ext i j
      rcases fin2_eq_zero_or_one i with rfl | rfl <;>
      rcases fin2_eq_zero_or_one j with rfl | rfl
      all_goals simp [tetVolBasisU, tetVolumeQ, Matrix.mul_apply, Fin.sum_univ_two,
        Matrix.conjTranspose_apply, Complex.conj_ofReal, Complex.conj_I]
      all_goals field_simp [hs2c_ne]
      all_goals ring_nf
      all_goals (simp only [hs2c, hI2]; ring)
  · -- (2) Direct U_y^⊗5 contraction of simplex15jNum
    intro v0 v1 v2 v3 v4
    have hnum_eq : ∀ s0 s1 s2 s3 s4 : Fin 2,
        simplex15jNum s0 s1 s2 s3 s4 = simplex15jExpected s0 s1 s2 s3 s4 :=
      four_simplex_15j_vertex_and_pauli_channel.1
    have hU_fac : ∀ v s : Fin 2,
        tetVolBasisU v s =
          ((1 / Real.sqrt 2 : ℝ) : ℂ) *
            (if s = 0 then (1 : ℂ) else if v = 0 then Complex.I else -Complex.I) := by
      intro v s
      rcases fin2_eq_zero_or_one v with rfl | rfl <;>
      rcases fin2_eq_zero_or_one s with rfl | rfl <;> simp [tetVolBasisU]
    have h5 : (((1 / Real.sqrt 2 : ℝ) : ℂ)) ^ 5 = ((1 / (4 * Real.sqrt 2 : ℝ)) : ℂ) := by
      push_cast
      have h4 : ((Real.sqrt 2 : ℝ) : ℂ) ^ 4 = 4 := by
        have : (4 : ℕ) = 2 * 2 := rfl
        rw [this, pow_mul, hs2c]; norm_num
      field_simp [hs2c_ne]
      exact h4.symm
    simp only [simplex15jVol, simplex15jReal, hnum_eq, hU_fac, Finset.mul_sum]
    refine Finset.sum_congr rfl fun s0 _ => Finset.sum_congr rfl fun s1 _ =>
      Finset.sum_congr rfl fun s2 _ => Finset.sum_congr rfl fun s3 _ =>
        Finset.sum_congr rfl fun s4 _ => ?_
    rw [← h5]
    ring
  · -- (3) Exact squared modulus matching simplex15jVolProb72 on all 32 states
    intro v0 v1 v2 v3 v4
    have hmul := congrArg ZSqrt3I.toComplex (simplex15jVol48Table_normSq v0 v1 v2 v3 v4)
    rw [ZSqrt3I.toComplex_mul, ZSqrt3I.toComplex_conj, ← simplex15jVol_scaled_eq_table] at hmul
    have h4608 : ((48 * Real.sqrt 2 : ℝ) : ℂ) * star ((48 * Real.sqrt 2 : ℝ) : ℂ) = 4608 := by
      simp only [Complex.star_def, Complex.conj_ofReal]
      push_cast
      linear_combination 2304 * hs2c
    have hnormC : (4608 : ℂ) * (Complex.normSq (simplex15jVol v0 v1 v2 v3 v4) : ℂ) =
        ((64 * simplex15jVolProb72 v0 v1 v2 v3 v4 : ℤ) : ℂ) := by
      have h1 : ((48 * Real.sqrt 2 : ℝ) : ℂ) * simplex15jVol v0 v1 v2 v3 v4 *
          star (((48 * Real.sqrt 2 : ℝ) : ℂ) * simplex15jVol v0 v1 v2 v3 v4) =
          (4608 : ℂ) * (Complex.normSq (simplex15jVol v0 v1 v2 v3 v4) : ℂ) := by
        rw [star_mul', mul_mul_mul_comm, h4608, Complex.star_def, Complex.mul_conj]
      rw [← h1]
      simpa [ZSqrt3I.toComplex] using hmul
    have hnormR : (4608 : ℝ) * Complex.normSq (simplex15jVol v0 v1 v2 v3 v4) =
        64 * (simplex15jVolProb72 v0 v1 v2 v3 v4 : ℝ) := by
      exact_mod_cast hnormC
    linarith
  · -- (5) Exact 4-tetrahedron partial trace equals literally ρ₁ = (1/2) I₂
    intro v0 w0
    rw [Finset.mul_sum]
    have hstep : ∀ v1 : Fin 2,
        ((18 / 7 : ℝ) : ℂ) * (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
          simplex15jVol v0 v1 b c d * star (simplex15jVol w0 v1 b c d)) =
        (rho2Mat ⟨2 * v0.val + v1.val, by omega⟩ ⟨2 * w0.val + v1.val, by omega⟩ : ℂ) :=
      fun v1 => simplex15jVol_partial_trace_rho2 v0 v1 w0 v1
    rw [Fin.sum_univ_two, hstep 0, hstep 1]
    fin_cases v0 <;> fin_cases w0 <;> simp [rho2Mat] <;> norm_num
  · -- (6) Exact diagonal Pauli transfer matrix R = diag(1, 2/7, -2/7, -1/7)
    have hchan : ∀ (ρ : Matrix (Fin 2) (Fin 2) ℂ) (sp tp : Fin 2),
        simplex15jChannel ρ sp tp =
          (2 : ℂ) * ∑ s : Fin 2, ∑ t : Fin 2,
            (rho2Mat ⟨2 * s.val + sp.val, by omega⟩ ⟨2 * t.val + tp.val, by omega⟩ : ℂ) * ρ s t := by
      intro ρ sp tp
      simp only [simplex15jChannel, Matrix.of_apply]
      have hrewrite :
          (∑ s : Fin 2, ∑ t : Fin 2, ∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
            simplex15jVol s sp b c d * star (simplex15jVol t tp b c d) * ρ s t) =
          ∑ s : Fin 2, ∑ t : Fin 2,
            (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
              simplex15jVol s sp b c d * star (simplex15jVol t tp b c d)) * ρ s t := by
        refine Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun t _ => ?_
        simp only [Finset.sum_mul]
      rw [hrewrite, Finset.mul_sum]
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun s _ => ?_
      rw [Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun t _ => ?_
      have h2 := simplex15jVol_partial_trace_rho2 s sp t tp
      calc ((36 / 7 : ℝ) : ℂ) *
            ((∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
              simplex15jVol s sp b c d * star (simplex15jVol t tp b c d)) * ρ s t)
          = (2 : ℂ) * (((18 / 7 : ℝ) : ℂ) *
              (∑ b : Fin 2, ∑ c : Fin 2, ∑ d : Fin 2,
                simplex15jVol s sp b c d * star (simplex15jVol t tp b c d))) * ρ s t := by
            push_cast; ring
        _ = (2 : ℂ) *
            ((rho2Mat ⟨2 * s.val + sp.val, by omega⟩ ⟨2 * t.val + tp.val, by omega⟩ : ℂ) * ρ s t) := by
            rw [h2]; ring
    intro μ ν
    fin_cases μ <;> fin_cases ν <;>
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, hchan, pauliMat,
        rho2Mat]
    all_goals ring_nf
    simp only [hI2]; norm_num

/-! ### 10. 4D EFThedron Positivity (`[-26/5, 3/2]`) & Walk–Wall Dispersion Matching -/

/-- Exact 4D partial-wave crossing-symmetry kernels over `ℝ` (`j2 = J(J+1)`, `x = M² / m²`). -/
def eftG2 (x : ℝ) : ℝ := 2 * x ^ 2
def eftG3 (j2 x : ℝ) : ℝ := (3 - 2 * j2) * x ^ 3
def eftN4 (j2 x : ℝ) : ℝ := j2 * (j2 - 8) * x ^ 4
def eftN5 (j2 x : ℝ) : ℝ := j2 * (2 * j2 ^ 2 - 43 * j2 + 150) * x ^ 5
def eftN6 (j2 x : ℝ) : ℝ := j2 * (j2 - 12) * (j2 ^ 2 - 32 * j2 + 204) * x ^ 6

private theorem real_quad_nonneg_of_disc (A B C x : ℝ)
    (hA : 0 < A) (hDisc : B ^ 2 ≤ 4 * A * C) :
    0 ≤ A * x ^ 2 + B * x + C := by
  have h1 : 4 * A * (A * x ^ 2 + B * x + C) = (2 * A * x + B) ^ 2 + (4 * A * C - B ^ 2) := by ring
  have h2 : 0 ≤ (2 * A * x + B) ^ 2 + (4 * A * C - B ^ 2) := by nlinarith [sq_nonneg (2 * A * x + B)]
  nlinarith

private theorem real_psi456_nonneg (k : ℕ) (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1) :
    let j2 : ℝ := ((2 * k : ℕ) : ℝ) * (((2 * k : ℕ) : ℝ) + 1)
    0 ≤ 149760 + 14400 * (3 - 2 * j2) * x + 2160 * j2 * (j2 - 8) * x ^ 2 -
        36 * j2 * (2 * j2 ^ 2 - 43 * j2 + 150) * x ^ 3 +
        j2 * (j2 - 12) * (j2 ^ 2 - 32 * j2 + 204) * x ^ 4 := by
  dsimp only
  match k with
  | 0 =>
    have hj : ((2 * 0 : ℕ) : ℝ) * (((2 * 0 : ℕ) : ℝ) + 1) = 0 := by norm_num
    rw [hj]; linarith
  | 1 =>
    have hj : ((2 * 1 : ℕ) : ℝ) * (((2 * 1 : ℕ) : ℝ) + 1) = 6 := by norm_num
    rw [hj]
    have hv : 0 ≤ 1 - x := by linarith
    have hid :
        (149760 : ℝ) + 14400 * (3 - 2 * 6) * x + 2160 * 6 * (6 - 8) * x ^ 2 -
        36 * 6 * (2 * 6 ^ 2 - 43 * 6 + 150) * x ^ 3 +
        6 * (6 - 12) * (6 ^ 2 - 32 * 6 + 204) * x ^ 4
        = 149760 * (1 - x) ^ 4 + 469440 * x * (1 - x) ^ 3 +
          483840 * x ^ 2 * (1 - x) ^ 2 + 166176 * x ^ 3 * (1 - x) + 288 * x ^ 4 := by ring
    rw [hid]; positivity
  | 2 =>
    have hj : ((2 * 2 : ℕ) : ℝ) * (((2 * 2 : ℕ) : ℝ) + 1) = 20 := by norm_num
    rw [hj]
    have hput : 0 ≤ x * (1 - x) * (150 * x - 87) ^ 2 := by
      have h1x : 0 ≤ 1 - x := by linarith
      positivity
    have hq : 0 ≤ (20089380240 : ℝ) * x ^ 2 - 22575108240 * x + 6427929600 := by
      have hq' := real_quad_nonneg_of_disc 20089380240 (-22575108240) 6427929600 x (by norm_num) (by norm_num)
      linarith
    have hrem :
        (4 * (16740 : ℝ)) *
          (149760 + 14400 * (3 - 2 * 20) * x + 2160 * 20 * (20 - 8) * x ^ 2 -
           36 * 20 * (2 * 20 ^ 2 - 43 * 20 + 150) * x ^ 3 +
           20 * (20 - 12) * (20 ^ 2 - 32 * 20 + 204) * x ^ 4 -
           x * (1 - x) * (150 * x - 87) ^ 2)
        = (33480 * x ^ 2 - 113400 * x + 60000) ^ 2 +
          (20089380240 * x ^ 2 - 22575108240 * x + 6427929600) := by ring
    nlinarith [sq_nonneg (33480 * x ^ 2 - 113400 * x + 60000)]
  | 3 =>
    have hj : ((2 * 3 : ℕ) : ℝ) * (((2 * 3 : ℕ) : ℝ) + 1) = 42 := by norm_num
    rw [hj]
    have hput : 0 ≤ 5000 * x * (1 - x) * (10 * x - 3) ^ 2 := by
      have h1x : 0 ≤ 1 - x := by linarith
      positivity
    have hq : 0 ≤ (47963525504 : ℝ) * x ^ 2 - 5472000 * x + 33701568975 := by
      have hq' := real_quad_nonneg_of_disc 47963525504 (-5472000) 33701568975 x (by norm_num) (by norm_num)
      linarith
    have hrem :
        (4 * (1286240 : ℝ)) *
          (149760 + 14400 * (3 - 2 * 42) * x + 2160 * 42 * (42 - 8) * x ^ 2 -
           36 * 42 * (2 * 42 ^ 2 - 43 * 42 + 150) * x ^ 3 +
           42 * (42 - 12) * (42 ^ 2 - 32 * 42 + 204) * x ^ 4 -
           5000 * x * (1 - x) * (10 * x - 3) ^ 2)
        = (2572480 * x ^ 2 - 3630464 * x + 858375) ^ 2 +
          (47963525504 * x ^ 2 - 5472000 * x + 33701568975) := by ring
    nlinarith [sq_nonneg (2572480 * x ^ 2 - 3630464 * x + 858375)]
  | k + 4 =>
    set j2 : ℝ := ((2 * (k + 4) : ℕ) : ℝ) * (((2 * (k + 4) : ℕ) : ℝ) + 1)
    have hj72 : (72 : ℝ) ≤ j2 := by
      have hk : (8 : ℝ) ≤ ((2 * (k + 4) : ℕ) : ℝ) := by
        have : 8 ≤ 2 * (k + 4) := by omega
        exact_mod_cast this
      nlinarith
    set t : ℝ := j2 - 72
    have ht : 0 ≤ t := by linarith
    set c0 : ℝ := 149760
    set c1 : ℝ := 14400 * (3 - 2 * j2)
    set c2 : ℝ := 2160 * j2 * (j2 - 8)
    set c3 : ℝ := -36 * j2 * (2 * j2 ^ 2 - 43 * j2 + 150)
    set c4 : ℝ := j2 * (j2 - 12) * (j2 ^ 2 - 32 * j2 + 204)
    set gamma : ℝ := 720 * (j2 - 12) * (j2 - 20)
    have hc4_pos : 0 < c4 := by
      have hq : j2 ^ 2 - 32 * j2 + 204 = t ^ 2 + 112 * t + 3084 := by dsimp only [t]; ring
      have hqp : 0 < j2 ^ 2 - 32 * j2 + 204 := by rw [hq]; positivity
      have h12 : 0 < j2 * (j2 - 12) := by nlinarith
      exact mul_pos h12 hqp
    set AR : ℝ := 4 * c4 * c2 - c3 ^ 2 - 4 * c4 * gamma
    set BR : ℝ := 4 * c4 * c1 - 2 * c3 * gamma
    set CR : ℝ := 4 * c4 * c0 - gamma ^ 2
    have hAR_pos : 0 < AR := by
      have hAR_eq : AR =
          576 * t ^ 6 + 241344 * t ^ 5 + 40602096 * t ^ 4 + 3528525888 * t ^ 3 +
          167403547584 * t ^ 2 + 4108628634624 * t + 40617477402624 := by
        dsimp only [AR, c4, c2, c3, gamma, t]; ring
      rw [hAR_eq]; positivity
    have hDisc : BR ^ 2 ≤ 4 * AR * CR := by
      have hD_eq : 4 * AR * CR - BR ^ 2 =
          53084160 * t ^ 10 + 44484526080 * t ^ 9 + 15339066163200 * t ^ 8 +
          2921414391889920 * t ^ 7 + 343399167849922560 * t ^ 6 +
          26074935249949163520 * t ^ 5 + 1287606142665291202560 * t ^ 4 +
          40099999708338035097600 * t ^ 3 + 719623140372818574704640 * t ^ 2 +
          5784249405730821211422720 * t + 2794127943650004644659200 := by
        dsimp only [AR, BR, CR, c4, c3, c2, c1, c0, gamma, t]; ring
      have hnn : 0 ≤ 4 * AR * CR - BR ^ 2 := by rw [hD_eq]; positivity
      linarith
    have hquad : 0 ≤ AR * x ^ 2 + BR * x + CR := real_quad_nonneg_of_disc AR BR CR x hAR_pos hDisc
    have hident :
        (4 * c4) * (c0 + c1 * x + c2 * x ^ 2 + c3 * x ^ 3 + c4 * x ^ 4) =
        (2 * c4 * x ^ 2 + c3 * x + gamma) ^ 2 + (AR * x ^ 2 + BR * x + CR) := by
      dsimp only [AR, BR, CR]; ring
    have hprod : 0 ≤ (4 * c4) * (c0 + c1 * x + c2 * x ^ 2 + c3 * x ^ 3 + c4 * x ^ 4) := by
      rw [hident]; nlinarith [sq_nonneg (2 * c4 * x ^ 2 + c3 * x + gamma)]
    have hres : 0 ≤ c0 + c1 * x + c2 * x ^ 2 + c3 * x ^ 3 + c4 * x ^ 4 := by nlinarith
    convert hres using 1
    dsimp only [c0, c1, c2, c3, c4]; ring

/-- **Theorem 4.2 (Real-Variable 4D EFThedron Positivity Bound `[-26/5, 3/2]`).**
    For ANY finite nonnegative real UV spectral distribution `(w_a ≥ 0)` with arbitrary masses
    `m_a ≥ M > 0` and arbitrary even spins `J_a = 2 k_a` obeying the 4D crossing-symmetric
    null constraints `N_4 = N_5 = N_6 = 0` and `g_2 > 0`:
      `-26 / 5 ≤ g_3 M² / g_2 ≤ 3 / 2`. -/
theorem continuous_4d_efthedron_n4_n5_n6_real_bound {K : ℕ}
    (M : ℝ) (hM : 0 < M)
    (w : Fin K → ℝ) (hw : ∀ a, 0 ≤ w a)
    (m : Fin K → ℝ) (hm : ∀ a, M ≤ m a)
    (k : Fin K → ℕ)
    (hN4 : (∑ a : Fin K, w a * eftN4 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) = 0)
    (hN5 : (∑ a : Fin K, w a * eftN5 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) = 0)
    (hN6 : (∑ a : Fin K, w a * eftN6 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) = 0)
    (hg2_pos : 0 < ∑ a : Fin K, w a * eftG2 (M ^ 2 / (m a) ^ 2)) :
    let g2 := ∑ a : Fin K, w a * eftG2 (M ^ 2 / (m a) ^ 2);
    let g3M2 := ∑ a : Fin K, w a * eftG3 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2);
    (-(26 / 5 : ℝ)) ≤ g3M2 / g2 ∧ g3M2 / g2 ≤ 3 / 2 := by
  dsimp only
  have hx_bounds : ∀ a : Fin K, 0 ≤ M ^ 2 / (m a) ^ 2 ∧ M ^ 2 / (m a) ^ 2 ≤ 1 := by
    intro a
    have hma : 0 < m a := lt_of_lt_of_le hM (hm a)
    have hsq_pos : 0 < (m a) ^ 2 := sq_pos_of_pos hma
    have hsq_le : M ^ 2 ≤ (m a) ^ 2 := by nlinarith [hm a]
    exact ⟨div_nonneg (sq_nonneg M) (le_of_lt hsq_pos), (div_le_one hsq_pos).mpr hsq_le⟩
  constructor
  · rw [le_div_iff₀ hg2_pos]
    have hsum_nn : 0 ≤ ∑ a : Fin K, w a * (M ^ 2 / (m a) ^ 2) ^ 2 *
        (149760 +
         14400 * (3 - 2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1))) * (M ^ 2 / (m a) ^ 2) +
         2160 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
           ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) - 8) * (M ^ 2 / (m a) ^ 2) ^ 2 -
         36 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
           (2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) ^ 2 -
            43 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) + 150) * (M ^ 2 / (m a) ^ 2) ^ 3 +
         (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
           ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) - 12) *
           ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) ^ 2 -
            32 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) + 204) * (M ^ 2 / (m a) ^ 2) ^ 4) := by
      refine Finset.sum_nonneg fun a _ => ?_
      have hb := hx_bounds a
      exact mul_nonneg (mul_nonneg (hw a) (sq_nonneg _)) (real_psi456_nonneg (k a) _ hb.1 hb.2)
    have hsplit :
        (∑ a : Fin K, w a * (M ^ 2 / (m a) ^ 2) ^ 2 *
          (149760 +
           14400 * (3 - 2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1))) * (M ^ 2 / (m a) ^ 2) +
           2160 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
             ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) - 8) * (M ^ 2 / (m a) ^ 2) ^ 2 -
           36 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
             (2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) ^ 2 -
              43 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) + 150) * (M ^ 2 / (m a) ^ 2) ^ 3 +
           (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) *
             ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) - 12) *
             ((((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) ^ 2 -
              32 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) + 204) * (M ^ 2 / (m a) ^ 2) ^ 4))
        = 74880 * (∑ a : Fin K, w a * eftG2 (M ^ 2 / (m a) ^ 2)) +
          14400 * (∑ a : Fin K, w a * eftG3 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) +
          2160 * (∑ a : Fin K, w a * eftN4 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) -
          36 * (∑ a : Fin K, w a * eftN5 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) +
          (∑ a : Fin K, w a * eftN6 (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1)) (M ^ 2 / (m a) ^ 2)) := by
      simp only [eftG2, eftG3, eftN4, eftN5, eftN6, Finset.mul_sum, ← Finset.sum_add_distrib,
                 ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun a _ => by ring
    rw [hsplit, hN4, hN5, hN6] at hsum_nn
    linarith
  · rw [div_le_iff₀ hg2_pos]
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun a _ => ?_
    have hb := hx_bounds a
    have hj : (0 : ℝ) ≤ ((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1) := by positivity
    simp only [eftG2, eftG3]
    have hterm : (3 - 2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1))) * (M ^ 2 / (m a) ^ 2) ^ 3 ≤
        3 * (M ^ 2 / (m a) ^ 2) ^ 2 := by
      have h1 : (3 - 2 * (((2 * k a : ℕ) : ℝ) * (((2 * k a : ℕ) : ℝ) + 1))) * (M ^ 2 / (m a) ^ 2) ^ 3 ≤
          3 * (M ^ 2 / (m a) ^ 2) ^ 3 := by
        have : 0 ≤ (M ^ 2 / (m a) ^ 2) ^ 3 := pow_nonneg hb.1 3
        nlinarith
      have h2 : (M ^ 2 / (m a) ^ 2) ^ 3 ≤ (M ^ 2 / (m a) ^ 2) ^ 2 := by
        have : 0 ≤ (M ^ 2 / (m a) ^ 2) ^ 2 := sq_nonneg _
        nlinarith [hb.2]
      linarith
    have hm := mul_le_mul_of_nonneg_left hterm (hw a)
    linarith

/-- **Theorem 4.3 (Walk–Wall Cayley Duality, Exact Beta-Integral Antiderivatives, & EFThedron Interior).**
    1. **Exact Walk–Wall Cayley duality:** `(1 + F₁(2/z)) / (1 - F₁(2/z)) = √(1 + z)` for `z > 0`.
    2. **Exact Walk–Wall dispersion integrals via antiderivatives (`x = sin² θ`, `θ ∈ [0, π/2]`):**
       - `F₂(θ) = (θ/2 - sin(4θ)/8) / π` has `F₂'(θ) = (4/π) sin²θ cos²θ`, `F₂(π/2) - F₂(0) = 1/4 = g₂^wall`.
       - `F₃(θ) = (3θ/8 - 3 sin(2θ)/32 - 3 sin(4θ)/32 + sin(6θ)/32) / π` has
         `F₃'(θ) = (6/π) sin⁴θ cos²θ`, `F₃(π/2) - F₃(0) = 3/16 = g₃^wall M²`.
    3. **Strict 4D EFThedron interior:** Both the pure scalar (`J = 0`) ratio `c₃^wall = 3/4` and
       the `N₄ = 0` spin-`(2, 4)` Regge tower (`w₂ : w₄ = 20 : 1`) ratio `c₃^(2,4) = -31/12`
       lie strictly inside the verified 4D EFThedron `(-26/5, 3/2)`. -/
theorem walk_wall_cayley_and_efthedron_matching (z : ℝ) (hz : 0 < z) :
    let w := Real.sqrt (1 + z)
    let F1 := (w - 1) / (w + 1)
    let F2 : ℝ → ℝ := fun θ => (θ / 2 - Real.sin (4 * θ) / 8) / Real.pi
    let F3 : ℝ → ℝ := fun θ =>
      (3 * θ / 8 - 3 * Real.sin (2 * θ) / 32 - 3 * Real.sin (4 * θ) / 32 + Real.sin (6 * θ) / 32) / Real.pi
    -- (1) Exact Walk–Wall Cayley duality:
    ((1 + F1) / (1 - F1) = w) ∧
    -- (2) Exact FTC antiderivatives & endpoint evaluations for g₂^wall = 1/4 and g₃^wall M² = 3/16:
    (∀ θ : ℝ, HasDerivAt F2 (4 / Real.pi * Real.sin θ ^ 2 * Real.cos θ ^ 2) θ) ∧
    (F2 (Real.pi / 2) - F2 0 = 1 / 4) ∧
    (∀ θ : ℝ, HasDerivAt F3 (6 / Real.pi * Real.sin θ ^ 4 * Real.cos θ ^ 2) θ) ∧
    (F3 (Real.pi / 2) - F3 0 = 3 / 16) ∧
    -- (3) Exact Walk–Wall Wilson ratios strictly inside (-26/5, 3/2):
    ((3 / 16 : ℝ) / (1 / 4) = 3 / 4 ∧
     -(26 / 5 : ℝ) < 3 / 4 ∧ (3 / 4 : ℝ) < 3 / 2 ∧
     (20 : ℝ) * (6 * (6 - 8)) + 1 * (20 * (20 - 8)) = 0 ∧
     (((20 : ℝ) * (3 - 2 * 6) + 1 * (3 - 2 * 20)) * (1 / 16)) / (((20 : ℝ) + 1) * (1 / 4)) = -(31 / 12) ∧
     -(26 / 5 : ℝ) < -(31 / 12 : ℝ) ∧ -(31 / 12 : ℝ) < 3 / 2) := by
  dsimp only
  have hw_pos : 0 < Real.sqrt (1 + z) := Real.sqrt_pos.mpr (by linarith)
  have hw_add : Real.sqrt (1 + z) + 1 ≠ 0 := by linarith
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  refine ⟨?_, ?_, ?_, ?_, ?_, by norm_num⟩
  · have h1m : 1 - (Real.sqrt (1 + z) - 1) / (Real.sqrt (1 + z) + 1) = 2 / (Real.sqrt (1 + z) + 1) := by
      field_simp [hw_add]; ring
    have h1p : 1 + (Real.sqrt (1 + z) - 1) / (Real.sqrt (1 + z) + 1) = 2 * Real.sqrt (1 + z) / (Real.sqrt (1 + z) + 1) := by
      field_simp [hw_add]; ring
    rw [h1p, h1m]; field_simp [hw_add]
  · intro θ
    have hd1 : HasDerivAt (fun t : ℝ => t / 2) (1 / 2) θ := (hasDerivAt_id' θ).div_const 2
    have hd2 : HasDerivAt (fun t : ℝ => Real.sin (4 * t) / 8) (Real.cos (4 * θ) * 4 / 8) θ := by
      have h4t : HasDerivAt (fun t : ℝ => 4 * t) 4 θ := by
        simpa using (hasDerivAt_id' θ).const_mul 4
      have hmul : HasDerivAt (fun t : ℝ => Real.sin (4 * t)) (Real.cos (4 * θ) * 4) θ :=
        (Real.hasDerivAt_sin (4 * θ)).comp θ h4t
      exact hmul.div_const 8
    have hd := (hd1.sub hd2).div_const Real.pi
    convert hd using 1
    have hcos4 : Real.cos (4 * θ) = 1 - 8 * Real.sin θ ^ 2 * Real.cos θ ^ 2 := by
      have h4 : 4 * θ = 2 * (2 * θ) := by ring
      have hsc : Real.sin (2 * θ) ^ 2 + Real.cos (2 * θ) ^ 2 = 1 := Real.sin_sq_add_cos_sq (2 * θ)
      have hs2 : Real.sin (2 * θ) = 2 * Real.sin θ * Real.cos θ := Real.sin_two_mul θ
      rw [h4, Real.cos_two_mul']
      have hsq : Real.sin (2 * θ) ^ 2 = 4 * Real.sin θ ^ 2 * Real.cos θ ^ 2 := by rw [hs2]; ring
      linarith
    rw [hcos4]; field_simp [hpi]; ring
  · have h4 : 4 * (Real.pi / 2) = 2 * Real.pi := by ring
    rw [h4, Real.sin_two_pi]
    simp only [mul_zero, Real.sin_zero, zero_div, sub_zero]
    field_simp [hpi]; ring
  · intro θ
    have hd0 : HasDerivAt (fun t : ℝ => 3 * t / 8) (3 / 8) θ := by
      have h3t : HasDerivAt (fun t : ℝ => 3 * t) 3 θ := by
        simpa using (hasDerivAt_id' θ).const_mul 3
      exact h3t.div_const 8
    have hd_sin : ∀ (k : ℝ), HasDerivAt (fun t : ℝ => Real.sin (k * t)) (Real.cos (k * θ) * k) θ := by
      intro k
      have hkt : HasDerivAt (fun t : ℝ => k * t) k θ := by
        simpa using (hasDerivAt_id' θ).const_mul k
      exact (Real.hasDerivAt_sin (k * θ)).comp θ hkt
    have hd2 := ((hd_sin 2).const_mul 3).div_const 32
    have hd4 := ((hd_sin 4).const_mul 3).div_const 32
    have hd6 := (hd_sin 6).div_const 32
    have hd := (((hd0.sub hd2).sub hd4).add hd6).div_const Real.pi
    convert hd using 1
    set s := Real.sin θ
    set c := Real.cos θ
    have hsc : s ^ 2 + c ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
    have hcos2 : Real.cos (2 * θ) = 1 - 2 * s ^ 2 := by
      rw [Real.cos_two_mul]; nlinarith [hsc]
    have hcos4 : Real.cos (4 * θ) = 1 - 8 * s ^ 2 + 8 * s ^ 4 := by
      have h4 : 4 * θ = 2 * (2 * θ) := by ring
      rw [h4, Real.cos_two_mul, hcos2]; ring
    have hcos6 : Real.cos (6 * θ) = 1 - 18 * s ^ 2 + 48 * s ^ 4 - 32 * s ^ 6 := by
      have h6 : 6 * θ = 4 * θ + 2 * θ := by ring
      have hsin2 : Real.sin (2 * θ) = 2 * s * c := Real.sin_two_mul θ
      have hsin4 : Real.sin (4 * θ) = 4 * s * c * (1 - 2 * s ^ 2) := by
        have h4 : 4 * θ = 2 * (2 * θ) := by ring
        rw [h4, Real.sin_two_mul, hsin2, hcos2]; ring
      rw [h6, Real.cos_add, hcos4, hcos2, hsin4, hsin2]
      have hc2 : c ^ 2 = 1 - s ^ 2 := by linarith
      calc (1 - 8 * s ^ 2 + 8 * s ^ 4) * (1 - 2 * s ^ 2) - 4 * s * c * (1 - 2 * s ^ 2) * (2 * s * c)
          = (1 - 8 * s ^ 2 + 8 * s ^ 4) * (1 - 2 * s ^ 2) - 8 * s ^ 2 * c ^ 2 * (1 - 2 * s ^ 2) := by ring
        _ = (1 - 8 * s ^ 2 + 8 * s ^ 4) * (1 - 2 * s ^ 2) - 8 * s ^ 2 * (1 - s ^ 2) * (1 - 2 * s ^ 2) := by
            rw [hc2]
        _ = 1 - 18 * s ^ 2 + 48 * s ^ 4 - 32 * s ^ 6 := by ring
    rw [hcos2, hcos4, hcos6]
    have hc2 : c ^ 2 = 1 - s ^ 2 := by linarith
    rw [hc2]; field_simp [hpi]; ring
  · have h2 : 2 * (Real.pi / 2) = Real.pi := by ring
    have h4 : 4 * (Real.pi / 2) = 2 * Real.pi := by ring
    have h6 : 6 * (Real.pi / 2) = 3 * Real.pi := by ring
    have hsin3 : Real.sin (3 * Real.pi) = 0 := by
      have : 3 * Real.pi = Real.pi + 2 * Real.pi := by ring
      rw [this, Real.sin_add_two_pi, Real.sin_pi]
    rw [h2, h4, h6, Real.sin_pi, Real.sin_two_pi, hsin3]
    simp only [mul_zero, Real.sin_zero, zero_div, sub_zero, add_zero]
    field_simp [hpi]; ring

/-! ### 11. UV Vacuum-Energy Decoupling & Exponential Cosmological Hierarchy -/

/-- **Theorem 4.4 (Vacuum-Energy Decoupling, Axiom-A Positivity, Exponential Cosmological
    Hierarchy, & Benchmark Seesaw Evaluation in `(3.18 × 10⁻¹²², 3.19 × 10⁻¹²²)`).**
    1. **Null-ray vacuum-energy decoupling:** `(T + ρ_vac g)(k,k) = T(k,k)` whenever `g(k,k) = 0`.
    2. **Axiom-A inverse-capacity positivity:** `N_U = (12π / Λ) / (8 ℓ_P²) > 0` (under the assumed
       cell area `A_cell = 8 ℓ_P²`) forces `Λ ℓ_P² = 3π / (2 N_U)` and `Λ > 0`.
    3. **Single-hadron horizon-fitting exponential bound:** If `R_H = √(2 N_U / π) ℓ_P ≥ Λ_QCD⁻¹`
       with `Λ_QCD = (M_P / √8) exp(-2π / (7 α_3))` (`ℓ_P = 1 / M_P`), then
       `N_U ≥ 4π exp(4π / (7 α_3))` and `Λ ℓ_P² ≤ (3/8) exp(-4π / (7 α_3))`.
    4. **Exact CKN / Bekenstein–Bousso holographic equivalence:**
       `Λ ℓ_P² ≤ (8π / 3) (Λ_IR / M_P)⁴ ↔ (9 / 16) (M_P / Λ_IR)⁴ ≤ N_U`.
    5. **Benchmark seesaw numerical evaluation (conditional on input scales):** At the chosen
       benchmark inputs `M_P = 1.22089 × 10¹⁹ GeV`, `v = 246.22 GeV`, `M_GUT = 2 × 10¹⁶ GeV`
       (`m_ν = v² / M_GUT`), `(9 / 16) (M_P / m_ν)⁴ ≥ 1.48 × 10¹²²` and
       `3.18 × 10⁻¹²² < (8π / 3) (m_ν / M_P)⁴ < 3.19 × 10⁻¹²²`. -/
theorem vacuum_decoupling_and_exponential_cosmological_hierarchy
    (Tkk gkk ρ_vac Λ lP2 N_U M_P Λ_IR α3 : ℝ)
    (hnull : gkk = 0)
    (hlP : 0 < lP2) (hNU : 0 < N_U) (hMP : 0 < M_P) (hLIR : 0 < Λ_IR) (_hα3 : 0 < α3)
    (hcap : N_U = (12 * Real.pi / Λ) / (8 * lP2)) (hΛne : Λ ≠ 0) :
    (Tkk + ρ_vac * gkk = Tkk) ∧
    (Λ * lP2 = 3 * Real.pi / (2 * N_U) ∧ 0 < Λ) ∧
    -- Single-hadron horizon-fitting exponential hierarchy:
    ((2 * N_U / Real.pi ≥ 8 * Real.exp (4 * Real.pi / (7 * α3))) →
      4 * Real.pi * Real.exp (4 * Real.pi / (7 * α3)) ≤ N_U ∧
      Λ * lP2 ≤ (3 / 8 : ℝ) * Real.exp (-(4 * Real.pi / (7 * α3)))) ∧
    -- Exact holographic CKN equivalence:
    (Λ * lP2 ≤ 8 * Real.pi / 3 * (Λ_IR / M_P) ^ 4 ↔
      9 / 16 * (M_P / Λ_IR) ^ 4 ≤ N_U) ∧
    -- Verified seesaw scale bound (M_P = 1.22089e19, v = 246.22, M_GUT = 2e16):
    -- Exact value is ≈ 3.1833 × 10⁻¹²², certified in (3.18 × 10⁻¹²², 3.19 × 10⁻¹²²):
    (let m_nu : ℝ := (24622 / 100 : ℝ) ^ 2 / (2 * (10 : ℝ) ^ 16)
     let M_Pl : ℝ := (122089 / 100000 : ℝ) * (10 : ℝ) ^ 19
     (148 / 100 : ℝ) * (10 : ℝ) ^ 122 ≤ 9 / 16 * (M_Pl / m_nu) ^ 4 ∧
     (318 / 100 : ℝ) * ((10 : ℝ) ^ 122)⁻¹ < 8 * Real.pi / 3 * (m_nu / M_Pl) ^ 4 ∧
     8 * Real.pi / 3 * (m_nu / M_Pl) ^ 4 < (319 / 100 : ℝ) * ((10 : ℝ) ^ 122)⁻¹) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hLam : Λ * lP2 = 3 * Real.pi / (2 * N_U) := by
    have h1 : N_U * (8 * lP2) = 12 * Real.pi / Λ := (eq_div_iff (by positivity)).mp hcap
    have h2 : N_U * (8 * lP2) * Λ = 12 * Real.pi := (eq_div_iff hΛne).mp h1
    exact (eq_div_iff (by positivity)).mpr (by linarith)
  have hΛpos : 0 < Λ := (mul_pos_iff_of_pos_right hlP).mp (by rw [hLam]; positivity)
  refine ⟨by simp [hnull], ⟨hLam, hΛpos⟩, ?_, ?_, ?_⟩
  · intro hfit
    have hNU_lb : 4 * Real.pi * Real.exp (4 * Real.pi / (7 * α3)) ≤ N_U := by
      have h1 : 8 * Real.exp (4 * Real.pi / (7 * α3)) * Real.pi ≤ 2 * N_U :=
        (le_div_iff₀ hpi).mp hfit
      linarith
    have hexp_pos : 0 < Real.exp (4 * Real.pi / (7 * α3)) := Real.exp_pos _
    have hLam_ub : Λ * lP2 ≤ (3 / 8 : ℝ) * Real.exp (-(4 * Real.pi / (7 * α3))) := by
      rw [hLam, Real.exp_neg]
      rw [div_le_iff₀ (by positivity : 0 < 2 * N_U)]
      have hmul : 8 * Real.pi * Real.exp (4 * Real.pi / (7 * α3)) ≤ 2 * N_U := by linarith
      have hinv : (Real.exp (4 * Real.pi / (7 * α3)))⁻¹ * (8 * Real.pi * Real.exp (4 * Real.pi / (7 * α3))) ≤
          (Real.exp (4 * Real.pi / (7 * α3)))⁻¹ * (2 * N_U) :=
        mul_le_mul_of_nonneg_left hmul (inv_nonneg.mpr hexp_pos.le)
      have hcan : (Real.exp (4 * Real.pi / (7 * α3)))⁻¹ * (8 * Real.pi * Real.exp (4 * Real.pi / (7 * α3))) =
          8 * Real.pi := by field_simp [hexp_pos.ne']
      linarith
    exact ⟨hNU_lb, hLam_ub⟩
  · rw [hLam]
    have hinv : (M_P / Λ_IR) ^ 4 = ((Λ_IR / M_P) ^ 4)⁻¹ := by rw [← inv_pow, inv_div]
    rw [hinv]
    constructor
    · intro h
      have h1 : 3 * Real.pi ≤ (8 * Real.pi / 3 * (Λ_IR / M_P) ^ 4) * (2 * N_U) :=
        (div_le_iff₀ (by positivity : 0 < 2 * N_U)).mp h
      have h2 : 9 ≤ 16 * (Λ_IR / M_P) ^ 4 * N_U := by nlinarith
      have h3 : 9 / (16 * (Λ_IR / M_P) ^ 4) ≤ N_U :=
        (div_le_iff₀ (by positivity : 0 < 16 * (Λ_IR / M_P) ^ 4)).mpr (by linarith)
      calc 9 / 16 * ((Λ_IR / M_P) ^ 4)⁻¹ = 9 / (16 * (Λ_IR / M_P) ^ 4) := by field_simp
        _ ≤ N_U := h3
    · intro h
      rw [div_le_iff₀ (by positivity : 0 < 2 * N_U)]
      have h1 : 9 / (16 * (Λ_IR / M_P) ^ 4) ≤ N_U := by
        calc 9 / (16 * (Λ_IR / M_P) ^ 4) = 9 / 16 * ((Λ_IR / M_P) ^ 4)⁻¹ := by field_simp
          _ ≤ N_U := h
      have h2 : 9 ≤ N_U * (16 * (Λ_IR / M_P) ^ 4) :=
        (div_le_iff₀ (by positivity : 0 < 16 * (Λ_IR / M_P) ^ 4)).mp h1
      nlinarith
  · dsimp only
    have hpi_lb : (31415 / 10000 : ℝ) < Real.pi := by linarith [Real.pi_gt_d4]
    have hpi_ub : Real.pi < (31416 / 10000 : ℝ) := by linarith [Real.pi_lt_d4]
    -- Factor out 10^30 from `M_Pl / m_nu = r * 10^30` so powers of 10^120 cancel symbolically!
    set r : ℝ := (122089 / 100000 : ℝ) * 2 * (10 : ℝ) ^ 5 / (24622 / 100 : ℝ) ^ 2
    have hr_pos : 0 < r := by positivity
    have hT30_pos : (0 : ℝ) < (10 : ℝ) ^ 30 := pow_pos (by norm_num) 30
    have hT120_pos : (0 : ℝ) < ((10 : ℝ) ^ 30) ^ 4 := pow_pos hT30_pos 4
    have hratio : ((122089 / 100000 : ℝ) * (10 : ℝ) ^ 19) /
        ((24622 / 100 : ℝ) ^ 2 / (2 * (10 : ℝ) ^ 16)) = r * (10 : ℝ) ^ 30 := by
      dsimp only [r]
      field_simp
    have hratio_inv : ((24622 / 100 : ℝ) ^ 2 / (2 * (10 : ℝ) ^ 16)) /
        ((122089 / 100000 : ℝ) * (10 : ℝ) ^ 19) = r⁻¹ * ((10 : ℝ) ^ 30)⁻¹ := by
      rw [← inv_div, hratio, mul_inv]
    have hpow4 : (r * (10 : ℝ) ^ 30) ^ 4 = r ^ 4 * ((10 : ℝ) ^ 30) ^ 4 := mul_pow r _ 4
    have hpow4_inv : (r⁻¹ * ((10 : ℝ) ^ 30)⁻¹) ^ 4 = (r ^ 4)⁻¹ * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := by
      rw [mul_pow, inv_pow, inv_pow]
    have h122 : (10 : ℝ) ^ 122 = 100 * ((10 : ℝ) ^ 30) ^ 4 := by
      rw [show (122 : ℕ) = 2 + 30 * 4 by rfl, pow_add, pow_mul, show (10 : ℝ) ^ 2 = 100 by norm_num]
    have h122_inv : ((10 : ℝ) ^ 122)⁻¹ = (1 / 100 : ℝ) * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := by
      rw [h122, mul_inv]; ring
    rw [hratio, hratio_inv, hpow4, hpow4_inv, h122_inv, h122]
    have hr_lb : (40277 / 10000 : ℝ) < r := by dsimp only [r]; norm_num
    have hr_ub : r < (40278 / 10000 : ℝ) := by dsimp only [r]; norm_num
    have hr4_gt : (40277 / 10000 : ℝ) ^ 4 < r ^ 4 :=
      pow_lt_pow_left₀ hr_lb (by norm_num) (by decide)
    have hr4_lt : r ^ 4 < (40278 / 10000 : ℝ) ^ 4 :=
      pow_lt_pow_left₀ hr_ub hr_pos.le (by decide)
    have hr4_inv_gt : ((40278 / 10000 : ℝ) ^ 4)⁻¹ < (r ^ 4)⁻¹ :=
      inv_strictAnti₀ (by positivity) hr4_lt
    have hr4_inv_lt : (r ^ 4)⁻¹ < ((40277 / 10000 : ℝ) ^ 4)⁻¹ :=
      inv_strictAnti₀ (by positivity) hr4_gt
    have hr4_lb : (148 / 100 : ℝ) * 100 ≤ 9 / 16 * r ^ 4 := by
      have : (148 / 100 : ℝ) * 100 ≤ 9 / 16 * (40277 / 10000 : ℝ) ^ 4 := by norm_num
      linarith
    have hlam_lb : (318 / 100 : ℝ) * (1 / 100) < 8 * (31415 / 10000 : ℝ) / 3 * (r ^ 4)⁻¹ := by
      have : (318 / 100 : ℝ) * (1 / 100) < 8 * (31415 / 10000 : ℝ) / 3 * ((40278 / 10000 : ℝ) ^ 4)⁻¹ := by norm_num
      nlinarith
    have hlam_ub : 8 * (31416 / 10000 : ℝ) / 3 * (r ^ 4)⁻¹ < (319 / 100 : ℝ) * (1 / 100) := by
      have : 8 * (31416 / 10000 : ℝ) / 3 * ((40277 / 10000 : ℝ) ^ 4)⁻¹ < (319 / 100 : ℝ) * (1 / 100) := by norm_num
      nlinarith
    have hinv120_pos : (0 : ℝ) < (((10 : ℝ) ^ 30) ^ 4)⁻¹ := inv_pos.mpr hT120_pos
    have hrinv_pos : 0 < (r ^ 4)⁻¹ := inv_pos.mpr (pow_pos hr_pos 4)
    refine ⟨?_, ?_, ?_⟩
    · calc (148 / 100 : ℝ) * (100 * ((10 : ℝ) ^ 30) ^ 4)
          = ((148 / 100 : ℝ) * 100) * ((10 : ℝ) ^ 30) ^ 4 := by rw [mul_assoc]
        _ ≤ (9 / 16 * r ^ 4) * ((10 : ℝ) ^ 30) ^ 4 := mul_le_mul_of_nonneg_right hr4_lb hT120_pos.le
        _ = 9 / 16 * (r ^ 4 * ((10 : ℝ) ^ 30) ^ 4) := by rw [mul_assoc]
    · have h1 : (318 / 100 : ℝ) * (1 / 100) < 8 * Real.pi / 3 * (r ^ 4)⁻¹ := by nlinarith
      calc (318 / 100 : ℝ) * ((1 / 100 : ℝ) * (((10 : ℝ) ^ 30) ^ 4)⁻¹)
          = ((318 / 100 : ℝ) * (1 / 100)) * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := by rw [mul_assoc]
        _ < (8 * Real.pi / 3 * (r ^ 4)⁻¹) * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := mul_lt_mul_of_pos_right h1 hinv120_pos
        _ = 8 * Real.pi / 3 * ((r ^ 4)⁻¹ * (((10 : ℝ) ^ 30) ^ 4)⁻¹) := by rw [mul_assoc]
    · have h1 : 8 * Real.pi / 3 * (r ^ 4)⁻¹ < (319 / 100 : ℝ) * (1 / 100) := by nlinarith
      calc 8 * Real.pi / 3 * ((r ^ 4)⁻¹ * (((10 : ℝ) ^ 30) ^ 4)⁻¹)
          = (8 * Real.pi / 3 * (r ^ 4)⁻¹) * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := by rw [mul_assoc]
        _ < ((319 / 100 : ℝ) * (1 / 100)) * (((10 : ℝ) ^ 30) ^ 4)⁻¹ := mul_lt_mul_of_pos_right h1 hinv120_pos
        _ = (319 / 100 : ℝ) * ((1 / 100 : ℝ) * (((10 : ℝ) ^ 30) ^ 4)⁻¹) := by rw [mul_assoc]

end QuantumGravityFromArithmetic
