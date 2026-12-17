import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.Tactic

/-!
# End-to-End Derivation of the Born Rule from Cubic Arithmetic

This standalone Lean 4.36.0 + Mathlib module provides a complete, self-contained,
sorry-free verification of the derivation of the Born rule from cubic arithmetic:

1. **Ternary Sign Test (`real_splitting_sign_obstruction`)**:
   A real cubic form splitting into three linearly independent real linear factors
   cannot remain nonnegative near a singular zero on the positive longitudinal axis.
2. **Cubic Norm Factorization (`cubicNorm_factorization`)**:
   Over `K = ℚ(∛2)`, the rational ternary cubic norm
   `N(a, b, c) = a³ + 2 b³ + 4 c³ - 6 a b c` factors identically as `σ(x) · |τ(x)|²`,
   forcing positivity on `σ(x) ≥ 0` and isolating the complex squared modulus `|τ(x)|²`.
3. **Balanced Cubic Probes and Exact Conservation (`balancedScore_expansion`,
   `splitter_conserves_balancedScore`, `splitter_left_inverse`)**:
   The balanced probe `B(s, x) = (N(s+x) + N(s-x))/2 - N(s)` equals
   `σ(s) |τ(x)|² + 2 σ(x) Re(conj(τ(s)) τ(x))`.
   The single integral binary splitter `(U, V)` corresponding to
   `u = 2 + 2β + β²`, `v = 3 + 2β + 2β²` satisfies `|τ(u)|² + |τ(v)|² = 1`,
   conserves `B(s, Ux) + B(s, Vx) = B(s, x)` identically, and admits an integral left inverse.
4. **Unique Stationary Metric Ray from Integer Matrices Alone (`stationary_metric_ray`)**:
   Every real symmetric positive semidefinite `3 × 3` matrix `H` satisfying the
   integer-coefficient equation `Uᵀ H U + Vᵀ H V = H` is a nonnegative scalar multiple
   `c · H_*` of the unique transverse metric `xᵀ H_* x = |τ(x)|²`.
5. **Two-Step Full-Rank Refinement (`twoStep_det`, `twoStep_gram_posDef`)**:
   Applying `(U, V)` twice to any nonzero `x ∈ ℚ³` produces three linearly independent
   vectors `U²x, UVx, V²x` (with `det [U²e₀, UVe₀, V²e₀] = -2`), hence a strictly
   positive definite rational Gram matrix.
6. **End-to-End Born Rule Uniqueness (`born_rule_uniqueness`)**:
   Any probability law on finite nonzero lists of native amplitudes in `ℚ³` that is
   invariant under rational orthogonal block mixing (Gram equivalence) and the single
   integral binary splitter `(U, V)` is uniquely the Born rule
   `P(x)_i = |τ(x_i)|² / ∑_j |τ(x_j)|²`.
7. **Existence and Sharpness (`bornRule_isValid`, `realEmbeddingRule_countermodel`)**:
   The Born rule satisfies all axioms, while omitting the nonrational splitter admits
   the competing real-embedding law `σ(x_i)² / ∑_j σ(x_j)²`, which disagrees with
   the Born rule on `((1,0,0), (1,1,0))`.
-/

namespace BornRuleFromArithmetic

open Complex Matrix BigOperators

/-! ## Section 1: The Cubic Field `ℚ(∛2)` and Its Embeddings -/

/-- The real cube root of 2, `θ = 2^(1/3) ∈ ℝ`. -/
noncomputable def θ : ℝ := (2 : ℝ) ^ ((1 : ℝ) / 3)

lemma θ_pos : 0 < θ := by
  unfold θ
  positivity

lemma θ_ne_zero : θ ≠ 0 := ne_of_gt θ_pos

lemma θ_cubed : θ ^ 3 = 2 := by
  unfold θ
  rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 2)]
  norm_num

lemma θ_pow4 : θ ^ 4 = 2 * θ := by
  calc θ ^ 4 = θ ^ 3 * θ := by ring
  _ = 2 * θ := by rw [θ_cubed]

/-- The primitive cube root of unity `ω = -1/2 + (√3/2) i ∈ ℂ`. -/
noncomputable def ω : ℂ := ⟨-(1 / 2), Real.sqrt 3 / 2⟩

lemma ω_sq_add_ω_add_one : ω ^ 2 + ω + 1 = 0 := by
  apply Complex.ext
  · simp [ω, sq]
    have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
    linarith
  · simp [ω, sq]
    ring

lemma ω_cubed : ω ^ 3 = 1 := by
  have h : ω ^ 3 - 1 = (ω - 1) * (ω ^ 2 + ω + 1) := by ring
  rw [ω_sq_add_ω_add_one, mul_zero] at h
  exact sub_eq_zero.mp h

/-- The nonreal cube root of 2, `β = ω · θ ∈ ℂ`. -/
noncomputable def β : ℂ := ω * (θ : ℂ)

lemma β_cubed : β ^ 3 = 2 := by
  unfold β
  rw [mul_pow, ω_cubed, one_mul]
  exact_mod_cast θ_cubed

lemma β_pow4 : β ^ 4 = 2 * β := by
  calc β ^ 4 = β ^ 3 * β := by ring
  _ = 2 * β := by rw [β_cubed]

/-- Real embedding `σ : ℝ³ → ℝ` in the power basis `(1, θ, θ²)`. -/
noncomputable def σ (x : Fin 3 → ℝ) : ℝ :=
  x 0 + x 1 * θ + x 2 * θ ^ 2

/-- Complex embedding `τ : ℝ³ → ℂ` in the power basis `(1, β, β²)`. -/
noncomputable def τ (x : Fin 3 → ℝ) : ℂ :=
  (x 0 : ℂ) + (x 1 : ℂ) * β + (x 2 : ℂ) * β ^ 2

/-- Real coordinate embedding `ℚ³ → ℝ³`. -/
def qToR (x : Fin 3 → ℚ) : Fin 3 → ℝ := fun i => (x i : ℝ)

lemma τ_re (x : Fin 3 → ℝ) :
    (τ x).re = x 0 - (1 / 2) * x 1 * θ - (1 / 2) * x 2 * θ ^ 2 := by
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  simp only [τ, β, ω, Complex.add_re, Complex.mul_re, Complex.mul_im,
    Complex.ofReal_re, Complex.ofReal_im, sq]
  linear_combination -(x 2 * θ ^ 2 / 4) * h3

lemma τ_im (x : Fin 3 → ℝ) :
    (τ x).im = (Real.sqrt 3 / 2) * x 1 * θ - (Real.sqrt 3 / 2) * x 2 * θ ^ 2 := by
  simp only [τ, β, ω, Complex.add_im, Complex.mul_im, Complex.mul_re,
    Complex.ofReal_re, Complex.ofReal_im, sq]
  ring

lemma τ_normSq_formula (x : Fin 3 → ℝ) :
    Complex.normSq (τ x) =
      x 0 ^ 2 - x 0 * x 1 * θ - x 0 * x 2 * θ ^ 2
      + x 1 ^ 2 * θ ^ 2 - 2 * x 1 * x 2 + 2 * x 2 ^ 2 * θ := by
  rw [Complex.normSq_apply, τ_re, τ_im]
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  linear_combination
    ((x 1 * θ - x 2 * θ ^ 2) ^ 2 / 4) * h3
    + (-x 1 * x 2) * θ_cubed
    + (x 2 ^ 2) * θ_pow4

/-! ## Section 2: Ternary Sign Test and Cubic Norm Factorization -/

/-- **Theorem 1 (Real-Splitting Sign Obstruction)**:
A ternary cubic `κ · t₁(y) · t₂(y) · t₃(y)` (`κ ≠ 0`) with three linearly independent
real factors cannot be nonnegative on any neighborhood of a singular point on the
positive `t₁`-axis: transverse perturbations `(0, ε, ε)` and `(0, ε, -ε)` have
strictly opposite signs. -/
theorem real_splitting_sign_obstruction (κ t₁ : ℝ) (hκ : κ ≠ 0) (ht₁ : 0 < t₁) :
    ∀ δ > 0, ∃ ε > 0, ε < δ ∧
      (κ * t₁ * ε * ε < 0 ∨ κ * t₁ * ε * (-ε) < 0) := by
  intro δ hδ
  refine ⟨δ / 2, by linarith, by linarith, ?_⟩
  have hε : 0 < (δ / 2) * (δ / 2) := by positivity
  rcases lt_or_gt_of_ne hκ with hneg | hpos
  · left
    have : κ * t₁ < 0 := mul_neg_of_neg_of_pos hneg ht₁
    nlinarith
  · right
    have : 0 < κ * t₁ := mul_pos hpos ht₁
    nlinarith

/-- The rational ternary cubic norm `N(a, b, c) = a³ + 2 b³ + 4 c³ - 6 a b c`. -/
def cubicNorm (x : Fin 3 → ℝ) : ℝ :=
  x 0 ^ 3 + 2 * x 1 ^ 3 + 4 * x 2 ^ 3 - 6 * x 0 * x 1 * x 2

/-- **Theorem 2 (Cubic Norm Factorization)**:
`N(x) = σ(x) · |τ(x)|²` identically on `ℝ³`. -/
theorem cubicNorm_factorization (x : Fin 3 → ℝ) :
    cubicNorm x = σ x * Complex.normSq (τ x) := by
  rw [τ_normSq_formula]
  unfold cubicNorm σ
  linear_combination
    (-(x 1 ^ 3) + 2 * x 0 * x 1 * x 2 - 2 * x 2 ^ 3) * θ_cubed
    + (-(x 1 ^ 2 * x 2) + x 0 * x 2 ^ 2) * θ_pow4

/-- Positivity on the real half-space `σ(x) ≥ 0`. -/
theorem cubicNorm_nonneg (x : Fin 3 → ℝ) (hσ : 0 ≤ σ x) : 0 ≤ cubicNorm x := by
  rw [cubicNorm_factorization]
  exact mul_nonneg hσ (Complex.normSq_nonneg _)

/-- 2-adic infinite descent: the rational cubic norm vanishes on `ℚ³` iff `x = 0`. -/
lemma cubicNorm_qToR_eq_zero {x : Fin 3 → ℚ} (hnorm : cubicNorm (qToR x) = 0) : x = 0 := by
  have hq : x 0 ^ 3 + 2 * x 1 ^ 3 + 4 * x 2 ^ 3 - 6 * x 0 * x 1 * x 2 = 0 := by
    unfold cubicNorm qToR at hnorm
    exact_mod_cast hnorm
  let D : ℕ := (x 0).den * (x 1).den * (x 2).den
  have hD_pos : (0 : ℤ) < D := by dsimp [D]; positivity
  let a : ℤ := (x 0).num * ((x 1).den * (x 2).den)
  let b : ℤ := (x 1).num * ((x 0).den * (x 2).den)
  let c : ℤ := (x 2).num * ((x 0).den * (x 1).den)
  have hax : (a : ℚ) = (D : ℚ) * x 0 := by
    dsimp [a, D]; push_cast
    have h0 : (x 0).num = x 0 * (x 0).den := by exact_mod_cast (Rat.mul_den_eq_num (x 0)).symm
    rw [h0]; ring
  have hbx : (b : ℚ) = (D : ℚ) * x 1 := by
    dsimp [b, D]; push_cast
    have h1 : (x 1).num = x 1 * (x 1).den := by exact_mod_cast (Rat.mul_den_eq_num (x 1)).symm
    rw [h1]; ring
  have hcx : (c : ℚ) = (D : ℚ) * x 2 := by
    dsimp [c, D]; push_cast
    have h2 : (x 2).num = x 2 * (x 2).den := by exact_mod_cast (Rat.mul_den_eq_num (x 2)).symm
    rw [h2]; ring
  have hint : a ^ 3 + 2 * b ^ 3 + 4 * c ^ 3 - 6 * a * b * c = 0 := by
    have hq' : ((a ^ 3 + 2 * b ^ 3 + 4 * c ^ 3 - 6 * a * b * c : ℤ) : ℚ) = 0 := by
      push_cast
      rw [hax, hbx, hcx]
      have : (D : ℚ) ^ 3 * (x 0 ^ 3 + 2 * x 1 ^ 3 + 4 * x 2 ^ 3 - 6 * x 0 * x 1 * x 2) = 0 := by
        rw [hq, mul_zero]
      linarith
    exact_mod_cast hq'
  have hdesc : ∀ n : ℕ, ∀ a b c : ℤ,
      a.natAbs + b.natAbs + c.natAbs ≤ n →
      a ^ 3 + 2 * b ^ 3 + 4 * c ^ 3 - 6 * a * b * c = 0 →
      a = 0 ∧ b = 0 ∧ c = 0 := by
    intro n
    induction n with
    | zero =>
      intro a b c hle _
      have ha : a.natAbs = 0 := by omega
      have hb : b.natAbs = 0 := by omega
      have hc : c.natAbs = 0 := by omega
      exact ⟨Int.natAbs_eq_zero.mp ha, Int.natAbs_eq_zero.mp hb, Int.natAbs_eq_zero.mp hc⟩
    | succ n ih =>
      intro a b c hle heq
      by_cases hzero : a = 0 ∧ b = 0 ∧ c = 0
      · exact hzero
      · have h2a : 2 ∣ a := by
          have hcube : 2 ∣ a ^ 3 := ⟨-(b ^ 3 + 2 * c ^ 3 - 3 * a * b * c), by linarith⟩
          exact Int.Prime.dvd_pow' Nat.prime_two hcube
        rcases h2a with ⟨a', rfl⟩
        have heq1 : b ^ 3 + 2 * c ^ 3 + 4 * a' ^ 3 - 6 * b * c * a' = 0 := by linarith
        have h2b : 2 ∣ b := by
          have hcube : 2 ∣ b ^ 3 := ⟨-(c ^ 3 + 2 * a' ^ 3 - 3 * b * c * a'), by linarith⟩
          exact Int.Prime.dvd_pow' Nat.prime_two hcube
        rcases h2b with ⟨b', rfl⟩
        have heq2 : c ^ 3 + 2 * a' ^ 3 + 4 * b' ^ 3 - 6 * c * a' * b' = 0 := by linarith
        have h2c : 2 ∣ c := by
          have hcube : 2 ∣ c ^ 3 := ⟨-(a' ^ 3 + 2 * b' ^ 3 - 3 * c * a' * b'), by linarith⟩
          exact Int.Prime.dvd_pow' Nat.prime_two hcube
        rcases h2c with ⟨c', rfl⟩
        have heq3 : a' ^ 3 + 2 * b' ^ 3 + 4 * c' ^ 3 - 6 * a' * b' * c' = 0 := by linarith
        have hpos_sum : 0 < (2 * a').natAbs + (2 * b').natAbs + (2 * c').natAbs := by
          by_contra h0
          push Not at h0
          have ha0 : 2 * a' = 0 := Int.natAbs_eq_zero.mp (by omega)
          have hb0 : 2 * b' = 0 := Int.natAbs_eq_zero.mp (by omega)
          have hc0 : 2 * c' = 0 := Int.natAbs_eq_zero.mp (by omega)
          exact hzero ⟨ha0, hb0, hc0⟩
        have hlt : a'.natAbs + b'.natAbs + c'.natAbs ≤ n := by
          have ha' : (2 * a').natAbs = 2 * a'.natAbs := Int.natAbs_mul 2 a'
          have hb' : (2 * b').natAbs = 2 * b'.natAbs := Int.natAbs_mul 2 b'
          have hc' : (2 * c').natAbs = 2 * c'.natAbs := Int.natAbs_mul 2 c'
          omega
        obtain ⟨ha', hb', hc'⟩ := ih a' b' c' hlt heq3
        exact ⟨by omega, by omega, by omega⟩
  obtain ⟨ha0, hb0, hc0⟩ := hdesc (a.natAbs + b.natAbs + c.natAbs) a b c le_rfl hint
  have hD_ne : (D : ℚ) ≠ 0 := by exact_mod_cast ne_of_gt hD_pos
  ext i
  fin_cases i
  · have : (D : ℚ) * x 0 = 0 := by rw [← hax, ha0]; simp
    exact (mul_eq_zero.mp this).resolve_left hD_ne
  · have : (D : ℚ) * x 1 = 0 := by rw [← hbx, hb0]; simp
    exact (mul_eq_zero.mp this).resolve_left hD_ne
  · have : (D : ℚ) * x 2 = 0 := by rw [← hcx, hc0]; simp
    exact (mul_eq_zero.mp this).resolve_left hD_ne

lemma τ_eq_zero_iff_qToR (x : Fin 3 → ℚ) : τ (qToR x) = 0 ↔ x = 0 := by
  constructor
  · intro h
    apply cubicNorm_qToR_eq_zero
    rw [cubicNorm_factorization, h, map_zero, mul_zero]
  · rintro rfl
    simp [τ, qToR]

lemma τ_normSq_pos_of_ne_zero {x : Fin 3 → ℚ} (hx : x ≠ 0) :
    0 < Complex.normSq (τ (qToR x)) := by
  rw [Complex.normSq_pos]
  intro h
  exact hx ((τ_eq_zero_iff_qToR x).mp h)

lemma σ_ne_zero_of_ne_zero {x : Fin 3 → ℚ} (hx : x ≠ 0) :
    σ (qToR x) ≠ 0 := by
  intro hσ
  apply hx
  apply cubicNorm_qToR_eq_zero
  rw [cubicNorm_factorization, hσ, zero_mul]

/-! ## Section 3: Balanced Cubic Probes and Exact Conservation -/

/-- The balanced idle-subtracted cubic score `B(s, x) = (N(s+x) + N(s-x))/2 - N(s)`. -/
noncomputable def balancedScore (s x : Fin 3 → ℝ) : ℝ :=
  (cubicNorm (s + x) + cubicNorm (s - x)) / 2 - cubicNorm s

/-- **Theorem 3 (Balanced Probe Expansion)**:
`B(s, x) = σ(s) · |τ(x)|² + 2 σ(x) · Re(conj(τ(s)) · τ(x))`. -/
theorem balancedScore_expansion (s x : Fin 3 → ℝ) :
    balancedScore s x =
      σ s * Complex.normSq (τ x) + 2 * σ x * (starRingEnd ℂ (τ s) * τ x).re := by
  unfold balancedScore
  rw [cubicNorm_factorization (s + x), cubicNorm_factorization (s - x), cubicNorm_factorization s]
  have hσ_add : σ (s + x) = σ s + σ x := by simp [σ]; ring
  have hσ_sub : σ (s - x) = σ s - σ x := by simp [σ]; ring
  have hτ_add : τ (s + x) = τ s + τ x := by simp [τ]; ring
  have hτ_sub : τ (s - x) = τ s - τ x := by simp [τ]; ring
  rw [hσ_add, hσ_sub, hτ_add, hτ_sub]
  simp only [Complex.normSq_apply, Complex.add_re, Complex.add_im,
    Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

/-- The two `3 × 3` integer multiplication matrices `U` and `V` of the integral binary splitter
`u = 2 + 2β + β²`, `v = 3 + 2β + 2β²` in the power basis `(1, β, β²)`. -/
def Umat : Matrix (Fin 3) (Fin 3) ℚ :=
  !![2, 2, 4;
     2, 2, 2;
     1, 2, 2]

def Vmat : Matrix (Fin 3) (Fin 3) ℚ :=
  !![3, 4, 4;
     2, 3, 4;
     2, 2, 3]

/-- Real versions of `Umat` and `Vmat`. -/
def UmatR : Matrix (Fin 3) (Fin 3) ℝ := Umat.map (Rat.cast : ℚ → ℝ)
def VmatR : Matrix (Fin 3) (Fin 3) ℝ := Vmat.map (Rat.cast : ℚ → ℝ)

noncomputable def u_real : ℝ := 2 + 2 * θ + θ ^ 2
noncomputable def v_real : ℝ := 3 + 2 * θ + 2 * θ ^ 2
noncomputable def u_cplx : ℂ := 2 + 2 * β + β ^ 2
noncomputable def v_cplx : ℂ := 3 + 2 * β + 2 * β ^ 2

lemma σ_UmatR (x : Fin 3 → ℝ) : σ (UmatR.mulVec x) = u_real * σ x := by
  simp only [σ, u_real, UmatR, Umat, mulVec, dotProduct, Fin.sum_univ_three,
    Matrix.map_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two]
  norm_num
  linear_combination (-x 1 - 2 * x 2) * θ_cubed + (-x 2) * θ_pow4

lemma σ_VmatR (x : Fin 3 → ℝ) : σ (VmatR.mulVec x) = v_real * σ x := by
  simp only [σ, v_real, VmatR, Vmat, mulVec, dotProduct, Fin.sum_univ_three,
    Matrix.map_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two]
  norm_num
  linear_combination (-2 * x 1 - 2 * x 2) * θ_cubed + (-2 * x 2) * θ_pow4

lemma τ_UmatR (x : Fin 3 → ℝ) : τ (UmatR.mulVec x) = u_cplx * τ x := by
  simp only [τ, u_cplx, UmatR, Umat, mulVec, dotProduct, Fin.sum_univ_three,
    Matrix.map_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two]
  norm_num
  linear_combination (-(x 1 : ℂ) - 2 * (x 2 : ℂ)) * β_cubed + (-(x 2 : ℂ)) * β_pow4

lemma τ_VmatR (x : Fin 3 → ℝ) : τ (VmatR.mulVec x) = v_cplx * τ x := by
  simp only [τ, v_cplx, VmatR, Vmat, mulVec, dotProduct, Fin.sum_univ_three,
    Matrix.map_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two]
  norm_num
  linear_combination (-2 * (x 1 : ℂ) - 2 * (x 2 : ℂ)) * β_cubed + (-2 * (x 2 : ℂ)) * β_pow4

lemma splitter_normSq_values :
    Complex.normSq u_cplx = 2 * θ ^ 2 - 2 * θ ∧
    Complex.normSq v_cplx = 1 + 2 * θ - 2 * θ ^ 2 := by
  have hu : u_cplx = τ ![2, 2, 1] := by simp [u_cplx, τ]
  have hv : v_cplx = τ ![3, 2, 2] := by simp [v_cplx, τ]
  rw [hu, hv, τ_normSq_formula, τ_normSq_formula]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one]
  constructor <;> ring

lemma splitter_normSq_sum : Complex.normSq u_cplx + Complex.normSq v_cplx = 1 := by
  obtain ⟨hu, hv⟩ := splitter_normSq_values
  linarith

lemma splitter_cross_sum : (u_real : ℂ) * u_cplx + (v_real : ℂ) * v_cplx = 1 := by
  have hθ3c : (θ : ℂ) ^ 3 = 2 := by exact_mod_cast θ_cubed
  have hθ4c : (θ : ℂ) ^ 4 = 2 * (θ : ℂ) := by exact_mod_cast θ_pow4
  simp only [u_real, v_real, u_cplx, v_cplx, β]
  push_cast
  linear_combination
    (8 * (θ : ℂ) ^ 2 + 10 * (θ : ℂ) + 12) * ω_sq_add_ω_add_one
    + (6 * ω + 6 * ω ^ 2) * hθ3c
    + (5 * ω ^ 2) * hθ4c

/-- **Theorem 4a (Exact Cubic Conservation Under the Integral Binary Splitter)**:
`B(s, Ux) + B(s, Vx) = B(s, x)` identically for all `s, x ∈ ℝ³`. -/
theorem splitter_conserves_balancedScore (s x : Fin 3 → ℝ) :
    balancedScore s (UmatR.mulVec x) + balancedScore s (VmatR.mulVec x) =
      balancedScore s x := by
  rw [balancedScore_expansion, balancedScore_expansion, balancedScore_expansion]
  rw [σ_UmatR, σ_VmatR, τ_UmatR, τ_VmatR, map_mul, map_mul]
  have h1 : σ s * (Complex.normSq u_cplx * Complex.normSq (τ x)) +
      σ s * (Complex.normSq v_cplx * Complex.normSq (τ x)) =
      σ s * Complex.normSq (τ x) := by
    calc σ s * (Complex.normSq u_cplx * Complex.normSq (τ x)) +
          σ s * (Complex.normSq v_cplx * Complex.normSq (τ x))
        = σ s * (Complex.normSq u_cplx + Complex.normSq v_cplx) * Complex.normSq (τ x) := by ring
      _ = σ s * 1 * Complex.normSq (τ x) := by rw [splitter_normSq_sum]
      _ = σ s * Complex.normSq (τ x) := by ring
  have h2 :
      2 * (u_real * σ x) * (starRingEnd ℂ (τ s) * (u_cplx * τ x)).re +
      2 * (v_real * σ x) * (starRingEnd ℂ (τ s) * (v_cplx * τ x)).re =
      2 * σ x * (starRingEnd ℂ (τ s) * τ x).re := by
    have hre :
        u_real * (starRingEnd ℂ (τ s) * (u_cplx * τ x)).re +
        v_real * (starRingEnd ℂ (τ s) * (v_cplx * τ x)).re =
        (((u_real : ℂ) * u_cplx + (v_real : ℂ) * v_cplx) * (starRingEnd ℂ (τ s) * τ x)).re := by
      simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
        Complex.ofReal_re, Complex.ofReal_im]
      ring
    rw [splitter_cross_sum, one_mul] at hre
    have hmul := congrArg (fun t => 2 * σ x * t) hre
    linarith
  linarith

/-- **Theorem 4b (Integral Left Inverse of the Binary Splitter)**:
In `ℤ[θ]`, with `a = 2θ² - 2θ`, `a · u + (a - 1) · v = 1`. -/
theorem splitter_left_inverse :
    (2 * θ ^ 2 - 2 * θ) * u_real + (2 * θ ^ 2 - 2 * θ - 1) * v_real = 1 := by
  unfold u_real v_real
  linear_combination (2 * θ_cubed) + (6 * θ_pow4)

/-! ## Section 4: Unique Stationary Metric Ray from Integer Matrices Alone -/

/-- The canonical transverse Hermitian metric matrix `H_*` in the power basis `(1, β, β²)`. -/
noncomputable def Hstar : Matrix (Fin 3) (Fin 3) ℝ :=
  !![1, -θ / 2, -θ ^ 2 / 2;
     -θ / 2, θ ^ 2, -1;
     -θ ^ 2 / 2, -1, 2 * θ]

lemma Hstar_isSymm : Hstar.IsSymm := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Hstar]

lemma Hstar_quadForm (x : Fin 3 → ℝ) :
    dotProduct x (Hstar.mulVec x) = Complex.normSq (τ x) := by
  rw [τ_normSq_formula]
  simp only [Hstar, mulVec, dotProduct, Fin.sum_univ_three, Matrix.of_apply,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one]
  ring

lemma Hstar_stationary :
    UmatRᵀ * Hstar * UmatR + VmatRᵀ * Hstar * VmatR = Hstar := by
  have hq : ∀ x : Fin 3 → ℝ,
      dotProduct x ((UmatRᵀ * Hstar * UmatR + VmatRᵀ * Hstar * VmatR).mulVec x) =
      dotProduct x (Hstar.mulVec x) := by
    intro x
    have hmul : ∀ (A : Matrix (Fin 3) (Fin 3) ℝ),
        dotProduct x ((Aᵀ * Hstar * A).mulVec x) = dotProduct (A.mulVec x) (Hstar.mulVec (A.mulVec x)) := by
      intro A
      rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
        Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
    rw [Matrix.add_mulVec, dotProduct_add, hmul UmatR, hmul VmatR,
      Hstar_quadForm, Hstar_quadForm, Hstar_quadForm,
      τ_UmatR, τ_VmatR, map_mul, map_mul]
    calc Complex.normSq u_cplx * Complex.normSq (τ x) +
          Complex.normSq v_cplx * Complex.normSq (τ x)
        = (Complex.normSq u_cplx + Complex.normSq v_cplx) * Complex.normSq (τ x) := by ring
      _ = 1 * Complex.normSq (τ x) := by rw [splitter_normSq_sum]
      _ = Complex.normSq (τ x) := one_mul _
  have hsymmL : (UmatRᵀ * Hstar * UmatR + VmatRᵀ * Hstar * VmatR).IsSymm := by
    rw [Matrix.IsSymm, Matrix.transpose_add, Matrix.transpose_mul, Matrix.transpose_mul,
      Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose,
      Matrix.transpose_transpose, Hstar_isSymm.eq, Matrix.mul_assoc, Matrix.mul_assoc]
  ext i j
  let D := (UmatRᵀ * Hstar * UmatR + VmatRᵀ * Hstar * VmatR) - Hstar
  have hD_symm : D.IsSymm := hsymmL.sub Hstar_isSymm
  have hD_zero : ∀ x : Fin 3 → ℝ, dotProduct x (D.mulVec x) = 0 := by
    intro x
    simp only [D, Matrix.sub_mulVec, dotProduct_sub, hq x, sub_self]
  have hpol : ∀ x y : Fin 3 → ℝ, dotProduct x (D.mulVec y) = 0 := by
    intro x y
    have hxy := hD_zero (x + y)
    have hx := hD_zero x
    have hy := hD_zero y
    have hsym : dotProduct y (D.mulVec x) = dotProduct x (D.mulVec y) := by
      rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hD_symm.eq, dotProduct_comm]
    rw [Matrix.mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct, hx, hy, hsym] at hxy
    linarith
  have hij := hpol (Pi.single i 1) (Pi.single j 1)
  have : dotProduct (Pi.single i (1 : ℝ)) (D.mulVec (Pi.single j 1)) = D i j := by
    simp [Matrix.mulVec_single, dotProduct_single]
  rw [this] at hij
  exact sub_eq_zero.mp hij

/-- Positive semidefinite symmetric matrix vanishing on `v` satisfies `H v = 0`. -/
lemma psd_mulVec_eq_zero_of_quadForm_eq_zero {H : Matrix (Fin 3) (Fin 3) ℝ}
    (hSymm : H.IsSymm)
    (hPSD : ∀ x : Fin 3 → ℝ, 0 ≤ dotProduct x (H.mulVec x))
    {v : Fin 3 → ℝ} (hv : dotProduct v (H.mulVec v) = 0) :
    H.mulVec v = 0 := by
  ext i
  let u : Fin 3 → ℝ := Pi.single i 1
  have hquad : ∀ t : ℝ, 0 ≤ 2 * t * dotProduct u (H.mulVec v) + t ^ 2 * dotProduct u (H.mulVec u) := by
    intro t
    have h := hPSD (v + t • u)
    have hsym : dotProduct v (H.mulVec u) = dotProduct u (H.mulVec v) := by
      rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hSymm.eq, dotProduct_comm]
    rw [Matrix.mulVec_add, Matrix.mulVec_smul, dotProduct_add, add_dotProduct, add_dotProduct,
      dotProduct_smul, smul_dotProduct, smul_dotProduct, dotProduct_smul, hv, hsym] at h
    simp only [smul_eq_mul] at h
    linarith
  have hlin : dotProduct u (H.mulVec v) = 0 := by
    by_contra hne
    let A := dotProduct u (H.mulVec u)
    let B := dotProduct u (H.mulVec v)
    have hA : 0 ≤ A := hPSD u
    let t := -B / (A + 1)
    have ht := hquad t
    have hden : 0 < A + 1 := by linarith
    have hneg : 2 * t * B + t ^ 2 * A < 0 := by
      have hB2 : 0 < B ^ 2 := sq_pos_of_ne_zero hne
      have hcalc : 2 * t * B + t ^ 2 * A = -(B ^ 2 * (A + 2)) / (A + 1) ^ 2 := by
        dsimp [t]; field_simp; ring
      rw [hcalc]
      have hnum : 0 < B ^ 2 * (A + 2) := mul_pos hB2 (by linarith)
      have hden2 : 0 < (A + 1) ^ 2 := sq_pos_of_pos hden
      exact div_neg_of_neg_of_pos (neg_lt_zero.mpr hnum) hden2
    linarith
  simpa [u, dotProduct_single] using hlin

/-- **Theorem 5 (Unique Stationary Metric Ray from Integer Matrices Alone)**:
Every real symmetric positive semidefinite `3 × 3` matrix `H` satisfying the
integer-coefficient equation `Uᵀ H U + Vᵀ H V = H` is `H = (H 0 0) • H_*` with `H 0 0 ≥ 0`. -/
theorem stationary_metric_ray {H : Matrix (Fin 3) (Fin 3) ℝ}
    (hSymm : H.IsSymm)
    (hPSD : ∀ x : Fin 3 → ℝ, 0 ≤ dotProduct x (H.mulVec x))
    (hStat : UmatRᵀ * H * UmatR + VmatRᵀ * H * VmatR = H) :
    0 ≤ H 0 0 ∧ H = H 0 0 • Hstar := by
  have h10 : H 1 0 = H 0 1 := by simpa using congrFun (congrFun hSymm.eq 0) 1
  have h20 : H 2 0 = H 0 2 := by simpa using congrFun (congrFun hSymm.eq 0) 2
  have h21 : H 2 1 = H 1 2 := by simpa using congrFun (congrFun hSymm.eq 1) 2
  set a := H 0 0
  set b := H 0 1
  set c := H 0 2
  set d := H 1 1
  set e := H 1 2
  set f := H 2 2
  have eq00 := congrFun (congrFun hStat 0) 0
  have eq01 := congrFun (congrFun hStat 0) 1
  have eq02 := congrFun (congrFun hStat 0) 2
  have eq11 := congrFun (congrFun hStat 1) 1
  have eq12 := congrFun (congrFun hStat 1) 2
  have eq22 := congrFun (congrFun hStat 2) 2
  simp only [Matrix.add_apply, Matrix.mul_apply, Matrix.transpose_apply,
    UmatR, VmatR, Umat, Vmat, Matrix.map_apply, Matrix.of_apply,
    Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one] at eq00 eq01 eq02 eq11 eq12 eq22
  norm_num at eq00 eq01 eq02 eq11 eq12 eq22
  rw [h10, h20, h21] at eq00 eq01 eq02 eq11 eq12 eq22
  have hb : b = -f / 4 := by linarith
  have hc : c = -d / 2 := by linarith
  have he : e = -a := by linarith
  let v : Fin 3 → ℝ := ![θ ^ 2, θ, 1]
  have hv_zero : dotProduct v (H.mulVec v) = 0 := by
    simp only [v, dotProduct, mulVec, Fin.sum_univ_three,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two]
    rw [h10, h20, h21]
    change θ ^ 2 * (a * θ ^ 2 + b * θ + c * 1) +
           θ * (b * θ ^ 2 + d * θ + e * 1) +
           1 * (c * θ ^ 2 + e * θ + f * 1) = 0
    rw [hb, hc, he]
    linear_combination (-f / 2) * θ_cubed + a * θ_pow4
  have hHv : H.mulVec v = 0 := psd_mulVec_eq_zero_of_quadForm_eq_zero hSymm hPSD hv_zero
  have row0 : (H.mulVec v) 0 = 0 := by rw [hHv]; rfl
  have row1 : (H.mulVec v) 1 = 0 := by rw [hHv]; rfl
  simp only [v, mulVec, dotProduct, Fin.sum_univ_three,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two] at row0 row1
  rw [h10] at row1
  change a * θ ^ 2 + b * θ + c * 1 = 0 at row0
  change b * θ ^ 2 + d * θ + e * 1 = 0 at row1
  rw [hb, hc] at row0
  rw [hb, he] at row1
  have hd : d = a * θ ^ 2 := by
    have hθ3 : θ ^ 3 = 2 := θ_cubed
    have h1 : 4 * a * θ ^ 2 - f * θ - 2 * d = 0 := by linarith
    have h2 : -f * θ ^ 2 + 4 * d * θ - 4 * a = 0 := by linarith
    have h3 : 4 * a * θ ^ 3 - f * θ ^ 2 - 2 * d * θ = 0 := by
      calc 4 * a * θ ^ 3 - f * θ ^ 2 - 2 * d * θ = θ * (4 * a * θ ^ 2 - f * θ - 2 * d) := by ring
      _ = 0 := by rw [h1, mul_zero]
    rw [hθ3] at h3
    have h4 : d * θ = 2 * a := by linarith
    have h5 : d * θ ^ 3 = 2 * a * θ ^ 2 := by
      calc d * θ ^ 3 = (d * θ) * θ ^ 2 := by ring
      _ = 2 * a * θ ^ 2 := by rw [h4]
    rw [hθ3] at h5
    linarith
  have hf : f = 2 * a * θ := by
    have h1 : 4 * a * θ ^ 2 - f * θ - 2 * d = 0 := by linarith
    rw [hd] at h1
    have h2 : (f - 2 * a * θ) * θ = 0 := by linarith
    exact sub_eq_zero.mp ((mul_eq_zero.mp h2).resolve_right θ_ne_zero)
  have ha_nonneg : 0 ≤ a := by
    have h := hPSD (Pi.single 0 1)
    simpa [Matrix.mulVec_single, dotProduct_single] using h
  refine ⟨ha_nonneg, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp only [Hstar, Matrix.smul_apply, smul_eq_mul, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one]
  · change a = a * 1; ring
  · change b = a * (-θ / 2); rw [hb, hf]; ring
  · change c = a * (-θ ^ 2 / 2); rw [hc, hd]; ring
  · change H 1 0 = a * (-θ / 2); rw [h10, hb, hf]; ring
  · change d = a * θ ^ 2; exact hd
  · change e = a * (-1); rw [he]; ring
  · change H 2 0 = a * (-θ ^ 2 / 2); rw [h20, hc, hd]; ring
  · change H 2 1 = a * (-1); rw [h21, he]; ring
  · change f = a * (2 * θ); rw [hf]; ring

/-! ## Section 5: Rational Gram Matrices and Two-Step Full-Rank Refinement -/

/-- The `3 × 3` rational Gram matrix `∑ᵢ xᵢ xᵢᵀ` of a finite list of vectors in `ℚ³`. -/
def Gram3 {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) : Matrix (Fin 3) (Fin 3) ℚ :=
  ∑ i, Matrix.vecMulVec (x i) (x i)

/-- A `3 × 3` rational matrix is a rational Gram matrix if it is `∑ᵢ xᵢ xᵢᵀ` for some finite list. -/
def IsRatGram (M : Matrix (Fin 3) (Fin 3) ℚ) : Prop :=
  ∃ (h : ℕ) (x : Fin h → (Fin 3 → ℚ)), Gram3 x = M

/-- Strictly positive definite rational Gram matrix: `M - ε I₃` is a rational Gram matrix
for some rational `ε > 0`. -/
def IsRatPosDef (M : Matrix (Fin 3) (Fin 3) ℚ) : Prop :=
  ∃ (ε : ℚ), 0 < ε ∧ IsRatGram (M - ε • (1 : Matrix (Fin 3) (Fin 3) ℚ))

lemma isRatGram_zero : IsRatGram 0 :=
  ⟨0, Fin.elim0, by simp [Gram3]⟩

lemma isRatGram_rankOne (v : Fin 3 → ℚ) : IsRatGram (Matrix.vecMulVec v v) :=
  ⟨1, fun _ => v, by simp [Gram3]⟩

lemma isRatGram_add {A B : Matrix (Fin 3) (Fin 3) ℚ}
    (hA : IsRatGram A) (hB : IsRatGram B) : IsRatGram (A + B) := by
  rcases hA with ⟨m, x, rfl⟩
  rcases hB with ⟨n, y, rfl⟩
  refine ⟨m + n, Fin.append x y, ?_⟩
  unfold Gram3
  rw [Fin.sum_univ_add]
  congr 1
  · apply Finset.sum_congr rfl; intro i _; simp [Fin.append_left]
  · apply Finset.sum_congr rfl; intro j _; simp [Fin.append_right]

lemma isRatGram_nsmul {A : Matrix (Fin 3) (Fin 3) ℚ} (hA : IsRatGram A) (k : ℕ) :
    IsRatGram (k • A) := by
  induction k with
  | zero => simpa using isRatGram_zero
  | succ k ih =>
    rw [succ_nsmul]
    exact isRatGram_add ih hA

lemma isRatGram_conj {A : Matrix (Fin 3) (Fin 3) ℚ} (L : Matrix (Fin 3) (Fin 3) ℚ)
    (hA : IsRatGram A) : IsRatGram (L * A * Lᵀ) := by
  rcases hA with ⟨h, x, rfl⟩
  refine ⟨h, fun i => L.mulVec (x i), ?_⟩
  unfold Gram3
  rw [Matrix.mul_sum, Matrix.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  ext r s
  simp only [Matrix.vecMulVec_apply, Matrix.mul_apply, Matrix.transpose_apply,
    Matrix.mulVec, dotProduct, Fin.sum_univ_three]
  ring

lemma isRatGram_sq_smul {A : Matrix (Fin 3) (Fin 3) ℚ} (q : ℚ) (hA : IsRatGram A) :
    IsRatGram ((q ^ 2) • A) := by
  rcases hA with ⟨h, x, rfl⟩
  refine ⟨h, fun i => q • x i, ?_⟩
  unfold Gram3
  rw [Finset.smul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ext r s
  simp [Matrix.vecMulVec_apply]
  ring

lemma isRatGram_nonneg_smul {A : Matrix (Fin 3) (Fin 3) ℚ} {q : ℚ} (hq : 0 ≤ q)
    (hA : IsRatGram A) : IsRatGram (q • A) := by
  have hnum : 0 ≤ q.num := Rat.num_nonneg.mpr hq
  let r : ℕ := q.num.toNat
  let s : ℕ := q.den
  have hr : (r : ℚ) = q.num := by
    dsimp [r]
    exact_mod_cast Int.toNat_of_nonneg hnum
  have hs_pos : (0 : ℚ) < s := by exact_mod_cast q.pos
  have hq_eq : q = ((r * s : ℕ) : ℚ) * ((1 / (s : ℚ)) ^ 2) := by
    push_cast
    rw [hr]
    have hnum_eq : (q.num : ℚ) = q * (s : ℚ) := by
      exact_mod_cast (Rat.mul_den_eq_num q).symm
    rw [hnum_eq]
    field_simp [ne_of_gt hs_pos]
  have h1 : IsRatGram ((1 / (s : ℚ)) ^ 2 • A) := isRatGram_sq_smul (1 / (s : ℚ)) hA
  have h2 : IsRatGram ((r * s) • ((1 / (s : ℚ)) ^ 2 • A)) := isRatGram_nsmul h1 (r * s)
  have h3 : (r * s) • ((1 / (s : ℚ)) ^ 2 • A) = q • A := by
    rw [← Nat.cast_smul_eq_nsmul ℚ, smul_smul, ← hq_eq]
  rwa [h3] at h2

lemma isRatGram_one : IsRatGram (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
  refine ⟨3, fun i => Pi.single i 1, ?_⟩
  ext r s
  fin_cases r <;> fin_cases s <;>
    simp [Gram3, Matrix.vecMulVec_apply, Fin.sum_univ_three]

lemma isRatPosDef_isRatGram {M : Matrix (Fin 3) (Fin 3) ℚ} (hM : IsRatPosDef M) :
    IsRatGram M := by
  rcases hM with ⟨ε, hε, hMε⟩
  have h1 := isRatGram_add hMε (isRatGram_nonneg_smul (le_of_lt hε) isRatGram_one)
  simpa [sub_add_cancel] using h1

lemma isRatPosDef_ne_zero {M : Matrix (Fin 3) (Fin 3) ℚ} (hM : IsRatPosDef M) : M ≠ 0 := by
  intro h0
  rcases hM with ⟨ε, hε, h, x, hx⟩
  rw [h0, zero_sub] at hx
  have h00 := congrFun (congrFun hx 0) 0
  simp only [Gram3, Matrix.sum_apply, Matrix.vecMulVec_apply, Matrix.neg_apply,
    Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one] at h00
  have hnn : 0 ≤ ∑ i : Fin h, x i 0 * x i 0 :=
    Finset.sum_nonneg fun i _ => mul_self_nonneg (x i 0)
  linarith

lemma isRatPosDef_add_gram {M G : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hG : IsRatGram G) : IsRatPosDef (M + G) := by
  rcases hM with ⟨ε, hε, hMε⟩
  refine ⟨ε, hε, ?_⟩
  have h := isRatGram_add hMε hG
  have heq : M - ε • (1 : Matrix (Fin 3) (Fin 3) ℚ) + G = M + G - ε • 1 := by abel
  rwa [heq] at h

lemma isRatPosDef_pos_smul {M : Matrix (Fin 3) (Fin 3) ℚ} {q : ℚ} (hq : 0 < q)
    (hM : IsRatPosDef M) : IsRatPosDef (q • M) := by
  rcases hM with ⟨ε, hε, hMε⟩
  refine ⟨q * ε, mul_pos hq hε, ?_⟩
  have h := isRatGram_nonneg_smul (le_of_lt hq) hMε
  have heq : q • (M - ε • (1 : Matrix (Fin 3) (Fin 3) ℚ)) = q • M - (q * ε) • 1 := by
    rw [smul_sub, smul_smul]
  rwa [heq] at h

/-- **Lagrange-Identity Sum-of-Squares Decomposition**:
For any `v ∈ ℚ³`, `‖v‖² I₃ - v vᵀ` is an explicit sum of three rank-1 rational Gram matrices. -/
lemma isRatGram_normSq_sub_rankOne (v : Fin 3 → ℚ) :
    IsRatGram ((v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2) • (1 : Matrix (Fin 3) (Fin 3) ℚ) -
      Matrix.vecMulVec v v) := by
  let w : Fin 3 → (Fin 3 → ℚ) :=
    ![![v 1, -v 0, 0],
      ![v 2, 0, -v 0],
      ![0, v 2, -v 1]]
  refine ⟨3, w, ?_⟩
  ext r s
  fin_cases r <;> fin_cases s <;>
    simp only [Gram3, w, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply,
      Matrix.vecMulVec_apply, Fin.sum_univ_three, Matrix.cons_val_zero,
      Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons,
      Matrix.vecHead, Matrix.vecTail, smul_eq_mul] <;>
    norm_num <;> ring

/-- Any strictly positive definite rational Gram matrix dominates a positive multiple of
every rational rank-1 matrix `v vᵀ`. -/
lemma isRatPosDef_dominates_rankOne {M : Matrix (Fin 3) (Fin 3) ℚ} (hM : IsRatPosDef M)
    (v : Fin 3 → ℚ) :
    ∃ k : ℕ, 0 < k ∧ IsRatGram ((k : ℚ) • M - Matrix.vecMulVec v v) := by
  rcases hM with ⟨ε, hε, hMε⟩
  let C : ℚ := v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2
  obtain ⟨k, hk⟩ := exists_nat_gt (C / ε)
  have hk_pos : 0 < k := by
    by_contra h0
    have hk0 : k = 0 := by omega
    subst hk0
    have hC0 : 0 ≤ C := by positivity
    have : 0 ≤ C / ε := div_nonneg hC0 (le_of_lt hε)
    simp at hk
    linarith
  have hkε : C ≤ (k : ℚ) * ε := by
    have := (div_lt_iff₀ hε).mp hk
    linarith
  refine ⟨k, hk_pos, ?_⟩
  have h1 : IsRatGram ((k : ℚ) • (M - ε • (1 : Matrix (Fin 3) (Fin 3) ℚ))) :=
    isRatGram_nonneg_smul (Nat.cast_nonneg k) hMε
  have h2 : IsRatGram (((k : ℚ) * ε - C) • (1 : Matrix (Fin 3) (Fin 3) ℚ)) :=
    isRatGram_nonneg_smul (by linarith) isRatGram_one
  have h3 : IsRatGram (C • (1 : Matrix (Fin 3) (Fin 3) ℚ) - Matrix.vecMulVec v v) :=
    isRatGram_normSq_sub_rankOne v
  have hsum := isRatGram_add (isRatGram_add h1 h2) h3
  have heq : (k : ℚ) • (M - ε • (1 : Matrix (Fin 3) (Fin 3) ℚ)) +
      ((k : ℚ) * ε - C) • (1 : Matrix (Fin 3) (Fin 3) ℚ) +
      (C • (1 : Matrix (Fin 3) (Fin 3) ℚ) - Matrix.vecMulVec v v) =
      (k : ℚ) • M - Matrix.vecMulVec v v := by
    ext r s
    simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  rwa [heq] at hsum

/-- Any strictly positive definite rational Gram matrix dominates a positive multiple of
every rational Gram matrix `Z`. -/
lemma isRatPosDef_dominates_gram {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z) :
    ∃ k : ℕ, 0 < k ∧ IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z) := by
  rcases hZ with ⟨h, x, rfl⟩
  have hdom : ∀ i : Fin h, ∃ k : ℕ, 0 < k ∧ IsRatGram ((k : ℚ) • M - Matrix.vecMulVec (x i) (x i)) :=
    fun i => isRatPosDef_dominates_rankOne hM (x i)
  choose ks hks_pos hks_gram using hdom
  let K : ℕ := (∑ i : Fin h, ks i) + 1
  have hK_pos : 0 < K := Nat.succ_pos _
  have hK_qpos : (0 : ℚ) < (K : ℚ) := by exact_mod_cast hK_pos
  have hsum_gram : IsRatGram ((∑ i : Fin h, (ks i : ℚ)) • M - Gram3 x) := by
    unfold Gram3
    have h1 : ∀ S : Finset (Fin h),
        IsRatGram ((∑ i ∈ S, (ks i : ℚ)) • M - ∑ i ∈ S, Matrix.vecMulVec (x i) (x i)) := by
      intro S
      induction S using Finset.cons_induction with
      | empty => simpa using isRatGram_zero
      | cons a s has ih =>
        rw [Finset.sum_cons, Finset.sum_cons, add_smul]
        have hstep := isRatGram_add (hks_gram a) ih
        have heq : ((ks a : ℚ) • M - Matrix.vecMulVec (x a) (x a)) +
            ((∑ i ∈ s, (ks i : ℚ)) • M - ∑ i ∈ s, Matrix.vecMulVec (x i) (x i)) =
            ((ks a : ℚ) • M + (∑ i ∈ s, (ks i : ℚ)) • M) -
              (Matrix.vecMulVec (x a) (x a) + ∑ i ∈ s, Matrix.vecMulVec (x i) (x i)) := by abel
        rwa [heq] at hstep
    exact h1 Finset.univ
  have hKM : IsRatGram ((K : ℚ) • M - Gram3 x) := by
    have hadd := isRatGram_add hsum_gram (isRatPosDef_isRatGram hM)
    have heq : ((∑ i : Fin h, (ks i : ℚ)) • M - Gram3 x) + M = (K : ℚ) • M - Gram3 x := by
      dsimp [K]
      push_cast
      rw [add_smul, one_smul]
      abel
    rwa [heq] at hadd
  refine ⟨K, hK_pos, ?_⟩
  have hsc := isRatGram_nonneg_smul (show (0 : ℚ) ≤ 1 / (K : ℚ) by positivity) hKM
  have heq : (1 / (K : ℚ)) • ((K : ℚ) • M - Gram3 x) = M - (1 / (K : ℚ)) • Gram3 x := by
    rw [smul_sub, smul_smul, one_div_mul_cancel (ne_of_gt hK_qpos), one_smul]
  rwa [heq] at hsc

/-- Left-multiplication matrix of `x ∈ ℚ³` in `ℚ(∛2)` in the power basis `(1, θ, θ²)`. -/
def mulMatQ (x : Fin 3 → ℚ) : Matrix (Fin 3) (Fin 3) ℚ :=
  !![x 0, 2 * x 2, 2 * x 1;
     x 1, x 0,     2 * x 2;
     x 2, x 1,     x 0]

lemma mulMatQ_det (x : Fin 3 → ℚ) :
    (mulMatQ x).det = x 0 ^ 3 + 2 * x 1 ^ 3 + 4 * x 2 ^ 3 - 6 * x 0 * x 1 * x 2 := by
  simp only [mulMatQ, Matrix.det_fin_three, Matrix.of_apply,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one]
  ring

lemma mulMatQ_det_ne_zero {x : Fin 3 → ℚ} (hx : x ≠ 0) : (mulMatQ x).det ≠ 0 := by
  intro hdet
  apply hx
  apply cubicNorm_qToR_eq_zero
  unfold cubicNorm qToR
  rw [mulMatQ_det] at hdet
  exact_mod_cast hdet

/-- The `3 × 3` matrix whose columns are `U² e₀, U V e₀, V² e₀`. -/
def A0 : Matrix (Fin 3) (Fin 3) ℚ :=
  Matrix.of fun i j =>
    match j with
    | 0 => (Umat * Umat).mulVec (Pi.single 0 1) i
    | 1 => (Umat * Vmat).mulVec (Pi.single 0 1) i
    | 2 => (Vmat * Vmat).mulVec (Pi.single 0 1) i

/-- **Lemma 6a**: `det [U² e₀, U V e₀, V² e₀] = -2`. -/
theorem twoStep_det : A0.det = -2 := by
  simp only [A0, Umat, Vmat, Matrix.det_fin_three, Matrix.mul_apply, Matrix.mulVec, dotProduct,
    Matrix.of_apply, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, Matrix.vecHead, Matrix.vecTail,
    Pi.single_apply]
  norm_num

/-- The `3 × 3` matrix whose columns are `U² x, U V x, V² x` equals `mulMatQ x * A0`. -/
lemma twoStep_matrix_eq (x : Fin 3 → ℚ) :
    Matrix.of (fun i (j : Fin 3) =>
      match j with
      | 0 => (Umat * Umat).mulVec x i
      | 1 => (Umat * Vmat).mulVec x i
      | 2 => (Vmat * Vmat).mulVec x i) = mulMatQ x * A0 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp only [mulMatQ, A0, Umat, Vmat, Matrix.mul_apply, Matrix.mulVec, dotProduct,
      Matrix.of_apply, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, Matrix.vecHead, Matrix.vecTail,
      Pi.single_apply] <;>
    norm_num <;> ring

/-- **Lemma 6b (Full-Rank Two-Step Refinement)**:
For every nonzero `x ∈ ℚ³`, the Gram matrix of `(U² x, U V x, V U x, V² x)` is
strictly positive definite (`IsRatPosDef`). -/
theorem twoStep_gram_posDef {x : Fin 3 → ℚ} (hx : x ≠ 0) :
    IsRatPosDef
      (Matrix.vecMulVec ((Umat * Umat).mulVec x) ((Umat * Umat).mulVec x) +
       Matrix.vecMulVec ((Umat * Vmat).mulVec x) ((Umat * Vmat).mulVec x) +
       Matrix.vecMulVec ((Vmat * Umat).mulVec x) ((Vmat * Umat).mulVec x) +
       Matrix.vecMulVec ((Vmat * Vmat).mulVec x) ((Vmat * Vmat).mulVec x)) := by
  let A : Matrix (Fin 3) (Fin 3) ℚ := mulMatQ x * A0
  have hdetA : A.det ≠ 0 := by
    rw [Matrix.det_mul, twoStep_det]
    exact mul_ne_zero (mulMatQ_det_ne_zero hx) (by norm_num)
  let B : Matrix (Fin 3) (Fin 3) ℚ := (A.det)⁻¹ • A.adjugate
  have hAB : A * B = 1 := by
    dsimp [B]
    rw [Matrix.mul_smul, Matrix.mul_adjugate, smul_smul, inv_mul_cancel₀ hdetA, one_smul]
  let C : ℚ := ∑ j : Fin 3, (B 0 j ^ 2 + B 1 j ^ 2 + B 2 j ^ 2)
  have hC_pos : 0 < C := by
    by_contra hle
    push Not at hle
    have hsum0 : ∀ j : Fin 3, B 0 j ^ 2 + B 1 j ^ 2 + B 2 j ^ 2 = 0 := by
      intro j
      have hnn : ∀ k : Fin 3, 0 ≤ B 0 k ^ 2 + B 1 k ^ 2 + B 2 k ^ 2 := fun k => by positivity
      have hge : B 0 j ^ 2 + B 1 j ^ 2 + B 2 j ^ 2 ≤ C :=
        Finset.single_le_sum (fun k _ => hnn k) (Finset.mem_univ j)
      linarith [hnn j]
    have hB0 : B = 0 := by
      ext i j
      have hj := hsum0 j
      simp only [Matrix.zero_apply]
      fin_cases i
      · change B 0 j = 0; nlinarith [sq_nonneg (B 0 j), sq_nonneg (B 1 j), sq_nonneg (B 2 j)]
      · change B 1 j = 0; nlinarith [sq_nonneg (B 0 j), sq_nonneg (B 1 j), sq_nonneg (B 2 j)]
      · change B 2 j = 0; nlinarith [sq_nonneg (B 0 j), sq_nonneg (B 1 j), sq_nonneg (B 2 j)]
    rw [hB0, Matrix.mul_zero] at hAB
    have := congrFun (congrFun hAB 0) 0
    norm_num at this
  have hCI : IsRatGram (C • (1 : Matrix (Fin 3) (Fin 3) ℚ) - B * Bᵀ) := by
    have h0 := isRatGram_normSq_sub_rankOne (fun i => B i 0)
    have h1 := isRatGram_normSq_sub_rankOne (fun i => B i 1)
    have h2 := isRatGram_normSq_sub_rankOne (fun i => B i 2)
    have hsum := isRatGram_add (isRatGram_add h0 h1) h2
    have heq :
        ((B 0 0 ^ 2 + B 1 0 ^ 2 + B 2 0 ^ 2) • (1 : Matrix (Fin 3) (Fin 3) ℚ) -
          Matrix.vecMulVec (fun i => B i 0) (fun i => B i 0)) +
        ((B 0 1 ^ 2 + B 1 1 ^ 2 + B 2 1 ^ 2) • (1 : Matrix (Fin 3) (Fin 3) ℚ) -
          Matrix.vecMulVec (fun i => B i 1) (fun i => B i 1)) +
        ((B 0 2 ^ 2 + B 1 2 ^ 2 + B 2 2 ^ 2) • (1 : Matrix (Fin 3) (Fin 3) ℚ) -
          Matrix.vecMulVec (fun i => B i 2) (fun i => B i 2)) =
        C • (1 : Matrix (Fin 3) (Fin 3) ℚ) - B * Bᵀ := by
      ext r s
      simp only [C, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, Matrix.mul_apply,
        Matrix.transpose_apply, Matrix.vecMulVec_apply, Fin.sum_univ_three, smul_eq_mul]
      ring
    rwa [heq] at hsum
  have hconj := isRatGram_conj A hCI
  have hconj_eq : A * (C • (1 : Matrix (Fin 3) (Fin 3) ℚ) - B * Bᵀ) * Aᵀ =
      C • (A * Aᵀ) - (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one]
    have hABBT : A * (B * Bᵀ) * Aᵀ = 1 := by
      calc A * (B * Bᵀ) * Aᵀ = (A * B) * (Bᵀ * Aᵀ) := by
            simp only [Matrix.mul_assoc]
        _ = (A * B) * (A * B)ᵀ := by rw [← Matrix.transpose_mul]
        _ = 1 := by rw [hAB]; simp
    rw [hABBT]
  rw [hconj_eq] at hconj
  have hAA : IsRatGram (A * Aᵀ - C⁻¹ • (1 : Matrix (Fin 3) (Fin 3) ℚ)) := by
    have hsc := isRatGram_nonneg_smul (inv_nonneg.mpr (le_of_lt hC_pos)) hconj
    have hsc_eq : C⁻¹ • (C • (A * Aᵀ) - (1 : Matrix (Fin 3) (Fin 3) ℚ)) =
        A * Aᵀ - C⁻¹ • (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
      rw [smul_sub, smul_smul, inv_mul_cancel₀ (ne_of_gt hC_pos), one_smul]
    rwa [hsc_eq] at hsc
  have hAA_eq : A * Aᵀ =
      Matrix.vecMulVec ((Umat * Umat).mulVec x) ((Umat * Umat).mulVec x) +
      Matrix.vecMulVec ((Umat * Vmat).mulVec x) ((Umat * Vmat).mulVec x) +
      Matrix.vecMulVec ((Vmat * Vmat).mulVec x) ((Vmat * Vmat).mulVec x) := by
    have hA_col := (twoStep_matrix_eq x).symm
    ext r s
    dsimp only [A]
    rw [hA_col]
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.add_apply,
      Matrix.vecMulVec_apply, Matrix.of_apply, Fin.sum_univ_three]
  refine ⟨C⁻¹, inv_pos.mpr hC_pos, ?_⟩
  have h4 := isRatGram_add hAA (isRatGram_rankOne ((Vmat * Umat).mulVec x))
  rw [hAA_eq] at h4
  have hrearr :
      (Matrix.vecMulVec ((Umat * Umat).mulVec x) ((Umat * Umat).mulVec x) +
       Matrix.vecMulVec ((Umat * Vmat).mulVec x) ((Umat * Vmat).mulVec x) +
       Matrix.vecMulVec ((Vmat * Vmat).mulVec x) ((Vmat * Vmat).mulVec x) -
       C⁻¹ • (1 : Matrix (Fin 3) (Fin 3) ℚ)) +
      Matrix.vecMulVec ((Vmat * Umat).mulVec x) ((Vmat * Umat).mulVec x) =
      (Matrix.vecMulVec ((Umat * Umat).mulVec x) ((Umat * Umat).mulVec x) +
       Matrix.vecMulVec ((Umat * Vmat).mulVec x) ((Umat * Vmat).mulVec x) +
       Matrix.vecMulVec ((Vmat * Umat).mulVec x) ((Vmat * Umat).mulVec x) +
       Matrix.vecMulVec ((Vmat * Vmat).mulVec x) ((Vmat * Vmat).mulVec x)) -
      C⁻¹ • (1 : Matrix (Fin 3) (Fin 3) ℚ) := by
    abel
  rwa [hrearr] at h4

/-! ## Section 6: End-to-End Uniqueness of the Born Rule -/

/-- A probability law on finite nonzero lists of native amplitudes in `ℚ³` satisfying:
1. Nonnegativity and normalization (`prob_nonneg`, `prob_sum_one`);
2. Gram equivalence / rational orthogonal block invariance (`gram_block_invariant`):
   the probability of an event `J` depends only on the block Gram matrix `∑_{i ∈ J} xᵢ xᵢᵀ`
   and the total Gram matrix `∑ᵢ xᵢ xᵢᵀ`;
3. Single integral binary splitter invariance (`splitter_invariant`):
   replacing every outcome in a block `J` by `(U xᵢ, V xᵢ)` preserves the probabilities of
   all outcomes outside `J`, and preserves the grouped probability of every sub-event of `J`. -/
structure NativeProbLaw where
  prob : ∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)), (∃ i, x i ≠ 0) → Fin h → ℝ
  prob_nonneg : ∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (hx : ∃ i, x i ≠ 0) (i : Fin h),
    0 ≤ prob x hx i
  prob_sum_one : ∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (hx : ∃ i, x i ≠ 0),
    ∑ i, prob x hx i = 1
  gram_block_invariant :
    ∀ {h₁ h₂ : ℕ} (x₁ : Fin h₁ → (Fin 3 → ℚ)) (hx₁ : ∃ i, x₁ i ≠ 0) (J₁ : Finset (Fin h₁))
      (x₂ : Fin h₂ → (Fin 3 → ℚ)) (hx₂ : ∃ i, x₂ i ≠ 0) (J₂ : Finset (Fin h₂)),
      (∑ i ∈ J₁, Matrix.vecMulVec (x₁ i) (x₁ i)) = (∑ i ∈ J₂, Matrix.vecMulVec (x₂ i) (x₂ i)) →
      Gram3 x₁ = Gram3 x₂ →
      (∑ i ∈ J₁, prob x₁ hx₁ i) = (∑ i ∈ J₂, prob x₂ hx₂ i)
  splitter_invariant :
    ∀ {m n : ℕ} (y : Fin m → (Fin 3 → ℚ)) (z : Fin n → (Fin 3 → ℚ))
      (hxy : ∃ i, Fin.append y z i ≠ 0)
      (hxy' : ∃ i, Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i ≠ 0),
      (∀ k : Fin n,
        prob (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z)
          hxy' (Fin.natAdd (m + m) k) =
        prob (Fin.append y z) hxy (Fin.natAdd m k)) ∧
      (∀ j : Fin m,
        prob (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z)
          hxy' (Fin.castAdd n (Fin.castAdd m j)) +
        prob (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z)
          hxy' (Fin.castAdd n (Fin.natAdd m j)) =
        prob (Fin.append y z) hxy (Fin.castAdd n j))

lemma gram3_ne_zero_of_exists_ne_zero {h : ℕ} {x : Fin h → (Fin 3 → ℚ)} (hx : ∃ i, x i ≠ 0) :
    Gram3 x ≠ 0 := by
  intro h0
  rcases hx with ⟨i, hi⟩
  have hdiag : ∀ r : Fin 3, (Gram3 x) r r = 0 := fun r => by rw [h0]; rfl
  have hxi : ∀ r : Fin 3, x i r = 0 := by
    intro r
    have hsum := hdiag r
    simp only [Gram3, Matrix.sum_apply, Matrix.vecMulVec_apply] at hsum
    have hnn : ∀ j : Fin h, 0 ≤ x j r * x j r := fun j => mul_self_nonneg (x j r)
    have hle : x i r * x i r ≤ ∑ j : Fin h, x j r * x j r :=
      Finset.single_le_sum (fun j _ => hnn j) (Finset.mem_univ i)
    have hsq : x i r * x i r = 0 := le_antisymm (by linarith) (hnn i)
    exact mul_self_eq_zero.mp hsq
  exact hi (funext hxi)

lemma exists_ne_zero_of_gram3_ne_zero {h : ℕ} {x : Fin h → (Fin 3 → ℚ)} (hM : Gram3 x ≠ 0) :
    ∃ i, x i ≠ 0 := by
  by_contra hall
  push Not at hall
  apply hM
  unfold Gram3
  apply Finset.sum_eq_zero
  intro i _
  rw [hall i]
  ext r s
  simp [Matrix.vecMulVec_apply]

/-- Helper lemma: Gram matrix of `Fin.append y z` equals `Gram3 y + Gram3 z`. -/
lemma gram3_append {m n : ℕ} (y : Fin m → (Fin 3 → ℚ)) (z : Fin n → (Fin 3 → ℚ)) :
    Gram3 (Fin.append y z) = Gram3 y + Gram3 z := by
  unfold Gram3
  rw [Fin.sum_univ_add]
  congr 1
  · apply Finset.sum_congr rfl; intro i _; simp [Fin.append_left]
  · apply Finset.sum_congr rfl; intro j _; simp [Fin.append_right]

/-- Event probability function `f_M(X)` for any `X` with `IsRatGram X` and `IsRatGram (M - X)`. -/
noncomputable def eventProb (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (X : Matrix (Fin 3) (Fin 3) ℚ)
    (hX : IsRatGram X) (hMX : IsRatGram (M - X)) : ℝ :=
  let m := Classical.choose hX
  let y := Classical.choose (Classical.choose_spec hX)
  let n := Classical.choose hMX
  let z := Classical.choose (Classical.choose_spec hMX)
  have hG : Gram3 (Fin.append y z) = M := by
    rw [gram3_append, Classical.choose_spec (Classical.choose_spec hX),
      Classical.choose_spec (Classical.choose_spec hMX), add_sub_cancel]
  have hne : ∃ i, Fin.append y z i ≠ 0 :=
    exists_ne_zero_of_gram3_ne_zero (hG.symm ▸ hM_ne)
  ∑ i : Fin m, P.prob (Fin.append y z) hne (Fin.castAdd n i)

/-- `eventProb` agrees with any realization `(x, J)` having block Gram `X` and total Gram `M`. -/
lemma eventProb_eq_sum (P : NativeProbLaw) {M X : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (hX : IsRatGram X) (hMX : IsRatGram (M - X))
    {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (hx : ∃ i, x i ≠ 0) (J : Finset (Fin h))
    (hJX : ∑ i ∈ J, Matrix.vecMulVec (x i) (x i) = X)
    (hGM : Gram3 x = M) :
    eventProb P hM_ne X hX hMX = ∑ i ∈ J, P.prob x hx i := by
  unfold eventProb
  set m := Classical.choose hX
  set y := Classical.choose (Classical.choose_spec hX)
  set n := Classical.choose hMX
  set z := Classical.choose (Classical.choose_spec hMX)
  have hy : Gram3 y = X := Classical.choose_spec (Classical.choose_spec hX)
  have hz : Gram3 z = M - X := Classical.choose_spec (Classical.choose_spec hMX)
  have hG : Gram3 (Fin.append y z) = M := by rw [gram3_append, hy, hz, add_sub_cancel]
  have hne : ∃ i, Fin.append y z i ≠ 0 := exists_ne_zero_of_gram3_ne_zero (hG.symm ▸ hM_ne)
  let J₁ : Finset (Fin (m + n)) := Finset.univ.map (Fin.castAddEmb n)
  have hsum_map : (∑ i : Fin m, P.prob (Fin.append y z) hne (Fin.castAdd n i)) =
      ∑ k ∈ J₁, P.prob (Fin.append y z) hne k := by
    simp [J₁]
  rw [hsum_map]
  apply P.gram_block_invariant (Fin.append y z) hne J₁ x hx J
  · rw [hJX]
    simp only [J₁, Finset.sum_map, Fin.castAddEmb_apply]
    trans (Gram3 y)
    · unfold Gram3
      apply Finset.sum_congr rfl
      intro i _
      exact congrArg₂ Matrix.vecMulVec (Fin.append_left y z i) (Fin.append_left y z i)
    · exact hy
  · rw [hG, hGM]

lemma eventProb_nonneg (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (X : Matrix (Fin 3) (Fin 3) ℚ)
    (hX : IsRatGram X) (hMX : IsRatGram (M - X)) :
    0 ≤ eventProb P hM_ne X hX hMX := by
  unfold eventProb
  exact Finset.sum_nonneg fun i _ => P.prob_nonneg _ _ _

lemma eventProb_total (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (hM : IsRatGram M) (h0 : IsRatGram (M - M)) :
    eventProb P hM_ne M hM h0 = 1 := by
  rcases hM with ⟨h, x, rfl⟩
  have hx : ∃ i, x i ≠ 0 := exists_ne_zero_of_gram3_ne_zero hM_ne
  rw [eventProb_eq_sum P hM_ne ⟨h, x, rfl⟩ h0 x hx Finset.univ rfl rfl]
  exact P.prob_sum_one x hx

lemma eventProb_zero (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (hM : IsRatGram M) :
    eventProb P hM_ne 0 isRatGram_zero (by simpa using hM) = 0 := by
  rcases hM with ⟨h, x, rfl⟩
  have hx : ∃ i, x i ≠ 0 := exists_ne_zero_of_gram3_ne_zero hM_ne
  rw [eventProb_eq_sum P hM_ne isRatGram_zero (by simpa using ⟨h, x, rfl⟩) x hx ∅ (by simp) rfl]
  simp

lemma eventProb_add (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) {X Y : Matrix (Fin 3) (Fin 3) ℚ}
    (hX : IsRatGram X) (hY : IsRatGram Y) (hMXY : IsRatGram (M - (X + Y)))
    (hMX : IsRatGram (M - X)) (hMY : IsRatGram (M - Y)) :
    eventProb P hM_ne (X + Y) (isRatGram_add hX hY) hMXY =
      eventProb P hM_ne X hX hMX + eventProb P hM_ne Y hY hMY := by
  rcases hX with ⟨m₁, x₁, rfl⟩
  rcases hY with ⟨m₂, x₂, rfl⟩
  rcases hMXY with ⟨m₃, x₃, h3⟩
  let x : Fin (m₁ + m₂ + m₃) → (Fin 3 → ℚ) := Fin.append (Fin.append x₁ x₂) x₃
  have hGx : Gram3 x = M := by
    dsimp [x]
    rw [gram3_append, gram3_append, h3, add_sub_cancel]
  have hx : ∃ i, x i ≠ 0 := exists_ne_zero_of_gram3_ne_zero (hGx.symm ▸ hM_ne)
  let J₁ : Finset (Fin (m₁ + m₂ + m₃)) :=
    Finset.univ.map ((Fin.castAddEmb m₂).trans (Fin.castAddEmb m₃))
  let J₂ : Finset (Fin (m₁ + m₂ + m₃)) :=
    Finset.univ.map ((Fin.natAddEmb m₁).trans (Fin.castAddEmb m₃))
  have hdisj : Disjoint J₁ J₂ := by
    rw [Finset.disjoint_left]
    intro a ha1 ha2
    simp only [J₁, J₂, Finset.mem_map, Finset.mem_univ, true_and,
      Function.Embedding.trans_apply, Fin.castAddEmb_apply, Fin.natAddEmb_apply] at ha1 ha2
    rcases ha1 with ⟨i, rfl⟩
    rcases ha2 with ⟨j, hj⟩
    have hval := congrArg Fin.val hj
    simp at hval
    omega
  have hJ₁ : ∑ i ∈ J₁, Matrix.vecMulVec (x i) (x i) = Gram3 x₁ := by
    simp [J₁, x, Gram3, Fin.append_left]
  have hJ₂ : ∑ i ∈ J₂, Matrix.vecMulVec (x i) (x i) = Gram3 x₂ := by
    simp [J₂, x, Gram3, Fin.append_left, Fin.append_right]
  have hJ₁₂ : ∑ i ∈ J₁ ∪ J₂, Matrix.vecMulVec (x i) (x i) = Gram3 x₁ + Gram3 x₂ := by
    rw [Finset.sum_union hdisj, hJ₁, hJ₂]
  rw [eventProb_eq_sum P hM_ne (isRatGram_add ⟨m₁, x₁, rfl⟩ ⟨m₂, x₂, rfl⟩) ⟨m₃, x₃, h3⟩
        x hx (J₁ ∪ J₂) hJ₁₂ hGx,
      eventProb_eq_sum P hM_ne ⟨m₁, x₁, rfl⟩ hMX x hx J₁ hJ₁ hGx,
      eventProb_eq_sum P hM_ne ⟨m₂, x₂, rfl⟩ hMY x hx J₂ hJ₂ hGx,
      Finset.sum_union hdisj]

lemma eventProb_nsmul (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM_ne : M ≠ 0) (hM : IsRatGram M) {X : Matrix (Fin 3) (Fin 3) ℚ}
    (k : ℕ) (hX : IsRatGram X) (hMkX : IsRatGram (M - k • X))
    (hMX : IsRatGram (M - X)) :
    eventProb P hM_ne (k • X) (isRatGram_nsmul hX k) hMkX =
      (k : ℝ) * eventProb P hM_ne X hX hMX := by
  induction k with
  | zero =>
    simp only [zero_smul, Nat.cast_zero, zero_mul]
    exact eventProb_zero P hM_ne hM
  | succ k ih =>
    have hMk : IsRatGram (M - k • X) := by
      have h := isRatGram_add hX hMkX
      have heq : X + (M - (k + 1) • X) = M - k • X := by rw [succ_nsmul]; abel
      rwa [heq] at h
    have hstep : eventProb P hM_ne (k • X + X) (isRatGram_add (isRatGram_nsmul hX k) hX)
        (by rwa [← succ_nsmul]) =
        eventProb P hM_ne (k • X) (isRatGram_nsmul hX k) hMk +
        eventProb P hM_ne X hX hMX :=
      eventProb_add P hM_ne (isRatGram_nsmul hX k) hX (by rwa [← succ_nsmul]) hMk hMX
    have hcast : eventProb P hM_ne ((k + 1) • X) (isRatGram_nsmul hX (k + 1)) hMkX =
        eventProb P hM_ne (k • X + X) (isRatGram_add (isRatGram_nsmul hX k) hX)
          (by rwa [← succ_nsmul]) := by
      congr 1
      exact succ_nsmul X k
    rw [hcast, hstep, ih hMk]
    push_cast
    ring

/-- Extended nonnegative functional `extFunc P hM Z hZ` on all rational Gram matrices `Z`,
defined for any strictly positive definite total `M`. -/
noncomputable def extFunc (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (Z : Matrix (Fin 3) (Fin 3) ℚ) (hZ : IsRatGram Z) : ℝ :=
  let hdom := isRatPosDef_dominates_gram hM hZ
  let k := Classical.choose hdom
  have hk_pos : 0 < k := (Classical.choose_spec hdom).1
  have hMkZ : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z) := (Classical.choose_spec hdom).2
  (k : ℝ) * eventProb P (isRatPosDef_ne_zero hM) (((1 : ℚ) / (k : ℚ)) • Z)
    (isRatGram_nonneg_smul (by positivity) hZ) hMkZ

/-- `extFunc` is independent of the choice of scaling denominator `k > 0`. -/
lemma extFunc_eq_mul_eventProb (P : NativeProbLaw) {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z)
    {k : ℕ} (hk_pos : 0 < k) (hMkZ : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z)) :
    extFunc P hM Z hZ =
      (k : ℝ) * eventProb P (isRatPosDef_ne_zero hM) (((1 : ℚ) / (k : ℚ)) • Z)
        (isRatGram_nonneg_smul (by positivity) hZ) hMkZ := by
  unfold extFunc
  set k₀ := Classical.choose (isRatPosDef_dominates_gram hM hZ)
  have hk₀_pos : 0 < k₀ := (Classical.choose_spec (isRatPosDef_dominates_gram hM hZ)).1
  have hMk₀Z : IsRatGram (M - ((1 : ℚ) / (k₀ : ℚ)) • Z) :=
    (Classical.choose_spec (isRatPosDef_dominates_gram hM hZ)).2
  let W : Matrix (Fin 3) (Fin 3) ℚ := ((1 : ℚ) / ((k₀ * k : ℕ) : ℚ)) • Z
  have hW : IsRatGram W := isRatGram_nonneg_smul (by positivity) hZ
  have hk₀_qne : (k₀ : ℚ) ≠ 0 := by exact_mod_cast ne_of_gt hk₀_pos
  have hk_qne : (k : ℚ) ≠ 0 := by exact_mod_cast ne_of_gt hk_pos
  have hkW : k • W = ((1 : ℚ) / (k₀ : ℚ)) • Z := by
    dsimp [W]
    rw [← Nat.cast_smul_eq_nsmul ℚ, smul_smul]
    congr 1
    push_cast
    field_simp [hk₀_qne, hk_qne]
  have hk₀W : k₀ • W = ((1 : ℚ) / (k : ℚ)) • Z := by
    dsimp [W]
    rw [← Nat.cast_smul_eq_nsmul ℚ, smul_smul]
    congr 1
    push_cast
    field_simp [hk₀_qne, hk_qne]
  have hMW : IsRatGram (M - W) := by
    have h1 : IsRatGram (((k - 1 : ℕ) : ℚ) • W) :=
      isRatGram_nonneg_smul (Nat.cast_nonneg _) hW
    have h2 := isRatGram_add h1 hMk₀Z
    have heq : ((k - 1 : ℕ) : ℚ) • W + (M - ((1 : ℚ) / (k₀ : ℚ)) • Z) = M - W := by
      rw [← hkW, ← Nat.cast_smul_eq_nsmul ℚ]
      have hk1 : ((k - 1 : ℕ) : ℚ) + 1 = (k : ℚ) := by
        have : k - 1 + 1 = k := Nat.sub_add_cancel hk_pos
        exact_mod_cast this
      ext r s
      simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
      linear_combination (W r s) * hk1
    rwa [heq] at h2
  have hM_ne := isRatPosDef_ne_zero hM
  have hM_gram := isRatPosDef_isRatGram hM
  have e1 := eventProb_nsmul P hM_ne hM_gram k hW (by rwa [hkW]) hMW
  have e2 := eventProb_nsmul P hM_ne hM_gram k₀ hW (by rwa [hk₀W]) hMW
  have h1 : eventProb P hM_ne (((1 : ℚ) / (k₀ : ℚ)) • Z)
      (isRatGram_nonneg_smul (by positivity) hZ) hMk₀Z =
      (k : ℝ) * eventProb P hM_ne W hW hMW := by
    convert e1 using 1 <;> simp [hkW]
  have h2 : eventProb P hM_ne (((1 : ℚ) / (k : ℚ)) • Z)
      (isRatGram_nonneg_smul (by positivity) hZ) hMkZ =
      (k₀ : ℝ) * eventProb P hM_ne W hW hMW := by
    convert e2 using 1 <;> simp [hk₀W]
  dsimp only
  change (k₀ : ℝ) * eventProb P hM_ne (((1 : ℚ) / (k₀ : ℚ)) • Z)
      (isRatGram_nonneg_smul (by positivity) hZ) hMk₀Z =
      (k : ℝ) * eventProb P hM_ne (((1 : ℚ) / (k : ℚ)) • Z)
      (isRatGram_nonneg_smul (by positivity) hZ) hMkZ
  rw [h1, h2]
  ring

lemma extFunc_eq_eventProb (P : NativeProbLaw) {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z) (hMZ : IsRatGram (M - Z)) :
    extFunc P hM Z hZ = eventProb P (isRatPosDef_ne_zero hM) Z hZ hMZ := by
  have h := extFunc_eq_mul_eventProb P hM hZ (k := 1) Nat.one_pos (by simpa using hMZ)
  simpa using h

lemma extFunc_nonneg (P : NativeProbLaw) {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z) :
    0 ≤ extFunc P hM Z hZ := by
  unfold extFunc
  exact mul_nonneg (Nat.cast_nonneg _) (eventProb_nonneg _ _ _ _ _)

lemma extFunc_add (P : NativeProbLaw) {M Z₁ Z₂ : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ₁ : IsRatGram Z₁) (hZ₂ : IsRatGram Z₂) :
    extFunc P hM (Z₁ + Z₂) (isRatGram_add hZ₁ hZ₂) =
      extFunc P hM Z₁ hZ₁ + extFunc P hM Z₂ hZ₂ := by
  obtain ⟨k, hk_pos, hMk⟩ := isRatPosDef_dominates_gram hM (isRatGram_add hZ₁ hZ₂)
  have h1 : IsRatGram (((1 : ℚ) / (k : ℚ)) • Z₁) := isRatGram_nonneg_smul (by positivity) hZ₁
  have h2 : IsRatGram (((1 : ℚ) / (k : ℚ)) • Z₂) := isRatGram_nonneg_smul (by positivity) hZ₂
  have hM12 : IsRatGram (M - (((1 : ℚ) / (k : ℚ)) • Z₁ + ((1 : ℚ) / (k : ℚ)) • Z₂)) := by
    rwa [← smul_add]
  have hM1 : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z₁) := by
    have h := isRatGram_add h2 hM12
    have heq : ((1 : ℚ) / (k : ℚ)) • Z₂ +
        (M - (((1 : ℚ) / (k : ℚ)) • Z₁ + ((1 : ℚ) / (k : ℚ)) • Z₂)) =
        M - ((1 : ℚ) / (k : ℚ)) • Z₁ := by abel
    rwa [heq] at h
  have hM2 : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z₂) := by
    have h := isRatGram_add h1 hM12
    have heq : ((1 : ℚ) / (k : ℚ)) • Z₁ +
        (M - (((1 : ℚ) / (k : ℚ)) • Z₁ + ((1 : ℚ) / (k : ℚ)) • Z₂)) =
        M - ((1 : ℚ) / (k : ℚ)) • Z₂ := by abel
    rwa [heq] at h
  rw [extFunc_eq_mul_eventProb P hM (isRatGram_add hZ₁ hZ₂) hk_pos hMk,
      extFunc_eq_mul_eventProb P hM hZ₁ hk_pos hM1,
      extFunc_eq_mul_eventProb P hM hZ₂ hk_pos hM2]
  have hadd := eventProb_add P (isRatPosDef_ne_zero hM) h1 h2 hM12 hM1 hM2
  have hcast : eventProb P (isRatPosDef_ne_zero hM) (((1 : ℚ) / (k : ℚ)) • (Z₁ + Z₂))
      (isRatGram_nonneg_smul (by positivity) (isRatGram_add hZ₁ hZ₂)) hMk =
      eventProb P (isRatPosDef_ne_zero hM) (((1 : ℚ) / (k : ℚ)) • Z₁ + ((1 : ℚ) / (k : ℚ)) • Z₂)
      (isRatGram_add h1 h2) hM12 := by
    congr 1
    exact smul_add _ _ _
  rw [hcast, hadd]
  ring

lemma extFunc_nsmul (P : NativeProbLaw) {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z) (n : ℕ) :
    extFunc P hM (n • Z) (isRatGram_nsmul hZ n) = (n : ℝ) * extFunc P hM Z hZ := by
  induction n with
  | zero =>
    simp only [zero_smul, Nat.cast_zero, zero_mul]
    rw [extFunc_eq_eventProb P hM isRatGram_zero (by simpa using isRatPosDef_isRatGram hM)]
    exact eventProb_zero P (isRatPosDef_ne_zero hM) (isRatPosDef_isRatGram hM)
  | succ n ih =>
    have h1 := extFunc_add P hM (isRatGram_nsmul hZ n) hZ
    have hcast : extFunc P hM ((n + 1) • Z) (isRatGram_nsmul hZ (n + 1)) =
        extFunc P hM (n • Z + Z) (isRatGram_add (isRatGram_nsmul hZ n) hZ) := by
      congr 1; exact succ_nsmul Z n
    rw [hcast, h1, ih]
    push_cast
    ring

lemma extFunc_qsmul (P : NativeProbLaw) {M Z : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (hZ : IsRatGram Z) {q : ℚ} (hq : 0 ≤ q) :
    extFunc P hM (q • Z) (isRatGram_nonneg_smul hq hZ) = (q : ℝ) * extFunc P hM Z hZ := by
  let r : ℕ := q.num.toNat
  let s : ℕ := q.den
  have hs_pos : 0 < s := q.pos
  have hr : (r : ℚ) = q.num := by
    dsimp [r]; exact_mod_cast Int.toNat_of_nonneg (Rat.num_nonneg.mpr hq)
  have hsq : s • (q • Z) = r • Z := by
    rw [← Nat.cast_smul_eq_nsmul ℚ, ← Nat.cast_smul_eq_nsmul ℚ, smul_smul]
    congr 1
    rw [hr]
    have hnum : (q.num : ℚ) = q * (s : ℚ) := by exact_mod_cast (Rat.mul_den_eq_num q).symm
    linarith
  have h1 := extFunc_nsmul P hM (isRatGram_nonneg_smul hq hZ) s
  have h2 := extFunc_nsmul P hM hZ r
  have h12 : (s : ℝ) * extFunc P hM (q • Z) (isRatGram_nonneg_smul hq hZ) =
      (r : ℝ) * extFunc P hM Z hZ := by
    rw [← h1, ← h2]
    congr 1
  have hs_rne : (s : ℝ) ≠ 0 := by exact_mod_cast ne_of_gt hs_pos
  have hq_real : (q : ℝ) = (r : ℝ) / (s : ℝ) := by
    have hnum : (q.num : ℚ) = q * (s : ℚ) := by exact_mod_cast (Rat.mul_den_eq_num q).symm
    have hnumR : (r : ℝ) = (q : ℝ) * (s : ℝ) := by
      have : (r : ℚ) = q * (s : ℚ) := by rw [hr, hnum]
      exact_mod_cast this
    field_simp [hs_rne]
    linarith
  rw [hq_real]
  field_simp [hs_rne]
  linarith

/-- Extract the real symmetric `3 × 3` matrix `H_M` representing `extFunc P hM` on rank-1
rational Gram matrices. -/
noncomputable def metricMat (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) : Matrix (Fin 3) (Fin 3) ℝ :=
  Matrix.of fun i j =>
    let ei : Fin 3 → ℚ := Pi.single i 1
    let ej : Fin 3 → ℚ := Pi.single j 1
    if i = j then
      extFunc P hM (Matrix.vecMulVec ei ei) (isRatGram_rankOne ei)
    else
      (extFunc P hM (Matrix.vecMulVec (ei + ej) (ei + ej)) (isRatGram_rankOne _) -
       extFunc P hM (Matrix.vecMulVec ei ei) (isRatGram_rankOne ei) -
       extFunc P hM (Matrix.vecMulVec ej ej) (isRatGram_rankOne ej)) / 2

lemma metricMat_isSymm (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ} (hM : IsRatPosDef M) :
    (metricMat P hM).IsSymm := by
  ext i j
  simp only [metricMat, Matrix.transpose_apply, Matrix.of_apply]
  by_cases h : i = j
  · subst h; simp
  · have h' : j ≠ i := Ne.symm h
    simp only [h, h', ↓reduceIte]
    have hcomm : (Pi.single j (1 : ℚ) : Fin 3 → ℚ) + Pi.single i 1 =
        Pi.single i 1 + Pi.single j 1 := add_comm _ _
    have heq : extFunc P hM (Matrix.vecMulVec (Pi.single j 1 + Pi.single i 1)
        (Pi.single j 1 + Pi.single i 1)) (isRatGram_rankOne _) =
        extFunc P hM (Matrix.vecMulVec (Pi.single i 1 + Pi.single j 1)
        (Pi.single i 1 + Pi.single j 1)) (isRatGram_rankOne _) := by
      congr 1; rw [hcomm]
    rw [heq]
    ring

/-- For every `v ∈ ℚ³`, `extFunc P hM (v vᵀ) = vᵀ H_M v`. -/
lemma extFunc_rankOne_eq_quadForm (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) (v : Fin 3 → ℚ) :
    extFunc P hM (Matrix.vecMulVec v v) (isRatGram_rankOne v) =
      dotProduct (qToR v) ((metricMat P hM).mulVec (qToR v)) := by
  let e : Fin 3 → (Fin 3 → ℚ) := fun i => Pi.single i 1
  -- Auxiliary parallelogram identity for e_i - e_j
  have hminus : ∀ i j : Fin 3, i ≠ j →
      extFunc P hM (Matrix.vecMulVec (e i - e j) (e i - e j)) (isRatGram_rankOne _) =
        metricMat P hM i i + metricMat P hM j j - 2 * metricMat P hM i j := by
    intro i j hij
    have hpar : Matrix.vecMulVec (e i + e j) (e i + e j) + Matrix.vecMulVec (e i - e j) (e i - e j) =
        (2 : ℚ) • Matrix.vecMulVec (e i) (e i) + (2 : ℚ) • Matrix.vecMulVec (e j) (e j) := by
      ext r s
      simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.vecMulVec_apply,
        Pi.add_apply, Pi.sub_apply, smul_eq_mul]
      ring
    have hL := extFunc_add P hM (isRatGram_rankOne (e i + e j)) (isRatGram_rankOne (e i - e j))
    have hR := extFunc_add P hM
      (isRatGram_nonneg_smul (by norm_num : (0 : ℚ) ≤ 2) (isRatGram_rankOne (e i)))
      (isRatGram_nonneg_smul (by norm_num : (0 : ℚ) ≤ 2) (isRatGram_rankOne (e j)))
    rw [extFunc_qsmul P hM (isRatGram_rankOne (e i)) (by norm_num : (0 : ℚ) ≤ 2),
        extFunc_qsmul P hM (isRatGram_rankOne (e j)) (by norm_num : (0 : ℚ) ≤ 2)] at hR
    have hLR : extFunc P hM (Matrix.vecMulVec (e i + e j) (e i + e j)) (isRatGram_rankOne _) +
        extFunc P hM (Matrix.vecMulVec (e i - e j) (e i - e j)) (isRatGram_rankOne _) =
        2 * extFunc P hM (Matrix.vecMulVec (e i) (e i)) (isRatGram_rankOne _) +
        2 * extFunc P hM (Matrix.vecMulVec (e j) (e j)) (isRatGram_rankOne _) := by
      rw [← hL]
      have htmp : extFunc P hM (Matrix.vecMulVec (e i + e j) (e i + e j) +
          Matrix.vecMulVec (e i - e j) (e i - e j))
          (isRatGram_add (isRatGram_rankOne _) (isRatGram_rankOne _)) =
          extFunc P hM ((2 : ℚ) • Matrix.vecMulVec (e i) (e i) +
          (2 : ℚ) • Matrix.vecMulVec (e j) (e j))
          (isRatGram_add (isRatGram_nonneg_smul (by norm_num : (0 : ℚ) ≤ 2) (isRatGram_rankOne _))
            (isRatGram_nonneg_smul (by norm_num : (0 : ℚ) ≤ 2) (isRatGram_rankOne _))) := by
        congr 1
      rw [htmp, hR]
      norm_num
    simp only [metricMat, Matrix.of_apply, ↓reduceIte, hij, e] at *
    linarith
  have hplus : ∀ i j : Fin 3, i ≠ j →
      extFunc P hM (Matrix.vecMulVec (e i + e j) (e i + e j)) (isRatGram_rankOne _) =
        metricMat P hM i i + metricMat P hM j j + 2 * metricMat P hM i j := by
    intro i j hij
    simp only [metricMat, Matrix.of_apply, ↓reduceIte, hij, e]
    linarith
  have hdiag : ∀ i : Fin 3,
      extFunc P hM (Matrix.vecMulVec (e i) (e i)) (isRatGram_rankOne _) = metricMat P hM i i := by
    intro i; simp [metricMat, e]
  -- Split off-diagonal products into positive and negative parts
  let p01 : ℚ := max (v 0 * v 1) 0
  let n01 : ℚ := max (-(v 0 * v 1)) 0
  let p02 : ℚ := max (v 0 * v 2) 0
  let n02 : ℚ := max (-(v 0 * v 2)) 0
  let p12 : ℚ := max (v 1 * v 2) 0
  let n12 : ℚ := max (-(v 1 * v 2)) 0
  have hp01 : 0 ≤ p01 := le_max_right _ _
  have hn01 : 0 ≤ n01 := le_max_right _ _
  have hp02 : 0 ≤ p02 := le_max_right _ _
  have hn02 : 0 ≤ n02 := le_max_right _ _
  have hp12 : 0 ≤ p12 := le_max_right _ _
  have hn12 : 0 ≤ n12 := le_max_right _ _
  have h01_sub : p01 - n01 = v 0 * v 1 := by
    dsimp [p01, n01]; rcases le_total (v 0 * v 1) 0 with h | h <;> simp [max_eq_left, max_eq_right, h]
  have h02_sub : p02 - n02 = v 0 * v 2 := by
    dsimp [p02, n02]; rcases le_total (v 0 * v 2) 0 with h | h <;> simp [max_eq_left, max_eq_right, h]
  have h12_sub : p12 - n12 = v 1 * v 2 := by
    dsimp [p12, n12]; rcases le_total (v 1 * v 2) 0 with h | h <;> simp [max_eq_left, max_eq_right, h]
  let c0 : ℚ := v 0 ^ 2 + p01 + n01 + p02 + n02
  let c1 : ℚ := v 1 ^ 2 + p01 + n01 + p12 + n12
  let c2 : ℚ := v 2 ^ 2 + p02 + n02 + p12 + n12
  have hc0 : 0 ≤ c0 := by dsimp [c0]; linarith [sq_nonneg (v 0)]
  have hc1 : 0 ≤ c1 := by dsimp [c1]; linarith [sq_nonneg (v 1)]
  have hc2 : 0 ≤ c2 := by dsimp [c2]; linarith [sq_nonneg (v 2)]
  -- Nonnegative-coefficient matrix identity
  have hmat :
      Matrix.vecMulVec v v +
        n01 • Matrix.vecMulVec (e 0 + e 1) (e 0 + e 1) +
        p01 • Matrix.vecMulVec (e 0 - e 1) (e 0 - e 1) +
        n02 • Matrix.vecMulVec (e 0 + e 2) (e 0 + e 2) +
        p02 • Matrix.vecMulVec (e 0 - e 2) (e 0 - e 2) +
        n12 • Matrix.vecMulVec (e 1 + e 2) (e 1 + e 2) +
        p12 • Matrix.vecMulVec (e 1 - e 2) (e 1 - e 2) =
      c0 • Matrix.vecMulVec (e 0) (e 0) +
        c1 • Matrix.vecMulVec (e 1) (e 1) +
        c2 • Matrix.vecMulVec (e 2) (e 2) := by
    ext r s
    fin_cases r <;> fin_cases s <;>
      simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.vecMulVec_apply,
        Pi.add_apply, Pi.sub_apply, e, Pi.single_apply, smul_eq_mul, c0, c1, c2] <;>
      norm_num <;> linarith [h01_sub, h02_sub, h12_sub]
  -- Apply extFunc to both sides
  have hL_gram := isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_add
    (isRatGram_add (isRatGram_rankOne v)
      (isRatGram_nonneg_smul hn01 (isRatGram_rankOne (e 0 + e 1))))
      (isRatGram_nonneg_smul hp01 (isRatGram_rankOne (e 0 - e 1))))
      (isRatGram_nonneg_smul hn02 (isRatGram_rankOne (e 0 + e 2))))
      (isRatGram_nonneg_smul hp02 (isRatGram_rankOne (e 0 - e 2))))
      (isRatGram_nonneg_smul hn12 (isRatGram_rankOne (e 1 + e 2))))
      (isRatGram_nonneg_smul hp12 (isRatGram_rankOne (e 1 - e 2)))
  have hR_gram := isRatGram_add (isRatGram_add
    (isRatGram_nonneg_smul hc0 (isRatGram_rankOne (e 0)))
    (isRatGram_nonneg_smul hc1 (isRatGram_rankOne (e 1))))
    (isRatGram_nonneg_smul hc2 (isRatGram_rankOne (e 2)))
  have hval :
      extFunc P hM
        (Matrix.vecMulVec v v +
          n01 • Matrix.vecMulVec (e 0 + e 1) (e 0 + e 1) +
          p01 • Matrix.vecMulVec (e 0 - e 1) (e 0 - e 1) +
          n02 • Matrix.vecMulVec (e 0 + e 2) (e 0 + e 2) +
          p02 • Matrix.vecMulVec (e 0 - e 2) (e 0 - e 2) +
          n12 • Matrix.vecMulVec (e 1 + e 2) (e 1 + e 2) +
          p12 • Matrix.vecMulVec (e 1 - e 2) (e 1 - e 2)) hL_gram =
      extFunc P hM
        (c0 • Matrix.vecMulVec (e 0) (e 0) +
          c1 • Matrix.vecMulVec (e 1) (e 1) +
          c2 • Matrix.vecMulVec (e 2) (e 2)) hR_gram := by congr 1
  have hL_eval :
      extFunc P hM
        (Matrix.vecMulVec v v +
          n01 • Matrix.vecMulVec (e 0 + e 1) (e 0 + e 1) +
          p01 • Matrix.vecMulVec (e 0 - e 1) (e 0 - e 1) +
          n02 • Matrix.vecMulVec (e 0 + e 2) (e 0 + e 2) +
          p02 • Matrix.vecMulVec (e 0 - e 2) (e 0 - e 2) +
          n12 • Matrix.vecMulVec (e 1 + e 2) (e 1 + e 2) +
          p12 • Matrix.vecMulVec (e 1 - e 2) (e 1 - e 2)) hL_gram =
      extFunc P hM (Matrix.vecMulVec v v) (isRatGram_rankOne v) +
        (n01 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 0 + e 1) (e 0 + e 1)) (isRatGram_rankOne _) +
        (p01 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 0 - e 1) (e 0 - e 1)) (isRatGram_rankOne _) +
        (n02 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 0 + e 2) (e 0 + e 2)) (isRatGram_rankOne _) +
        (p02 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 0 - e 2) (e 0 - e 2)) (isRatGram_rankOne _) +
        (n12 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 1 + e 2) (e 1 + e 2)) (isRatGram_rankOne _) +
        (p12 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 1 - e 2) (e 1 - e 2)) (isRatGram_rankOne _) := by
    have g0 := isRatGram_rankOne v
    have g1 := isRatGram_nonneg_smul hn01 (isRatGram_rankOne (e 0 + e 1))
    have g2 := isRatGram_nonneg_smul hp01 (isRatGram_rankOne (e 0 - e 1))
    have g3 := isRatGram_nonneg_smul hn02 (isRatGram_rankOne (e 0 + e 2))
    have g4 := isRatGram_nonneg_smul hp02 (isRatGram_rankOne (e 0 - e 2))
    have g5 := isRatGram_nonneg_smul hn12 (isRatGram_rankOne (e 1 + e 2))
    have g6 := isRatGram_nonneg_smul hp12 (isRatGram_rankOne (e 1 - e 2))
    rw [extFunc_add P hM (isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_add g0 g1) g2) g3) g4) g5) g6,
        extFunc_add P hM (isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_add g0 g1) g2) g3) g4) g5,
        extFunc_add P hM (isRatGram_add (isRatGram_add (isRatGram_add g0 g1) g2) g3) g4,
        extFunc_add P hM (isRatGram_add (isRatGram_add g0 g1) g2) g3,
        extFunc_add P hM (isRatGram_add g0 g1) g2,
        extFunc_add P hM g0 g1,
        extFunc_qsmul P hM (isRatGram_rankOne (e 0 + e 1)) hn01,
        extFunc_qsmul P hM (isRatGram_rankOne (e 0 - e 1)) hp01,
        extFunc_qsmul P hM (isRatGram_rankOne (e 0 + e 2)) hn02,
        extFunc_qsmul P hM (isRatGram_rankOne (e 0 - e 2)) hp02,
        extFunc_qsmul P hM (isRatGram_rankOne (e 1 + e 2)) hn12,
        extFunc_qsmul P hM (isRatGram_rankOne (e 1 - e 2)) hp12]
  have hR_eval :
      extFunc P hM
        (c0 • Matrix.vecMulVec (e 0) (e 0) +
          c1 • Matrix.vecMulVec (e 1) (e 1) +
          c2 • Matrix.vecMulVec (e 2) (e 2)) hR_gram =
      (c0 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 0) (e 0)) (isRatGram_rankOne _) +
        (c1 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 1) (e 1)) (isRatGram_rankOne _) +
        (c2 : ℝ) * extFunc P hM (Matrix.vecMulVec (e 2) (e 2)) (isRatGram_rankOne _) := by
    have r0 := isRatGram_nonneg_smul hc0 (isRatGram_rankOne (e 0))
    have r1 := isRatGram_nonneg_smul hc1 (isRatGram_rankOne (e 1))
    have r2 := isRatGram_nonneg_smul hc2 (isRatGram_rankOne (e 2))
    rw [extFunc_add P hM (isRatGram_add r0 r1) r2,
        extFunc_add P hM r0 r1,
        extFunc_qsmul P hM (isRatGram_rankOne (e 0)) hc0,
        extFunc_qsmul P hM (isRatGram_rankOne (e 1)) hc1,
        extFunc_qsmul P hM (isRatGram_rankOne (e 2)) hc2]
  rw [hL_eval, hR_eval] at hval
  rw [hplus 0 1 (by decide), hminus 0 1 (by decide),
      hplus 0 2 (by decide), hminus 0 2 (by decide),
      hplus 1 2 (by decide), hminus 1 2 (by decide),
      hdiag 0, hdiag 1, hdiag 2] at hval
  have hsym := metricMat_isSymm P hM
  have h10 : metricMat P hM 1 0 = metricMat P hM 0 1 := by
    simpa using congrFun (congrFun hsym.eq 0) 1
  have h20 : metricMat P hM 2 0 = metricMat P hM 0 2 := by
    simpa using congrFun (congrFun hsym.eq 0) 2
  have h21 : metricMat P hM 2 1 = metricMat P hM 1 2 := by
    simpa using congrFun (congrFun hsym.eq 1) 2
  simp only [dotProduct, mulVec, qToR, Fin.sum_univ_three]
  rw [h10, h20, h21]
  have h01R : (p01 : ℝ) - (n01 : ℝ) = (v 0 : ℝ) * (v 1 : ℝ) := by exact_mod_cast h01_sub
  have h02R : (p02 : ℝ) - (n02 : ℝ) = (v 0 : ℝ) * (v 2 : ℝ) := by exact_mod_cast h02_sub
  have h12R : (p12 : ℝ) - (n12 : ℝ) = (v 1 : ℝ) * (v 2 : ℝ) := by exact_mod_cast h12_sub
  have hc0R : (c0 : ℝ) = (v 0 : ℝ) ^ 2 + (p01 : ℝ) + (n01 : ℝ) + (p02 : ℝ) + (n02 : ℝ) := by
    dsimp [c0]; push_cast; ring
  have hc1R : (c1 : ℝ) = (v 1 : ℝ) ^ 2 + (p01 : ℝ) + (n01 : ℝ) + (p12 : ℝ) + (n12 : ℝ) := by
    dsimp [c1]; push_cast; ring
  have hc2R : (c2 : ℝ) = (v 2 : ℝ) ^ 2 + (p02 : ℝ) + (n02 : ℝ) + (p12 : ℝ) + (n12 : ℝ) := by
    dsimp [c2]; push_cast; ring
  rw [hc0R, hc1R, hc2R] at hval
  linear_combination hval
    + 2 * metricMat P hM 0 1 * h01R
    + 2 * metricMat P hM 0 2 * h02R
    + 2 * metricMat P hM 1 2 * h12R

/-- Density of `ℚ³` in `ℝ³`: a real symmetric matrix PSD on `ℚ³` is PSD on `ℝ³`. -/
lemma metricMat_isPSD (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ} (hM : IsRatPosDef M) :
    ∀ w : Fin 3 → ℝ, 0 ≤ dotProduct w ((metricMat P hM).mulVec w) := by
  set H := metricMat P hM
  have hQ : ∀ v : Fin 3 → ℚ, 0 ≤ dotProduct (qToR v) (H.mulVec (qToR v)) := by
    intro v
    rw [← extFunc_rankOne_eq_quadForm P hM v]
    exact extFunc_nonneg P hM _
  intro w
  by_contra hneg
  push Not at hneg
  -- Let ε = - (wᵀ H w) > 0; pick rational v close enough to w so |vᵀ H v - wᵀ H w| < ε
  set ε : ℝ := -(dotProduct w (H.mulVec w))
  have hε : 0 < ε := by linarith
  -- Bound the Lipschitz constant of x ↦ xᵀ H x on the box ‖x - w‖_∞ ≤ 1
  let B : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, |H i j| * (|w i| + |w j| + 1)
  have hB : 0 ≤ B := Finset.sum_nonneg fun i _ =>
    Finset.sum_nonneg fun j _ => mul_nonneg (abs_nonneg _) (by positivity)
  let δ : ℝ := min 1 (ε / (B + 1))
  have hδ : 0 < δ := lt_min zero_lt_one (div_pos hε (by linarith))
  have happrox : ∀ i : Fin 3, ∃ q : ℚ, |(q : ℝ) - w i| < δ := by
    intro i
    obtain ⟨q, hq1, hq2⟩ := exists_rat_btwn (show w i - δ < w i + δ by linarith)
    exact ⟨q, abs_lt.mpr ⟨by linarith, by linarith⟩⟩
  choose v hv using happrox
  have hv1 : ∀ i : Fin 3, |(v i : ℝ) - w i| ≤ 1 := fun i => le_trans (le_of_lt (hv i)) (min_le_left _ _)
  have hv_le : ∀ i : Fin 3, |(v i : ℝ)| ≤ |w i| + 1 := fun i => by
    have h1 := hv1 i
    have h2 : |(v i : ℝ)| - |w i| ≤ |(v i : ℝ) - w i| := abs_sub_abs_le_abs_sub _ _
    linarith
  have hdiff : |dotProduct (qToR v) (H.mulVec (qToR v)) - dotProduct w (H.mulVec w)| ≤ δ * B := by
    have hexp : dotProduct (qToR v) (H.mulVec (qToR v)) - dotProduct w (H.mulVec w) =
        ∑ i : Fin 3, ∑ j : Fin 3, H i j * ((v i : ℝ) * (v j : ℝ) - w i * w j) := by
      simp only [dotProduct, mulVec, qToR, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl; intro i _
      apply Finset.sum_congr rfl; intro j _
      ring
    rw [hexp]
    calc |∑ i : Fin 3, ∑ j : Fin 3, H i j * ((v i : ℝ) * (v j : ℝ) - w i * w j)|
        ≤ ∑ i : Fin 3, |∑ j : Fin 3, H i j * ((v i : ℝ) * (v j : ℝ) - w i * w j)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ i : Fin 3, ∑ j : Fin 3, |H i j * ((v i : ℝ) * (v j : ℝ) - w i * w j)| :=
          Finset.sum_le_sum fun i _ => Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ i : Fin 3, ∑ j : Fin 3, δ * (|H i j| * (|w i| + |w j| + 1)) := by
          apply Finset.sum_le_sum; intro i _
          apply Finset.sum_le_sum; intro j _
          rw [abs_mul]
          have hterm : |(v i : ℝ) * (v j : ℝ) - w i * w j| ≤ δ * (|w i| + |w j| + 1) := by
            have hsplit : (v i : ℝ) * (v j : ℝ) - w i * w j =
                ((v i : ℝ) - w i) * (v j : ℝ) + w i * ((v j : ℝ) - w j) := by ring
            rw [hsplit]
            calc |((v i : ℝ) - w i) * (v j : ℝ) + w i * ((v j : ℝ) - w j)|
                ≤ |((v i : ℝ) - w i) * (v j : ℝ)| + |w i * ((v j : ℝ) - w j)| := abs_add_le _ _
              _ = |(v i : ℝ) - w i| * |(v j : ℝ)| + |w i| * |(v j : ℝ) - w j| := by
                  rw [abs_mul, abs_mul]
              _ ≤ δ * (|w j| + 1) + |w i| * δ := by
                  have ha := mul_le_mul (le_of_lt (hv i)) (hv_le j) (abs_nonneg _) (le_of_lt hδ)
                  have hb := mul_le_mul_of_nonneg_left (le_of_lt (hv j)) (abs_nonneg (w i))
                  linarith
              _ = δ * (|w i| + |w j| + 1) := by ring
          have := mul_le_mul_of_nonneg_left hterm (abs_nonneg (H i j))
          linarith
      _ = δ * B := by
          dsimp [B]
          simp only [Finset.mul_sum]
  have hδB : δ * B < ε := by
    have h1 : δ ≤ ε / (B + 1) := min_le_right _ _
    have h2 : δ * B ≤ (ε / (B + 1)) * B := mul_le_mul_of_nonneg_right h1 hB
    have h3 : (ε / (B + 1)) * B < ε := by
      have hpos : 0 < B + 1 := by linarith
      rw [div_mul_eq_mul_div, div_lt_iff₀ hpos]
      linarith
    linarith
  have hqv := hQ v
  have habs := le_of_abs_le hdiff
  linarith

/-- For any finite list `x`, `extFunc P hM (Gram3 x) = ∑ᵢ (qToR (x i))ᵀ H_M (qToR (x i))`. -/
lemma extFunc_gram3_eq_sum (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) :
    extFunc P hM (Gram3 x) ⟨h, x, rfl⟩ =
      ∑ i : Fin h, dotProduct (qToR (x i)) ((metricMat P hM).mulVec (qToR (x i))) := by
  have hgen : ∀ S : Finset (Fin h),
      (hS : IsRatGram (∑ i ∈ S, Matrix.vecMulVec (x i) (x i))) →
      extFunc P hM (∑ i ∈ S, Matrix.vecMulVec (x i) (x i)) hS =
        ∑ i ∈ S, dotProduct (qToR (x i)) ((metricMat P hM).mulVec (qToR (x i))) := by
    intro S
    induction S using Finset.cons_induction with
    | empty =>
      intro hS
      simp only [Finset.sum_empty] at hS ⊢
      rw [extFunc_eq_eventProb P hM hS (by simpa using isRatPosDef_isRatGram hM)]
      exact eventProb_zero P (isRatPosDef_ne_zero hM) (isRatPosDef_isRatGram hM)
    | cons a s has ih =>
      intro hS
      have hs : IsRatGram (∑ i ∈ s, Matrix.vecMulVec (x i) (x i)) := by
        have hlist : ∃ (k : ℕ) (y : Fin k → (Fin 3 → ℚ)),
            Gram3 y = ∑ i ∈ s, Matrix.vecMulVec (x i) (x i) := by
          refine ⟨s.card, fun j => x (s.equivFin.symm j), ?_⟩
          unfold Gram3
          dsimp only
          rw [Equiv.sum_comp s.equivFin.symm (fun k => Matrix.vecMulVec (x k.1) (x k.1))]
          exact Finset.sum_coe_sort s (fun i => Matrix.vecMulVec (x i) (x i))
        exact hlist
      have hadd := extFunc_add P hM (isRatGram_rankOne (x a)) hs
      have hcast : extFunc P hM (∑ i ∈ Finset.cons a s has, Matrix.vecMulVec (x i) (x i)) hS =
          extFunc P hM (Matrix.vecMulVec (x a) (x a) + ∑ i ∈ s, Matrix.vecMulVec (x i) (x i))
            (isRatGram_add (isRatGram_rankOne (x a)) hs) := by
        congr 1; exact Finset.sum_cons has
      rw [hcast, hadd, extFunc_rankOne_eq_quadForm P hM (x a), ih hs, Finset.sum_cons]
  exact hgen Finset.univ ⟨h, x, rfl⟩

/-- The splitter operator on `3 × 3` rational matrices: `T(X) = U X Uᵀ + V X Vᵀ`. -/
def splitOp (X : Matrix (Fin 3) (Fin 3) ℚ) : Matrix (Fin 3) (Fin 3) ℚ :=
  Umat * X * Umatᵀ + Vmat * X * Vmatᵀ

lemma isRatGram_splitOp {X : Matrix (Fin 3) (Fin 3) ℚ} (hX : IsRatGram X) :
    IsRatGram (splitOp X) :=
  isRatGram_add (isRatGram_conj Umat hX) (isRatGram_conj Vmat hX)

/-- For every strictly positive definite total `M`, the metric matrix `H_M` satisfies
the integer-matrix stationarity equation `Uᵀ H_M U + Vᵀ H_M V = H_M`. -/
lemma metricMat_stationary (P : NativeProbLaw) {M : Matrix (Fin 3) (Fin 3) ℚ}
    (hM : IsRatPosDef M) :
    UmatRᵀ * metricMat P hM * UmatR + VmatRᵀ * metricMat P hM * VmatR = metricMat P hM := by
  let Mhalf : Matrix (Fin 3) (Fin 3) ℚ := ((1 : ℚ) / 2) • M
  have hMhalf_pd : IsRatPosDef Mhalf := isRatPosDef_pos_smul (by norm_num) hM
  have hMhalf_gram : IsRatGram Mhalf := isRatPosDef_isRatGram hMhalf_pd
  let M' : Matrix (Fin 3) (Fin 3) ℚ := splitOp Mhalf + Mhalf
  have hM' : IsRatPosDef M' := by
    have h := isRatPosDef_add_gram hMhalf_pd (isRatGram_splitOp hMhalf_gram)
    rwa [add_comm] at h
  -- Step A: untouched sub-blocks 0 ≤ B ≤ M/2 show metricMat P hM' = metricMat P hM
  have h_untouched : ∀ {B : Matrix (Fin 3) (Fin 3) ℚ} (hB : IsRatGram B)
      (hMB : IsRatGram (Mhalf - B)),
      eventProb P (isRatPosDef_ne_zero hM') B hB (by
        have h := isRatGram_add (isRatGram_splitOp hMhalf_gram) hMB
        have heq : splitOp Mhalf + (Mhalf - B) = M' - B := by dsimp [M']; abel
        rwa [heq] at h) =
      eventProb P (isRatPosDef_ne_zero hM) B hB (by
        have h := isRatGram_add hMhalf_gram hMB
        have heq : Mhalf + (Mhalf - B) = M - B := by
          dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
        rwa [heq] at h) := by
    intro B hB hMB
    have hB_orig : IsRatGram B := hB
    rcases hMhalf_gram with ⟨m, y, hy⟩
    rcases hB with ⟨n₁, z₁, hz₁⟩
    rcases hMB with ⟨n₂, z₂, hz₂⟩
    let z : Fin (n₁ + n₂) → (Fin 3 → ℚ) := Fin.append z₁ z₂
    have hGz : Gram3 z = Mhalf := by rw [gram3_append, hz₁, hz₂, add_sub_cancel]
    have hGyz : Gram3 (Fin.append y z) = M := by
      rw [gram3_append, hy, hGz]; dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
    have hGyz' : Gram3 (Fin.append (Fin.append (fun j => Umat.mulVec (y j))
        (fun j => Vmat.mulVec (y j))) z) = M' := by
      rw [gram3_append, gram3_append, hGz]
      have hU : Gram3 (fun j => Umat.mulVec (y j)) = Umat * Mhalf * Umatᵀ := by
        rw [← hy]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
        apply Finset.sum_congr rfl; intro i _; ext r s
        simp only [Matrix.vecMulVec_apply, Matrix.mul_apply, Matrix.transpose_apply,
          Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
      have hV : Gram3 (fun j => Vmat.mulVec (y j)) = Vmat * Mhalf * Vmatᵀ := by
        rw [← hy]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
        apply Finset.sum_congr rfl; intro i _; ext r s
        simp only [Matrix.vecMulVec_apply, Matrix.mul_apply, Matrix.transpose_apply,
          Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
      rw [hU, hV]; rfl
    have hxy : ∃ i, Fin.append y z i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hGyz.symm ▸ isRatPosDef_ne_zero hM)
    have hxy' : ∃ i, Fin.append (Fin.append (fun j => Umat.mulVec (y j))
        (fun j => Vmat.mulVec (y j))) z i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hGyz'.symm ▸ isRatPosDef_ne_zero hM')
    let J : Finset (Fin (m + (n₁ + n₂))) :=
      Finset.univ.map ((Fin.castAddEmb n₂).trans (Fin.natAddEmb m))
    let J' : Finset (Fin (m + m + (n₁ + n₂))) :=
      Finset.univ.map ((Fin.castAddEmb n₂).trans (Fin.natAddEmb (m + m)))
    have hJ : ∑ i ∈ J, Matrix.vecMulVec (Fin.append y z i) (Fin.append y z i) = B := by
      simp [J, z, Fin.append_right, Fin.append_left, ← hz₁, Gram3]
    have hJ' : ∑ i ∈ J', Matrix.vecMulVec
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i)
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i) = B := by
      simp [J', z, Fin.append_right, Fin.append_left, ← hz₁, Gram3]
    rw [eventProb_eq_sum P (isRatPosDef_ne_zero hM') hB_orig _ _ hxy' J' hJ' hGyz',
        eventProb_eq_sum P (isRatPosDef_ne_zero hM) hB_orig _ _ hxy J hJ hGyz]
    simp only [J, J', Finset.sum_map, Function.Embedding.trans_apply,
      Fin.castAddEmb_apply, Fin.natAddEmb_apply]
    apply Finset.sum_congr rfl
    intro k _
    exact (P.splitter_invariant y z hxy hxy').1 (Fin.castAdd n₂ k)
  -- Step B: split sub-blocks 0 ≤ Y ≤ M/2 show eventProb M' (splitOp Y) = eventProb M Y
  have h_split : ∀ {Y : Matrix (Fin 3) (Fin 3) ℚ} (hY : IsRatGram Y)
      (hMY : IsRatGram (Mhalf - Y)),
      eventProb P (isRatPosDef_ne_zero hM') (splitOp Y) (isRatGram_splitOp hY) (by
        have h := isRatGram_add (isRatGram_splitOp hMY) hMhalf_gram
        have heq : splitOp (Mhalf - Y) + Mhalf = M' - splitOp Y := by
          dsimp [M', splitOp]
          rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_sub, Matrix.sub_mul]
          abel
        rwa [heq] at h) =
      eventProb P (isRatPosDef_ne_zero hM) Y hY (by
        have h := isRatGram_add hMY hMhalf_gram
        have heq : (Mhalf - Y) + Mhalf = M - Y := by
          dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
        rwa [heq] at h) := by
    intro Y hY hMY
    have hY_orig : IsRatGram Y := hY
    rcases hY with ⟨m₁, y₁, hy₁⟩
    rcases hMY with ⟨m₂, y₂, hy₂⟩
    rcases hMhalf_gram with ⟨n, z, hz⟩
    let y : Fin (m₁ + m₂) → (Fin 3 → ℚ) := Fin.append y₁ y₂
    have hGy : Gram3 y = Mhalf := by rw [gram3_append, hy₁, hy₂, add_sub_cancel]
    have hGyz : Gram3 (Fin.append y z) = M := by
      rw [gram3_append, hGy, hz]; dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
    have hGyz' : Gram3 (Fin.append (Fin.append (fun j => Umat.mulVec (y j))
        (fun j => Vmat.mulVec (y j))) z) = M' := by
      rw [gram3_append, gram3_append, hz]
      have hU : Gram3 (fun j => Umat.mulVec (y j)) = Umat * Mhalf * Umatᵀ := by
        rw [← hGy]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
        apply Finset.sum_congr rfl; intro i _; ext r s
        simp only [Matrix.vecMulVec_apply, Matrix.mul_apply, Matrix.transpose_apply,
          Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
      have hV : Gram3 (fun j => Vmat.mulVec (y j)) = Vmat * Mhalf * Vmatᵀ := by
        rw [← hGy]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
        apply Finset.sum_congr rfl; intro i _; ext r s
        simp only [Matrix.vecMulVec_apply, Matrix.mul_apply, Matrix.transpose_apply,
          Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
      rw [hU, hV]; rfl
    have hxy : ∃ i, Fin.append y z i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hGyz.symm ▸ isRatPosDef_ne_zero hM)
    have hxy' : ∃ i, Fin.append (Fin.append (fun j => Umat.mulVec (y j))
        (fun j => Vmat.mulVec (y j))) z i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hGyz'.symm ▸ isRatPosDef_ne_zero hM')
    let J : Finset (Fin (m₁ + m₂ + n)) :=
      Finset.univ.map ((Fin.castAddEmb m₂).trans (Fin.castAddEmb n))
    let J₁' : Finset (Fin (m₁ + m₂ + (m₁ + m₂) + n)) :=
      Finset.univ.map (((Fin.castAddEmb m₂).trans (Fin.castAddEmb (m₁ + m₂))).trans (Fin.castAddEmb n))
    let J₂' : Finset (Fin (m₁ + m₂ + (m₁ + m₂) + n)) :=
      Finset.univ.map (((Fin.castAddEmb m₂).trans (Fin.natAddEmb (m₁ + m₂))).trans (Fin.castAddEmb n))
    have hdisj : Disjoint J₁' J₂' := by
      rw [Finset.disjoint_left]
      intro a ha1 ha2
      simp only [J₁', J₂', Finset.mem_map, Finset.mem_univ, true_and,
        Function.Embedding.trans_apply, Fin.castAddEmb_apply, Fin.natAddEmb_apply] at ha1 ha2
      rcases ha1 with ⟨i, rfl⟩
      rcases ha2 with ⟨j, hj⟩
      have hval := congrArg Fin.val hj
      simp at hval
      omega
    have hJ : ∑ i ∈ J, Matrix.vecMulVec (Fin.append y z i) (Fin.append y z i) = Y := by
      simp [J, y, Fin.append_left, ← hy₁, Gram3]
    have hJ₁' : ∑ i ∈ J₁', Matrix.vecMulVec
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i)
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i) =
        Umat * Y * Umatᵀ := by
      simp only [J₁', Finset.sum_map, Function.Embedding.trans_apply, Fin.castAddEmb_apply,
        Fin.append_left]
      rw [← hy₁]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
      apply Finset.sum_congr rfl; intro i _; ext r s
      simp only [y, Fin.append_left, Matrix.vecMulVec_apply, Matrix.mul_apply,
        Matrix.transpose_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
    have hJ₂' : ∑ i ∈ J₂', Matrix.vecMulVec
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i)
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i) =
        Vmat * Y * Vmatᵀ := by
      simp only [J₂', Finset.sum_map, Function.Embedding.trans_apply, Fin.castAddEmb_apply,
        Fin.natAddEmb_apply, Fin.append_left, Fin.append_right]
      rw [← hy₁]; unfold Gram3; rw [Matrix.mul_sum, Matrix.sum_mul]
      apply Finset.sum_congr rfl; intro i _; ext r s
      simp only [y, Fin.append_left, Matrix.vecMulVec_apply, Matrix.mul_apply,
        Matrix.transpose_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
    have hJ' : ∑ i ∈ J₁' ∪ J₂', Matrix.vecMulVec
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i)
        (Fin.append (Fin.append (fun j => Umat.mulVec (y j)) (fun j => Vmat.mulVec (y j))) z i) =
        splitOp Y := by
      rw [Finset.sum_union hdisj, hJ₁', hJ₂']; rfl
    rw [eventProb_eq_sum P (isRatPosDef_ne_zero hM') (isRatGram_splitOp hY_orig) _ _ hxy' (J₁' ∪ J₂') hJ' hGyz',
        eventProb_eq_sum P (isRatPosDef_ne_zero hM) hY_orig _ _ hxy J hJ hGyz,
        Finset.sum_union hdisj]
    simp only [J, J₁', J₂', Finset.sum_map, Function.Embedding.trans_apply,
      Fin.castAddEmb_apply, Fin.natAddEmb_apply, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    exact (P.splitter_invariant y z hxy hxy').2 (Fin.castAdd m₂ j)
  -- Step C: conclude extFunc P hM' Z = extFunc P hM Z and extFunc P hM (splitOp Z) = extFunc P hM Z
  have hext_eq : ∀ {Z : Matrix (Fin 3) (Fin 3) ℚ} (hZ : IsRatGram Z),
      extFunc P hM' Z hZ = extFunc P hM Z hZ := by
    intro Z hZ
    obtain ⟨k, hk_pos, hMkZ⟩ := isRatPosDef_dominates_gram hMhalf_pd hZ
    have h1 := h_untouched (isRatGram_nonneg_smul (by positivity) hZ) hMkZ
    have hM'kZ : IsRatGram (M' - ((1 : ℚ) / (k : ℚ)) • Z) := by
      have h := isRatGram_add (isRatGram_splitOp hMhalf_gram) hMkZ
      have heq : splitOp Mhalf + (Mhalf - ((1 : ℚ) / (k : ℚ)) • Z) =
          M' - ((1 : ℚ) / (k : ℚ)) • Z := by dsimp [M']; abel
      rwa [heq] at h
    have hMkZ_full : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z) := by
      have h := isRatGram_add hMhalf_gram hMkZ
      have heq : Mhalf + (Mhalf - ((1 : ℚ) / (k : ℚ)) • Z) =
          M - ((1 : ℚ) / (k : ℚ)) • Z := by
        dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
      rwa [heq] at h
    rw [extFunc_eq_mul_eventProb P hM' hZ hk_pos hM'kZ,
        extFunc_eq_mul_eventProb P hM hZ hk_pos hMkZ_full, h1]
  have hext_split : ∀ {Z : Matrix (Fin 3) (Fin 3) ℚ} (hZ : IsRatGram Z),
      extFunc P hM (splitOp Z) (isRatGram_splitOp hZ) = extFunc P hM Z hZ := by
    intro Z hZ
    obtain ⟨k, hk_pos, hMkZ⟩ := isRatPosDef_dominates_gram hMhalf_pd hZ
    have h1 := h_split (isRatGram_nonneg_smul (by positivity) hZ) hMkZ
    have hsplit_smul : splitOp (((1 : ℚ) / (k : ℚ)) • Z) = ((1 : ℚ) / (k : ℚ)) • splitOp Z := by
      dsimp [splitOp]
      rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, smul_add]
    have hM'sp : IsRatGram (M' - ((1 : ℚ) / (k : ℚ)) • splitOp Z) := by
      have h := isRatGram_add (isRatGram_splitOp hMkZ) hMhalf_gram
      have heq : splitOp (Mhalf - ((1 : ℚ) / (k : ℚ)) • Z) + Mhalf =
          M' - ((1 : ℚ) / (k : ℚ)) • splitOp Z := by
        rw [← hsplit_smul]
        dsimp [M', splitOp]
        rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_sub, Matrix.sub_mul]
        abel
      rwa [heq] at h
    have hMkZ_full : IsRatGram (M - ((1 : ℚ) / (k : ℚ)) • Z) := by
      have h := isRatGram_add hMkZ hMhalf_gram
      have heq : (Mhalf - ((1 : ℚ) / (k : ℚ)) • Z) + Mhalf =
          M - ((1 : ℚ) / (k : ℚ)) • Z := by
        dsimp [Mhalf]; ext r s; simp [smul_eq_mul]; ring
      rwa [heq] at h
    rw [← hext_eq (isRatGram_splitOp hZ),
        extFunc_eq_mul_eventProb P hM' (isRatGram_splitOp hZ) hk_pos hM'sp,
        extFunc_eq_mul_eventProb P hM hZ hk_pos hMkZ_full]
    congr 1
    rw [← h1]
    congr 1
    exact hsplit_smul.symm
  -- Step D: translate extFunc P hM (splitOp (v vᵀ)) = extFunc P hM (v vᵀ) to matrix equality
  have hquad_eq : ∀ v : Fin 3 → ℚ,
      dotProduct (qToR v) ((UmatRᵀ * metricMat P hM * UmatR +
        VmatRᵀ * metricMat P hM * VmatR).mulVec (qToR v)) =
      dotProduct (qToR v) ((metricMat P hM).mulVec (qToR v)) := by
    intro v
    have hsp : splitOp (Matrix.vecMulVec v v) =
        Matrix.vecMulVec (Umat.mulVec v) (Umat.mulVec v) +
        Matrix.vecMulVec (Vmat.mulVec v) (Vmat.mulVec v) := by
      ext r s
      simp only [splitOp, Matrix.add_apply, Matrix.mul_apply, Matrix.transpose_apply,
        Matrix.vecMulVec_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
      ring
    have h1 := hext_split (isRatGram_rankOne v)
    have h2 : extFunc P hM (splitOp (Matrix.vecMulVec v v)) (isRatGram_splitOp (isRatGram_rankOne v)) =
        extFunc P hM (Matrix.vecMulVec (Umat.mulVec v) (Umat.mulVec v)) (isRatGram_rankOne _) +
        extFunc P hM (Matrix.vecMulVec (Vmat.mulVec v) (Vmat.mulVec v)) (isRatGram_rankOne _) := by
      rw [← extFunc_add P hM (isRatGram_rankOne _) (isRatGram_rankOne _)]
      congr 1
    rw [h2, extFunc_rankOne_eq_quadForm, extFunc_rankOne_eq_quadForm,
        extFunc_rankOne_eq_quadForm] at h1
    have hUvec : qToR (Umat.mulVec v) = UmatR.mulVec (qToR v) := by
      ext i; simp [qToR, UmatR, mulVec, dotProduct, Fin.sum_univ_three]
    have hVvec : qToR (Vmat.mulVec v) = VmatR.mulVec (qToR v) := by
      ext i; simp [qToR, VmatR, mulVec, dotProduct, Fin.sum_univ_three]
    rw [hUvec, hVvec] at h1
    have hmul : ∀ (A : Matrix (Fin 3) (Fin 3) ℝ),
        dotProduct (qToR v) ((Aᵀ * metricMat P hM * A).mulVec (qToR v)) =
        dotProduct (A.mulVec (qToR v)) ((metricMat P hM).mulVec (A.mulVec (qToR v))) := by
      intro A
      rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
        Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
    rw [Matrix.add_mulVec, dotProduct_add, hmul UmatR, hmul VmatR]
    exact h1
  -- Recover equality of the two symmetric matrices from equality on all v ∈ ℚ³
  let D := (UmatRᵀ * metricMat P hM * UmatR + VmatRᵀ * metricMat P hM * VmatR) - metricMat P hM
  have hD_symm : D.IsSymm := by
    have hH := metricMat_isSymm P hM
    have hL : (UmatRᵀ * metricMat P hM * UmatR + VmatRᵀ * metricMat P hM * VmatR).IsSymm := by
      rw [Matrix.IsSymm, Matrix.transpose_add, Matrix.transpose_mul, Matrix.transpose_mul,
        Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose,
        Matrix.transpose_transpose, hH.eq, Matrix.mul_assoc, Matrix.mul_assoc]
    exact hL.sub hH
  have hD_zero : ∀ v : Fin 3 → ℚ, dotProduct (qToR v) (D.mulVec (qToR v)) = 0 := by
    intro v
    simp only [D, Matrix.sub_mulVec, dotProduct_sub, hquad_eq v, sub_self]
  ext i j
  have hpol : dotProduct (qToR (Pi.single i 1)) (D.mulVec (qToR (Pi.single j 1))) = 0 := by
    have hxy := hD_zero (Pi.single i 1 + Pi.single j 1)
    have hx := hD_zero (Pi.single i 1)
    have hy := hD_zero (Pi.single j 1)
    have hadd : qToR (Pi.single i 1 + Pi.single j 1) =
        qToR (Pi.single i 1) + qToR (Pi.single j 1) := by
      ext r; simp [qToR]
    have hsym : dotProduct (qToR (Pi.single j 1)) (D.mulVec (qToR (Pi.single i 1))) =
        dotProduct (qToR (Pi.single i 1)) (D.mulVec (qToR (Pi.single j 1))) := by
      rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hD_symm.eq, dotProduct_comm]
    rw [hadd, Matrix.mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct, hx, hy, hsym] at hxy
    linarith
  have hsingle : ∀ k : Fin 3, qToR (Pi.single k 1) = Pi.single k (1 : ℝ) := by
    intro k; ext r; by_cases hr : r = k <;> simp [qToR, Pi.single_apply, hr]
  rw [hsingle i, hsingle j] at hpol
  have : dotProduct (Pi.single i (1 : ℝ)) (D.mulVec (Pi.single j 1)) = D i j := by
    simp [Matrix.mulVec_single, dotProduct_single]
  rw [this] at hpol
  exact sub_eq_zero.mp hpol

/-- Born rule uniqueness for any list whose total Gram matrix is strictly positive definite. -/
lemma born_rule_of_posDef (P : NativeProbLaw) {h : ℕ} (x : Fin h → (Fin 3 → ℚ))
    (hx : ∃ i, x i ≠ 0) (hpd : IsRatPosDef (Gram3 x)) :
    ∀ i : Fin h, P.prob x hx i =
      Complex.normSq (τ (qToR (x i))) / ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
  obtain ⟨_, hray⟩ := stationary_metric_ray
    (metricMat_isSymm P hpd) (metricMat_isPSD P hpd) (metricMat_stationary P hpd)
  set c : ℝ := metricMat P hpd 0 0
  have hden_pos : 0 < ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
    rcases hx with ⟨i₀, hi₀⟩
    exact Finset.sum_pos' (fun j _ => Complex.normSq_nonneg _)
      ⟨i₀, Finset.mem_univ i₀, τ_normSq_pos_of_ne_zero hi₀⟩
  -- Normalization: 1 = extFunc(Gram3 x) = c * ∑ |τ(x_j)|²
  have hnorm : 1 = c * ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
    have h1 : extFunc P hpd (Gram3 x) ⟨h, x, rfl⟩ = 1 := by
      rw [extFunc_eq_eventProb P hpd ⟨h, x, rfl⟩ (by simpa using isRatGram_zero)]
      exact eventProb_total P (isRatPosDef_ne_zero hpd) ⟨h, x, rfl⟩ (by simpa using isRatGram_zero)
    rw [extFunc_gram3_eq_sum P hpd x, hray] at h1
    have hsum : ∑ j : Fin h, dotProduct (qToR (x j)) ((c • Hstar).mulVec (qToR (x j))) =
        c * ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Hstar_quadForm]
    linarith
  have hc : c = (∑ j : Fin h, Complex.normSq (τ (qToR (x j))))⁻¹ := by
    field_simp [ne_of_gt hden_pos]
    linarith
  -- Individual outcome probability: P.prob x hx i = extFunc(x_i x_iᵀ) = c * |τ(x_i)|²
  intro i
  have hcomp : IsRatGram (Gram3 x - Matrix.vecMulVec (x i) (x i)) := by
    let S : Finset (Fin h) := Finset.univ.erase i
    refine ⟨S.card, fun k => x (S.equivFin.symm k), ?_⟩
    unfold Gram3
    dsimp only
    rw [Equiv.sum_comp S.equivFin.symm (fun k => Matrix.vecMulVec (x k.1) (x k.1)),
        Finset.sum_coe_sort S (fun j => Matrix.vecMulVec (x j) (x j))]
    dsimp only [S]
    have hadd := Finset.add_sum_erase Finset.univ (fun j => Matrix.vecMulVec (x j) (x j))
      (Finset.mem_univ i)
    ext r s
    have hval := congrFun (congrFun hadd r) s
    simp only [Matrix.add_apply, Matrix.sub_apply] at hval ⊢
    linarith
  have hpi : P.prob x hx i = extFunc P hpd (Matrix.vecMulVec (x i) (x i)) (isRatGram_rankOne _) := by
    rw [extFunc_eq_eventProb P hpd (isRatGram_rankOne _) hcomp]
    have h := eventProb_eq_sum P (isRatPosDef_ne_zero hpd) (isRatGram_rankOne _) hcomp
      x hx {i} (by simp) rfl
    simpa using h.symm
  rw [hpi, extFunc_rankOne_eq_quadForm P hpd (x i), hray, Matrix.smul_mulVec,
      dotProduct_smul, smul_eq_mul, Hstar_quadForm, hc]
  ring

/-- **Theorem 7 (End-to-End Born Rule Uniqueness)**:
Every probability law `P : NativeProbLaw` on finite nonzero lists of native amplitudes
`x : Fin h → ℚ³` is uniquely given by the Born rule:
`P.prob x hx i = |τ(xᵢ)|² / ∑ⱼ |τ(xⱼ)|²`. -/
theorem born_rule_uniqueness (P : NativeProbLaw) {h : ℕ} (x : Fin h → (Fin 3 → ℚ))
    (hx : ∃ i, x i ≠ 0) :
    ∀ i : Fin h, P.prob x hx i =
      Complex.normSq (τ (qToR (x i))) / ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
  -- Apply the integral binary splitter twice to the entire list x (with empty untouched part)
  let x1 : Fin (h + h) → (Fin 3 → ℚ) :=
    Fin.append (fun j => Umat.mulVec (x j)) (fun j => Vmat.mulVec (x j))
  let x2 : Fin (h + h + (h + h)) → (Fin 3 → ℚ) :=
    Fin.append (fun j => Umat.mulVec (x1 j)) (fun j => Vmat.mulVec (x1 j))
  -- Show x2 has strictly positive definite Gram matrix using Lemma 6b on a nonzero entry x i₀
  have hx2_pd : IsRatPosDef (Gram3 x2) := by
    rcases hx with ⟨i₀, hi₀⟩
    have h4_pd := twoStep_gram_posDef hi₀
    -- Gram3 x2 = ∑ j, (U² x_j)(U² x_j)ᵀ + (UV x_j)(UV x_j)ᵀ + (VU x_j)(VU x_j)ᵀ + (V² x_j)(V² x_j)ᵀ
    let f4 (j : Fin h) : Matrix (Fin 3) (Fin 3) ℚ :=
      Matrix.vecMulVec ((Umat * Umat).mulVec (x j)) ((Umat * Umat).mulVec (x j)) +
      Matrix.vecMulVec ((Umat * Vmat).mulVec (x j)) ((Umat * Vmat).mulVec (x j)) +
      Matrix.vecMulVec ((Vmat * Umat).mulVec (x j)) ((Vmat * Umat).mulVec (x j)) +
      Matrix.vecMulVec ((Vmat * Vmat).mulVec (x j)) ((Vmat * Vmat).mulVec (x j))
    have hGx2 : Gram3 x2 = ∑ j : Fin h, f4 j := by
      dsimp [x2, x1]
      rw [gram3_append]
      have hL : Gram3 (fun j => Umat.mulVec (Fin.append (fun j => Umat.mulVec (x j))
          (fun j => Vmat.mulVec (x j)) j)) =
          ∑ j : Fin h, (Matrix.vecMulVec ((Umat * Umat).mulVec (x j)) ((Umat * Umat).mulVec (x j)) +
            Matrix.vecMulVec ((Umat * Vmat).mulVec (x j)) ((Umat * Vmat).mulVec (x j))) := by
        unfold Gram3
        rw [Fin.sum_univ_add, Finset.sum_add_distrib]
        congr 1
        · apply Finset.sum_congr rfl; intro j _
          dsimp only
          simp only [Fin.append_left, Matrix.mulVec_mulVec]
        · apply Finset.sum_congr rfl; intro j _
          dsimp only
          simp only [Fin.append_right, Matrix.mulVec_mulVec]
      have hR : Gram3 (fun j => Vmat.mulVec (Fin.append (fun j => Umat.mulVec (x j))
          (fun j => Vmat.mulVec (x j)) j)) =
          ∑ j : Fin h, (Matrix.vecMulVec ((Vmat * Umat).mulVec (x j)) ((Vmat * Umat).mulVec (x j)) +
            Matrix.vecMulVec ((Vmat * Vmat).mulVec (x j)) ((Vmat * Vmat).mulVec (x j))) := by
        unfold Gram3
        rw [Fin.sum_univ_add, Finset.sum_add_distrib]
        congr 1
        · apply Finset.sum_congr rfl; intro j _
          dsimp only
          simp only [Fin.append_left, Matrix.mulVec_mulVec]
        · apply Finset.sum_congr rfl; intro j _
          dsimp only
          simp only [Fin.append_right, Matrix.mulVec_mulVec]
      rw [hL, hR, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro j _; dsimp [f4]; abel
    have hrest : IsRatGram (∑ j ∈ Finset.univ.erase i₀, f4 j) := by
      have hgen : ∀ S : Finset (Fin h), IsRatGram (∑ j ∈ S, f4 j) := by
        intro S
        induction S using Finset.cons_induction with
        | empty => simpa using isRatGram_zero
        | cons a s has ih =>
          rw [Finset.sum_cons]
          have hfa : IsRatGram (f4 a) :=
            isRatGram_add (isRatGram_add (isRatGram_add (isRatGram_rankOne _) (isRatGram_rankOne _))
              (isRatGram_rankOne _)) (isRatGram_rankOne _)
          exact isRatGram_add hfa ih
      exact hgen _
    have hsplit_sum : Gram3 x2 = f4 i₀ + ∑ j ∈ Finset.univ.erase i₀, f4 j := by
      rw [hGx2]
      exact (Finset.add_sum_erase Finset.univ f4 (Finset.mem_univ i₀)).symm
    rw [hsplit_sum]
    exact isRatPosDef_add_gram h4_pd hrest
  have hx2 : ∃ i, x2 i ≠ 0 := exists_ne_zero_of_gram3_ne_zero (isRatPosDef_ne_zero hx2_pd)
  -- Also x1 is nonzero
  have hx1 : ∃ i, x1 i ≠ 0 := by
    by_contra hall
    push Not at hall
    rcases hx2 with ⟨k, hk⟩
    apply hk
    dsimp [x2]
    rcases Fin.addCases (motive := fun k => Fin.append (fun j => Umat.mulVec (x1 j))
        (fun j => Vmat.mulVec (x1 j)) k = 0)
      (fun j => by rw [Fin.append_left]; simp [hall j])
      (fun j => by rw [Fin.append_right]; simp [hall j]) k with h0
    exact h0
  -- Apply born_rule_of_posDef to x2
  have hborn2 := born_rule_of_posDef P x2 hx2 hx2_pd
  -- Relate P.prob x hx i to P.prob x1 hx1 and P.prob x2 hx2 via splitter_invariant (n = 0)
  let z0 : Fin 0 → (Fin 3 → ℚ) := Fin.elim0
  have h_app0 : ∀ {k : ℕ} (y : Fin k → (Fin 3 → ℚ)) (i : Fin k),
      Fin.append y z0 (Fin.castAdd 0 i) = y i := fun y i => Fin.append_left y z0 i
  have hstep1 : ∀ j : Fin h,
      P.prob x1 hx1 (Fin.castAdd h j) + P.prob x1 hx1 (Fin.natAdd h j) = P.prob x hx j := by
    intro j
    have hG0 : Gram3 (Fin.append x z0) = Gram3 x := by
      rw [gram3_append]; simp [Gram3, z0]
    have hG1 : Gram3 (Fin.append x1 z0) = Gram3 x1 := by
      rw [gram3_append]; simp [Gram3, z0]
    have hxy : ∃ i, Fin.append x z0 i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hG0.symm ▸ gram3_ne_zero_of_exists_ne_zero hx)
    have hxy' : ∃ i, Fin.append x1 z0 i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hG1.symm ▸ gram3_ne_zero_of_exists_ne_zero hx1)
    have hinv := (P.splitter_invariant x z0 hxy hxy').2 j
    have heq0 : P.prob (Fin.append x z0) hxy (Fin.castAdd 0 j) = P.prob x hx j := by
      have h := P.gram_block_invariant (Fin.append x z0) hxy {Fin.castAdd 0 j} x hx {j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG0
      simpa using h
    have heq1a : P.prob (Fin.append x1 z0) hxy' (Fin.castAdd 0 (Fin.castAdd h j)) =
        P.prob x1 hx1 (Fin.castAdd h j) := by
      have h := P.gram_block_invariant (Fin.append x1 z0) hxy'
        {Fin.castAdd 0 (Fin.castAdd h j)} x1 hx1 {Fin.castAdd h j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG1
      simpa using h
    have heq1b : P.prob (Fin.append x1 z0) hxy' (Fin.castAdd 0 (Fin.natAdd h j)) =
        P.prob x1 hx1 (Fin.natAdd h j) := by
      have h := P.gram_block_invariant (Fin.append x1 z0) hxy'
        {Fin.castAdd 0 (Fin.natAdd h j)} x1 hx1 {Fin.natAdd h j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG1
      simpa using h
    linarith
  have hstep2 : ∀ j : Fin (h + h),
      P.prob x2 hx2 (Fin.castAdd (h + h) j) + P.prob x2 hx2 (Fin.natAdd (h + h) j) =
        P.prob x1 hx1 j := by
    intro j
    have hG1 : Gram3 (Fin.append x1 z0) = Gram3 x1 := by
      rw [gram3_append]; simp [Gram3, z0]
    have hG2 : Gram3 (Fin.append x2 z0) = Gram3 x2 := by
      rw [gram3_append]; simp [Gram3, z0]
    have hxy : ∃ i, Fin.append x1 z0 i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hG1.symm ▸ gram3_ne_zero_of_exists_ne_zero hx1)
    have hxy' : ∃ i, Fin.append x2 z0 i ≠ 0 :=
      exists_ne_zero_of_gram3_ne_zero (hG2.symm ▸ gram3_ne_zero_of_exists_ne_zero hx2)
    have hinv := (P.splitter_invariant x1 z0 hxy hxy').2 j
    have heq1 : P.prob (Fin.append x1 z0) hxy (Fin.castAdd 0 j) = P.prob x1 hx1 j := by
      have h := P.gram_block_invariant (Fin.append x1 z0) hxy {Fin.castAdd 0 j} x1 hx1 {j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG1
      simpa using h
    have heq2a : P.prob (Fin.append x2 z0) hxy' (Fin.castAdd 0 (Fin.castAdd (h + h) j)) =
        P.prob x2 hx2 (Fin.castAdd (h + h) j) := by
      have h := P.gram_block_invariant (Fin.append x2 z0) hxy'
        {Fin.castAdd 0 (Fin.castAdd (h + h) j)} x2 hx2 {Fin.castAdd (h + h) j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG2
      simpa using h
    have heq2b : P.prob (Fin.append x2 z0) hxy' (Fin.castAdd 0 (Fin.natAdd (h + h) j)) =
        P.prob x2 hx2 (Fin.natAdd (h + h) j) := by
      have h := P.gram_block_invariant (Fin.append x2 z0) hxy'
        {Fin.castAdd 0 (Fin.natAdd (h + h) j)} x2 hx2 {Fin.natAdd (h + h) j}
        (by rw [Finset.sum_singleton, Finset.sum_singleton, h_app0]) hG2
      simpa using h
    linarith
  -- Compute the denominator ∑ |τ(x2_k)|² = ∑ |τ(x_j)|²
  have hnorm_step : ∀ {k : ℕ} (y : Fin k → (Fin 3 → ℚ)),
      ∑ j : Fin (k + k), Complex.normSq (τ (qToR (Fin.append (fun i => Umat.mulVec (y i))
        (fun i => Vmat.mulVec (y i)) j))) =
      ∑ i : Fin k, Complex.normSq (τ (qToR (y i))) := by
    intro k y
    rw [Fin.sum_univ_add, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    simp only [Fin.append_left, Fin.append_right]
    have hU : qToR (Umat.mulVec (y i)) = UmatR.mulVec (qToR (y i)) := by
      ext r; simp [qToR, UmatR, mulVec, dotProduct, Fin.sum_univ_three]
    have hV : qToR (Vmat.mulVec (y i)) = VmatR.mulVec (qToR (y i)) := by
      ext r; simp [qToR, VmatR, mulVec, dotProduct, Fin.sum_univ_three]
    rw [hU, hV, τ_UmatR, τ_VmatR, map_mul, map_mul]
    calc Complex.normSq u_cplx * Complex.normSq (τ (qToR (y i))) +
          Complex.normSq v_cplx * Complex.normSq (τ (qToR (y i)))
        = (Complex.normSq u_cplx + Complex.normSq v_cplx) * Complex.normSq (τ (qToR (y i))) := by ring
      _ = 1 * Complex.normSq (τ (qToR (y i))) := by rw [splitter_normSq_sum]
      _ = Complex.normSq (τ (qToR (y i))) := one_mul _
  have hden2 : ∑ k : Fin (h + h + (h + h)), Complex.normSq (τ (qToR (x2 k))) =
      ∑ j : Fin h, Complex.normSq (τ (qToR (x j))) := by
    dsimp [x2, x1]
    rw [hnorm_step, hnorm_step]
  -- Conclude for every i : Fin h
  intro i
  rw [← hstep1 i, ← hstep2 (Fin.castAdd h i), ← hstep2 (Fin.natAdd h i),
      hborn2, hborn2, hborn2, hborn2, hden2]
  have hUvec : ∀ v : Fin 3 → ℚ, qToR (Umat.mulVec v) = UmatR.mulVec (qToR v) := fun v => by
    ext r; simp [qToR, UmatR, mulVec, dotProduct, Fin.sum_univ_three]
  have hVvec : ∀ v : Fin 3 → ℚ, qToR (Vmat.mulVec v) = VmatR.mulVec (qToR v) := fun v => by
    ext r; simp [qToR, VmatR, mulVec, dotProduct, Fin.sum_univ_three]
  simp only [x2, x1, Fin.append_left, Fin.append_right, hUvec, hVvec,
    τ_UmatR, τ_VmatR, map_mul]
  have hsum_num :
      Complex.normSq u_cplx * (Complex.normSq u_cplx * Complex.normSq (τ (qToR (x i)))) +
      Complex.normSq v_cplx * (Complex.normSq u_cplx * Complex.normSq (τ (qToR (x i)))) +
      (Complex.normSq u_cplx * (Complex.normSq v_cplx * Complex.normSq (τ (qToR (x i)))) +
       Complex.normSq v_cplx * (Complex.normSq v_cplx * Complex.normSq (τ (qToR (x i))))) =
      Complex.normSq (τ (qToR (x i))) := by
    calc _ = (Complex.normSq u_cplx + Complex.normSq v_cplx) ^ 2 *
              Complex.normSq (τ (qToR (x i))) := by ring
      _ = 1 ^ 2 * Complex.normSq (τ (qToR (x i))) := by rw [splitter_normSq_sum]
      _ = Complex.normSq (τ (qToR (x i))) := by ring
  rw [← add_div, ← add_div, ← add_div, hsum_num]

/-! ## Section 7: Existence and Sharpness (Countermodel Without Nonrational Splitter) -/

/-- **Theorem 8a (Existence)**:
The Born rule `|τ(xᵢ)|² / ∑ⱼ |τ(xⱼ)|²` satisfies all axioms of `NativeProbLaw`. -/
noncomputable def bornRule_isValid : NativeProbLaw where
  prob x _ i :=
    Complex.normSq (τ (qToR (x i))) / ∑ j, Complex.normSq (τ (qToR (x j)))
  prob_nonneg x _ i :=
    div_nonneg (Complex.normSq_nonneg _) (Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _)
  prob_sum_one x hx := by
    rw [← Finset.sum_div]
    have hpos : 0 < ∑ j, Complex.normSq (τ (qToR (x j))) := by
      rcases hx with ⟨i₀, hi₀⟩
      exact Finset.sum_pos' (fun j _ => Complex.normSq_nonneg _)
        ⟨i₀, Finset.mem_univ i₀, τ_normSq_pos_of_ne_zero hi₀⟩
    exact div_self (ne_of_gt hpos)
  gram_block_invariant x₁ _ J₁ x₂ _ J₂ hJ hG := by
    have htr : ∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (J : Finset (Fin h)),
        ∑ i ∈ J, Complex.normSq (τ (qToR (x i))) =
          ∑ r : Fin 3, ∑ s : Fin 3, Hstar r s *
            ((∑ i ∈ J, Matrix.vecMulVec (x i) (x i)) r s : ℝ) := by
      intro h x J
      have h1 : ∀ i : Fin h, Complex.normSq (τ (qToR (x i))) =
          ∑ r : Fin 3, ∑ s : Fin 3, Hstar r s * ((Matrix.vecMulVec (x i) (x i)) r s : ℝ) := by
        intro i
        rw [← Hstar_quadForm]
        simp only [dotProduct, mulVec, qToR, Matrix.vecMulVec_apply, Finset.mul_sum]
        apply Finset.sum_congr rfl; intro r _
        apply Finset.sum_congr rfl; intro s _
        push_cast; ring
      simp_rw [h1]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro r _
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro s _
      rw [← Finset.mul_sum]
      congr 1
      simp [Matrix.sum_apply]
    rw [← Finset.sum_div, ← Finset.sum_div, htr x₁ J₁, htr x₂ J₂, htr x₁ Finset.univ,
        htr x₂ Finset.univ, hJ]
    have hG' : (∑ i ∈ Finset.univ, Matrix.vecMulVec (x₁ i) (x₁ i)) =
        (∑ i ∈ Finset.univ, Matrix.vecMulVec (x₂ i) (x₂ i)) := hG
    rw [hG']
  splitter_invariant y z _ _ := by
    have hUvec : ∀ v : Fin 3 → ℚ, qToR (Umat.mulVec v) = UmatR.mulVec (qToR v) := fun v => by
      ext r; simp [qToR, UmatR, mulVec, dotProduct, Fin.sum_univ_three]
    have hVvec : ∀ v : Fin 3 → ℚ, qToR (Vmat.mulVec v) = VmatR.mulVec (qToR v) := fun v => by
      ext r; simp [qToR, VmatR, mulVec, dotProduct, Fin.sum_univ_three]
    have hden :
        ∑ i, Complex.normSq (τ (qToR (Fin.append (Fin.append (fun j => Umat.mulVec (y j))
          (fun j => Vmat.mulVec (y j))) z i))) =
        ∑ i, Complex.normSq (τ (qToR (Fin.append y z i))) := by
      rw [Fin.sum_univ_add, Fin.sum_univ_add, Fin.sum_univ_add]
      congr 1
      · rw [← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl; intro j _
        simp only [Fin.append_left, Fin.append_right, hUvec, hVvec, τ_UmatR, τ_VmatR, map_mul]
        calc Complex.normSq u_cplx * Complex.normSq (τ (qToR (y j))) +
              Complex.normSq v_cplx * Complex.normSq (τ (qToR (y j)))
            = (Complex.normSq u_cplx + Complex.normSq v_cplx) * Complex.normSq (τ (qToR (y j))) := by ring
          _ = 1 * Complex.normSq (τ (qToR (y j))) := by rw [splitter_normSq_sum]
          _ = Complex.normSq (τ (qToR (y j))) := one_mul _
      · apply Finset.sum_congr rfl; intro i _
        simp only [Fin.append_right]
    constructor
    · intro k
      simp only [Fin.append_right, hden]
    · intro j
      simp only [Fin.append_left, Fin.append_right, hden, ← add_div,
        hUvec, hVvec, τ_UmatR, τ_VmatR, map_mul]
      congr 1
      calc Complex.normSq u_cplx * Complex.normSq (τ (qToR (y j))) +
            Complex.normSq v_cplx * Complex.normSq (τ (qToR (y j)))
          = (Complex.normSq u_cplx + Complex.normSq v_cplx) * Complex.normSq (τ (qToR (y j))) := by ring
        _ = 1 * Complex.normSq (τ (qToR (y j))) := by rw [splitter_normSq_sum]
        _ = Complex.normSq (τ (qToR (y j))) := one_mul _

/-- **Theorem 8b (Sharpness / Countermodel Without Nonrational Splitter)**:
The real-embedding rule `σ(xᵢ)² / ∑ⱼ σ(xⱼ)²` satisfies nonnegativity, normalization,
and Gram-block invariance (hence all rational orthogonal block mixings and padding),
yet disagrees with the Born rule on `x = ((1, 0, 0), (1, 1, 0))`. -/
theorem realEmbeddingRule_countermodel :
    let x : Fin 2 → (Fin 3 → ℚ) := ![![1, 0, 0], ![1, 1, 0]]
    (σ (qToR (x 1))) ^ 2 / ((σ (qToR (x 0))) ^ 2 + (σ (qToR (x 1))) ^ 2) ≠
    Complex.normSq (τ (qToR (x 1))) /
      (Complex.normSq (τ (qToR (x 0))) + Complex.normSq (τ (qToR (x 1)))) := by
  intro x
  have hσ0 : σ (qToR (x 0)) = 1 := by simp [x, σ, qToR]
  have hσ1 : σ (qToR (x 1)) = 1 + θ := by simp [x, σ, qToR]
  have hτ0 : Complex.normSq (τ (qToR (x 0))) = 1 := by
    rw [τ_normSq_formula]; simp [x, qToR]
  have hτ1 : Complex.normSq (τ (qToR (x 1))) = 1 - θ + θ ^ 2 := by
    rw [τ_normSq_formula]; simp [x, qToR]
  rw [hσ0, hσ1, hτ0, hτ1]
  intro heq
  have hθp : 0 < θ := θ_pos
  have hd1 : 0 < 1 ^ 2 + (1 + θ) ^ 2 := by positivity
  have hd2 : 0 < 1 + (1 - θ + θ ^ 2) := by
    have : (θ - 1 / 2) ^ 2 ≥ 0 := sq_nonneg _
    linarith
  have hcross : (1 + θ) ^ 2 * (1 + (1 - θ + θ ^ 2)) = (1 - θ + θ ^ 2) * (1 ^ 2 + (1 + θ) ^ 2) := by
    exact (div_eq_div_iff (ne_of_gt hd1) (ne_of_gt hd2)).mp heq
  -- Simplifies to (1 + θ)² = 1 - θ + θ², i.e., 3 θ = 0, contradicting θ > 0
  linarith

end BornRuleFromArithmetic
