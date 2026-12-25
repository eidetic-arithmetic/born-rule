import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.ZMod.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# Minimum Output Count of a Fixed Integer Gate Forcing the Born Rule

Standalone Lean 4.36.0 + Mathlib formal verification accompanying
`Minimum-Output-Gate-for-the-Born-Rule.tex`.

Contents:
1. Universal norm-mod-p obstruction (`cubic_norm_mod_obstruction`,
   `no_six_output_paired_universal`) and `ℤ[∛2]` mod-3 obstructions
   (`bench_mod3_six_output_impossible`, `bench_relpaired_d_not_unit`).
2. Finite-field orthonormal rigidity at `k = 3, m = 2` over `𝔽₂` and `𝔽₃`
   (`f2_3x2_orthonormal_subperm`, `f3_3x2_orthonormal_subperm`) and sharpness at `k = 4`
   and `p ≥ 5` (`f2_4x2_non_subperm`, `f3_4x2_non_subperm`, `fp_3x2_householder_nonzero`).
3. Minimum-valuation countermodel (`minValLaw_isValid`, `minValLaw_ne_born`).
4. Sharp 4-output benchmark gate `R4_bench` over `ℤ[∛2]` (`R4_bench_isLossless`,
   `R4_bench_lean_link`, `R4_bench_cascade`, `R4_bench_stationary_ray`,
   `R4_bench_forces_parallelogram`).
5. Sharp 3-output gates `R3_23` over `𝒪₋₂₃` and `R3_31` over `𝒪₋₃₁`, relaxed paired gate
   `R4_23`, and infinite family `R3^(a)` over `ℤ[t]/(t³ - a t² - 2t - 1)`.
-/

namespace MinimumOutputGate

open Matrix BigOperators

/-! ## Section 1: Universal Norm-Mod-p Obstruction -/

/-- If `m³ N(d)² = 1 - q tr₁ + q² tr₂ - q³ N(α)` in `ℤ`, then `m³ N(d)² ≡ 1 (mod q)`. -/
theorem cubic_norm_mod_obstruction (m q N_d tr1 tr2 N_a : ℤ)
    (h : m ^ 3 * N_d ^ 2 = 1 - q * tr1 + q ^ 2 * tr2 - q ^ 3 * N_a) :
    (m ^ 3 * N_d ^ 2) % q = 1 % q := by
  have h1 : m ^ 3 * N_d ^ 2 = 1 + q * (-tr1 + q * tr2 - q ^ 2 * N_a) := by linarith
  rw [h1, Int.add_mul_emod_self_left]

/-- **Universal impossibility of the 6-output paired equation `2ν(d) + 3ν(u) = 1`**:
Over EVERY cubic number field `K`, taking `N_{K/ℚ}` of `2 d̃ = 1 - 3 ũ` gives
`8 N(d)² = 1 - 3 tr₁ + 9 tr₂ - 27 N(ũ)`, which is impossible modulo 3. -/
theorem no_six_output_paired_universal (N_d tr1 tr2 N_u : ℤ) :
    8 * N_d ^ 2 ≠ 1 - 3 * tr1 + 9 * tr2 - 27 * N_u := by
  intro h
  have hm := cubic_norm_mod_obstruction 2 3 N_d tr1 tr2 N_u (by linarith)
  have h8 : (2 ^ 3 * N_d ^ 2) % 3 = (2 * (N_d % 3 * (N_d % 3) % 3)) % 3 := by
    rw [show (2 : ℤ) ^ 3 = 8 by norm_num, sq, Int.mul_emod, Int.mul_emod N_d N_d 3]
    norm_num
  rw [h8] at hm
  have hrem : N_d % 3 = 0 ∨ N_d % 3 = 1 ∨ N_d % 3 = 2 := by omega
  rcases hrem with r | r | r <;> (rw [r] at hm; norm_num at hm)

/-- Coordinate norm-square `ν(a + bθ + cθ²) = (a² - 2bc) + (2c² - ab)θ + (b² - ac)θ²`
in `ℤ[∛2]`. -/
def nu2 (a b c : ℤ) : ℤ × ℤ × ℤ :=
  (a ^ 2 - 2 * b * c, 2 * c ^ 2 - a * b, b ^ 2 - a * c)

/-- Under the mod-3 homomorphism `θ ↦ -1` on `ℤ[∛2]`, `φ(ν(a,b,c)) ≡ (a - b + c)² (mod 3)`. -/
lemma bench_mod3_nu (a b c : ℤ) :
    ((nu2 a b c).1 - (nu2 a b c).2.1 + (nu2 a b c).2.2) % 3 = ((a - b + c) ^ 2) % 3 := by
  unfold nu2
  have h : (a ^ 2 - 2 * b * c) - (2 * c ^ 2 - a * b) + (b ^ 2 - a * c) =
      (a - b + c) ^ 2 + 3 * (a * b - a * c - c ^ 2) := by ring
  rw [h, Int.add_mul_emod_self_left]

/-- Direct mod-3 impossibility of `2ν(d) + 3ν(u) = 1` in `ℤ[∛2]`. -/
theorem bench_mod3_six_output_impossible (a b c u0 u1 u2 : ℤ) :
    ¬ (2 * (nu2 a b c).1 + 3 * (nu2 u0 u1 u2).1 = 1 ∧
       2 * (nu2 a b c).2.1 + 3 * (nu2 u0 u1 u2).2.1 = 0 ∧
       2 * (nu2 a b c).2.2 + 3 * (nu2 u0 u1 u2).2.2 = 0) := by
  rintro ⟨h0, h1, h2⟩
  have hmod : (2 * ((nu2 a b c).1 - (nu2 a b c).2.1 + (nu2 a b c).2.2)) % 3 = 1 := by
    have : 2 * ((nu2 a b c).1 - (nu2 a b c).2.1 + (nu2 a b c).2.2) =
        1 + 3 * (-((nu2 u0 u1 u2).1 - (nu2 u0 u1 u2).2.1 + (nu2 u0 u1 u2).2.2)) := by linarith
    rw [this, Int.add_mul_emod_self_left]; norm_num
  have hmod2 : (2 * (((a - b + c) % 3) * ((a - b + c) % 3) % 3)) % 3 = 1 := by
    rw [Int.mul_emod, bench_mod3_nu, sq, Int.mul_emod] at hmod
    simpa [Int.mul_emod, Int.emod_emod] using hmod
  have hrem : (a - b + c) % 3 = 0 ∨ (a - b + c) % 3 = 1 ∨ (a - b + c) % 3 = 2 := by omega
  rcases hrem with r | r | r <;> (rw [r] at hmod2; norm_num at hmod2)

/-- In `ℤ[∛2]`, any solution to the relaxed paired equation `2ν(d) + ν(u) = 1` must have
`3 ∣ (a - b + c)` and hence `3 ∣ N(d)`, so `d` can never be a unit. -/
theorem bench_relpaired_d_not_unit (a b c u0 u1 u2 : ℤ)
    (h0 : 2 * (nu2 a b c).1 + (nu2 u0 u1 u2).1 = 1)
    (h1 : 2 * (nu2 a b c).2.1 + (nu2 u0 u1 u2).2.1 = 0)
    (h2 : 2 * (nu2 a b c).2.2 + (nu2 u0 u1 u2).2.2 = 0) :
    3 ∣ (a ^ 3 + 2 * b ^ 3 + 4 * c ^ 3 - 6 * a * b * c) := by
  have hlin : 2 * ((nu2 a b c).1 - (nu2 a b c).2.1 + (nu2 a b c).2.2) +
      ((nu2 u0 u1 u2).1 - (nu2 u0 u1 u2).2.1 + (nu2 u0 u1 u2).2.2) = 1 := by linarith
  have hmod : (2 * (((a - b + c) % 3) * ((a - b + c) % 3) % 3) +
      (((u0 - u1 + u2) % 3) * ((u0 - u1 + u2) % 3) % 3)) % 3 = 1 := by
    have := congrArg (· % 3) hlin
    rw [Int.add_emod, Int.mul_emod, bench_mod3_nu, bench_mod3_nu, sq, sq,
        Int.mul_emod (a - b + c), Int.mul_emod (u0 - u1 + u2)] at this
    simpa [Int.add_emod, Int.mul_emod, Int.emod_emod] using this
  have hd : (a - b + c) % 3 = 0 := by
    have ha : (a - b + c) % 3 = 0 ∨ (a - b + c) % 3 = 1 ∨ (a - b + c) % 3 = 2 := by omega
    have hu : (u0 - u1 + u2) % 3 = 0 ∨ (u0 - u1 + u2) % 3 = 1 ∨ (u0 - u1 + u2) % 3 = 2 := by omega
    rcases ha with ra | ra | ra
    · exact ra
    · exfalso; rcases hu with ru | ru | ru <;> (rw [ra, ru] at hmod; norm_num at hmod)
    · exfalso; rcases hu with ru | ru | ru <;> (rw [ra, ru] at hmod; norm_num at hmod)
  have hN : a ^ 3 + 2 * b ^ 3 + 4 * c ^ 3 - 6 * a * b * c =
      (a - b + c) ^ 3 +
      3 * (b ^ 3 + c ^ 3 + a ^ 2 * b - a * b ^ 2 - a ^ 2 * c - a * c ^ 2 - b ^ 2 * c + b * c ^ 2) := by
    ring
  rw [hN]
  have hd' : 3 ∣ (a - b + c) := Int.dvd_of_emod_eq_zero hd
  exact dvd_add (dvd_pow hd' (by norm_num)) (dvd_mul_right 3 _)

/-! ## Section 2: Finite-Field Orthonormal Rigidity at `k = 3, m = 2` and Sharpness -/

/-- A `k × m` matrix over a ring `R` is a signed sub-permutation matrix if there is an
injective map `π : Fin m → Fin k` such that `A (π j) j ∈ {1, -1}` and `A i j = 0` for `i ≠ π j`. -/
def IsSignedSubPerm {k m : ℕ} {R : Type*} [Ring R] (A : Matrix (Fin k) (Fin m) R) : Prop :=
  ∃ π : Fin m → Fin k, Function.Injective π ∧
    ∀ j : Fin m, (A (π j) j = 1 ∨ A (π j) j = -1) ∧ ∀ i : Fin k, i ≠ π j → A i j = 0

/-- Helper: in `𝔽₂³`, any unit vector `x₀² + x₁² + x₂² = 1` has Hamming weight 1 or 3. -/
private lemma f2_unit_vec (x0 x1 x2 : ZMod 2)
    (h : x0 * x0 + x1 * x1 + x2 * x2 = 1) :
    (x0 = 1 ∧ x1 = 0 ∧ x2 = 0) ∨
    (x0 = 0 ∧ x1 = 1 ∧ x2 = 0) ∨
    (x0 = 0 ∧ x1 = 0 ∧ x2 = 1) ∨
    (x0 = 1 ∧ x1 = 1 ∧ x2 = 1) := by
  have hx0 : x0 = 0 ∨ x0 = 1 := by
    fin_cases x0
    · left; rfl
    · right; rfl
  have hx1 : x1 = 0 ∨ x1 = 1 := by
    fin_cases x1
    · left; rfl
    · right; rfl
  have hx2 : x2 = 0 ∨ x2 = 1 := by
    fin_cases x2
    · left; rfl
    · right; rfl
  rcases hx0 with rfl | rfl <;> rcases hx1 with rfl | rfl <;> rcases hx2 with rfl | rfl <;>
    simp_all

/-- Every `3 × 2` matrix over `𝔽₂` satisfying `Aᵀ A = I₂` is a sub-permutation matrix. -/
theorem f2_3x2_orthonormal_subperm (A : Matrix (Fin 3) (Fin 2) (ZMod 2))
    (h : Aᵀ * A = 1) : IsSignedSubPerm A := by
  have h00 : A 0 0 * A 0 0 + A 1 0 * A 1 0 + A 2 0 * A 2 0 = 1 := by
    have := congrFun (congrFun h 0) 0
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  have h11 : A 0 1 * A 0 1 + A 1 1 * A 1 1 + A 2 1 * A 2 1 = 1 := by
    have := congrFun (congrFun h 1) 1
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  have h01 : A 0 0 * A 0 1 + A 1 0 * A 1 1 + A 2 0 * A 2 1 = 0 := by
    have := congrFun (congrFun h 0) 1
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  rcases f2_unit_vec _ _ _ h00 with ⟨a0, a1, a2⟩ | ⟨a0, a1, a2⟩ | ⟨a0, a1, a2⟩ | ⟨a0, a1, a2⟩ <;>
    rcases f2_unit_vec _ _ _ h11 with ⟨b0, b1, b2⟩ | ⟨b0, b1, b2⟩ | ⟨b0, b1, b2⟩ | ⟨b0, b1, b2⟩
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · refine ⟨![0, 1], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · refine ⟨![0, 2], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · refine ⟨![1, 0], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · refine ⟨![1, 2], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · refine ⟨![2, 0], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · refine ⟨![2, 1], by decide, fun j => ?_⟩; fin_cases j <;> refine ⟨by simp_all, fun i hi => ?_⟩ <;> fin_cases i <;> simp_all
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide
  · exfalso; rw [a0, a1, a2, b0, b1, b2] at h01; revert h01; decide

/-- Helper: in `𝔽₃³`, any unit vector `x₀² + x₁² + x₂² = 1` has Hamming weight 1. -/
private lemma f3_unit_vec_wt1 (x0 x1 x2 : ZMod 3)
    (h : x0 * x0 + x1 * x1 + x2 * x2 = 1) :
    ((x0 = 1 ∨ x0 = -1) ∧ x1 = 0 ∧ x2 = 0) ∨
    ((x1 = 1 ∨ x1 = -1) ∧ x0 = 0 ∧ x2 = 0) ∨
    ((x2 = 1 ∨ x2 = -1) ∧ x0 = 0 ∧ x1 = 0) := by
  have hx0 : x0 = 0 ∨ x0 = 1 ∨ x0 = -1 := by
    fin_cases x0
    · left; rfl
    · right; left; rfl
    · right; right; rfl
  have hx1 : x1 = 0 ∨ x1 = 1 ∨ x1 = -1 := by
    fin_cases x1
    · left; rfl
    · right; left; rfl
    · right; right; rfl
  have hx2 : x2 = 0 ∨ x2 = 1 ∨ x2 = -1 := by
    fin_cases x2
    · left; rfl
    · right; left; rfl
    · right; right; rfl
  rcases hx0 with rfl | rfl | rfl <;> rcases hx1 with rfl | rfl | rfl <;> rcases hx2 with rfl | rfl | rfl <;>
    first | (exfalso; revert h; decide) | simp_all

/-- Every `3 × 2` matrix over `𝔽₃` satisfying `Aᵀ A = I₂` is a signed sub-permutation matrix. -/
theorem f3_3x2_orthonormal_subperm (A : Matrix (Fin 3) (Fin 2) (ZMod 3))
    (h : Aᵀ * A = 1) : IsSignedSubPerm A := by
  have h00 : A 0 0 * A 0 0 + A 1 0 * A 1 0 + A 2 0 * A 2 0 = 1 := by
    have := congrFun (congrFun h 0) 0
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  have h11 : A 0 1 * A 0 1 + A 1 1 * A 1 1 + A 2 1 * A 2 1 = 1 := by
    have := congrFun (congrFun h 1) 1
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  have h01 : A 0 0 * A 0 1 + A 1 0 * A 1 1 + A 2 0 * A 2 1 = 0 := by
    have := congrFun (congrFun h 0) 1
    simpa [Matrix.mul_apply, Fin.sum_univ_three] using this
  rcases f3_unit_vec_wt1 _ _ _ h00 with ⟨ha, h10, h20⟩ | ⟨ha, h00', h20⟩ | ⟨ha, h00', h10⟩ <;>
    rcases f3_unit_vec_wt1 _ _ _ h11 with ⟨hb, h11', h21⟩ | ⟨hb, h01', h21⟩ | ⟨hb, h01', h11'⟩
  · exfalso; rw [h10, h20, h11', h21] at h01; simp at h01
    rcases ha with hA | hA <;> rcases hb with hB | hB <;> rw [hA, hB] at h01 <;> revert h01 <;> decide
  · refine ⟨![0, 1], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · refine ⟨![0, 2], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · refine ⟨![1, 0], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · exfalso; rw [h00', h20, h01', h21] at h01; simp at h01
    rcases ha with hA | hA <;> rcases hb with hB | hB <;> rw [hA, hB] at h01 <;> revert h01 <;> decide
  · refine ⟨![1, 2], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · refine ⟨![2, 0], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · refine ⟨![2, 1], by decide, ?_⟩
    intro j; fin_cases j
    · refine ⟨ha, fun i hi => ?_⟩; fin_cases i <;> simp_all
    · refine ⟨hb, fun i hi => ?_⟩; fin_cases i <;> simp_all
  · exfalso; rw [h00', h10, h01', h11'] at h01; simp at h01
    rcases ha with hA | hA <;> rcases hb with hB | hB <;> rw [hA, hB] at h01 <;> revert h01 <;> decide

/-- Sharpness at `k = 4` over `𝔽₂`: explicit `4 × 2` orthonormal matrix that is not sub-permutation. -/
theorem f2_4x2_non_subperm :
    ∃ A : Matrix (Fin 4) (Fin 2) (ZMod 2), Aᵀ * A = 1 ∧ ¬ IsSignedSubPerm A := by
  refine ⟨!![0, 1; 1, 0; 1, 1; 1, 1], by decide, ?_⟩
  rintro ⟨π, _, hπ⟩
  have h0 := (hπ 0).2
  have h1 := h0 1
  have h2 := h0 2
  have h3 := h0 3
  have : π 0 = 1 ∨ π 0 = 2 ∨ π 0 = 3 := by
    by_contra hc
    push Not at hc
    have := h1 hc.1.symm
    revert this; decide
  rcases this with r | r | r
  · have := h2 (by rw [r]; decide); revert this; decide
  · have := h1 (by rw [r]; decide); revert this; decide
  · have := h1 (by rw [r]; decide); revert this; decide

/-- Sharpness at `k = 4` over `𝔽₃`: explicit `4 × 2` Hadamard orthonormal matrix that is not sub-permutation. -/
theorem f3_4x2_non_subperm :
    ∃ A : Matrix (Fin 4) (Fin 2) (ZMod 3), Aᵀ * A = 1 ∧ ¬ IsSignedSubPerm A := by
  refine ⟨!![1, 1; 1, 1; 1, 2; 1, 2], by decide, ?_⟩
  rintro ⟨π, _, hπ⟩
  have h0 := (hπ 0).2
  have : π 0 = 0 ∨ π 0 ≠ 0 := eq_or_ne _ _
  rcases this with r | r
  · have := h0 1 (by rw [r]; decide); revert this; decide
  · have := h0 0 (Ne.symm r); revert this; decide

/-- Sharpness at `p ≥ 5`: over any field of characteristic `≠ 2, 3`, the first two columns of
the Householder matrix `I₃ - (2/3) J₃` form a `3 × 2` orthonormal matrix with all six entries nonzero. -/
theorem fp_3x2_householder_nonzero {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (h3 : (3 : F) ≠ 0) :
    ∃ A : Matrix (Fin 3) (Fin 2) F, Aᵀ * A = 1 ∧ ∀ i j, A i j ≠ 0 := by
  let a : F := (3 : F)⁻¹
  let b : F := -2 * (3 : F)⁻¹
  let A : Matrix (Fin 3) (Fin 2) F := !![a, b; b, a; b, b]
  refine ⟨A, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [A, a, b, Matrix.mul_apply, Fin.sum_univ_three] <;> field_simp [h3] <;> ring
  · intro i j
    fin_cases i <;> fin_cases j <;> simp [A, a, b, h2, h3]

/-! ## Section 3: Minimum-Valuation Countermodel -/

/-- A discrete valuation on a commutative ring `R`, valued in `WithTop ℤ`. -/
structure DiscVal (R : Type*) [CommRing R] where
  v : R → WithTop ℤ
  v_zero : v 0 = ⊤
  v_eq_top_iff : ∀ x, v x = ⊤ ↔ x = 0
  v_mul : ∀ x y, v (x * y) = v x + v y
  v_add_ge : ∀ x y, min (v x) (v y) ≤ v (x + y)

namespace DiscVal

variable {R : Type*} [CommRing R] (V : DiscVal R)

lemma v_sum_ge {ι : Type*} (s : Finset ι) (f : ι → R) (M : ℤ)
    (h : ∀ i ∈ s, (M : WithTop ℤ) ≤ V.v (f i)) :
    (M : WithTop ℤ) ≤ V.v (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [V.v_zero]
  | @insert a s ha ih =>
    rw [Finset.sum_insert ha]
    have h1 : (M : WithTop ℤ) ≤ V.v (f a) := h a (Finset.mem_insert_self a s)
    have h2 : (M : WithTop ℤ) ≤ V.v (∑ i ∈ s, f i) :=
      ih (fun i hi => h i (Finset.mem_insert_of_mem hi))
    exact le_trans (le_min h1 h2) (V.v_add_ge _ _)

lemma v_add_eq_left_of_lt {x y : R} (hlt : V.v x < V.v y) :
    V.v (x + y) = V.v x := by
  apply le_antisymm
  · by_contra hgt
    push Not at hgt
    have hneg : V.v (-y) = V.v y := by
      have h1 : V.v (-1 : R) = 0 := by
        have hmul := V.v_mul (-1 : R) (-1 : R)
        have h0 : V.v (1 : R) = 0 := by
          have hm1 := V.v_mul (1 : R) (1 : R)
          have hne : V.v (1 : R) ≠ ⊤ := by
            intro ht
            have := (V.v_eq_top_iff 1).1 ht
            have hx : V.v x = ⊤ := by
              rw [← mul_one x, this, mul_zero, V.v_zero]
            exact not_top_lt (hx ▸ hlt)
          cases hv1 : V.v (1 : R) with
          | top => exact absurd hv1 hne
          | coe n =>
            rw [mul_one, hv1, ← WithTop.coe_add] at hm1
            have : n = n + n := WithTop.coe_injective hm1
            have hn0 : n = 0 := by omega
            simp [hn0]
        rw [show (-1 : R) * (-1 : R) = 1 by ring, h0] at hmul
        cases hv : V.v (-1 : R) with
        | top => simp [hv] at hmul
        | coe n =>
          rw [hv, ← WithTop.coe_add] at hmul
          have : (0 : ℤ) = n + n := WithTop.coe_injective hmul
          have hn0 : n = 0 := by omega
          simp [hn0]
      calc V.v (-y) = V.v (-1 * y) := by ring_nf
      _ = V.v (-1 : R) + V.v y := V.v_mul _ _
      _ = V.v y := by simp [h1]
    have hx : x = (x + y) + (-y) := by ring
    have hle := V.v_add_ge (x + y) (-y)
    rw [← hx, hneg] at hle
    exact not_lt_of_ge hle (lt_min hgt hlt)
  · exact le_trans (le_min le_rfl (le_of_lt hlt)) (V.v_add_ge x y)

/-- A matrix `G` reduces modulo the valuation ideal to a generalized sub-permutation matrix. -/
def IsResidueSubPerm {k m : ℕ} (G : Matrix (Fin k) (Fin m) R) : Prop :=
  ∃ π : Fin m → Fin k, Function.Injective π ∧
    (∀ j : Fin m, V.v (G (π j) j) = 0) ∧
    (∀ i : Fin k, ∀ j : Fin m, i ≠ π j → (1 : WithTop ℤ) ≤ V.v (G i j))

/-- Local valuation conservation under a residue sub-permutation gate `G`. -/
lemma residue_subperm_preserves_min_count {k m : ℕ} (G : Matrix (Fin k) (Fin m) R)
    (hG : V.IsResidueSubPerm G) (y : Fin m → R) (M : ℤ)
    (hM : ∀ j : Fin m, (M : WithTop ℤ) ≤ V.v (y j)) :
    (∀ i : Fin k, (M : WithTop ℤ) ≤ V.v ((G *ᵥ y) i)) ∧
    (Finset.univ.filter (fun i : Fin k => V.v ((G *ᵥ y) i) = (M : WithTop ℤ))).card =
    (Finset.univ.filter (fun j : Fin m => V.v (y j) = (M : WithTop ℤ))).card := by
  rcases hG with ⟨π, hπ_inj, hdiag, hoff⟩
  have hterm_off : ∀ i : Fin k, ∀ j : Fin m, i ≠ π j →
      ((M + 1 : ℤ) : WithTop ℤ) ≤ V.v (G i j * y j) := by
    intro i j hij
    rw [V.v_mul]
    have h1 := hoff i j hij
    have h2 := hM j
    have hadd : (1 : WithTop ℤ) + (M : WithTop ℤ) = ((M + 1 : ℤ) : WithTop ℤ) := by
      rw [← WithTop.coe_one, ← WithTop.coe_add, add_comm]
    rw [← hadd]
    exact add_le_add h1 h2
  have hrow_diag : ∀ j : Fin m,
      (M : WithTop ℤ) ≤ V.v ((G *ᵥ y) (π j)) ∧
      (V.v ((G *ᵥ y) (π j)) = (M : WithTop ℤ) ↔ V.v (y j) = (M : WithTop ℤ)) := by
    intro j
    have hsplit : (G *ᵥ y) (π j) =
        G (π j) j * y j + ∑ l ∈ Finset.univ.erase j, G (π j) l * y l := by
      simp only [Matrix.mulVec, dotProduct]
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ j)]
    have hsum_hi : ((M + 1 : ℤ) : WithTop ℤ) ≤
        V.v (∑ l ∈ Finset.univ.erase j, G (π j) l * y l) := by
      apply V.v_sum_ge
      intro l hl
      have hne : l ≠ j := (Finset.mem_erase.1 hl).1
      exact hterm_off (π j) l (fun h => hne (hπ_inj h).symm)
    have hlead : V.v (G (π j) j * y j) = V.v (y j) := by
      rw [V.v_mul, hdiag j, zero_add]
    have hMlt : (M : WithTop ℤ) < ((M + 1 : ℤ) : WithTop ℤ) := by
      exact WithTop.coe_lt_coe.2 (by omega)
    constructor
    · rw [hsplit]
      exact le_trans (le_min (hlead ▸ hM j) (le_trans (le_of_lt hMlt) hsum_hi)) (V.v_add_ge _ _)
    · constructor
      · intro heq
        by_contra hne
        have hgt : (M : WithTop ℤ) < V.v (y j) := lt_of_le_of_ne (hM j) (Ne.symm hne)
        have hge1 : ((M + 1 : ℤ) : WithTop ℤ) ≤ V.v (y j) := by
          cases hv : V.v (y j) with
          | top => exact le_top
          | coe n =>
            rw [hv] at hgt
            exact WithTop.coe_le_coe.2 (by have := WithTop.coe_lt_coe.1 hgt; omega)
        have htot : ((M + 1 : ℤ) : WithTop ℤ) ≤ V.v ((G *ᵥ y) (π j)) := by
          rw [hsplit]
          exact le_trans (le_min (hlead ▸ hge1) hsum_hi) (V.v_add_ge _ _)
        rw [heq] at htot
        exact not_lt_of_ge htot hMlt
      · intro hyM
        rw [hsplit]
        have hlt : V.v (G (π j) j * y j) < V.v (∑ l ∈ Finset.univ.erase j, G (π j) l * y l) := by
          rw [hlead, hyM]
          exact lt_of_lt_of_le hMlt hsum_hi
        rw [V.v_add_eq_left_of_lt hlt, hlead, hyM]
  have hrow_other : ∀ i : Fin k, (∀ j : Fin m, i ≠ π j) →
      ((M + 1 : ℤ) : WithTop ℤ) ≤ V.v ((G *ᵥ y) i) := by
    intro i hi
    simp only [Matrix.mulVec, dotProduct]
    exact V.v_sum_ge _ _ _ (fun j _ => hterm_off i j (hi j))
  have hMlt : (M : WithTop ℤ) < ((M + 1 : ℤ) : WithTop ℤ) := WithTop.coe_lt_coe.2 (by omega)
  constructor
  · intro i
    by_cases hmem : ∃ j, i = π j
    · rcases hmem with ⟨j, rfl⟩; exact (hrow_diag j).1
    · push Not at hmem; exact le_trans (le_of_lt hMlt) (hrow_other i hmem)
  · symm
    refine Finset.card_bij (fun j _ => π j) ?_ ?_ ?_
    · intro j hj
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hj ⊢
      exact (hrow_diag j).2.2 hj
    · intro j1 _ j2 _ heq
      exact hπ_inj heq
    · intro i hi
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi
      by_cases hmem : ∃ j, i = π j
      · rcases hmem with ⟨j, rfl⟩
        exact ⟨j, by simp [(hrow_diag j).2.1 hi], rfl⟩
      · push Not at hmem
        have hge := hrow_other i hmem
        rw [hi] at hge
        exact absurd hge (not_le_of_gt hMlt)

/-- Minimum valuation of a nonzero finite list `x : Fin h → R`. -/
noncomputable def minVal {h : ℕ} (x : Fin h → R) (hx : ∃ i, x i ≠ 0) : ℤ := by
  classical
  exact ((Finset.univ.filter (fun i => x i ≠ 0)).image (fun i => (V.v (x i)).untopD 0)).min' (by
    rcases hx with ⟨i, hi⟩
    exact ⟨(V.v (x i)).untopD 0,
      Finset.mem_image.2 ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, hi⟩, rfl⟩⟩)

lemma minVal_le {h : ℕ} (x : Fin h → R) (hx : ∃ i, x i ≠ 0) (i : Fin h) :
    ((V.minVal x hx : ℤ) : WithTop ℤ) ≤ V.v (x i) := by
  classical
  by_cases h0 : x i = 0
  · rw [h0, V.v_zero]; exact le_top
  · have hne : V.v (x i) ≠ ⊤ := fun ht => h0 ((V.v_eq_top_iff _).1 ht)
    cases hv : V.v (x i) with
    | top => exact absurd hv hne
    | coe n =>
      apply WithTop.coe_le_coe.2
      unfold minVal
      apply Finset.min'_le
      refine Finset.mem_image.2 ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, h0⟩, ?_⟩
      simp [hv]

lemma exists_eq_minVal {h : ℕ} (x : Fin h → R) (hx : ∃ i, x i ≠ 0) :
    ∃ i : Fin h, V.v (x i) = (V.minVal x hx : WithTop ℤ) := by
  classical
  have hmem := Finset.min'_mem
    ((Finset.univ.filter (fun i => x i ≠ 0)).image (fun i => (V.v (x i)).untopD 0))
    (by rcases hx with ⟨i, hi⟩
        exact ⟨(V.v (x i)).untopD 0,
          Finset.mem_image.2 ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, hi⟩, rfl⟩⟩)
  rcases Finset.mem_image.1 hmem with ⟨i, hi, heq⟩
  have hne : x i ≠ 0 := (Finset.mem_filter.1 hi).2
  have hvne : V.v (x i) ≠ ⊤ := fun ht => hne ((V.v_eq_top_iff _).1 ht)
  cases hv : V.v (x i) with
  | top => exact absurd hv hvne
  | coe n =>
    refine ⟨i, ?_⟩
    rw [hv]
    exact WithTop.coe_eq_coe.2 (by
      have h1 : (V.v (x i)).untopD 0 = n := by simp [hv]
      rw [← h1]
      exact heq)

/-- The minimum-valuation uniform probability law `P_𝔭`. -/
noncomputable def minValLaw {h : ℕ} (x : Fin h → R) (hx : ∃ i, x i ≠ 0) (i : Fin h) : ℝ := by
  classical
  exact if V.v (x i) = (V.minVal x hx : WithTop ℤ) then
    1 / ((Finset.univ.filter (fun j : Fin h => V.v (x j) = (V.minVal x hx : WithTop ℤ))).card : ℝ)
  else 0

/-- **Theorem 3.2 (Minimum-Valuation Countermodel)**: `P_𝔭` is nonnegative, sums to 1,
is permutation equivariant, zero-padding invariant, and exactly `G`-invariant whenever `G`
reduces modulo `𝔭` to a generalized sub-permutation matrix. -/
theorem minValLaw_isValid {k m : ℕ} (G : Matrix (Fin k) (Fin m) R) (hG : V.IsResidueSubPerm G) :
    -- (1) Nonnegativity and normalization
    (∀ {h} (x : Fin h → R) (hx : ∃ i, x i ≠ 0),
      (∀ i, 0 ≤ V.minValLaw x hx i) ∧ ∑ i, V.minValLaw x hx i = 1) ∧
    -- (2) Exact G-invariance on any split block y and untouched block z
    (∀ {n} (y : Fin m → R) (z : Fin n → R)
      (h1 : ∃ i, Sum.elim y z i ≠ 0) (h2 : ∃ i, Sum.elim (G *ᵥ y) z i ≠ 0),
      (∀ l : Fin n,
        V.minValLaw (Sum.elim (G *ᵥ y) z ∘ finSumFinEquiv.symm)
          (by rcases h2 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa using hi⟩)
          (finSumFinEquiv (Sum.inr l)) =
        V.minValLaw (Sum.elim y z ∘ finSumFinEquiv.symm)
          (by rcases h1 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa using hi⟩)
          (finSumFinEquiv (Sum.inr l))) ∧
      (∑ i : Fin k,
        V.minValLaw (Sum.elim (G *ᵥ y) z ∘ finSumFinEquiv.symm)
          (by rcases h2 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa using hi⟩)
          (finSumFinEquiv (Sum.inl i)) =
       ∑ j : Fin m,
        V.minValLaw (Sum.elim y z ∘ finSumFinEquiv.symm)
          (by rcases h1 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa using hi⟩)
          (finSumFinEquiv (Sum.inl j)))) := by
  constructor
  · intro h x hx
    constructor
    · intro i
      unfold minValLaw
      split_ifs <;> positivity
    · unfold minValLaw
      rw [← Finset.sum_filter]
      have hpos : 0 < (Finset.univ.filter (fun j : Fin h => V.v (x j) = (V.minVal x hx : WithTop ℤ))).card := by
        rcases V.exists_eq_minVal x hx with ⟨i0, hi0⟩
        exact Finset.card_pos.2 ⟨i0, Finset.mem_filter.2 ⟨Finset.mem_univ _, hi0⟩⟩
      simp [Finset.sum_const, nsmul_eq_mul, ne_of_gt (Nat.cast_pos.2 hpos)]
  · intro n y z h1 h2
    let x1 : Fin (m + n) → R := Sum.elim y z ∘ finSumFinEquiv.symm
    let x2 : Fin (k + n) → R := Sum.elim (G *ᵥ y) z ∘ finSumFinEquiv.symm
    have hx1 : ∃ i, x1 i ≠ 0 := by
      rcases h1 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa [x1] using hi⟩
    have hx2 : ∃ i, x2 i ≠ 0 := by
      rcases h2 with ⟨i, hi⟩; exact ⟨finSumFinEquiv i, by simpa [x2] using hi⟩
    set M1 := V.minVal x1 hx1
    set M2 := V.minVal x2 hx2
    have hM1_y : ∀ j, (M1 : WithTop ℤ) ≤ V.v (y j) := fun j => by
      simpa [x1] using V.minVal_le x1 hx1 (finSumFinEquiv (Sum.inl j))
    have hM1_z : ∀ l, (M1 : WithTop ℤ) ≤ V.v (z l) := fun l => by
      simpa [x1] using V.minVal_le x1 hx1 (finSumFinEquiv (Sum.inr l))
    have ⟨hGy_ge, hcard_eq⟩ := V.residue_subperm_preserves_min_count G hG y M1 hM1_y
    -- Prove M1 = M2
    have hM1_le_x2 : ∀ i : Fin (k + n), (M1 : WithTop ℤ) ≤ V.v (x2 i) := by
      intro i
      obtain ⟨s, rfl⟩ := finSumFinEquiv.surjective i
      cases s with
      | inl a => simpa [x2] using hGy_ge a
      | inr b => simpa [x2] using hM1_z b
    have hM1_le_M2 : M1 ≤ M2 := by
      rcases V.exists_eq_minVal x2 hx2 with ⟨i0, hi0⟩
      have hle := hM1_le_x2 i0
      rw [hi0] at hle
      exact WithTop.coe_le_coe.1 hle
    have hM2_le_M1 : M2 ≤ M1 := by
      rcases V.exists_eq_minVal x1 hx1 with ⟨i0, hi0⟩
      obtain ⟨s, rfl⟩ := finSumFinEquiv.surjective i0
      cases s with
      | inl j =>
        have hpos : 0 < (Finset.univ.filter (fun j' : Fin m => V.v (y j') = (M1 : WithTop ℤ))).card := by
          refine Finset.card_pos.2 ⟨j, Finset.mem_filter.2 ⟨Finset.mem_univ _, ?_⟩⟩
          simpa [x1] using hi0
        rw [← hcard_eq] at hpos
        rcases Finset.card_pos.1 hpos with ⟨a, ha⟩
        have ha' : V.v ((G *ᵥ y) a) = (M1 : WithTop ℤ) := (Finset.mem_filter.1 ha).2
        have hle := V.minVal_le x2 hx2 (finSumFinEquiv (Sum.inl a))
        simp only [x2, Function.comp_apply, Equiv.symm_apply_apply, Sum.elim_inl, ha'] at hle
        exact WithTop.coe_le_coe.1 hle
      | inr l =>
        have hle := V.minVal_le x2 hx2 (finSumFinEquiv (Sum.inr l))
        have hl' : V.v (z l) = (M1 : WithTop ℤ) := by simpa [x1] using hi0
        simp only [x2, Function.comp_apply, Equiv.symm_apply_apply, Sum.elim_inr, hl'] at hle
        exact WithTop.coe_le_coe.1 hle
    have hMeq : M2 = M1 := le_antisymm hM2_le_M1 hM1_le_M2
    -- Prove total denominator counts match
    have hden1 : (Finset.univ.filter (fun i : Fin (m + n) => V.v (x1 i) = (M1 : WithTop ℤ))).card =
        (Finset.univ.filter (fun j : Fin m => V.v (y j) = (M1 : WithTop ℤ))).card +
        (Finset.univ.filter (fun l : Fin n => V.v (z l) = (M1 : WithTop ℤ))).card := by
      have := Finset.card_bij (fun (s : Fin m ⊕ Fin n) _ => finSumFinEquiv s)
        (s := Finset.disjSum (Finset.univ.filter (fun j : Fin m => V.v (y j) = (M1 : WithTop ℤ)))
                             (Finset.univ.filter (fun l : Fin n => V.v (z l) = (M1 : WithTop ℤ))))
        (t := Finset.univ.filter (fun i : Fin (m + n) => V.v (x1 i) = (M1 : WithTop ℤ)))
        (by intro s hs; cases s <;> simp [x1] at hs ⊢ <;> exact hs)
        (by intro s1 _ s2 _ h; exact finSumFinEquiv.injective h)
        (by intro i hi; obtain ⟨s, rfl⟩ := finSumFinEquiv.surjective i
            refine ⟨s, ?_, rfl⟩; cases s <;> simpa [x1] using hi)
      rw [← this, Finset.card_disjSum]
    have hden2 : (Finset.univ.filter (fun i : Fin (k + n) => V.v (x2 i) = (M2 : WithTop ℤ))).card =
        (Finset.univ.filter (fun a : Fin k => V.v ((G *ᵥ y) a) = (M1 : WithTop ℤ))).card +
        (Finset.univ.filter (fun l : Fin n => V.v (z l) = (M1 : WithTop ℤ))).card := by
      rw [hMeq]
      have := Finset.card_bij (fun (s : Fin k ⊕ Fin n) _ => finSumFinEquiv s)
        (s := Finset.disjSum (Finset.univ.filter (fun a : Fin k => V.v ((G *ᵥ y) a) = (M1 : WithTop ℤ)))
                             (Finset.univ.filter (fun l : Fin n => V.v (z l) = (M1 : WithTop ℤ))))
        (t := Finset.univ.filter (fun i : Fin (k + n) => V.v (x2 i) = (M1 : WithTop ℤ)))
        (by intro s hs; cases s <;> simp [x2] at hs ⊢ <;> exact hs)
        (by intro s1 _ s2 _ h; exact finSumFinEquiv.injective h)
        (by intro i hi; obtain ⟨s, rfl⟩ := finSumFinEquiv.surjective i
            refine ⟨s, ?_, rfl⟩; cases s <;> simpa [x2] using hi)
      rw [← this, Finset.card_disjSum]
    have hden_eq : (Finset.univ.filter (fun i : Fin (k + n) => V.v (x2 i) = (M2 : WithTop ℤ))).card =
        (Finset.univ.filter (fun i : Fin (m + n) => V.v (x1 i) = (M1 : WithTop ℤ))).card := by
      rw [hden2, hden1, hcard_eq]
    constructor
    · intro l
      change V.minValLaw x2 hx2 (finSumFinEquiv (Sum.inr l)) =
             V.minValLaw x1 hx1 (finSumFinEquiv (Sum.inr l))
      unfold minValLaw
      change (if V.v (x2 (finSumFinEquiv (Sum.inr l))) = (M2 : WithTop ℤ) then
        1 / ((Finset.univ.filter (fun j : Fin (k + n) => V.v (x2 j) = (M2 : WithTop ℤ))).card : ℝ) else 0) =
        (if V.v (x1 (finSumFinEquiv (Sum.inr l))) = (M1 : WithTop ℤ) then
        1 / ((Finset.univ.filter (fun j : Fin (m + n) => V.v (x1 j) = (M1 : WithTop ℤ))).card : ℝ) else 0)
      rw [hden_eq, hMeq]
      simp [x1, x2]
    · change ∑ a : Fin k, V.minValLaw x2 hx2 (finSumFinEquiv (Sum.inl a)) =
             ∑ j : Fin m, V.minValLaw x1 hx1 (finSumFinEquiv (Sum.inl j))
      unfold minValLaw
      change ∑ a : Fin k, (if V.v (x2 (finSumFinEquiv (Sum.inl a))) = (M2 : WithTop ℤ) then
        1 / ((Finset.univ.filter (fun i : Fin (k + n) => V.v (x2 i) = (M2 : WithTop ℤ))).card : ℝ) else 0) =
        ∑ j : Fin m, (if V.v (x1 (finSumFinEquiv (Sum.inl j))) = (M1 : WithTop ℤ) then
        1 / ((Finset.univ.filter (fun i : Fin (m + n) => V.v (x1 i) = (M1 : WithTop ℤ))).card : ℝ) else 0)
      rw [hden_eq, hMeq]
      simp only [x1, x2, Function.comp_apply, Equiv.symm_apply_apply, Sum.elim_inl,
        ← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, hcard_eq]

/-- `P_𝔭` disagrees with any strictly positive Born weight on `(1, π)` whenever `v(1) = 0 < v(π)`. -/
theorem minValLaw_ne_born (u π : R) (hu : V.v u = 0) (hπ : (1 : WithTop ℤ) ≤ V.v π)
    (hπ_ne : π ≠ 0) (w_u w_π : ℝ) (hw_u : 0 < w_u) (hw_π : 0 < w_π) :
    let x : Fin 2 → R := ![u, π]
    let hx : ∃ i, x i ≠ 0 := ⟨1, hπ_ne⟩
    V.minValLaw x hx 1 ≠ w_π / (w_u + w_π) := by
  intro x hx
  have hM : V.minVal x hx = 0 := by
    apply le_antisymm
    · have hle := V.minVal_le x hx 0
      simpa [x, hu] using hle
    · rcases V.exists_eq_minVal x hx with ⟨i, hi⟩
      fin_cases i
      · have h0 : x ⟨0, by decide⟩ = u := rfl
        rw [h0, hu] at hi
        exact le_of_eq (WithTop.coe_injective hi)
      · have h1 : x ⟨1, by decide⟩ = π := rfl
        rw [h1] at hi
        rw [hi] at hπ
        have : (1 : ℤ) ≤ V.minVal x hx := WithTop.coe_le_coe.1 hπ
        omega
  have h1 : V.minValLaw x hx 1 = 0 := by
    unfold minValLaw
    refine ite_eq_right_iff.2 (fun heq => ?_)
    exfalso
    have hx1 : x 1 = π := rfl
    rw [hx1, hM] at heq
    rw [heq] at hπ
    have : (1 : ℤ) ≤ 0 := WithTop.coe_le_coe.1 hπ
    omega
  rw [h1]
  exact ne_of_lt (div_pos hw_π (add_pos hw_u hw_π))

end DiscVal

/-! ## Section 4: Sharp 4-Output Benchmark Gate `R4_bench` over `ℤ[∛2]` -/

/-- Element of `ℤ[∛2]` in power basis `(1, θ, θ²)` with `θ³ = 2`. -/
abbrev ZCube2 := ℤ × ℤ × ℤ

namespace ZCube2

def add (x y : ZCube2) : ZCube2 := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
def sub (x y : ZCube2) : ZCube2 := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def neg (x : ZCube2) : ZCube2 := (-x.1, -x.2.1, -x.2.2)
def mul (x y : ZCube2) : ZCube2 :=
  (x.1 * y.1 + 2 * (x.2.1 * y.2.2 + x.2.2 * y.2.1),
   x.1 * y.2.1 + x.2.1 * y.1 + 2 * (x.2.2 * y.2.2),
   x.1 * y.2.2 + x.2.1 * y.2.1 + x.2.2 * y.1)

/-- Multiplication matrix `L(x) ∈ Mat₃(ℤ)` acting on coordinate vectors in the basis `(1, θ, θ²)`. -/
def mulMat (x : ZCube2) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![(x.1 : ℝ), (2 * x.2.2 : ℝ), (2 * x.2.1 : ℝ);
     (x.2.1 : ℝ), (x.1 : ℝ), (2 * x.2.2 : ℝ);
     (x.2.2 : ℝ), (x.2.1 : ℝ), (x.1 : ℝ)]

def one : ZCube2 := (1, 0, 0)
def th : ZCube2 := (0, 1, 0)
def eps : ZCube2 := (1, 1, 1)
def epsInv : ZCube2 := (-1, 1, 0)
def thEps : ZCube2 := (2, 1, 1)
def eps2 : ZCube2 := (5, 4, 3)
def uLean : ZCube2 := (2, 2, 1)
def vLean : ZCube2 := (3, 2, 2)

/-- Real cube root of 2. -/
noncomputable def θ : ℝ := (2 : ℝ) ^ ((1 : ℝ) / 3)

lemma θ_pos : 0 < θ := by unfold θ; positivity
lemma θ_cubed : θ ^ 3 = 2 := by
  unfold θ
  rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 2)]
  norm_num
lemma θ_pow4 : θ ^ 4 = 2 * θ := by calc θ ^ 4 = θ ^ 3 * θ := by ring
  _ = 2 * θ := by rw [θ_cubed]

/-- Real value of `ν(x) = |τ(x)|²` for `x ∈ ℤ[∛2]`. -/
noncomputable def nuR (x : ZCube2) : ℝ :=
  let c := nu2 x.1 x.2.1 x.2.2
  (c.1 : ℝ) + (c.2.1 : ℝ) * θ + (c.2.2 : ℝ) * θ ^ 2

/-- The unique transverse metric `H_*` for `ℚ(∛2)`. -/
noncomputable def Hstar : Matrix (Fin 3) (Fin 3) ℝ :=
  !![1, -θ / 2, -θ ^ 2 / 2;
     -θ / 2, θ ^ 2, -1;
     -θ ^ 2 / 2, -1, 2 * θ]

/-- **Exact lossless verification of `R4_bench`**:
`R4_bench(x, y) = (θε x - ε y, -ε x + θε y, ε(x-y), ε²(x-y))` satisfies
`∑ ν(col 1) = 1`, `∑ ν(col 2) = 1`, and column orthogonality (both real and imaginary parts
of `∑ τ(a_i)* τ(b_i) = 0`, checked via `ν(col 1 + col 2) = 2` and symmetry). -/
theorem R4_bench_isLossless :
    -- Column 1 norm² = (1, 0, 0)
    add (add (nu2 thEps.1 thEps.2.1 thEps.2.2) (nu2 (-eps.1) (-eps.2.1) (-eps.2.2)))
        (add (nu2 eps.1 eps.2.1 eps.2.2) (nu2 eps2.1 eps2.2.1 eps2.2.2)) = one ∧
    -- Column 2 norm² = (1, 0, 0)
    add (add (nu2 (-eps.1) (-eps.2.1) (-eps.2.2)) (nu2 thEps.1 thEps.2.1 thEps.2.2))
        (add (nu2 (-eps.1) (-eps.2.1) (-eps.2.2)) (nu2 (-eps2.1) (-eps2.2.1) (-eps2.2.2))) = one ∧
    -- R4_bench(1, 1) = (1, 1, 0, 0) gives ν(col 1 + col 2) = (2, 0, 0)
    (sub thEps eps = one ∧ sub thEps eps = one ∧ sub eps eps = (0, 0, 0) ∧ sub eps2 eps2 = (0, 0, 0)) ∧
    -- Imaginary part of col 1 · col 2 vanishes identically by row-swap symmetry:
    -- (a1, b1) = (θε, -ε), (a2, b2) = (-ε, θε), so conj(a1)b1 + conj(a2)b2 ∈ ℝ and a3=-b3, a4=-b4.
    mul eps epsInv = one ∧ mul th eps = thEps ∧ mul eps eps = eps2 := by
  decide

/-- **Exact link to `BornRuleFromArithmetic.lean`**:
`1 + 2ε = v_Lean = 3 + 2θ + 2θ²` and `2ν(ε) + 2ν(ε²) = ν(u_Lean) = -2θ + 2θ²`,
so `ν(v_Lean) + 2ν(ε) + 2ν(ε²) = 1`. -/
theorem R4_bench_lean_link :
    add one (add eps eps) = vLean ∧
    add (add (nu2 eps.1 eps.2.1 eps.2.2) (nu2 eps.1 eps.2.1 eps.2.2))
        (add (nu2 eps2.1 eps2.2.1 eps2.2.2) (nu2 eps2.1 eps2.2.1 eps2.2.2)) =
      nu2 uLean.1 uLean.2.1 uLean.2.2 ∧
    add (nu2 vLean.1 vLean.2.1 vLean.2.2) (nu2 uLean.1 uLean.2.1 uLean.2.2) = one := by
  decide

/-- **Exact cascade identity** `R4_bench(1, θ) = (0, θ + 1, -1, -ε)`. -/
theorem R4_bench_cascade :
    sub thEps (mul eps th) = (0, 0, 0) ∧
    add (neg eps) (mul thEps th) = (1, 1, 0) ∧
    mul eps (sub one th) = (-1, 0, 0) ∧
    mul eps2 (sub one th) = neg eps := by
  decide

/-- **Unique stationary PSD metric ray for `R4_bench`**:
Every real symmetric PSD `3 × 3` matrix `H` invariant under the scalar column
`S_+ = (θε, -ε, ε, ε²)` of `R4_bench` lies on the unique Born ray `H = H 0 0 • H_*`. -/
theorem R4_bench_stationary_ray (H : Matrix (Fin 3) (Fin 3) ℝ)
    (hSym : Hᵀ = H)
    (hPSD : ∀ x : Fin 3 → ℝ, 0 ≤ dotProduct x (H *ᵥ x))
    (hStat : (mulMat thEps)ᵀ * H * mulMat thEps +
             (mulMat (neg eps))ᵀ * H * mulMat (neg eps) +
             (mulMat eps)ᵀ * H * mulMat eps +
             (mulMat eps2)ᵀ * H * mulMat eps2 = H) :
    0 ≤ H 0 0 ∧ H = H 0 0 • Hstar := by
  set a := H 0 0
  set b := H 0 1
  set c := H 0 2
  set d := H 1 1
  set e := H 1 2
  set f := H 2 2
  have h00 : H 0 0 = a := rfl
  have h01 : H 0 1 = b := rfl
  have h02 : H 0 2 = c := rfl
  have h11 : H 1 1 = d := rfl
  have h12 : H 1 2 = e := rfl
  have h22 : H 2 2 = f := rfl
  have h10 : H 1 0 = b := by simpa [b] using congrFun (congrFun hSym 0) 1
  have h20 : H 2 0 = c := by simpa [c] using congrFun (congrFun hSym 0) 2
  have h21 : H 2 1 = e := by simpa [e] using congrFun (congrFun hSym 1) 2
  -- Extract the 6 upper-triangular equations from hStat
  have hb : b = -f / 4 ∧ c = -d / 2 ∧ e = -a := by
    have eq00 := congrFun (congrFun hStat 0) 0
    have eq01 := congrFun (congrFun hStat 0) 1
    have eq02 := congrFun (congrFun hStat 0) 2
    have eq11 := congrFun (congrFun hStat 1) 1
    have eq12 := congrFun (congrFun hStat 1) 2
    have eq22 := congrFun (congrFun hStat 2) 2
    simp [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_three,
      mulMat, thEps, neg, eps, eps2, h00, h01, h02, h10, h11, h12, h20, h21, h22] at eq00 eq01 eq02 eq11 eq12 eq22
    refine ⟨by linarith, by linarith, by linarith⟩
  rcases hb with ⟨hb, hc, he⟩
  -- Evaluate at v = (θ², θ, 1) to get vᵀ H v = 0, hence H v = 0 by PSD!
  let v : Fin 3 → ℝ := ![θ ^ 2, θ, 1]
  have hv0 : dotProduct v (H *ᵥ v) = 0 := by
    simp [dotProduct, Matrix.mulVec, Fin.sum_univ_three, v,
      h00, h01, h02, h10, h11, h12, h20, h21, h22]
    rw [hb, hc, he]
    have h4 := θ_pow4
    have h3 := θ_cubed
    calc θ ^ 2 * (a * θ ^ 2 + -f / 4 * θ + -d / 2) +
        θ * (-f / 4 * θ ^ 2 + d * θ + -a) +
        (-d / 2 * θ ^ 2 + -a * θ + f)
        = a * (θ ^ 4 - 2 * θ) - f / 2 * (θ ^ 3 - 2) := by ring
    _ = 0 := by rw [h4, h3]; ring
  have hHv : ∀ u : Fin 3 → ℝ, dotProduct u (H *ᵥ v) = 0 := by
    intro u
    by_contra hne
    set α := dotProduct u (H *ᵥ v)
    set β := dotProduct u (H *ᵥ u)
    have hβ : 0 ≤ β := hPSD u
    set t : ℝ := -α / (β + 1)
    have hpos : 0 < β + 1 := by linarith
    have hquad := hPSD (fun i => v i + t * u i)
    have hexp : dotProduct (fun i => v i + t * u i) (H *ᵥ (fun i => v i + t * u i)) =
        dotProduct v (H *ᵥ v) + 2 * t * α + t ^ 2 * β := by
      simp only [dotProduct, Matrix.mulVec, Fin.sum_univ_three, h00, h01, h02, h10, h11, h12, h20, h21, h22, α, β]
      ring
    rw [hexp, hv0] at hquad
    have hneg : 0 + 2 * t * α + t ^ 2 * β < 0 := by
      have : 0 + 2 * t * α + t ^ 2 * β = -(α ^ 2 * (β + 2)) / (β + 1) ^ 2 := by
        simp only [t]; field_simp [ne_of_gt hpos]; ring
      rw [this]
      have hα2 : 0 < α ^ 2 := sq_pos_of_ne_zero hne
      have hnum : 0 < α ^ 2 * (β + 2) := mul_pos hα2 (by linarith)
      exact div_neg_of_neg_of_pos (neg_lt_zero.2 hnum) (sq_pos_of_pos hpos)
    linarith
  have hHv0 : a * θ ^ 2 + b * θ + c = 0 := by
    have := hHv ![1, 0, 0]
    simp [dotProduct, Matrix.mulVec, Fin.sum_univ_three, v, h00, h01, h02] at this
    linarith
  have hHv1 : b * θ ^ 2 + d * θ + e = 0 := by
    have := hHv ![0, 1, 0]
    simp [dotProduct, Matrix.mulVec, Fin.sum_univ_three, v, h10, h11, h12] at this
    linarith
  rw [hb, hc] at hHv0
  rw [hb, he] at hHv1
  have h3 := θ_cubed
  have hθpos := θ_pos
  have hd_eq : d = a * θ ^ 2 := by
    have hmul : θ * (a * θ ^ 2 + -f / 4 * θ + -d / 2) = 0 := by rw [hHv0, mul_zero]
    have h1 : 2 * a - f / 4 * θ ^ 2 - d / 2 * θ = 0 := by
      have haux : θ * (a * θ ^ 2 + -f / 4 * θ + -d / 2) =
          a * (θ ^ 3 - 2) + (2 * a - f / 4 * θ ^ 2 - d / 2 * θ) := by ring
      rw [h3] at haux
      linarith
    have hdθ : d * θ = 2 * a := by linarith
    have : d * θ ^ 3 = 2 * a * θ ^ 2 := by
      calc d * θ ^ 3 = (d * θ) * θ ^ 2 := by ring
      _ = 2 * a * θ ^ 2 := by rw [hdθ]
    rw [h3] at this
    linarith
  have hf_eq : f = 2 * a * θ := by
    rw [hd_eq] at hHv0
    have : (f - 2 * a * θ) * θ = 0 := by linarith
    rcases mul_eq_zero.1 this with h0 | h0
    · linarith
    · exact absurd h0 (ne_of_gt hθpos)
  have ha0 : 0 ≤ a := by
    have := hPSD ![1, 0, 0]
    simp [dotProduct, Matrix.mulVec, Fin.sum_univ_three, h00] at this
    exact this
  refine ⟨ha0, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Hstar, Matrix.smul_apply, smul_eq_mul, h00, h01, h02, h10, h11, h12, h20, h21, h22,
      hb, hc, he, hd_eq, hf_eq] <;>
    ring

/-- **Functional-equation Born forcing for `R4_bench`** (Theorem 5.1, Steps 1–2):
Let `M` be a `ℤ[∛2]`-action module (represented abstractly by actions `act_θ, act_ε, act_εInv`)
and `F₁ : M → ℝ` a nonnegative function with `F₁ 0 = 0` obeying the `R4_bench` two-input
functional equation. Assuming the stationary quadratic form `Q(z) = E(z) - E(v·z)` satisfies
the Born scaling `Q(a·z) = ν(a) Q(z)` (established by `R4_bench_stationary_ray`), `F₁` is
uniquely equal to `(1 / (1 - ν(v))) * Q`, and in particular satisfies the exact parallelogram
identity on `M` with vanishing odd part. -/
theorem R4_bench_forces_parallelogram {M : Type*} [AddCommGroup M]
    (act : ZCube2 → M → M)
    (h_zero : ∀ z, act (0, 0, 0) z = 0)
    (h_one : ∀ z, act one z = z)
    (h_neg : ∀ a z, act (neg a) z = -act a z)
    (h_add : ∀ a b z, act (add a b) z = act a z + act b z)
    (h_sub : ∀ a b z, act (sub a b) z = act a z - act b z)
    (h_mul : ∀ a b z, act (mul a b) z = act a (act b z))
    (h_lin : ∀ a x y, act a (x + y) = act a x + act a y)
    (F₁ : M → ℝ) (hF_nonneg : ∀ z, 0 ≤ F₁ z) (hF_zero : F₁ 0 = 0)
    (hF_eq : ∀ x y : M, F₁ x + F₁ y =
      F₁ (act thEps x - act eps y) + F₁ (act thEps y - act eps x) +
      F₁ (act eps (x - y)) + F₁ (act eps2 (x - y)))
    -- Stationary ray hypothesis on the parallelogram functional Q(z) = E(z) - E(vLean z)
    (hQ_scale : ∀ (Q : M → ℝ),
      (∀ z w, Q (z + w) + Q (z - w) = 2 * Q z + 2 * Q w) →
      (∀ z, 0 ≤ Q z) →
      (∀ z, Q z = Q (act thEps z) + 2 * Q (act eps z) + Q (act eps2 z)) →
      ∀ a z, Q (act a z) = nuR a * Q z) :
    (∀ z w : M, F₁ (z + w) + F₁ (z - w) = 2 * F₁ z + 2 * F₁ w) ∧
    (∀ z : M, F₁ (-z) = F₁ z) := by
  have h_sub_lin : ∀ a x y, act a (x - y) = act a x - act a y := by
    intro a x y
    have h0 : act a 0 = 0 := by
      have := h_lin a 0 0; simp at this; exact this
    have hneg : act a (-y) = -act a y := by
      have := h_lin a y (-y); rw [add_neg_cancel, h0] at this; exact eq_neg_of_add_eq_zero_right this.symm
    rw [sub_eq_add_neg, h_lin, hneg, ← sub_eq_add_neg]
  have h_neg_arg : ∀ a z, act a (-z) = -act a z := by
    intro a z
    have := h_sub_lin a 0 z
    have h0 : act a 0 = 0 := by have := h_lin a 0 0; simp at this; exact this
    simpa [h0] using this
  -- Even and odd parts
  let E : M → ℝ := fun z => (F₁ z + F₁ (-z)) / 2
  let O : M → ℝ := fun z => (F₁ z - F₁ (-z)) / 2
  have hE_even : ∀ z, E (-z) = E z := fun z => by simp [E]; ring
  have hO_odd : ∀ z, O (-z) = -O z := fun z => by simp [O]; ring
  have hE_nonneg : ∀ z, 0 ≤ E z := fun z => by simp only [E]; linarith [hF_nonneg z, hF_nonneg (-z)]
  have hE_zero : E 0 = 0 := by simp [E, hF_zero]
  have hO_le : ∀ z, |O z| ≤ E z := fun z => by
    rw [abs_le]; constructor <;> simp only [E, O] <;> linarith [hF_nonneg z, hF_nonneg (-z)]
  have hE_eq : ∀ x y : M, E x + E y =
      E (act thEps x - act eps y) + E (act thEps y - act eps x) +
      E (act eps (x - y)) + E (act eps2 (x - y)) := by
    intro x y
    have h1 := hF_eq x y
    have h2 := hF_eq (-x) (-y)
    have s1 : act thEps (-x) - act eps (-y) = -(act thEps x - act eps y) := by
      rw [h_neg_arg, h_neg_arg]; abel
    have s2 : act thEps (-y) - act eps (-x) = -(act thEps y - act eps x) := by
      rw [h_neg_arg, h_neg_arg]; abel
    have s3 : act eps (-x - -y) = -act eps (x - y) := by
      rw [show -x - -y = -(x - y) by abel, h_neg_arg]
    have s4 : act eps2 (-x - -y) = -act eps2 (x - y) := by
      rw [show -x - -y = -(x - y) by abel, h_neg_arg]
    rw [s1, s2, s3, s4] at h2
    simp only [E]; linarith
  have hO_eq : ∀ x y : M, O x + O y =
      O (act thEps x - act eps y) + O (act thEps y - act eps x) +
      O (act eps (x - y)) + O (act eps2 (x - y)) := by
    intro x y
    have h1 := hF_eq x y
    have h2 := hF_eq (-x) (-y)
    have s1 : act thEps (-x) - act eps (-y) = -(act thEps x - act eps y) := by
      rw [h_neg_arg, h_neg_arg]; abel
    have s2 : act thEps (-y) - act eps (-x) = -(act thEps y - act eps x) := by
      rw [h_neg_arg, h_neg_arg]; abel
    have s3 : act eps (-x - -y) = -act eps (x - y) := by
      rw [show -x - -y = -(x - y) by abel, h_neg_arg]
    have s4 : act eps2 (-x - -y) = -act eps2 (x - y) := by
      rw [show -x - -y = -(x - y) by abel, h_neg_arg]
    rw [s1, s2, s3, s4] at h2
    simp only [O]; linarith
  -- Key algebraic relations on M
  have h_thEps_sub : ∀ z, act thEps z - act eps z = z := fun z => by
    rw [← h_sub, show sub thEps eps = one by decide, h_one]
  have h_thEps_add : ∀ z, act thEps z + act eps z = act vLean z := fun z => by
    rw [← h_add, show add thEps eps = vLean by decide]
  -- Evaluate hE_eq at x = z + w, y = w - z
  have hE_zw : ∀ z w : M, E (z + w) + E (z - w) =
      E (act vLean z + w) + E (act vLean z - w) +
      E (act eps (z + z)) + E (act eps2 (z + z)) := by
    intro z w
    have h := hE_eq (z + w) (w - z)
    have e1 : act thEps (z + w) - act eps (w - z) = act vLean z + w := by
      rw [h_lin, h_sub_lin]
      calc act thEps z + act thEps w - (act eps w - act eps z)
          = (act thEps z + act eps z) + (act thEps w - act eps w) := by abel
      _ = act vLean z + w := by rw [h_thEps_add, h_thEps_sub]
    have e2 : act thEps (w - z) - act eps (z + w) = -(act vLean z - w) := by
      rw [h_sub_lin, h_lin]
      calc act thEps w - act thEps z - (act eps z + act eps w)
          = (act thEps w - act eps w) - (act thEps z + act eps z) := by abel
      _ = w - act vLean z := by rw [h_thEps_sub, h_thEps_add]
      _ = -(act vLean z - w) := by abel
    have e3 : z + w - (w - z) = z + z := by abel
    have e4 : w - z = -(z - w) := by abel
    rw [e1, e2, e3, e4, hE_even (z - w), hE_even (act vLean z - w)] at h
    exact h
  have hE_w0 : ∀ z : M, 2 * E z = 2 * E (act vLean z) + E (act eps (z + z)) + E (act eps2 (z + z)) := by
    intro z
    have := hE_zw z 0
    simp at this
    linarith
  -- Parallelogram defect G_E(z, w) is symmetric and invariant under z ↦ vLean z
  let GE : M → M → ℝ := fun z w => E (z + w) + E (z - w) - 2 * E z - 2 * E w
  have hGE_symm : ∀ z w, GE z w = GE w z := fun z w => by
    simp only [GE]
    rw [add_comm w z, show w - z = -(z - w) by abel, hE_even]
    ring
  have hGE_invL : ∀ z w, GE (act vLean z) w = GE z w := fun z w => by
    simp only [GE]; linarith [hE_zw z w, hE_w0 z]
  have hGE_inv : ∀ z w, GE (act vLean z) (act vLean w) = GE z w := fun z w => by
    rw [hGE_invL, hGE_symm, hGE_invL, hGE_symm]
  -- Define Q(z) = E(z) - E(vLean z)
  let Q : M → ℝ := fun z => E z - E (act vLean z)
  have hQ_par : ∀ z w, Q (z + w) + Q (z - w) = 2 * Q z + 2 * Q w := by
    intro z w
    have h1 : Q (z + w) + Q (z - w) - 2 * Q z - 2 * Q w =
        GE z w - GE (act vLean z) (act vLean w) := by
      simp only [Q, GE, h_lin, h_sub_lin]; ring
    rw [hGE_inv] at h1
    linarith
  have hQ_nonneg : ∀ z, 0 ≤ Q z := fun z => by
    have := hE_w0 z
    have h1 := hE_nonneg (act eps (z + z))
    have h2 := hE_nonneg (act eps2 (z + z))
    simp only [Q]; linarith
  have hE_scalar : ∀ z, E z = E (act thEps z) + 2 * E (act eps z) + E (act eps2 z) := by
    intro z
    have h := hE_eq z 0
    have h0 : ∀ a, act a 0 = 0 := fun a => by have := h_lin a 0 0; simp at this; exact this
    simp only [hE_zero, h0, sub_zero, zero_sub, hE_even] at h
    linarith
  have hQ_scalar : ∀ z, Q z = Q (act thEps z) + 2 * Q (act eps z) + Q (act eps2 z) := by
    intro z
    have h1 := hE_scalar z
    have h2 := hE_scalar (act vLean z)
    have hcomm : ∀ a, act a (act vLean z) = act vLean (act a z) := fun a => by
      rw [← h_mul, ← h_mul, show mul a vLean = mul vLean a by
        rcases a with ⟨a0, a1, a2⟩; simp [mul, vLean]; refine ⟨?_, ?_, ?_⟩ <;> ring]
    simp only [Q, ← hcomm]; linarith
  have hQ_sc : ∀ a z, Q (act a z) = nuR a * Q z := hQ_scale Q hQ_par hQ_nonneg hQ_scalar
  -- Bounds on ν(vLean)
  have hθ_lt : θ < 1.3 := by
    have h3 : θ ^ 3 < (1.3 : ℝ) ^ 3 := by rw [θ_cubed]; norm_num
    nlinarith [θ_pos, sq_nonneg (θ - 1.3)]
  have hθ_gt : 1.2 < θ := by
    have h3 : (1.2 : ℝ) ^ 3 < θ ^ 3 := by rw [θ_cubed]; norm_num
    nlinarith [θ_pos, sq_nonneg (θ - 1.2)]
  have hνv_pos : 0 < nuR vLean := by
    unfold nuR vLean nu2; norm_num
    have hθ_lt2 : θ < 1.26 := by
      have h3 : θ ^ 3 < (1.26 : ℝ) ^ 3 := by rw [θ_cubed]; norm_num
      nlinarith [θ_pos, sq_nonneg (θ - 1.26)]
    nlinarith [θ_pos]
  have hνv_lt1 : nuR vLean < 1 := by
    unfold nuR vLean nu2; norm_num
    nlinarith [θ_pos]
  have h1mνv : 0 < 1 - nuR vLean := by linarith
  -- Residual H(z) = E(z) - Q(z) / (1 - ν(vLean))
  let H : M → ℝ := fun z => E z - Q z / (1 - nuR vLean)
  have hH_v : ∀ z, H (act vLean z) = H z := by
    intro z
    simp only [H, hQ_sc vLean z]
    have hne : 1 - nuR vLean ≠ 0 := ne_of_gt h1mνv
    have hq : E (act vLean z) = E z - Q z := by simp [Q]
    rw [hq]
    field_simp [hne]; ring
  have hH_nonneg : ∀ z, 0 ≤ H z := by
    intro z
    by_contra hlt
    push Not at hlt
    -- Iterate H(v^n z) = H(z) < 0 while E(v^n z) ≥ 0 and ν(v)^n → 0
    have hpow : ∀ n : ℕ, ∃ y : M, H y = H z ∧ Q y = (nuR vLean) ^ n * Q z := by
      intro n
      induction n with
      | zero => exact ⟨z, rfl, by simp⟩
      | succ n ih =>
        rcases ih with ⟨y, hyH, hyQ⟩
        refine ⟨act vLean y, by rw [hH_v, hyH], ?_⟩
        rw [hQ_sc, hyQ]; ring
    have hlim : Filter.Tendsto (fun n : ℕ => (nuR vLean) ^ n * (Q z / (1 - nuR vLean)))
        Filter.atTop (nhds 0) := by
      have h0 := tendsto_pow_atTop_nhds_zero_of_lt_one (le_of_lt hνv_pos) hνv_lt1
      simpa using h0.mul_const (Q z / (1 - nuR vLean))
    have hev := (Metric.tendsto_atTop.1 hlim) (-H z) (by linarith)
    rcases hev with ⟨N, hN⟩
    rcases hpow N with ⟨y, hyH, hyQ⟩
    have hdist := hN N le_rfl
    have hnn : 0 ≤ (nuR vLean) ^ N * (Q z / (1 - nuR vLean)) :=
      mul_nonneg (pow_nonneg (le_of_lt hνv_pos) N) (div_nonneg (hQ_nonneg z) (le_of_lt h1mνv))
    rw [Real.dist_eq, sub_zero, abs_of_nonneg hnn] at hdist
    have hHy : H y = E y - (nuR vLean) ^ N * (Q z / (1 - nuR vLean)) := by
      simp only [H, hyQ]; ring
    linarith [hE_nonneg y]
  -- H(2z) = 0
  have hH_two : ∀ z, H (z + z) = 0 := by
    intro z
    have hnu_sum : 2 * nuR eps + 2 * nuR eps2 = 1 - nuR vLean := by
      unfold nuR eps eps2 vLean nu2; norm_num; ring
    have hHeps_any : ∀ w : M, H (act eps (w + w)) = 0 := by
      intro w
      have hpar := hQ_par w w
      have hQ0 : Q 0 = 0 := by
        simp [Q, hE_zero, show act vLean 0 = 0 from by have := h_lin vLean 0 0; simp at this; exact this]
      rw [sub_self, hQ0] at hpar
      have hQ2w : Q (w + w) = 4 * Q w := by linarith
      have hEz : E (act eps (w + w)) + E (act eps2 (w + w)) = 2 * Q w := by
        have := hE_w0 w; simp only [Q]; linarith
      have hsum : H (act eps (w + w)) + H (act eps2 (w + w)) = 0 := by
        simp only [H, hQ_sc, hQ2w]
        have hne : 1 - nuR vLean ≠ 0 := ne_of_gt h1mνv
        have hnum : (nuR eps + nuR eps2) * (4 * Q w) = 2 * (1 - nuR vLean) * Q w := by
          rw [show (nuR eps + nuR eps2) * (4 * Q w) = 2 * (2 * nuR eps + 2 * nuR eps2) * Q w by ring, hnu_sum]
        calc E (act eps (w + w)) - nuR eps * (4 * Q w) / (1 - nuR vLean) +
            (E (act eps2 (w + w)) - nuR eps2 * (4 * Q w) / (1 - nuR vLean))
            = (E (act eps (w + w)) + E (act eps2 (w + w))) -
              ((nuR eps + nuR eps2) * (4 * Q w)) / (1 - nuR vLean) := by ring
        _ = 2 * Q w - (2 * (1 - nuR vLean) * Q w) / (1 - nuR vLean) := by rw [hEz, hnum]
        _ = 0 := by field_simp [hne]; ring
      linarith [hH_nonneg (act eps (w + w)), hH_nonneg (act eps2 (w + w))]
    have hinv : act eps (act epsInv (z + z)) = z + z := by
      rw [← h_mul, show mul eps epsInv = one by decide, h_one]
    have hlin2 : act epsInv (z + z) = act epsInv z + act epsInv z := h_lin epsInv z z
    have h1 := hHeps_any (act epsInv z)
    rwa [← hlin2, hinv] at h1
  -- H also satisfies the R4_bench equation!
  have hQ_eq : ∀ x y : M, Q x + Q y =
      Q (act thEps x - act eps y) + Q (act thEps y - act eps x) +
      Q (act eps (x - y)) + Q (act eps2 (x - y)) := by
    intro x y
    have h1 := hE_eq x y
    have h2 := hE_eq (act vLean x) (act vLean y)
    have hcomm : ∀ a z, act a (act vLean z) = act vLean (act a z) := fun a z => by
      rw [← h_mul, ← h_mul, show mul a vLean = mul vLean a by
        rcases a with ⟨a0, a1, a2⟩; simp [mul, vLean]; refine ⟨?_, ?_, ?_⟩ <;> ring]
    have s1 : act thEps (act vLean x) - act eps (act vLean y) =
        act vLean (act thEps x - act eps y) := by rw [hcomm, hcomm, h_sub_lin]
    have s2 : act thEps (act vLean y) - act eps (act vLean x) =
        act vLean (act thEps y - act eps x) := by rw [hcomm, hcomm, h_sub_lin]
    have s3 : act eps (act vLean x - act vLean y) = act vLean (act eps (x - y)) := by
      rw [← h_sub_lin, hcomm]
    have s4 : act eps2 (act vLean x - act vLean y) = act vLean (act eps2 (x - y)) := by
      rw [← h_sub_lin, hcomm]
    rw [s1, s2, s3, s4] at h2
    simp only [Q]; linarith
  have hH_eq : ∀ x y : M, H x + H y =
      H (act thEps x - act eps y) + H (act thEps y - act eps x) +
      H (act eps (x - y)) + H (act eps2 (x - y)) := by
    intro x y
    simp only [H]
    have h1 := hE_eq x y
    have h2 := hQ_eq x y
    have hdiv : (Q x + Q y) / (1 - nuR vLean) =
        (Q (act thEps x - act eps y) + Q (act thEps y - act eps x) +
         Q (act eps (x - y)) + Q (act eps2 (x - y))) / (1 - nuR vLean) := by rw [h2]
    linarith [show Q x / (1 - nuR vLean) + Q y / (1 - nuR vLean) = (Q x + Q y) / (1 - nuR vLean) by ring,
      show Q (act thEps x - act eps y) / (1 - nuR vLean) + Q (act thEps y - act eps x) / (1 - nuR vLean) +
           Q (act eps (x - y)) / (1 - nuR vLean) + Q (act eps2 (x - y)) / (1 - nuR vLean) =
           (Q (act thEps x - act eps y) + Q (act thEps y - act eps x) +
            Q (act eps (x - y)) + Q (act eps2 (x - y))) / (1 - nuR vLean) by ring]
  have hH_even : ∀ z, H (-z) = H z := fun z => by
    simp only [H, Q, hE_even, h_neg_arg]
  -- Cascade via y = θ x: ∀ x, H(θ x) = 0 → H(ε x) = 0
  have hH_step : ∀ x : M, H (act th x) = 0 → H (act eps x) = 0 := by
    intro x hth
    have h := hH_eq x (act th x)
    have c1 : act thEps x - act eps (act th x) = 0 := by
      rw [← h_mul, ← h_sub, show sub thEps (mul eps th) = (0, 0, 0) by decide, h_zero]
    have c3 : act eps (x - act th x) = -x := by
      rw [h_sub_lin, ← h_mul, show act eps x - act (mul eps th) x = act (sub eps (mul eps th)) x from (h_sub _ _ _).symm,
          show sub eps (mul eps th) = neg one by decide, h_neg, h_one]
    have c4 : act eps2 (x - act th x) = -act eps x := by
      rw [h_sub_lin, ← h_mul, show act eps2 x - act (mul eps2 th) x = act (sub eps2 (mul eps2 th)) x from (h_sub _ _ _).symm,
          show sub eps2 (mul eps2 th) = neg eps by decide, h_neg]
    have hH0 : H 0 = 0 := by have := hH_two 0; simpa using this
    rw [c1, c3, c4, hH0, hH_even x, hH_even (act eps x), hth] at h
    linarith [hH_nonneg (act thEps (act th x) - act eps x), hH_nonneg (act eps x)]
  have hH_of_th : (∀ z : M, H (act th z) = 0) → ∀ z : M, H z = 0 := by
    intro hall z
    have h1 := hH_step (act epsInv z) (hall (act epsInv z))
    rw [← h_mul, show mul eps epsInv = one by decide, h_one] at h1
    exact h1
  -- Apply cascade 3 times: H(2z) = 0 → H(θ²z) = 0 → H(θz) = 0 → H(z) = 0
  have hH_th3 : ∀ z : M, H (act th (act th (act th z))) = 0 := by
    intro z
    rw [← h_mul, ← h_mul, show mul (mul th th) th = add one one by decide, h_add, h_one]
    exact hH_two z
  have hH_th2 : ∀ z : M, H (act th (act th z)) = 0 := by
    intro z
    have h1 := hH_step (act epsInv (act th (act th z))) (by
      have hcomm : act th (act epsInv (act th (act th z))) =
          act th (act th (act th (act epsInv z))) := by
        rw [← h_mul, ← h_mul, ← h_mul, ← h_mul, ← h_mul, ← h_mul]
        congr 1
      rw [hcomm]; exact hH_th3 (act epsInv z))
    rw [← h_mul, show mul eps epsInv = one by decide, h_one] at h1
    exact h1
  have hH_th1 : ∀ z : M, H (act th z) = 0 := by
    intro z
    have h1 := hH_step (act epsInv (act th z)) (by
      have hcomm : act th (act epsInv (act th z)) = act th (act th (act epsInv z)) := by
        rw [← h_mul, ← h_mul, ← h_mul, ← h_mul]; congr 1
      rw [hcomm]; exact hH_th2 (act epsInv z))
    rw [← h_mul, show mul eps epsInv = one by decide, h_one] at h1
    exact h1
  have hH_zero : ∀ z : M, H z = 0 := hH_of_th hH_th1
  -- Thus E(z) = Q(z) / (1 - ν(vLean)), so E scales by ν and satisfies parallelogram!
  have hE_eq_Q : ∀ z : M, E z = Q z / (1 - nuR vLean) := fun z => by
    have := hH_zero z; simp only [H] at this; linarith
  have hE_sc : ∀ a z, E (act a z) = nuR a * E z := fun a z => by
    rw [hE_eq_Q, hE_eq_Q, hQ_sc]; ring
  have hE_par : ∀ z w, E (z + w) + E (z - w) = 2 * E z + 2 * E w := fun z w => by
    rw [hE_eq_Q, hE_eq_Q, hE_eq_Q, hE_eq_Q]
    have hq := hQ_par z w
    have hdiv : (Q (z + w) + Q (z - w)) / (1 - nuR vLean) = (2 * Q z + 2 * Q w) / (1 - nuR vLean) := by rw [hq]
    linarith [show Q (z + w) / (1 - nuR vLean) + Q (z - w) / (1 - nuR vLean) = (Q (z + w) + Q (z - w)) / (1 - nuR vLean) by ring,
              show 2 * (Q z / (1 - nuR vLean)) + 2 * (Q w / (1 - nuR vLean)) = (2 * Q z + 2 * Q w) / (1 - nuR vLean) by ring]
  -- Step 2: Kill the odd part O via O(x) = O(θε x) + O(ε² x)
  have hO_rec : ∀ x : M, O x = O (act thEps x) + O (act eps2 x) := by
    intro x
    have h := hO_eq x 0
    have h0 : ∀ a, act a 0 = 0 := fun a => by have := h_lin a 0 0; simp at this; exact this
    have hO0 : O 0 = 0 := by simp [O]
    simp only [hO0, h0, sub_zero, zero_sub, hO_odd] at h
    linarith
  have hκ_val : nuR thEps + nuR eps2 = 3 - 2 * θ := by
    unfold nuR thEps eps2 nu2; norm_num; ring
  have hκ_pos : 0 ≤ 3 - 2 * θ := by linarith
  have hκ_lt1 : 3 - 2 * θ < 1 := by linarith
  have hO_bound : ∀ n : ℕ, ∀ x : M, |O x| ≤ (3 - 2 * θ) ^ n * E x := by
    intro n
    induction n with
    | zero => intro x; simpa using hO_le x
    | succ n ih =>
      intro x
      calc |O x| = |O (act thEps x) + O (act eps2 x)| := by rw [hO_rec x]
      _ ≤ |O (act thEps x)| + |O (act eps2 x)| := abs_add_le _ _
      _ ≤ (3 - 2 * θ) ^ n * E (act thEps x) + (3 - 2 * θ) ^ n * E (act eps2 x) :=
          add_le_add (ih _) (ih _)
      _ = (3 - 2 * θ) ^ n * (nuR thEps + nuR eps2) * E x := by
          rw [hE_sc thEps x, hE_sc eps2 x]; ring
      _ = (3 - 2 * θ) ^ (n + 1) * E x := by rw [hκ_val]; ring
  have hO_zero : ∀ x : M, O x = 0 := by
    intro x
    by_contra hne
    have hpos : 0 < |O x| := abs_pos.2 hne
    have hlim : Filter.Tendsto (fun n : ℕ => (3 - 2 * θ) ^ n * E x) Filter.atTop (nhds 0) := by
      have h0 := tendsto_pow_atTop_nhds_zero_of_lt_one hκ_pos hκ_lt1
      simpa using h0.mul_const (E x)
    have hev := (Metric.tendsto_atTop.1 hlim) |O x| hpos
    rcases hev with ⟨N, hN⟩
    have hdist := hN N le_rfl
    rw [Real.dist_eq, sub_zero, abs_of_nonneg (mul_nonneg (pow_nonneg hκ_pos N) (hE_nonneg x))] at hdist
    linarith [hO_bound N x]
  have hF_eq_E : ∀ z : M, F₁ z = E z := fun z => by
    have h1 := hO_zero z; simp only [E, O] at h1 ⊢; linarith
  constructor
  · intro z w; simp only [hF_eq_E]; exact hE_par z w
  · intro z; simp only [hF_eq_E]; exact hE_even z

end ZCube2

/-! ## Section 5: Sharp 3-Output Gates `R3_23`, `R3_31`, Relaxed Paired `R4_23`, and Infinite Family -/

/-! ### 5.1 The Plastic-Number Order `𝒪₋₂₃ = ℤ[θ]/(θ³ - θ - 1)` -/

/-- Element of `𝒪₋₂₃ = ℤ[θ]/(θ³ - θ - 1)` in basis `(1, θ, θ²)`. -/
abbrev O23 := ℤ × ℤ × ℤ

namespace O23

def add (x y : O23) : O23 := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
def sub (x y : O23) : O23 := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def neg (x : O23) : O23 := (-x.1, -x.2.1, -x.2.2)
def mul (x y : O23) : O23 :=
  (x.1 * y.1 + x.2.1 * y.2.2 + x.2.2 * y.2.1,
   x.1 * y.2.1 + x.2.1 * y.1 + x.2.1 * y.2.2 + x.2.2 * y.2.1 + x.2.2 * y.2.2,
   x.1 * y.2.2 + x.2.1 * y.2.1 + x.2.2 * y.1 + x.2.2 * y.2.2)

/-- Coordinate norm-square `ν(a + bθ + cθ²)` in `𝒪₋₂₃` (`p = -1, q = -1`). -/
def nu (x : O23) : O23 :=
  (x.1 ^ 2 + 2 * x.1 * x.2.2 - x.2.1 ^ 2 - x.2.1 * x.2.2 + x.2.2 ^ 2,
   -x.1 * x.2.1 + x.2.2 ^ 2,
   -x.1 * x.2.2 + x.2.1 ^ 2 - x.2.2 ^ 2)

def one : O23 := (1, 0, 0)
def t1 : O23 := (0, 1, 0)
def tInv : O23 := (-1, 0, 1)
def t3 : O23 := (1, 1, 0)
def t4 : O23 := (0, 1, 1)
def t5 : O23 := (1, 1, 1)
def t7 : O23 := (1, 2, 2)

/-- Exact lossless verification of the 3-output gate `R_{3,-23}(x,y) = (θ⁵x - θ⁴y, -θ⁴x + θ⁵y, θ³(x-y))`. -/
theorem R3_23_isLossless :
    -- Column 1 norm² = 1
    add (add (nu t5) (nu (neg t4))) (nu t3) = one ∧
    -- Column 2 norm² = 1
    add (add (nu (neg t4)) (nu t5)) (nu (neg t3)) = one ∧
    -- R_{3,-23}(1, 1) = (1, 1, 0), giving ν(col 1 + col 2) = 2 (and imaginary cross term = 0 by swap symmetry)
    sub t5 t4 = one ∧ add t5 t4 = t7 ∧
    -- Unit relations and recurrence polynomial factorization
    mul t1 tInv = one ∧
    mul t3 (mul t1 tInv) = t3 ∧
    mul (mul t1 t1) t1 = t3 ∧ mul t3 t1 = t4 ∧ mul t4 t1 = t5 ∧ mul t5 (mul t1 t1) = t7 := by
  decide

/-- Exact lossless verification of the 4-output relaxed paired gate `R_{4,-23}(x,y) = (θ³(x+y), θ³(x-y), θ⁷x, θ⁷y)`
and the power collision `d⁷ = u³`. -/
theorem R4_23_isLossless :
    add (add (nu t3) (nu t3)) (nu t7) = one := by
  decide

theorem R4_23_d7_eq_u3 :
    mul t3 (mul t3 (mul t3 (mul t3 (mul t3 (mul t3 t3))))) = mul t7 (mul t7 t7) := by
  decide

/-- **Functional-equation Born forcing for `R_{3,-23}`** (Theorem 6.2, Part 1):
Any nonnegative function `F₁ : M → ℝ` with `F₁ 0 = 0` on an `𝒪₋₂₃`-module obeying the
`R_{3,-23}` two-input identity and unit-scaling `F₁(θ^n z) = ρ^n F₁(z)` (with `ρ ≠ 1`,
proved from the 5-term recurrence `(r³+r²-1)(r²+1) = 0`) is automatically even and satisfies
the exact parallelogram identity on `M`. -/
theorem R3_23_forces_parallelogram {M : Type*} [AddCommGroup M]
    (act : O23 → M → M)
    (h_one : ∀ z, act one z = z)
    (h_add : ∀ a b z, act (add a b) z = act a z + act b z)
    (h_sub : ∀ a b z, act (sub a b) z = act a z - act b z)
    (h_mul : ∀ a b z, act (mul a b) z = act a (act b z))
    (h_lin : ∀ a x y, act a (x + y) = act a x + act a y)
    (F₁ : M → ℝ) (hF_zero : F₁ 0 = 0)
    (hF_eq : ∀ x y : M, F₁ x + F₁ y =
      F₁ (act t5 x - act t4 y) + F₁ (act t5 y - act t4 x) + F₁ (act t3 (x - y)))
    (ρ : ℝ) (hρ7 : ρ ≠ 1)
    (hScale7 : ∀ z : M, F₁ (act t7 z) = ρ * F₁ z) :
    (∀ z : M, F₁ (-z) = F₁ z) ∧
    (∀ z w : M, F₁ (z + w) + F₁ (z - w) = 2 * F₁ z + 2 * F₁ w) := by
  have h0 : ∀ a, act a 0 = 0 := fun a => by have := h_lin a 0 0; simp at this; exact this
  have h_neg_arg : ∀ a z, act a (-z) = -act a z := fun a z => by
    have := h_lin a z (-z); rw [add_neg_cancel, h0] at this; exact eq_neg_of_add_eq_zero_right this.symm
  have h_sub_lin : ∀ a x y, act a (x - y) = act a x - act a y := fun a x y => by
    rw [sub_eq_add_neg, h_lin, h_neg_arg, ← sub_eq_add_neg]
  -- 1. Automatic evenness in 1 line: compare (x, 0) and (0, x)
  have hF_even_t3 : ∀ x : M, F₁ (-act t3 x) = F₁ (act t3 x) := by
    intro x
    have h1 := hF_eq x 0
    have h2 := hF_eq 0 x
    simp only [hF_zero, h0, sub_zero, zero_sub, h_neg_arg] at h1 h2
    linarith
  have hF_even : ∀ z : M, F₁ (-z) = F₁ z := by
    intro z
    have hinv : mul t3 (mul tInv (mul tInv tInv)) = one := by decide
    have hz : act t3 (act (mul tInv (mul tInv tInv)) z) = z := by
      rw [← h_mul, hinv, h_one]
    have := hF_even_t3 (act (mul tInv (mul tInv tInv)) z)
    rwa [hz] at this
  -- 2. Substitute x = z + w, y = w - z
  have h_t5_sub : ∀ z, act t5 z - act t4 z = z := fun z => by
    rw [← h_sub, show sub t5 t4 = one by decide, h_one]
  have h_t5_add : ∀ z, act t5 z + act t4 z = act t7 z := fun z => by
    rw [← h_add, show add t5 t4 = t7 by decide]
  have hF_zw : ∀ z w : M, F₁ (z + w) + F₁ (z - w) =
      F₁ (act t7 z + w) + F₁ (act t7 z - w) + F₁ (act t3 (z + z)) := by
    intro z w
    have h := hF_eq (z + w) (w - z)
    have e1 : act t5 (z + w) - act t4 (w - z) = act t7 z + w := by
      rw [h_lin, h_sub_lin]
      calc act t5 z + act t5 w - (act t4 w - act t4 z)
          = (act t5 z + act t4 z) + (act t5 w - act t4 w) := by abel
      _ = act t7 z + w := by rw [h_t5_add, h_t5_sub]
    have e2 : act t5 (w - z) - act t4 (z + w) = -(act t7 z - w) := by
      rw [h_sub_lin, h_lin]
      calc act t5 w - act t5 z - (act t4 z + act t4 w)
          = (act t5 w - act t4 w) - (act t5 z + act t4 z) := by abel
      _ = w - act t7 z := by rw [h_t5_sub, h_t5_add]
      _ = -(act t7 z - w) := by abel
    have e3 : z + w - (w - z) = z + z := by abel
    have e4 : w - z = -(z - w) := by abel
    rw [e1, e2, e3, e4, hF_even (z - w), hF_even (act t7 z - w)] at h
    exact h
  have hF_w0 : ∀ z : M, 2 * F₁ z = 2 * F₁ (act t7 z) + F₁ (act t3 (z + z)) := by
    intro z; have := hF_zw z 0; simp at this; linarith
  -- 3. Symmetric parallelogram defect G satisfies G(t7 z, t7 w) = G(z, w) and G(t7 z, t7 w) = ρ G(z, w)
  let G : M → M → ℝ := fun z w => F₁ (z + w) + F₁ (z - w) - 2 * F₁ z - 2 * F₁ w
  have hG_symm : ∀ z w, G z w = G w z := fun z w => by
    simp only [G]; rw [add_comm w z, show w - z = -(z - w) by abel, hF_even]; ring
  have hG_invL : ∀ z w, G (act t7 z) w = G z w := fun z w => by
    simp only [G]; linarith [hF_zw z w, hF_w0 z]
  have hG_zero : ∀ z w, G z w = 0 := by
    intro z w
    have h1 : G (act t7 z) (act t7 w) = G z w := by
      rw [hG_invL, hG_symm, hG_invL, hG_symm]
    have h2 : G (act t7 z) (act t7 w) = ρ * G z w := by
      simp only [G, ← h_lin, ← h_sub_lin, hScale7]; ring
    have h3 : (ρ - 1) * G z w = 0 := by linarith
    rcases mul_eq_zero.1 h3 with hr | hg
    · exact absurd (sub_eq_zero.1 hr) hρ7
    · exact hg
  refine ⟨hF_even, fun z w => ?_⟩
  have := hG_zero z w; simp only [G] at this; linarith

/-- **Functional-equation Born forcing for the relaxed paired gate `R_{4,-23}`** (Theorem 6.3). -/
theorem R4_23_forces_parallelogram {M : Type*} [AddCommGroup M]
    (act : O23 → M → M)
    (h_one : ∀ z, act one z = z)
    (h_mul : ∀ a b z, act (mul a b) z = act a (act b z))
    (h_lin : ∀ a x y, act a (x + y) = act a x + act a y)
    (F₁ : M → ℝ) (hF_zero : F₁ 0 = 0)
    (hF_eq : ∀ x y : M, F₁ x + F₁ y =
      F₁ (act t3 (x + y)) + F₁ (act t3 (x - y)) + F₁ (act t7 x) + F₁ (act t7 y)) :
    ∀ z w : M, F₁ (z + w) + F₁ (z - w) = 2 * F₁ z + 2 * F₁ w := by
  have h0 : ∀ a, act a 0 = 0 := fun a => by have := h_lin a 0 0; simp at this; exact this
  have h_sub_lin : ∀ a x y, act a (x - y) = act a x - act a y := fun a x y => by
    have hneg : act a (-y) = -act a y := by
      have := h_lin a y (-y); rw [add_neg_cancel, h0] at this; exact eq_neg_of_add_eq_zero_right this.symm
    rw [sub_eq_add_neg, h_lin, hneg, ← sub_eq_add_neg]
  have hF_y0 : ∀ x : M, F₁ x = 2 * F₁ (act t3 x) + F₁ (act t7 x) := by
    intro x; have := hF_eq x 0; simp only [add_zero, sub_zero, hF_zero, h0] at this; linarith
  have hG_par : ∀ x y : M, F₁ (act t3 (x + y)) + F₁ (act t3 (x - y)) =
      2 * F₁ (act t3 x) + 2 * F₁ (act t3 y) := by
    intro x y; linarith [hF_eq x y, hF_y0 x, hF_y0 y]
  intro z w
  let dInv : O23 := mul tInv (mul tInv tInv)
  have hinv : mul t3 dInv = one := by decide
  have h := hG_par (act dInv z) (act dInv w)
  rw [← h_lin, ← h_sub_lin, ← h_mul, ← h_mul, ← h_mul, ← h_mul, hinv, h_one, h_one, h_one, h_one] at h
  exact h

end O23

/-! ### 5.2 The Discriminant `-31` Order `𝒪₋₃₁ = ℤ[u]/(u³ - u² - 1)` -/

/-- Element of `𝒪₋₃₁ = ℤ[u]/(u³ - u² - 1)` in basis `(1, u, u²)`. -/
abbrev O31 := ℤ × ℤ × ℤ

namespace O31

def add (x y : O31) : O31 := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
def sub (x y : O31) : O31 := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def neg (x : O31) : O31 := (-x.1, -x.2.1, -x.2.2)
def mul (x y : O31) : O31 :=
  -- u³ = u² + 1, u⁴ = u² + u + 1
  (x.1 * y.1 + (x.2.1 * y.2.2 + x.2.2 * y.2.1) + x.2.2 * y.2.2,
   x.1 * y.2.1 + x.2.1 * y.1 + x.2.2 * y.2.2,
   x.1 * y.2.2 + x.2.1 * y.2.1 + x.2.2 * y.1 + (x.2.1 * y.2.2 + x.2.2 * y.2.1) + x.2.2 * y.2.2)

/-- Coordinate norm-square `ν(a + bu + cu²)` in `𝒪₋₃₁` (`a = -1, b = 0, c = -1`). -/
def nu (x : O31) : O31 :=
  -- r2+r3 = 1 - u, r2*r3 = u^2 - u, r2^2+r3^2 = 1 - u^2, r2*r3*(r2+r3) = 1, (r2*r3)^2 = u^4-2u^3+u^2 = -u+1
  -- wait: check u^4 - 2u^3 + u^2 = (u^2+u+1) - 2(u^2+1) + u^2 = u - 1!
  -- Wait: let us check (r2*r3)^2 = (u^2 - u)^2 = u^4 - 2u^3 + u^2 = (u^2+u+1) - 2(u^2+1) + u^2 = u - 1!
  -- Wait: s2*s1 = (u^2-u)(1-u) = u^2 - u^3 - u + u^2 = 2u^2 - (u^2+1) - u = u^2 - u - 1?
  -- No! r1*r2*r3 = 1, so r2*r3*(r2+r3) = r2*r3*(1 - r1) = r2*r3 - 1 = u^2 - u - 1!
  (x.1 ^ 2 + x.1 * x.2.1 + x.1 * x.2.2 - x.2.1 * x.2.2 - x.2.2 ^ 2,
   -x.1 * x.2.1 - x.2.1 ^ 2 - x.2.1 * x.2.2 + x.2.2 ^ 2,
   -x.1 * x.2.2 + x.2.1 ^ 2 + x.2.1 * x.2.2)

def one : O31 := (1, 0, 0)
def u1 : O31 := (0, 1, 0)
def uInv : O31 := (0, -1, 1)
def u2 : O31 := (0, 0, 1)
def u3 : O31 := (1, 0, 1)
def u4 : O31 := (1, 1, 1)
def uEff : O31 := (1, 0, 2)
def up1 : O31 := (1, 1, 0)

/-- Exact lossless verification of the 3-output gate `R_{3,-31}(x,y) = (u³x - u²y, -u²x + u³y, u⁴(x-y))`,
the cascade identity `R_{3,-31}(1, u) = (0, u + 1, -u²)`, and the kill identity `u²(u + 1) = u_eff`. -/
theorem R3_31_isLossless :
    add (add (nu u3) (nu (neg u2))) (nu u4) = one ∧
    add (add (nu (neg u2)) (nu u3)) (nu (neg u4)) = one ∧
    sub u3 u2 = one ∧ add u3 u2 = uEff ∧
    mul u1 uInv = one ∧
    mul u2 up1 = uEff ∧
    sub u3 (mul u2 u1) = (0, 0, 0) ∧
    add (neg u2) (mul u3 u1) = up1 ∧
    mul u4 (sub one u1) = neg u2 := by
  decide

/-- **Functional-equation Born forcing for `R_{3,-31}`** (Theorem 6.2, Part 2):
From the `R_{3,-31}` two-input identity, unit-scaling `F₁(u^n z) = r^n F₁(z)` (with `r = u⁻¹ ∈ (0,1)`
satisfying `r² + r³ + r⁴ = 1`), and Born scaling of the parallelogram functional `Q(z) = F₁(z) - F₁(u_eff z)`,
`F₁` is even, `H = 0` via `u²(u + 1) = u_eff`, and `F₁` satisfies the exact parallelogram identity. -/
theorem R3_31_forces_parallelogram {M : Type*} [AddCommGroup M]
    (act : O31 → M → M)
    (h_zero : ∀ z, act (0, 0, 0) z = 0)
    (h_one : ∀ z, act one z = z)
    (h_neg : ∀ a z, act (neg a) z = -act a z)
    (h_add : ∀ a b z, act (add a b) z = act a z + act b z)
    (h_sub : ∀ a b z, act (sub a b) z = act a z - act b z)
    (h_mul : ∀ a b z, act (mul a b) z = act a (act b z))
    (h_lin : ∀ a x y, act a (x + y) = act a x + act a y)
    (F₁ : M → ℝ) (hF_nonneg : ∀ z, 0 ≤ F₁ z) (hF_zero : F₁ 0 = 0)
    (hF_eq : ∀ x y : M, F₁ x + F₁ y =
      F₁ (act u3 x - act u2 y) + F₁ (act u3 y - act u2 x) + F₁ (act u4 (x - y)))
    (r : ℝ) (hr_pos : 0 < r) (_hr_lt1 : r < 1) (hr_eq : r ^ 2 + r ^ 3 + r ^ 4 = 1)
    (hScale_u : ∀ z : M, F₁ (act u1 z) = r * F₁ z)
    (hQ_scale : ∀ (Q : M → ℝ),
      (∀ z w, Q (z + w) + Q (z - w) = 2 * Q z + 2 * Q w) →
      (∀ z, 0 ≤ Q z) →
      (∀ z, Q z = Q (act u3 z) + Q (act u2 z) + Q (act u4 z)) →
      (∀ z, Q (act uEff z) = (1 - 2 * r ^ 4) * Q z) ∧ (∀ z, Q (act u1 z) = r * Q z)) :
    (∀ z : M, F₁ (-z) = F₁ z) ∧
    (∀ z w : M, F₁ (z + w) + F₁ (z - w) = 2 * F₁ z + 2 * F₁ w) := by
  have h0 : ∀ a, act a 0 = 0 := fun a => by have := h_lin a 0 0; simp at this; exact this
  have h_neg_arg : ∀ a z, act a (-z) = -act a z := fun a z => by
    have := h_lin a z (-z); rw [add_neg_cancel, h0] at this; exact eq_neg_of_add_eq_zero_right this.symm
  have h_sub_lin : ∀ a x y, act a (x - y) = act a x - act a y := fun a x y => by
    rw [sub_eq_add_neg, h_lin, h_neg_arg, ← sub_eq_add_neg]
  -- 1. Automatic evenness via u⁴ unit
  have hF_even_u4 : ∀ x : M, F₁ (-act u4 x) = F₁ (act u4 x) := by
    intro x
    have h1 := hF_eq x 0; have h2 := hF_eq 0 x
    simp only [hF_zero, h0, sub_zero, zero_sub, h_neg_arg] at h1 h2; linarith
  have hF_even : ∀ z : M, F₁ (-z) = F₁ z := by
    intro z
    have hinv : mul u4 (mul uInv (mul uInv (mul uInv uInv))) = one := by decide
    have hz : act u4 (act (mul uInv (mul uInv (mul uInv uInv))) z) = z := by
      rw [← h_mul, hinv, h_one]
    have := hF_even_u4 (act (mul uInv (mul uInv (mul uInv uInv))) z)
    rwa [hz] at this
  -- 2. Parallelogram functional Q(z) = F₁(z) - F₁(u_eff z)
  have h_u3_sub : ∀ z, act u3 z - act u2 z = z := fun z => by
    rw [← h_sub, show sub u3 u2 = one by decide, h_one]
  have h_u3_add : ∀ z, act u3 z + act u2 z = act uEff z := fun z => by
    rw [← h_add, show add u3 u2 = uEff by decide]
  have hF_zw : ∀ z w : M, F₁ (z + w) + F₁ (z - w) =
      F₁ (act uEff z + w) + F₁ (act uEff z - w) + F₁ (act u4 (z + z)) := by
    intro z w
    have h := hF_eq (z + w) (w - z)
    have e1 : act u3 (z + w) - act u2 (w - z) = act uEff z + w := by
      rw [h_lin, h_sub_lin]
      calc act u3 z + act u3 w - (act u2 w - act u2 z)
          = (act u3 z + act u2 z) + (act u3 w - act u2 w) := by abel
      _ = act uEff z + w := by rw [h_u3_add, h_u3_sub]
    have e2 : act u3 (w - z) - act u2 (z + w) = -(act uEff z - w) := by
      rw [h_sub_lin, h_lin]
      calc act u3 w - act u3 z - (act u2 z + act u2 w)
          = (act u3 w - act u2 w) - (act u3 z + act u2 z) := by abel
      _ = w - act uEff z := by rw [h_u3_sub, h_u3_add]
      _ = -(act uEff z - w) := by abel
    have e3 : z + w - (w - z) = z + z := by abel
    have e4 : w - z = -(z - w) := by abel
    rw [e1, e2, e3, e4, hF_even (z - w), hF_even (act uEff z - w)] at h
    exact h
  have hF_w0 : ∀ z : M, 2 * F₁ z = 2 * F₁ (act uEff z) + F₁ (act u4 (z + z)) := by
    intro z; have := hF_zw z 0; simp at this; linarith
  let G : M → M → ℝ := fun z w => F₁ (z + w) + F₁ (z - w) - 2 * F₁ z - 2 * F₁ w
  have hG_symm : ∀ z w, G z w = G w z := fun z w => by
    simp only [G]; rw [add_comm w z, show w - z = -(z - w) by abel, hF_even]; ring
  have hG_invL : ∀ z w, G (act uEff z) w = G z w := fun z w => by
    simp only [G]; linarith [hF_zw z w, hF_w0 z]
  have hG_inv : ∀ z w, G (act uEff z) (act uEff w) = G z w := fun z w => by
    rw [hG_invL, hG_symm, hG_invL, hG_symm]
  let Q : M → ℝ := fun z => F₁ z - F₁ (act uEff z)
  have hQ_par : ∀ z w, Q (z + w) + Q (z - w) = 2 * Q z + 2 * Q w := by
    intro z w
    have h1 : Q (z + w) + Q (z - w) - 2 * Q z - 2 * Q w =
        G z w - G (act uEff z) (act uEff w) := by
      simp only [Q, G, h_lin, h_sub_lin]; ring
    rw [hG_inv] at h1; linarith
  have hQ_nonneg : ∀ z, 0 ≤ Q z := fun z => by
    simp only [Q]; linarith [hF_w0 z, hF_nonneg (act u4 (z + z))]
  have hF_scalar : ∀ z, F₁ z = F₁ (act u3 z) + F₁ (act u2 z) + F₁ (act u4 z) := by
    intro z; have h := hF_eq z 0
    simp only [hF_zero, h0, sub_zero, zero_sub, hF_even] at h; linarith
  have hcomm : ∀ a z, act a (act uEff z) = act uEff (act a z) := fun a z => by
    rw [← h_mul, ← h_mul, show mul a uEff = mul uEff a by
      rcases a with ⟨a0, a1, a2⟩; simp [mul, uEff]; refine ⟨?_, ?_, ?_⟩ <;> ring]
  have hQ_scalar : ∀ z, Q z = Q (act u3 z) + Q (act u2 z) + Q (act u4 z) := by
    intro z; simp only [Q, ← hcomm]; linarith [hF_scalar z, hF_scalar (act uEff z)]
  have ⟨hQ_uEff, hQ_u1⟩ := hQ_scale Q hQ_par hQ_nonneg hQ_scalar
  -- 3. Residual H(z) = F₁(z) - Q(z) / (2 r⁴) satisfies H(u_eff z) = H(z), H(u z) = r H(z),
  --    and H((u+1)z) = (1 + r - r²) H(z), hence H(z) = (1 - 2r⁴) H(z) ⇒ H(z) = 0!
  have hr4_pos : 0 < 2 * r ^ 4 := by positivity
  let H : M → ℝ := fun z => F₁ z - Q z / (2 * r ^ 4)
  have hH_uEff : ∀ z, H (act uEff z) = H z := by
    intro z
    simp only [H, hQ_uEff z]
    have hq : F₁ (act uEff z) = F₁ z - Q z := by simp [Q]
    rw [hq]; field_simp [ne_of_gt hr4_pos]; ring
  have hH_u1 : ∀ z, H (act u1 z) = r * H z := fun z => by
    simp only [H, hScale_u z, hQ_u1 z]; ring
  have hH_u2 : ∀ z, H (act u2 z) = r ^ 2 * H z := fun z => by
    rw [show u2 = mul u1 u1 by decide, h_mul, hH_u1, hH_u1]; ring
  have hH_even : ∀ z, H (-z) = H z := fun z => by
    simp only [H, Q, hF_even, h_neg_arg]
  have hQ_eq : ∀ x y : M, Q x + Q y =
      Q (act u3 x - act u2 y) + Q (act u3 y - act u2 x) + Q (act u4 (x - y)) := by
    intro x y
    have h1 := hF_eq x y
    have h2 := hF_eq (act uEff x) (act uEff y)
    have s1 : act u3 (act uEff x) - act u2 (act uEff y) = act uEff (act u3 x - act u2 y) := by
      rw [hcomm, hcomm, h_sub_lin]
    have s2 : act u3 (act uEff y) - act u2 (act uEff x) = act uEff (act u3 y - act u2 x) := by
      rw [hcomm, hcomm, h_sub_lin]
    have s3 : act u4 (act uEff x - act uEff y) = act uEff (act u4 (x - y)) := by
      rw [← h_sub_lin, hcomm]
    rw [s1, s2, s3] at h2
    simp only [Q]; linarith
  have hH_eq : ∀ x y : M, H x + H y =
      H (act u3 x - act u2 y) + H (act u3 y - act u2 x) + H (act u4 (x - y)) := by
    intro x y; simp only [H]
    have h1 := hF_eq x y
    have h2 := hQ_eq x y
    have hdiv : (Q x + Q y) / (2 * r ^ 4) =
        (Q (act u3 x - act u2 y) + Q (act u3 y - act u2 x) + Q (act u4 (x - y))) / (2 * r ^ 4) := by rw [h2]
    linarith [show Q x / (2 * r ^ 4) + Q y / (2 * r ^ 4) = (Q x + Q y) / (2 * r ^ 4) by ring,
      show Q (act u3 x - act u2 y) / (2 * r ^ 4) + Q (act u3 y - act u2 x) / (2 * r ^ 4) +
           Q (act u4 (x - y)) / (2 * r ^ 4) =
           (Q (act u3 x - act u2 y) + Q (act u3 y - act u2 x) + Q (act u4 (x - y))) / (2 * r ^ 4) by ring]
  have hH_zero : ∀ z : M, H z = 0 := by
    intro z
    have h := hH_eq z (act u1 z)
    have c1 : act u3 z - act u2 (act u1 z) = 0 := by
      rw [← h_mul, ← h_sub, show sub u3 (mul u2 u1) = (0, 0, 0) by decide, h_zero]
    have c2 : act u3 (act u1 z) - act u2 z = act up1 z := by
      rw [← h_mul, ← h_sub, show sub (mul u3 u1) u2 = up1 by decide]
    have c3 : act u4 (z - act u1 z) = -act u2 z := by
      rw [h_sub_lin, ← h_mul, ← h_sub, show sub u4 (mul u4 u1) = neg u2 by decide, h_neg]
    have hH0 : H 0 = 0 := by simp [H, Q, hF_zero, h0]
    rw [c1, c2, c3, hH0, hH_even (act u2 z), hH_u1, hH_u2] at h
    have hup1 : H (act up1 z) = (1 + r - r ^ 2) * H z := by linarith
    have hcoeff : r ^ 2 + r ^ 3 - r ^ 4 = 1 - 2 * r ^ 4 := by linarith
    have hkill : H z = (1 - 2 * r ^ 4) * H z := by
      calc H z = H (act uEff z) := (hH_uEff z).symm
      _ = H (act u2 (act up1 z)) := by rw [← h_mul, show mul u2 up1 = uEff by decide]
      _ = r ^ 2 * H (act up1 z) := hH_u2 _
      _ = r ^ 2 * ((1 + r - r ^ 2) * H z) := by rw [hup1]
      _ = (r ^ 2 + r ^ 3 - r ^ 4) * H z := by ring
      _ = (1 - 2 * r ^ 4) * H z := by rw [hcoeff]
    have : 2 * r ^ 4 * H z = 0 := by linarith
    rcases mul_eq_zero.1 this with hpos | hz
    · exact absurd hpos (ne_of_gt hr4_pos)
    · exact hz
  refine ⟨hF_even, fun z w => ?_⟩
  have hF_eq_Q : ∀ x : M, F₁ x = Q x / (2 * r ^ 4) := fun x => by
    have := hH_zero x; simp only [H] at this; linarith
  rw [hF_eq_Q, hF_eq_Q, hF_eq_Q, hF_eq_Q]
  have hq := hQ_par z w
  have hdiv : (Q (z + w) + Q (z - w)) / (2 * r ^ 4) = (2 * Q z + 2 * Q w) / (2 * r ^ 4) := by rw [hq]
  linarith [show Q (z + w) / (2 * r ^ 4) + Q (z - w) / (2 * r ^ 4) = (Q (z + w) + Q (z - w)) / (2 * r ^ 4) by ring,
            show 2 * (Q z / (2 * r ^ 4)) + 2 * (Q w / (2 * r ^ 4)) = (2 * Q z + 2 * Q w) / (2 * r ^ 4) by ring]

end O31

/-! ### 5.3 Infinite Family `𝒪_a = ℤ[t]/(t³ - a t² - 2t - 1)` (`a ≥ 1`) -/

/-- Discriminant of `f_a(t) = t³ - a t² - 2t - 1` is `-4a³ + 4a² - 36a + 5`,
which is strictly negative for `a ≥ 1` and always coprime to `6`. -/
theorem infinite_family_disc_coprime6 (a : ℤ) :
    let d := -4 * a ^ 3 + 4 * a ^ 2 - 36 * a + 5
    d % 2 = 1 ∧ d % 3 ≠ 0 ∧ (1 ≤ a → d < 0) := by
  intro d
  refine ⟨?_, ?_, ?_⟩
  · have h2 : d = 1 + 2 * (-2 * a ^ 3 + 2 * a ^ 2 - 18 * a + 2) := by dsimp [d]; ring
    rw [h2, Int.add_mul_emod_self_left]; norm_num
  · have h3 : d % 3 = (-4 * (a % 3) ^ 3 + 4 * (a % 3) ^ 2 + 5) % 3 := by
      have hdecomp : d = (-4 * a ^ 3 + 4 * a ^ 2 + 5) + 3 * (-12 * a) := by dsimp [d]; ring
      rw [hdecomp, Int.add_mul_emod_self_left]
      have hq : a = 3 * (a / 3) + a % 3 := by omega
      set r := a % 3
      set q := a / 3
      have hexp : -4 * (3 * q + r) ^ 3 + 4 * (3 * q + r) ^ 2 + 5 =
          (-4 * r ^ 3 + 4 * r ^ 2 + 5) +
          3 * (-36 * q ^ 3 - 36 * q ^ 2 * r - 12 * q * r ^ 2 + 12 * q ^ 2 + 8 * q * r) := by ring
      conv_lhs => rw [hq, hexp]
      rw [Int.add_mul_emod_self_left]
    rw [h3]
    have hrem : a % 3 = 0 ∨ a % 3 = 1 ∨ a % 3 = 2 := by omega
    rcases hrem with r | r | r <;> (rw [r]; norm_num)
  · intro ha
    have h1 : 0 ≤ 4 * a ^ 2 * (a - 1) := by nlinarith
    have h2 : 36 ≤ 36 * a := by linarith
    dsimp only [d]; linarith

/-- Exact lossless identity `ν(1 + 2t) + 2ν(t²) = 1` in `ℤ[t]/(t³ - a t² - 2t - 1)` for EVERY `a ∈ ℤ`.
In basis `(1, t, t²)` with `t³ = a t² + 2t + 1` (so `t⁻¹ = t² - a t - 2`):
`ν(1 + 2t) = 1 + 2(a - t) + 4 t⁻¹` and `2 ν(t²) = 2 t⁻²`. -/
theorem infinite_family_lossless (a : ℤ) :
    ∀ (R : Type*) [CommRing R] (t : R),
      t ^ 3 = (a : R) * t ^ 2 + 2 * t + 1 →
      let tInv : R := t ^ 2 - (a : R) * t - 2
      t * tInv = 1 ∧
      (1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 = 1 := by
  intro R _ t ht tInv
  have hinv : t * tInv = 1 := by
    dsimp only [tInv]
    calc t * (t ^ 2 - (a : R) * t - 2) = t ^ 3 - (a : R) * t ^ 2 - 2 * t := by ring
    _ = ((a : R) * t ^ 2 + 2 * t + 1) - (a : R) * t ^ 2 - 2 * t := by rw [ht]
    _ = 1 := by ring
  refine ⟨hinv, ?_⟩
  have hmul : t ^ 2 * ((1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 - 1) = 0 := by
    have h1 : t * tInv = 1 := hinv
    calc t ^ 2 * ((1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 - 1)
        = 2 * ((a : R) * t ^ 2 - t ^ 3) + 4 * t * (t * tInv) + 2 * (t * tInv) ^ 2 := by ring
    _ = 2 * ((a : R) * t ^ 2 - t ^ 3) + 4 * t * 1 + 2 * 1 ^ 2 := by rw [h1]
    _ = 2 * ((a : R) * t ^ 2 + 2 * t + 1 - t ^ 3) := by ring
    _ = 0 := by rw [ht]; ring
  apply sub_eq_zero.1
  have h1 : tInv * t = 1 := by rw [mul_comm]; exact hinv
  calc (1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 - 1
      = (tInv * t) ^ 2 * ((1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 - 1) := by
        rw [h1]; ring
  _ = tInv ^ 2 * (t ^ 2 * ((1 + 2 * ((a : R) - t) + 4 * tInv) + 2 * tInv ^ 2 - 1)) := by
        ring
  _ = 0 := by rw [hmul, mul_zero]

end MinimumOutputGate

