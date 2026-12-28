import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Finite algebraic and convexity identities for `Wilson-infrared.md`

Formalizes the finite-spectrum core of Theorem 1 (three-slab convexity invariances,
positivity from convexity, shifted-energy tail bounds, and the weighted bin count
bound), the McShane–Whitney `ℓ∞` retraction of Theorem 2(3), and the Eidetic
Dirichlet elimination completion-of-squares identity (and abelian cancellation) of
Theorem 5(1).
-/

open scoped BigOperators

namespace WilsonInfrared

/-! ## Section 1: Three-slab partition convexity (Theorem 1) -/

/-- The three-slab defect `Ψ_L(s) = logZ(s) - (2 - s/L) logZ(L) + (1 - s/L) logZ(2L)`. -/
noncomputable def psiDefect (s L z_s z_L z_2L : ℝ) : ℝ :=
  z_s - (2 - s / L) * z_L + (1 - s / L) * z_2L

/-- Exact invariance under Perron rescaling `log Z(t) ↦ log Z(t) + c * t` and arbitrary
vacuum degeneracy `log Z(t) ↦ log Z(t) + log D`. -/
theorem psiDefect_invariant (s L z_s z_L z_2L c d : ℝ) (hL : L ≠ 0) :
    psiDefect s L (z_s + c * s + d) (z_L + c * L + d) (z_2L + c * (2 * L) + d) =
      psiDefect s L z_s z_L z_2L := by
  unfold psiDefect
  field_simp [hL]
  ring

/-- Nonnegativity of `Ψ_L(s)` from the convexity inequality at `L = (L/(2L-s)) s + ((L-s)/(2L-s)) (2L)`. -/
theorem psiDefect_nonneg {s L f_s f_L f_2L : ℝ} (hL : 0 < L) (hsL : s < L)
    (hconv : f_L ≤ (L / (2 * L - s)) * f_s + ((L - s) / (2 * L - s)) * f_2L) :
    0 ≤ psiDefect s L f_s f_L f_2L := by
  have hden : 0 < 2 * L - s := by linarith
  have hmul : (2 * L - s) * f_L ≤ L * f_s + (L - s) * f_2L := by
    have h1 := mul_le_mul_of_nonneg_left hconv hden.le
    have h2 : (2 * L - s) * ((L / (2 * L - s)) * f_s + ((L - s) / (2 * L - s)) * f_2L) =
        L * f_s + (L - s) * f_2L := by
      field_simp [hden.ne']
    linarith
  have hdiv := div_le_div_of_nonneg_right hmul hL.le
  unfold psiDefect
  have hEq1 : (2 * L - s) * f_L / L = (2 - s / L) * f_L := by field_simp [hL.ne']
  have hEq2 : (L * f_s + (L - s) * f_2L) / L = f_s + (1 - s / L) * f_2L := by
    field_simp [hL.ne']
  linarith

/-- Exact shifted-energy identities `f̃(2L) = f̃(L)` and `f̃(s) - f̃(L) = Ψ_L(s)` for
`Ē = (f(L) - f(2L)) / L` and `f̃(t) = f(t) + t Ē`. -/
theorem shifted_logZ_identities {s L f_s f_L f_2L : ℝ} (hL : L ≠ 0) :
    let Ebar := (f_L - f_2L) / L
    (f_2L + (2 * L) * Ebar = f_L + L * Ebar) ∧
    ((f_s + s * Ebar) - (f_L + L * Ebar) = psiDefect s L f_s f_L f_2L) := by
  intro Ebar
  constructor
  · dsimp [Ebar]; field_simp [hL]; ring
  · dsimp [Ebar, psiDefect]; field_simp [hL]; ring

/-- Upper thermal tail bound (eq. (6)): on any finite spectrum,
`∑_{E_i - Ē > E_*} π_i ≤ exp(-(L - s) E_* + Ψ_L(s))`. -/
theorem upper_thermal_tail {ι : Type*} (S : Finset ι) (E : ι → ℝ)
    {s L Ebar E_star f_s f_L : ℝ} (hsL : s ≤ L)
    (hZ_s : ∑ i ∈ S, Real.exp (-s * (E i - Ebar)) = Real.exp (f_s + s * Ebar)) :
    (∑ i ∈ S.filter (fun i => E_star < E i - Ebar),
        Real.exp (-L * (E i - Ebar)) / Real.exp (f_L + L * Ebar)) ≤
      Real.exp (-(L - s) * E_star + ((f_s + s * Ebar) - (f_L + L * Ebar))) := by
  have hposL : 0 < Real.exp (f_L + L * Ebar) := Real.exp_pos _
  simp_rw [div_eq_mul_inv]
  rw [← Finset.sum_mul, ← div_eq_mul_inv, div_le_iff₀ hposL]
  have hterm :
      ∑ i ∈ S.filter (fun i => E_star < E i - Ebar), Real.exp (-L * (E i - Ebar)) ≤
        ∑ i ∈ S.filter (fun i => E_star < E i - Ebar),
          Real.exp (-(L - s) * E_star) * Real.exp (-s * (E i - Ebar)) := by
    refine Finset.sum_le_sum fun i hi => ?_
    have hgt : E_star < E i - Ebar := (Finset.mem_filter.mp hi).2
    rw [← Real.exp_add]
    refine Real.exp_le_exp.mpr ?_
    nlinarith
  have hsub :
      ∑ i ∈ S.filter (fun i => E_star < E i - Ebar),
          Real.exp (-(L - s) * E_star) * Real.exp (-s * (E i - Ebar)) ≤
        ∑ i ∈ S, Real.exp (-(L - s) * E_star) * Real.exp (-s * (E i - Ebar)) := by
    refine Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun _ _ _ => ?_
    positivity
  have hcomb :
      Real.exp (-(L - s) * E_star + ((f_s + s * Ebar) - (f_L + L * Ebar))) *
          Real.exp (f_L + L * Ebar) =
        Real.exp (-(L - s) * E_star) * Real.exp (f_s + s * Ebar) := by
    rw [← Real.exp_add, ← Real.exp_add]
    congr 1; ring
  calc
    ∑ i ∈ S.filter (fun i => E_star < E i - Ebar), Real.exp (-L * (E i - Ebar))
        ≤ ∑ i ∈ S, Real.exp (-(L - s) * E_star) * Real.exp (-s * (E i - Ebar)) :=
          hterm.trans hsub
    _ = Real.exp (-(L - s) * E_star) * ∑ i ∈ S, Real.exp (-s * (E i - Ebar)) := by
          rw [← Finset.mul_sum]
    _ = Real.exp (-(L - s) * E_star) * Real.exp (f_s + s * Ebar) := by rw [hZ_s]
    _ = Real.exp (-(L - s) * E_star + ((f_s + s * Ebar) - (f_L + L * Ebar))) *
          Real.exp (f_L + L * Ebar) := hcomb.symm

/-- Lower thermal tail bound (eq. (7)): using `f̃(2L) = f̃(L)`,
`∑_{E_i - Ē < -E_*} π_i ≤ exp(-L E_*)`. -/
theorem lower_thermal_tail {ι : Type*} (S : Finset ι) (E : ι → ℝ)
    {L Ebar E_star f_L : ℝ} (hL : 0 ≤ L)
    (hZ_2L : ∑ i ∈ S, Real.exp (-(2 * L) * (E i - Ebar)) = Real.exp (f_L + L * Ebar)) :
    (∑ i ∈ S.filter (fun i => E i - Ebar < -E_star),
        Real.exp (-L * (E i - Ebar)) / Real.exp (f_L + L * Ebar)) ≤
      Real.exp (-L * E_star) := by
  have hposL : 0 < Real.exp (f_L + L * Ebar) := Real.exp_pos _
  simp_rw [div_eq_mul_inv]
  rw [← Finset.sum_mul, ← div_eq_mul_inv, div_le_iff₀ hposL]
  have hterm :
      ∑ i ∈ S.filter (fun i => E i - Ebar < -E_star), Real.exp (-L * (E i - Ebar)) ≤
        ∑ i ∈ S.filter (fun i => E i - Ebar < -E_star),
          Real.exp (-L * E_star) * Real.exp (-(2 * L) * (E i - Ebar)) := by
    refine Finset.sum_le_sum fun i hi => ?_
    have hlt : E i - Ebar < -E_star := (Finset.mem_filter.mp hi).2
    rw [← Real.exp_add]
    refine Real.exp_le_exp.mpr ?_
    nlinarith
  have hsub :
      ∑ i ∈ S.filter (fun i => E i - Ebar < -E_star),
          Real.exp (-L * E_star) * Real.exp (-(2 * L) * (E i - Ebar)) ≤
        ∑ i ∈ S, Real.exp (-L * E_star) * Real.exp (-(2 * L) * (E i - Ebar)) := by
    refine Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun _ _ _ => ?_
    positivity
  calc
    ∑ i ∈ S.filter (fun i => E i - Ebar < -E_star), Real.exp (-L * (E i - Ebar))
        ≤ ∑ i ∈ S, Real.exp (-L * E_star) * Real.exp (-(2 * L) * (E i - Ebar)) :=
          hterm.trans hsub
    _ = Real.exp (-L * E_star) * ∑ i ∈ S, Real.exp (-(2 * L) * (E i - Ebar)) := by
          rw [← Finset.mul_sum]
    _ = Real.exp (-L * E_star) * Real.exp (f_L + L * Ebar) := by rw [hZ_2L]

/-- Single-bin weighted destination bound (eq. (8)):
`Z⁻¹ exp(-L b₀) · #{j ∈ S : E_j ≤ Ē + E_* + v} ≤ exp(Ψ_L(s) + (L + s) E_* + s v)`. -/
theorem weighted_bin_bound {ι : Type*} (S : Finset ι) (E : ι → ℝ)
    {s L Ebar E_star b0 v f_s f_L : ℝ} (hs : 0 ≤ s) (hL : 0 ≤ L)
    (hb0 : Ebar - E_star ≤ b0)
    (hZ_s : ∑ j ∈ S, Real.exp (-s * (E j - Ebar)) = Real.exp (f_s + s * Ebar)) :
    Real.exp (-f_L - L * b0) *
        ((S.filter (fun j => E j ≤ Ebar + E_star + v)).card : ℝ) ≤
      Real.exp (((f_s + s * Ebar) - (f_L + L * Ebar)) + (L + s) * E_star + s * v) := by
  have hcard :
      ((S.filter (fun j => E j ≤ Ebar + E_star + v)).card : ℝ) ≤
        Real.exp (s * (v + E_star)) * Real.exp (f_s + s * Ebar) := by
    have h1 :
        ((S.filter (fun j => E j ≤ Ebar + E_star + v)).card : ℝ) =
          ∑ _j ∈ S.filter (fun j => E j ≤ Ebar + E_star + v), (1 : ℝ) := by
      simp
    rw [h1]
    have h2 :
        ∑ _j ∈ S.filter (fun j => E j ≤ Ebar + E_star + v), (1 : ℝ) ≤
          ∑ j ∈ S.filter (fun j => E j ≤ Ebar + E_star + v),
            Real.exp (s * (v + E_star)) * Real.exp (-s * (E j - Ebar)) := by
      refine Finset.sum_le_sum fun j hj => ?_
      have hle : E j ≤ Ebar + E_star + v := (Finset.mem_filter.mp hj).2
      rw [← Real.exp_add]
      have hexp : 0 ≤ s * (v + E_star) + -s * (E j - Ebar) := by nlinarith
      exact Real.one_le_exp hexp
    have h3 :
        ∑ j ∈ S.filter (fun j => E j ≤ Ebar + E_star + v),
            Real.exp (s * (v + E_star)) * Real.exp (-s * (E j - Ebar)) ≤
          ∑ j ∈ S, Real.exp (s * (v + E_star)) * Real.exp (-s * (E j - Ebar)) := by
      refine Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun _ _ _ => ?_
      positivity
    calc
      ∑ _j ∈ S.filter (fun j => E j ≤ Ebar + E_star + v), (1 : ℝ)
          ≤ ∑ j ∈ S, Real.exp (s * (v + E_star)) * Real.exp (-s * (E j - Ebar)) :=
            h2.trans h3
      _ = Real.exp (s * (v + E_star)) * ∑ j ∈ S, Real.exp (-s * (E j - Ebar)) := by
            rw [← Finset.mul_sum]
      _ = Real.exp (s * (v + E_star)) * Real.exp (f_s + s * Ebar) := by rw [hZ_s]
  have hpref : Real.exp (-f_L - L * b0) ≤ Real.exp (-(f_L + L * Ebar) + L * E_star) := by
    refine Real.exp_le_exp.mpr ?_
    nlinarith
  calc
    Real.exp (-f_L - L * b0) *
        ((S.filter (fun j => E j ≤ Ebar + E_star + v)).card : ℝ)
        ≤ Real.exp (-(f_L + L * Ebar) + L * E_star) *
            (Real.exp (s * (v + E_star)) * Real.exp (f_s + s * Ebar)) := by
          exact mul_le_mul hpref hcard (by positivity) (by positivity)
    _ = Real.exp (((f_s + s * Ebar) - (f_L + L * Ebar)) + (L + s) * E_star + s * v) := by
          rw [← Real.exp_add, ← Real.exp_add]
          congr 1; ring

/-! ## Section 2: McShane–Whitney retraction on a finite metric space (Theorem 2(3)) -/

/-- One-coordinate McShane–Whitney extension `f̃(x) = sup_{y ∈ K} (f(y) - d(x, y))` clamped
below by `-R`, for any nonempty finite set `K` inside a metric/pseudometric space. -/
def mcShaneCoord {α : Type*} (K : Finset α) (hK : K.Nonempty) (d : α → α → ℤ)
    (coord : α → ℤ) (R : ℤ) (x : α) : ℤ :=
  max (-R) (K.sup' hK fun y => coord y - d x y)

/-- The McShane–Whitney coordinate is `1`-Lipschitz whenever `d` is nonnegative, symmetric,
and satisfies the triangle inequality. -/
theorem mcShaneCoord_lipschitz {α : Type*} (K : Finset α) (hK : K.Nonempty)
    (d : α → α → ℤ) (coord : α → ℤ) (R : ℤ)
    (hnonneg : ∀ a b, 0 ≤ d a b)
    (hsym : ∀ a b, d a b = d b a)
    (htri : ∀ a b c, d a c ≤ d a b + d b c) (x x' : α) :
    mcShaneCoord K hK d coord R x - mcShaneCoord K hK d coord R x' ≤ d x x' := by
  unfold mcShaneCoord
  have h1 : -R ≤ max (-R) (K.sup' hK fun y => coord y - d x' y) + d x x' := by
    have hle : -R ≤ max (-R) (K.sup' hK fun y => coord y - d x' y) := le_max_left _ _
    linarith [hnonneg x x']
  have h2 : (K.sup' hK fun y => coord y - d x y) ≤
      max (-R) (K.sup' hK fun y => coord y - d x' y) + d x x' := by
    refine Finset.sup'_le hK _ fun y hy => ?_
    have hle1 : coord y - d x' y ≤ K.sup' hK (fun z => coord z - d x' z) :=
      Finset.le_sup' (f := fun z => coord z - d x' z) hy
    have hle2 : K.sup' hK (fun z => coord z - d x' z) ≤
        max (-R) (K.sup' hK fun z => coord z - d x' z) := le_max_right _ _
    have htri' : d x' y ≤ d x' x + d x y := htri x' x y
    rw [hsym x' x] at htri'
    linarith
  have hmax : max (-R) (K.sup' hK fun y => coord y - d x y) ≤
      max (-R) (K.sup' hK fun y => coord y - d x' y) + d x x' := max_le h1 h2
  linarith

/-- If `coord` is `1`-Lipschitz on `K` and takes values in `[-R, R]`, then `mcShaneCoord`
fixes `coord` pointwise on `K` and stays inside `[-R, R]` everywhere. -/
theorem mcShaneCoord_fixes_and_bounds {α : Type*} (K : Finset α) (hK : K.Nonempty)
    (d : α → α → ℤ) (coord : α → ℤ) (R : ℤ)
    (hdiag : ∀ a, d a a = 0)
    (hnonneg : ∀ a b, 0 ≤ d a b)
    (hbound : ∀ y ∈ K, -R ≤ coord y ∧ coord y ≤ R)
    (hlip : ∀ x ∈ K, ∀ y ∈ K, coord y - coord x ≤ d x y) :
    (∀ x, -R ≤ mcShaneCoord K hK d coord R x ∧ mcShaneCoord K hK d coord R x ≤ R) ∧
    (∀ x ∈ K, mcShaneCoord K hK d coord R x = coord x) := by
  constructor
  · intro x
    unfold mcShaneCoord
    refine ⟨le_max_left _ _, max_le ?_ ?_⟩
    · rcases hK with ⟨y0, hy0⟩
      linarith [(hbound y0 hy0).1, (hbound y0 hy0).2]
    · refine Finset.sup'_le hK _ fun y hy => ?_
      linarith [(hbound y hy).2, hnonneg x y]
  · intro x hx
    unfold mcShaneCoord
    apply le_antisymm
    · refine max_le (hbound x hx).1 ?_
      refine Finset.sup'_le hK _ fun y hy => ?_
      linarith [hlip x hx y hy]
    · have hle : coord x - d x x ≤ K.sup' hK (fun y => coord y - d x y) :=
        Finset.le_sup' (f := fun y => coord y - d x y) hx
      rw [hdiag x, sub_zero] at hle
      exact le_trans hle (le_max_right _ _)

/-! ## Section 3: Eidetic Dirichlet elimination identity (Theorem 5(1)) -/

/-- Exact completion of squares for finite weighted Euclidean/Hilbert–Schmidt sums:
`∑_γ w_γ ‖g_i - r_γ‖² = W ‖g_i - r̄‖² + (1/(2W)) ∑_{γ,γ'} w_γ w_{γ'} ‖r_γ - r_{γ'}‖²`. -/
theorem dirichlet_elimination_real {ι κ : Type*} (P : Finset ι) (C : Finset κ)
    (w : ι → ℝ) (gi : κ → ℝ) (r : ι → κ → ℝ)
    (hW : ∑ γ ∈ P, w γ ≠ 0) :
    let W := ∑ γ ∈ P, w γ
    let rbar : κ → ℝ := fun c => (∑ γ ∈ P, w γ * r γ c) / W
    (∑ γ ∈ P, w γ * ∑ c ∈ C, (gi c - r γ c) ^ 2) =
      W * (∑ c ∈ C, (gi c - rbar c) ^ 2) +
        (1 / (2 * W)) *
          ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * ∑ c ∈ C, (r γ c - r γ' c) ^ 2 := by
  intro W rbar
  have hW' : W ≠ 0 := hW
  have hcoord : ∀ c ∈ C,
      (∑ γ ∈ P, w γ * (gi c - r γ c) ^ 2) =
        W * (gi c - rbar c) ^ 2 +
          (1 / (2 * W)) * ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * (r γ c - r γ' c) ^ 2 := by
    intro c _
    have hsum_r : ∑ γ ∈ P, w γ * r γ c = W * rbar c := by
      dsimp [rbar]
      rw [mul_div_cancel₀ _ hW']
    have hL : ∑ γ ∈ P, w γ * (gi c - r γ c) ^ 2 =
        W * (gi c) ^ 2 - 2 * gi c * (W * rbar c) + ∑ γ ∈ P, w γ * (r γ c) ^ 2 := by
      have h1 : ∀ γ ∈ P,
          w γ * (gi c - r γ c) ^ 2 =
            w γ * (gi c) ^ 2 - 2 * gi c * (w γ * r γ c) + w γ * (r γ c) ^ 2 := fun γ _ => by ring
      rw [Finset.sum_congr rfl h1, Finset.sum_add_distrib, Finset.sum_sub_distrib,
          ← Finset.sum_mul, ← Finset.mul_sum, hsum_r]
    have hD : ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * (r γ c - r γ' c) ^ 2 =
        2 * W * (∑ γ ∈ P, w γ * (r γ c) ^ 2) - 2 * (W * rbar c) ^ 2 := by
      have h1 : ∀ γ ∈ P, ∀ γ' ∈ P,
          w γ * w γ' * (r γ c - r γ' c) ^ 2 =
            (w γ * (r γ c) ^ 2) * w γ' - (2 * (w γ * r γ c)) * (w γ' * r γ' c) +
              w γ * (w γ' * (r γ' c) ^ 2) := fun _ _ _ _ => by ring
      calc
        ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * (r γ c - r γ' c) ^ 2
            = ∑ γ ∈ P, ∑ γ' ∈ P,
                ((w γ * (r γ c) ^ 2) * w γ' - (2 * (w γ * r γ c)) * (w γ' * r γ' c) +
                  w γ * (w γ' * (r γ' c) ^ 2)) :=
              Finset.sum_congr rfl fun γ hγ => Finset.sum_congr rfl fun γ' hγ' => h1 γ hγ γ' hγ'
        _ = (∑ γ ∈ P, w γ * (r γ c) ^ 2) * W -
              (2 * (∑ γ ∈ P, w γ * r γ c)) * (∑ γ' ∈ P, w γ' * r γ' c) +
              W * (∑ γ' ∈ P, w γ' * (r γ' c) ^ 2) := by
              simp_rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
                       ← Finset.sum_mul]
              rw [← Finset.mul_sum]
        _ = 2 * W * (∑ γ ∈ P, w γ * (r γ c) ^ 2) - 2 * (W * rbar c) ^ 2 := by
              rw [hsum_r]; ring
    rw [hL, hD]
    field_simp [hW']
    ring
  calc
    (∑ γ ∈ P, w γ * ∑ c ∈ C, (gi c - r γ c) ^ 2)
        = ∑ c ∈ C, ∑ γ ∈ P, w γ * (gi c - r γ c) ^ 2 := by
          simp_rw [Finset.mul_sum]; exact Finset.sum_comm
    _ = ∑ c ∈ C, (W * (gi c - rbar c) ^ 2 +
          (1 / (2 * W)) * ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * (r γ c - r γ' c) ^ 2) :=
          Finset.sum_congr rfl hcoord
    _ = W * (∑ c ∈ C, (gi c - rbar c) ^ 2) +
          (1 / (2 * W)) *
            ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * ∑ c ∈ C, (r γ c - r γ' c) ^ 2 := by
          rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          congr 2
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun γ _ => ?_
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun γ' _ => ?_
          rw [Finset.mul_sum]

/-- Nonnegativity of the Dirichlet elimination deficit whenever weights are nonnegative. -/
theorem dirichlet_deficit_nonneg {ι κ : Type*} (P : Finset ι) (C : Finset κ)
    (w : ι → ℝ) (r : ι → κ → ℝ) (hw : ∀ γ ∈ P, 0 ≤ w γ) (hW : 0 < ∑ γ ∈ P, w γ) :
    0 ≤ (1 / (2 * ∑ γ ∈ P, w γ)) *
          ∑ γ ∈ P, ∑ γ' ∈ P, w γ * w γ' * ∑ c ∈ C, (r γ c - r γ' c) ^ 2 := by
  refine mul_nonneg (by positivity) ?_
  refine Finset.sum_nonneg fun γ hγ => Finset.sum_nonneg fun γ' hγ' => ?_
  refine mul_nonneg (mul_nonneg (hw γ hγ) (hw γ' hγ')) ?_
  exact Finset.sum_nonneg fun c _ => sq_nonneg _

end WilsonInfrared
