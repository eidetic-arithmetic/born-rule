import BornRuleFromArithmetic

/-!
# Supplement: full statements of two results of the paper

* `real_splitting_not_nonneg`: a product of three linearly independent real linear
  forms, times a nonzero constant, is negative somewhere in every neighborhood of a
  point where the first form is positive and the other two vanish.
* `realEmbeddingRule_axioms`: the real-embedding rule `σ(xᵢ)² / ∑ⱼ σ(xⱼ)²` satisfies
  nonnegativity, normalization and Gram-block invariance.
* `realEmbeddingRule_not_law`: it does not extend to a `NativeProbLaw`, so it fails splitter invariance.
-/

namespace BornRuleFromArithmetic

open Matrix BigOperators Filter Topology

/-- A cubic with three linearly independent real linear factors takes negative values in
every neighborhood of a point `d` with `t₁ d > 0` and `t₂ d = t₃ d = 0`. -/
theorem real_splitting_not_nonneg (κ : ℝ) (hκ : κ ≠ 0)
    (t : Fin 3 → ((Fin 3 → ℝ) →ₗ[ℝ] ℝ)) (ht : LinearIndependent ℝ t)
    (d : Fin 3 → ℝ) (h0 : 0 < t 0 d) (h1 : t 1 d = 0) (h2 : t 2 d = 0)
    (S : Set (Fin 3 → ℝ)) (hS : S ∈ 𝓝 d) :
    ∃ y ∈ S, κ * t 0 y * t 1 y * t 2 y < 0 := by
  -- the three forms are jointly injective, hence jointly surjective
  have hsurj : Function.Surjective (LinearMap.pi t) := by
    rw [← LinearMap.injective_iff_surjective, ← LinearMap.ker_eq_bot, LinearMap.ker_pi]
    have hspan : Submodule.span ℝ (Set.range t) = ⊤ :=
      ht.span_eq_top_of_card_eq_finrank' (by simp [Subspace.dual_finrank_eq])
    rw [eq_bot_iff]
    intro x hx
    rw [Submodule.mem_bot]
    have hall : ∀ f : (Fin 3 → ℝ) →ₗ[ℝ] ℝ, f x = 0 := by
      intro f
      have hf : f ∈ Submodule.span ℝ (Set.range t) := hspan ▸ Submodule.mem_top
      induction hf using Submodule.span_induction with
      | mem g hg => obtain ⟨i, rfl⟩ := hg; simpa using (Submodule.mem_iInf _).mp hx i
      | zero => simp
      | add a b _ _ ha hb => simp [ha, hb]
      | smul c a _ ha => simp [ha]
    ext i
    simpa using hall (LinearMap.proj i)
  -- a direction on which the transverse product has the sign opposite to `κ`
  obtain ⟨s, hs⟩ : ∃ s : ℝ, κ * s < 0 := by
    rcases lt_or_gt_of_ne hκ with h | h
    · exact ⟨1, by linarith⟩
    · exact ⟨-1, by linarith⟩
  obtain ⟨w, hw⟩ := hsurj ![0, 1, s]
  have w0 : t 0 w = 0 := by simpa using congrFun hw 0
  have w1 : t 1 w = 1 := by simpa using congrFun hw 1
  have w2 : t 2 w = s := by simpa using congrFun hw 2
  have hc : Tendsto (fun ε : ℝ => d + ε • w) (𝓝[>] 0) (𝓝 d) := by
    have : Continuous fun ε : ℝ => d + ε • w := by fun_prop
    simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
  obtain ⟨ε, hmem, hε⟩ := ((hc.eventually hS).and self_mem_nhdsWithin).exists
  refine ⟨d + ε • w, hmem, ?_⟩
  have hε' : (0 : ℝ) < ε := hε
  simp only [map_add, map_smul, smul_eq_mul, h1, h2, w0, w1, w2]
  have : 0 < t 0 d * ε ^ 2 := by positivity
  nlinarith [mul_neg_of_pos_of_neg this hs]

/-- The real-embedding rule. -/
noncomputable def realEmbeddingRule {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (i : Fin h) : ℝ :=
  σ (qToR (x i)) ^ 2 / ∑ j, σ (qToR (x j)) ^ 2

lemma sum_σ_sq_eq {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (J : Finset (Fin h)) :
    ∑ i ∈ J, σ (qToR (x i)) ^ 2 =
      ∑ r : Fin 3, ∑ s : Fin 3, θ ^ (r : ℕ) * θ ^ (s : ℕ) *
        (((∑ i ∈ J, Matrix.vecMulVec (x i) (x i)) r s : ℚ) : ℝ) := by
  simp only [Matrix.sum_apply, Rat.cast_sum, Finset.mul_sum]
  simp_rw [Finset.sum_comm (t := J)]
  apply Finset.sum_congr rfl
  intro i _
  simp only [Fin.sum_univ_three, Matrix.vecMulVec_apply, σ, qToR]
  push_cast
  simp
  ring

/-- The real-embedding rule is a nonnegative normalized law with Gram-block invariance. -/
theorem realEmbeddingRule_axioms :
    (∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (i : Fin h), 0 ≤ realEmbeddingRule x i) ∧
    (∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)), (∃ i, x i ≠ 0) →
      ∑ i, realEmbeddingRule x i = 1) ∧
    (∀ {h₁ h₂ : ℕ} (x₁ : Fin h₁ → (Fin 3 → ℚ)) (J₁ : Finset (Fin h₁))
      (x₂ : Fin h₂ → (Fin 3 → ℚ)) (J₂ : Finset (Fin h₂)),
      (∑ i ∈ J₁, Matrix.vecMulVec (x₁ i) (x₁ i)) =
        (∑ i ∈ J₂, Matrix.vecMulVec (x₂ i) (x₂ i)) →
      Gram3 x₁ = Gram3 x₂ →
      ∑ i ∈ J₁, realEmbeddingRule x₁ i = ∑ i ∈ J₂, realEmbeddingRule x₂ i) := by
  refine ⟨fun x i => by unfold realEmbeddingRule; positivity, fun x hx => ?_, ?_⟩
  · unfold realEmbeddingRule
    rw [← Finset.sum_div]
    obtain ⟨i₀, hi₀⟩ := hx
    have : 0 < σ (qToR (x i₀)) ^ 2 := by
      have := σ_ne_zero_of_ne_zero hi₀
      positivity
    exact div_self (ne_of_gt (Finset.sum_pos' (fun j _ => sq_nonneg _)
      ⟨i₀, Finset.mem_univ i₀, this⟩))
  · intro h₁ h₂ x₁ J₁ x₂ J₂ hJ hG
    have hG' : (∑ i ∈ Finset.univ, Matrix.vecMulVec (x₁ i) (x₁ i)) =
        (∑ i ∈ Finset.univ, Matrix.vecMulVec (x₂ i) (x₂ i)) := hG
    unfold realEmbeddingRule
    rw [← Finset.sum_div, ← Finset.sum_div, sum_σ_sq_eq x₁ J₁, sum_σ_sq_eq x₂ J₂,
      sum_σ_sq_eq x₁ Finset.univ, sum_σ_sq_eq x₂ Finset.univ, hJ, hG']

/-- The real-embedding rule does not extend to a native probability law, so it must fail
the one remaining axiom, splitter invariance. -/
theorem realEmbeddingRule_not_law :
    ¬ ∃ P : NativeProbLaw, ∀ {h : ℕ} (x : Fin h → (Fin 3 → ℚ)) (hx : ∃ i, x i ≠ 0)
      (i : Fin h), P.prob x hx i = realEmbeddingRule x i := by
  rintro ⟨P, hP⟩
  let x : Fin 2 → (Fin 3 → ℚ) := ![![1, 0, 0], ![1, 1, 0]]
  have hx : ∃ i, x i ≠ 0 := ⟨0, fun h => by simpa [x] using congrFun h 0⟩
  have h := (hP x hx 1).symm.trans (born_rule_uniqueness P x hx 1)
  exact realEmbeddingRule_countermodel
    (by simpa [x, realEmbeddingRule_isPreSplitterLaw, bornRule_isValid, realEmbeddingRule] using h)

end BornRuleFromArithmetic
