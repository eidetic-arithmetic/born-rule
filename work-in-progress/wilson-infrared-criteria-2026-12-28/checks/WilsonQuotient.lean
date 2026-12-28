import Mathlib.Algebra.Group.Fin.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Fintype.Card
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Additive identity transfer and positive reweighting for the Wilson quotient

The first estimate uses normalized short-term equality at a reference configuration
and equality of short-term increments within a common local chart. The large-period
additive identity and the remainder estimates are hypotheses. The integral comparison
uses a nonnegative pushed density, a real bounded exponent and integrability.
-/

open scoped BigOperators

namespace WilsonQuotient

section LinkUpdates

variable {I J A : Type*} [DecidableEq I] [DecidableEq J]

/-- A single-link oscillation bound controls the full oscillation on a finite link
space, by updating each link once. -/
theorem abs_change_le_card_mul [Fintype I] (f : (I → A) → ℝ) (δ : ℝ)
    (h : ∀ x i a, |f (Function.update x i a) - f x| ≤ δ) (x y : I → A) :
    |f y - f x| ≤ (Fintype.card I : ℝ) * δ := by
  let splice (s : Finset I) (i : I) := if i ∈ s then y i else x i
  have hsplice (s : Finset I) : |f (splice s) - f x| ≤ (s.card : ℝ) * δ := by
    induction s using Finset.induction_on with
    | empty => simp [splice]
    | @insert i s hi ih =>
      have hupdate : splice (insert i s) = Function.update (splice s) i (y i) := by
        funext j
        by_cases hj : j = i
        · subst j
          simp [splice]
        · simp [splice, hj, Function.update_of_ne]
      calc
        |f (splice (insert i s)) - f x|
            ≤ |f (splice (insert i s)) - f (splice s)| + |f (splice s) - f x| :=
              abs_sub_le _ _ _
        _ ≤ δ + (s.card : ℝ) * δ := add_le_add (hupdate ▸ h (splice s) i (y i)) ih
        _ = ((insert i s).card : ℝ) * δ := by
              rw [Finset.card_insert_of_notMem hi, Nat.cast_add, Nat.cast_one]
              ring
  simpa [splice] using hsplice Finset.univ

/-- The four positively oriented links incident from each site of a periodic four-cube. -/
abbrev Links (q : ℕ) := (Fin 4 → Fin q) × Fin 4

@[simp] theorem card_links (q : ℕ) : Fintype.card (Links q) = 4 * q ^ 4 := by
  simp [Links, mul_comm]

/-- Embed the same offset box in any period at least its width. Addition in
`Fin q` implements the periodic translation in each coordinate. -/
def boxLinks {width q : ℕ} (hw : width ≤ q) (corner : Fin 4 → Fin q) :
    Links width ↪ Links q where
  toFun e := (fun d => corner d + Fin.castLE hw (e.1 d), e.2)
  inj' := by
    intro a b hab
    apply Prod.ext
    · funext d
      apply Fin.ext
      have hcoord := congrFun (congrArg Prod.fst hab) d
      change corner d + Fin.castLE hw (a.1 d) = corner d + Fin.castLE hw (b.1 d) at hcoord
      exact congrArg (fun e : Fin q => e.val) (add_left_cancel hcoord)
    · exact congrArg (fun e : Links q => e.2) hab

/-- A pair of chart embeddings extends any small assignment to a large assignment
by filling unused large links from `base`. The same update on each period agrees on
all the chart's reads. The two charts may be chosen anew for each marked link. -/
theorem exists_chart_extension {C : Type*} (small : C ↪ I) (large : C ↪ J) (i : C)
    (x : I → A) (a : A) (base : J → A) :
    ∃ y : J → A, (∀ j : C, y (large j) = x (small j)) ∧
      (∀ j : C, Function.update y (large i) a (large j) =
        Function.update x (small i) a (small j)) := by
  classical
  let y := Function.extend large (fun j : C => x (small j)) base
  have hy (j : C) : y (large j) = x (small j) := large.injective.extend_apply _ _ _
  refine ⟨y, hy, fun j => ?_⟩
  by_cases hji : j = i
  · subst j
    simp
  · rw [Function.update_of_ne (large.injective.ne hji),
      Function.update_of_ne (small.injective.ne hji), hy]

/-- The short terms whose values can change have been placed in a common list
`terms`. If each pair agrees on assignments matching on the chart, their increments
match after extending the assignment. Terms are indexed by labels, so repeated
supports can occur. -/
theorem chart_short_increments {C K : Type*} (small : C ↪ I) (large : C ↪ J)
    (i : C) (terms : Finset K) (Sq : K → (I → A) → ℝ) (Sn : K → (J → A) → ℝ)
    (hlocal : ∀ k ∈ terms, ∀ x y, (∀ j : C, y (large j) = x (small j)) → Sq k x = Sn k y)
    (x : I → A) (a : A) (base : J → A) : ∃ y : J → A,
    (∑ k ∈ terms, (Sq k (Function.update x (small i) a) - Sq k x)) =
      ∑ k ∈ terms, (Sn k (Function.update y (large i) a) - Sn k y) := by
  obtain ⟨y, hbefore, hafter⟩ := exists_chart_extension small large i x a base
  refine ⟨y, Finset.sum_congr rfl fun k hk => ?_⟩
  rw [hlocal k hk _ _ hafter, hlocal k hk _ _ hbefore]

/-- Unchanged terms outside the affected list contribute zero to a short sum's
increment. A full read set, including flag-test links, suffices for the unchanged
condition. -/
theorem sum_increment_eq_affected {K : Type*} (all affected : Finset K)
    (hsub : affected ⊆ all) (terms : K → (I → A) → ℝ) (x : I → A) (i : I) (a : A)
    (hunchanged : ∀ k ∈ all, k ∉ affected → terms k (Function.update x i a) = terms k x) :
    (∑ k ∈ all, terms k (Function.update x i a)) - (∑ k ∈ all, terms k x) =
      ∑ k ∈ affected, (terms k (Function.update x i a) - terms k x) := by
  rw [← Finset.sum_sub_distrib]
  exact (Finset.sum_subset hsub (fun k hk hn => sub_eq_zero.mpr (hunchanged k hk hn))).symm

/-- Equation (7). The short increments are matched one link at a time, with the large
configuration and its changed link permitted to depend on each small update. This
matches changes of the whole short sum, including any changes in eligibility. The
remainder bounds are the normalized value at the reference configuration and the
unnormalized change of the sum for a single link. -/
theorem additive_identity_transfer [Fintype I] (q n : ℕ) (hq : 0 < q) (hn : 0 < n)
    (hcard : Fintype.card I = 4 * q ^ 4) (η wq wn : ℝ)
    (Sq Rq : (I → A) → ℝ) (Sn Rn : (J → A) → ℝ) (x₀ : I → A) (y₀ : J → A)
    (hzero : ∀ y, wn * (n : ℝ) ^ 4 + Sn y + Rn y = 0)
    (hscalar : |wq - wn| ≤ η)
    (hshort : Sq x₀ / (q : ℝ) ^ 4 = Sn y₀ / (n : ℝ) ^ 4)
    (hRq₀ : |Rq x₀ / (q : ℝ) ^ 4| ≤ η) (hRn₀ : |Rn y₀ / (n : ℝ) ^ 4| ≤ η)
    (hRq : ∀ x i a, |Rq (Function.update x i a) - Rq x| ≤ η)
    (hRn : ∀ y j a, |Rn (Function.update y j a) - Rn y| ≤ η)
    (hmatch : ∀ x i a, ∃ y j,
      Sq (Function.update x i a) - Sq x = Sn (Function.update y j a) - Sn y)
    (x : I → A) : |wq * (q : ℝ) ^ 4 + Sq x + Rq x| ≤ 11 * (q : ℝ) ^ 4 * η := by
  let Q : ℝ := (q : ℝ) ^ 4
  let N : ℝ := (n : ℝ) ^ 4
  let D (x : I → A) : ℝ := wq * Q + Sq x + Rq x
  have hQ : 0 < Q := by dsimp [Q]; positivity
  have hN : 0 < N := by dsimp [N]; positivity
  have hzero₀ : wn + Sn y₀ / N + Rn y₀ / N = 0 := by
    have h := congrArg (fun z : ℝ => z / N) (hzero y₀)
    change (wn * N + Sn y₀ + Rn y₀) / N = 0 / N at h
    simpa only [add_div, mul_div_cancel_right₀ _ hN.ne', zero_div] using h
  have hnormal : D x₀ / Q = (wq - wn) + (Rq x₀ / Q - Rn y₀ / N) := by
    have hshort' : Sq x₀ / Q = Sn y₀ / N := hshort
    simp only [D, add_div, mul_div_cancel_right₀ _ hQ.ne', hshort']
    linarith only [hzero₀]
  have hanchor : |D x₀| ≤ Q * (3 * η) := by
    have h := calc
      |D x₀ / Q| = |(wq - wn) + (Rq x₀ / Q - Rn y₀ / N)| := congrArg abs hnormal
      _ ≤ |wq - wn| + (|Rq x₀ / Q| + |Rn y₀ / N|) :=
        (abs_add_le _ _).trans (add_le_add le_rfl (abs_sub _ _))
      _ ≤ 3 * η := by linarith only [hscalar, hRq₀, hRn₀]
    rw [abs_div, abs_of_pos hQ] at h
    rw [mul_comm Q]
    exact (div_le_iff₀ hQ).mp h
  have hstep (z : I → A) (i : I) (a : A) :
      |D (Function.update z i a) - D z| ≤ 2 * η := by
    obtain ⟨y, j, hy⟩ := hmatch z i a
    have hcancel : Sn (Function.update y j a) - Sn y =
        -(Rn (Function.update y j a) - Rn y) := by
      linarith only [hzero y, hzero (Function.update y j a)]
    have hdiff : D (Function.update z i a) - D z =
        (Sq (Function.update z i a) - Sq z) + (Rq (Function.update z i a) - Rq z) := by
      dsimp [D]
      ring
    rw [hdiff, hy, hcancel]
    exact (abs_add_le _ _).trans (by rw [abs_neg]; linarith only [hRq z i a, hRn y j a])
  have hosc := abs_change_le_card_mul D (2 * η) hstep x₀ x
  rw [hcard, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_pow] at hosc
  change |D x| ≤ 11 * Q * η
  calc
    |D x| = |(D x - D x₀) + D x₀| := by rw [sub_add_cancel]
    _ ≤ |D x - D x₀| + |D x₀| := abs_add_le _ _
    _ ≤ 11 * Q * η := by
      have h := add_le_add hosc hanchor
      change |D x - D x₀| + |D x₀| ≤ 4 * Q * (2 * η) + Q * (3 * η) at h
      convert h using 1
      ring

end LinkUpdates

section Reweighting

open MeasureTheory

variable {X : Type*} [MeasurableSpace X] {μ : Measure X}

/-- Two-sided multiplicative control of a positive mass gives an additive bound
on its logarithm. Positivity of the reference mass follows from the upper bound. -/
theorem log_mass_bound_of_exp_bounds {new old δ : ℝ} (hnew : 0 < new)
    (hlower : Real.exp (-δ) * old ≤ new) (hupper : new ≤ Real.exp δ * old) :
    0 < old ∧ |Real.log new - Real.log old| ≤ δ := by
  have hold : 0 < old := pos_of_mul_pos_right (hnew.trans_le hupper) (Real.exp_pos _).le
  refine ⟨hold, abs_le.mpr ⟨?_, ?_⟩⟩
  · have hlog := Real.log_le_log (mul_pos (Real.exp_pos _) hold) hlower
    rw [Real.log_mul (Real.exp_ne_zero _) hold.ne', Real.log_exp] at hlog
    linarith only [hlog]
  · have hlog := Real.log_le_log hnew hupper
    rw [Real.log_mul (Real.exp_ne_zero _) hold.ne', Real.log_exp] at hlog
    linarith only [hlog]

/-- Dropping a bounded exponential factor from a positive push preserves
nonnegativity and positivity of the mass, and changes the log mass by at most
the bound on the exponent. The reweighting and nonnegativity may hold almost
everywhere. -/
theorem positive_reweighting_log_bound {f g D : X → ℝ} {δ : ℝ}
    (hf : Integrable f μ) (hg : Integrable g μ)
    (hg_nonneg : ∀ᵐ x ∂μ, 0 ≤ g x)
    (hweight : ∀ᵐ x ∂μ, g x = Real.exp (D x) * f x)
    (hbound : ∀ᵐ x ∂μ, |D x| ≤ δ) (hpos : 0 < ∫ x, g x ∂μ) :
    (∀ᵐ x ∂μ, 0 ≤ f x) ∧ 0 < (∫ x, f x ∂μ) ∧
      |Real.log (∫ x, g x ∂μ) - Real.log (∫ x, f x ∂μ)| ≤ δ := by
  have hf_nonneg : ∀ᵐ x ∂μ, 0 ≤ f x := by
    filter_upwards [hg_nonneg, hweight] with x hnonneg hw
    rw [hw] at hnonneg
    exact nonneg_of_mul_nonneg_right hnonneg (Real.exp_pos _)
  have hlower : Real.exp (-δ) * (∫ x, f x ∂μ) ≤ ∫ x, g x ∂μ := by
    rw [← integral_const_mul]
    apply integral_mono_ae (hf.const_mul _) hg
    filter_upwards [hf_nonneg, hweight, hbound] with x hnonneg hw hb
    rw [hw]
    exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (abs_le.mp hb).1) hnonneg
  have hupper : (∫ x, g x ∂μ) ≤ Real.exp δ * (∫ x, f x ∂μ) := by
    rw [← integral_const_mul]
    apply integral_mono_ae hg (hf.const_mul _)
    filter_upwards [hf_nonneg, hweight, hbound] with x hnonneg hw hb
    rw [hw]
    exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (abs_le.mp hb).2) hnonneg
  exact ⟨hf_nonneg, log_mass_bound_of_exp_bounds hpos hlower hupper⟩

/-- The log-mass errors from successive mass-preserving pushes add. `Z` lists the
masses in the order of the pushes, and `δ k` bounds the error of push `k`. -/
theorem log_mass_telescope (Z δ : ℕ → ℝ) (m : ℕ)
    (hstep : ∀ k < m, |Real.log (Z (k + 1)) - Real.log (Z k)| ≤ δ k) :
    |Real.log (Z m) - Real.log (Z 0)| ≤ ∑ k ∈ Finset.range m, δ k := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ]
    calc
      |Real.log (Z (m + 1)) - Real.log (Z 0)| ≤
          |Real.log (Z (m + 1)) - Real.log (Z m)| + |Real.log (Z m) - Real.log (Z 0)| :=
        abs_sub_le _ _ _
      _ ≤ δ m + ∑ k ∈ Finset.range m, δ k :=
        add_le_add (hstep m (Nat.lt_succ_self m)) (ih fun k hk => hstep k (Nat.lt_succ_of_lt hk))
      _ = _ := add_comm _ _

/-- Descend through possibly different measure spaces. Each push preserves mass
and nonnegativity. After dropping its bounded factor, the resulting density
stays nonnegative with positive mass, and all log errors telescope. -/
theorem positive_reweighting_chain {Y : ℕ → Type*} [∀ k, MeasurableSpace (Y k)]
    (m : ℕ) (μ : ∀ k, Measure (Y k)) (f g D : ∀ k, Y k → ℝ) (δ : ℕ → ℝ)
    (hf : ∀ k ≤ m, Integrable (f k) (μ k)) (hg : ∀ k < m, Integrable (g k) (μ k))
    (hnonneg : ∀ k < m, (∀ᵐ x ∂(μ (k + 1)), 0 ≤ f (k + 1) x) →
      ∀ᵐ x ∂(μ k), 0 ≤ g k x)
    (hpres : ∀ k < m, (∫ x, g k x ∂(μ k)) = ∫ x, f (k + 1) x ∂(μ (k + 1)))
    (hweight : ∀ k < m, ∀ᵐ x ∂(μ k), g k x = Real.exp (D k x) * f k x)
    (hbound : ∀ k < m, ∀ᵐ x ∂(μ k), |D k x| ≤ δ k)
    (hfinal_nonneg : ∀ᵐ x ∂(μ m), 0 ≤ f m x) (hfinal_pos : 0 < ∫ x, f m x ∂(μ m)) :
    (∀ k ≤ m, (∀ᵐ x ∂(μ k), 0 ≤ f k x) ∧ 0 < ∫ x, f k x ∂(μ k)) ∧
      |Real.log (∫ x, f m x ∂(μ m)) - Real.log (∫ x, f 0 x ∂(μ 0))| ≤
        ∑ k ∈ Finset.range m, δ k := by
  let Z (k : ℕ) := ∫ x, f k x ∂(μ k)
  let Pos (k : ℕ) := (∀ᵐ x ∂(μ k), 0 ≤ f k x) ∧ 0 < Z k
  have step (k : ℕ) (hk : k < m) (hp : Pos (k + 1)) :
      Pos k ∧ |Real.log (Z (k + 1)) - Real.log (Z k)| ≤ δ k := by
    have hpush_pos : 0 < ∫ x, g k x ∂(μ k) := by
      rw [hpres k hk]
      exact hp.2
    obtain ⟨hn, hpos, hlog⟩ := positive_reweighting_log_bound (hf k hk.le) (hg k hk)
      (hnonneg k hk hp.1) (hweight k hk) (hbound k hk) hpush_pos
    rw [hpres k hk] at hlog
    exact ⟨⟨hn, hpos⟩, hlog⟩
  have pos (k : ℕ) (hk : k ≤ m) : Pos k :=
    Nat.decreasingInduction (motive := fun i _ => Pos i)
      (fun i hi hp => (step i hi hp).1) ⟨hfinal_nonneg, hfinal_pos⟩ hk
  exact ⟨pos, log_mass_telescope Z δ m fun k hk => (step k hk (pos (k + 1) hk)).2⟩

end Reweighting

/-- A finite subset expansion with constant empty response has a difference from
argument zero bounded by the argument times the total majorant. This is the Paid
estimate at argument `t = 1 / λ` in Wilson quotient §4. -/
theorem paid_difference_le {Slot : Type*} [DecidableEq Slot] (slots : Finset Slot)
    (g : Finset Slot → ℝ → ℝ) (price : Finset Slot → ℝ) (c t : ℝ)
    (ht₀ : 0 ≤ t) (ht₁ : t ≤ 1)
    (hempty : g ∅ t = g ∅ 0)
    (hprice : ∀ s ∈ slots.powerset, |g s t| ≤ price s)
    (hcap : (∑ s ∈ slots.powerset, price s) ≤ c) :
    |(∑ s ∈ slots.powerset, t ^ s.card * g s t) -
      (∑ s ∈ slots.powerset, (0 : ℝ) ^ s.card * g s 0)| ≤ t * c := by
  let nonempty := slots.powerset.erase ∅
  let contribution (z : ℝ) (s : Finset Slot) := z ^ s.card * g s z
  have hsplit (z : ℝ) : (∑ s ∈ slots.powerset, contribution z s) =
      (∑ s ∈ nonempty, contribution z s) + g ∅ z := by
    simp [nonempty, contribution]
  have hcard (s : Finset Slot) (hs : s ∈ nonempty) : s.card ≠ 0 :=
    Finset.card_ne_zero.mpr (Finset.nonempty_iff_ne_empty.mpr (Finset.ne_of_mem_erase hs))
  have hzero : (∑ s ∈ nonempty, contribution 0 s) = 0 := by
    apply Finset.sum_eq_zero
    intro s hs
    simp [contribution, zero_pow (hcard s hs)]
  change |(∑ s ∈ slots.powerset, contribution t s) -
      (∑ s ∈ slots.powerset, contribution 0 s)| ≤ t * c
  rw [hsplit t, hsplit 0, hzero, zero_add, hempty, add_sub_cancel_right]
  calc
    |∑ s ∈ nonempty, contribution t s| ≤ ∑ s ∈ nonempty, |contribution t s| :=
      Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ s ∈ nonempty, t * price s := by
      apply Finset.sum_le_sum
      intro s hs
      have hpow : t ^ s.card ≤ t := by
        obtain ⟨k, hk⟩ := Nat.exists_eq_succ_of_ne_zero (hcard s hs)
        rw [hk, pow_succ']
        exact mul_le_of_le_one_right ht₀ (pow_le_one₀ ht₀ ht₁)
      have hp := hprice s (Finset.mem_of_mem_erase hs)
      change |t ^ s.card * g s t| ≤ t * price s
      rw [abs_mul, abs_of_nonneg (pow_nonneg ht₀ _)]
      exact mul_le_mul hpow hp (abs_nonneg _) ht₀
    _ = t * (∑ s ∈ nonempty, price s) := (Finset.mul_sum _ _ _).symm
    _ ≤ t * c := by
      apply mul_le_mul_of_nonneg_left _ ht₀
      refine (Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _) ?_).trans hcap
      intro s hs _
      exact (abs_nonneg _).trans (hprice s hs)

end WilsonQuotient
