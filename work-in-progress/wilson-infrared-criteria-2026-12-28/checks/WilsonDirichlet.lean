import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Pi
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Topology.Algebra.InfiniteSum.Real

/-!
# Finite Dirichlet identities for a Wilson crossing

The free and retained sites are the two summands of the vertex type. Each
assigned edge carries an orthogonal real transport. The exact completion is
proved on the ambient real inner-product space of the link matrices.
-/

open scoped BigOperators

namespace WilsonDirichlet

variable {I J A E : Type*} [AddCommGroup E] [Module ℝ E]

/-- The energy uses one chosen orientation for each assigned edge. -/
structure ConnectionGraph (I J A E : Type*) [AddCommGroup E] [Module ℝ E] where
  src : A → I ⊕ J
  dst : A → I ⊕ J
  transport : A → E →ₗ[ℝ] E

/-- The squared length for the real bilinear form of the link matrices. -/
def sqLen (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (x : E) : ℝ := B x x

private theorem sqLen_add (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, B x y = B y x) (x y : E) :
    sqLen B (x + y) = sqLen B x + 2 * B x y + sqLen B y := by
  simp only [sqLen, map_add, LinearMap.add_apply]
  rw [hsymm y x]
  ring

private theorem sqLen_smul (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (t : ℝ) (x : E) :
    sqLen B (t • x) = t ^ 2 * sqLen B x := by
  simp only [sqLen, map_smul, LinearMap.smul_apply, smul_eq_mul]
  ring

private theorem sqLen_sub_rev (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (x y : E) :
    sqLen B (x - y) = sqLen B (y - x) := by
  rw [show x - y = (-1 : ℝ) • (y - x) by simp, sqLen_smul]
  ring

private theorem sqLen_sub (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, B x y = B y x) (x y : E) :
    sqLen B (x - y) = sqLen B x + sqLen B y - 2 * B x y := by
  simp only [sqLen, map_sub, LinearMap.sub_apply]
  rw [hsymm y x]
  ring

/-- Cauchy–Schwarz for the positive real bilinear form on the link matrices. -/
theorem abs_pairing_le (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, B x y = B y x) (hpos : ∀ x, 0 ≤ sqLen B x) (x y : E) :
    |B x y| ≤ √(sqLen B x) * √(sqLen B y) := by
  have hd : discrim (sqLen B x) (2 * B x y) (sqLen B y) ≤ 0 := by
    apply discrim_le_zero
    intro t
    have h := hpos (t • x + y)
    rw [sqLen_add B hsymm, sqLen_smul, map_smul, LinearMap.smul_apply, smul_eq_mul] at h
    linarith only [show sqLen B x * (t * t) + (2 * B x y) * t + sqLen B y =
      t ^ 2 * sqLen B x + 2 * (t * B x y) + sqLen B y by ring, h]
  have hsq : (B x y) ^ 2 ≤ sqLen B x * sqLen B y := by
    unfold discrim at hd
    linarith
  apply (sq_le_sq₀ (abs_nonneg _) (by positivity)).mp
  rw [sq_abs, mul_pow, Real.sq_sqrt (hpos x), Real.sq_sqrt (hpos y)]
  exact hsq

/-- Reverse triangle inequality in squared form. -/
theorem scalar_discrepancy_le (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, B x y = B y x) (hpos : ∀ x, 0 ≤ sqLen B x) (x y : E) :
    (√(sqLen B x) - √(sqLen B y)) ^ 2 ≤ sqLen B (x - y) := by
  have hprod := (le_abs_self (B x y)).trans (abs_pairing_le B hsymm hpos x y)
  rw [sqLen_sub B hsymm]
  nlinarith only [hprod, Real.sq_sqrt (hpos x), Real.sq_sqrt (hpos y)]

namespace ConnectionGraph

variable [Fintype A] (G : ConnectionGraph I J A E) (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)

/-- Edge displacement with the retained values `b` held fixed. -/
def residual (b : J → E) (x : I → E) (a : A) : E :=
  Sum.elim x b (G.src a) - G.transport a (Sum.elim x b (G.dst a))

/-- Crossing energy on the ambient affine space with prescribed boundary. -/
noncomputable def energy (b : J → E) (x : I → E) : ℝ :=
  (∑ a, sqLen B (G.residual b x a)) / 2

/-- First variation at `m` paired against a variation vanishing on retained sites. -/
noncomputable def pairing (b : J → E) (m v : I → E) : ℝ :=
  ∑ a, B (G.residual b m a) (G.residual 0 v a)

omit [Module ℝ E] in
private theorem extend_add (b : J → E) (m v : I → E) (p : I ⊕ J) :
    Sum.elim (m + v) b p = Sum.elim m b p + Sum.elim v (0 : J → E) p := by
  cases p <;> simp

private theorem extend_smul (v : I → E) (t : ℝ) (p : I ⊕ J) :
    Sum.elim (t • v) (0 : J → E) p = t • Sum.elim v (0 : J → E) p := by
  cases p <;> simp

omit [Fintype A] in
private theorem residual_add (b : J → E) (m v : I → E) (a : A) :
    G.residual b (m + v) a = G.residual b m a + G.residual 0 v a := by
  simp only [residual, extend_add, map_add]
  abel

omit [Fintype A] in
private theorem residual_smul (v : I → E) (t : ℝ) (a : A) :
    G.residual 0 (t • v) a = t • G.residual 0 v a := by
  simp only [residual, extend_smul, map_smul, smul_sub]

/-- Expansion before imposing the normal equation. The energy of `v` with
zero retained values is half the Dirichlet quadratic form. -/
theorem energy_add (hsymm : ∀ x y, B x y = B y x) (b : J → E) (m v : I → E) :
    G.energy B b (m + v) = G.energy B b m + G.pairing B b m v + G.energy B 0 v := by
  simp only [energy, pairing, residual_add, sqLen_add B hsymm, Finset.sum_add_distrib,
    ← Finset.mul_sum]
  ring

private theorem energy_nonneg (hpos : ∀ x, 0 ≤ sqLen B x) (b : J → E) (x : I → E) : 0 ≤ G.energy B b x :=
  div_nonneg (Finset.sum_nonneg fun _ _ => hpos _) (by norm_num)

private theorem energy_smul (v : I → E) (t : ℝ) :
    G.energy B 0 (t • v) = t ^ 2 * G.energy B 0 v := by
  simp only [energy, residual_smul, sqLen_smul,
    ← Finset.mul_sum]
  ring

private theorem pairing_smul (b : J → E) (m v : I → E) (t : ℝ) :
    G.pairing B b m (t • v) = t * G.pairing B b m v := by
  simp only [pairing, residual_smul, map_smul, smul_eq_mul, Finset.mul_sum]

/-- A free-site minimizer satisfies the normal equation and conversely. -/
theorem isMin_iff_pairing_eq_zero (hsymm : ∀ x y, B x y = B y x)
    (hpos : ∀ x, 0 ≤ sqLen B x) (b : J → E) (m : I → E) :
    (∀ x, G.energy B b m ≤ G.energy B b x) ↔ (∀ v, G.pairing B b m v = 0) := by
  constructor
  · intro h v
    let C := G.pairing B b m v
    let D := G.energy B 0 v
    have hD : 0 ≤ D := G.energy_nonneg B hpos 0 v
    have hp : 0 < D + 1 := by linarith
    let t := -C / (D + 1)
    have ht := h (m + t • v)
    rw [G.energy_add B hsymm, G.pairing_smul B, G.energy_smul B] at ht
    change G.energy B b m ≤ G.energy B b m + t * C + t ^ 2 * D at ht
    have ht0 : 0 ≤ t * C + t ^ 2 * D := by linarith
    have hm := mul_nonneg ht0 (sq_nonneg (D + 1))
    have hs : (t * C + t ^ 2 * D) * (D + 1) ^ 2 = -(C ^ 2) := by
      dsimp [t]
      field_simp
      ring
    rw [hs] at hm
    have hC : C = 0 := by nlinarith [sq_nonneg C]
    exact hC
  · intro h x
    have hx : m + (x - m) = x := by abel
    rw [← hx, G.energy_add B hsymm, h, add_zero]
    exact le_add_of_nonneg_right (G.energy_nonneg B hpos 0 _)

/-- Exact Dirichlet completion (4) for any ambient minimizer. -/
theorem energy_eq_min_add_dirichlet (hsymm : ∀ x y, B x y = B y x)
    (hpos : ∀ x, 0 ≤ sqLen B x) (b : J → E) (m : I → E)
    (hm : ∀ y, G.energy B b m ≤ G.energy B b y) (x : I → E) :
    G.energy B b x = G.energy B b m + G.energy B 0 (x - m) := by
  have h := G.energy_add B hsymm b m (x - m)
  have hx : m + (x - m) = x := by abel
  rw [hx, (G.isMin_iff_pairing_eq_zero B hsymm hpos b m).mp hm, add_zero] at h
  exact h

/-- Strict positivity of the homogeneous Dirichlet form gives uniqueness
of the ambient minimizing extension. -/
theorem minimizer_unique (hsymm : ∀ x y, B x y = B y x) (hpos : ∀ x, 0 ≤ sqLen B x)
    (hstrict : ∀ v ≠ 0, 0 < G.energy B 0 v) (b : J → E) (m n : I → E)
    (hm : ∀ y, G.energy B b m ≤ G.energy B b y)
    (hn : ∀ y, G.energy B b n ≤ G.energy B b y) : m = n := by
  have heq := G.energy_eq_min_add_dirichlet B hsymm hpos b m hm n
  by_contra hne
  have hstrict' := hstrict (n - m) (sub_ne_zero.mpr fun h => hne h.symm)
  linarith [hn m]

/-- At a minimizing extension, the energy equals half its boundary
pairing. `residual b 0` is the edge field of the boundary values extended
by zero. This is the Schur complement in quadratic form. -/
theorem energy_eq_boundary_pairing (hsymm : ∀ x y, B x y = B y x)
    (hpos : ∀ x, 0 ≤ sqLen B x) (b : J → E) (m : I → E)
    (hm : ∀ y, G.energy B b m ≤ G.energy B b y) :
    G.energy B b m = (∑ a, B (G.residual b m a) (G.residual b 0 a)) / 2 := by
  have hd := (G.isMin_iff_pairing_eq_zero B hsymm hpos b m).mp hm m
  have hsplit (a : A) : G.residual b m a = G.residual b 0 a + G.residual 0 m a := by
    simpa only [zero_add] using G.residual_add b 0 m a
  have hsum : (∑ a, sqLen B (G.residual b m a)) =
      (∑ a, B (G.residual b m a) (G.residual b 0 a)) + G.pairing B b m m := by
    rw [pairing, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun a _ => by rw [← map_add, ← hsplit, sqLen]
  rw [energy, hsum, hd, add_zero]

/-- Scalar Dirichlet energy on the lengths of the extended vertex values
is dominated by the connection energy, including edges to retained sites. -/
theorem scalar_energy_le (hsymm : ∀ x y, B x y = B y x) (hpos : ∀ x, 0 ≤ sqLen B x)
    (hiso : ∀ a x, sqLen B (G.transport a x) = sqLen B x) (b : J → E) (x : I → E) :
    (∑ a, (√(sqLen B (Sum.elim x b (G.src a))) - √(sqLen B (Sum.elim x b (G.dst a)))) ^ 2) / 2 ≤
      G.energy B b x := by
  apply div_le_div_of_nonneg_right _ (by norm_num)
  refine Finset.sum_le_sum fun a _ => ?_
  simpa only [residual, hiso] using scalar_discrepancy_le B hsymm hpos
    (Sum.elim x b (G.src a)) (G.transport a (Sum.elim x b (G.dst a)))

end ConnectionGraph

section PacketCharge

variable {F K : Type*} [Fintype F] [Nonempty F] [Fintype A] [DecidableEq K]

/-- All frames contribute the full assigned-face price before averaging.
The geometric input in (13) gives a distinct inventory key for every
assigned face in each frame, with exactly the stated contribution. -/
theorem assigned_prices_le_average_charge (inventory : F → Finset K)
    (key : F → A → K) (price : A → ℝ) (due : F → K → ℝ)
    (hkey : ∀ f a, key f a ∈ inventory f) (hinj : ∀ f, Function.Injective (key f))
    (hprice : ∀ f a, due f (key f a) = price a)
    (hnonneg : ∀ f k, k ∈ inventory f → 0 ≤ due f k) :
    (∑ a, price a) ≤ (∑ f, ∑ k ∈ inventory f, due f k) / (Fintype.card F : ℝ) := by
  classical
  have hframe (f : F) : (∑ a, price a) ≤ ∑ k ∈ inventory f, due f k := by
    calc
      _ = ∑ a, due f (key f a) := Finset.sum_congr rfl fun a _ => (hprice f a).symm
      _ = ∑ k ∈ Finset.univ.image (key f), due f k :=
        (Finset.sum_image (fun _ _ _ _ h => hinj f h)).symm
      _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg
        (fun k hk => by
          obtain ⟨a, _, rfl⟩ := Finset.mem_image.mp hk
          exact hkey f a) (fun k hk _ => hnonneg f k hk)
  have hf : (0 : ℝ) < Fintype.card F := by exact_mod_cast Fintype.card_pos (α := F)
  apply (le_div_iff₀ hf).mpr
  simpa only [mul_comm (∑ a, price a), Finset.sum_const, Finset.card_univ, nsmul_eq_mul] using
    (Finset.sum_le_sum (s := Finset.univ) fun f _ => hframe f)

end PacketCharge

section Paths

variable [Fintype A] [Fintype J] [DecidableEq J]

/-- The sum of outgoing weights multiplied by the value at their initial
site agrees with summing each site's total outgoing weight. -/
private theorem sum_by_source (s : A → J) (w : A → ℝ) (F : J → ℝ) :
    (∑ a, w a * F (s a)) = ∑ i, (∑ a with s a = i, w a) * F i := by
  rw [← Finset.sum_fiberwise Finset.univ s (fun a => w a * F (s a))]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun a ha => by rw [(Finset.mem_filter.mp ha).2]

/-- Finite reversible path formula for the boundary quadratic form (5).
The path index permits multiplicities and returns to the same retained vertex.
`d` is the total outgoing path weight at each retained vertex. -/
theorem weighted_path_energy (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (hsymm : ∀ x y, B x y = B y x)
    (src dst : A → J) (rev : A ≃ A) (w : A → ℝ) (d : J → ℝ) (T : A → E →ₗ[ℝ] E)
    (hsrc : ∀ a, src (rev a) = dst a) (hw : ∀ a, w (rev a) = w a)
    (hiso : ∀ a x, sqLen B (T a x) = sqLen B x)
    (hd : ∀ i, (∑ a with src a = i, w a) = d i) (g : J → E) :
    ((∑ i, d i * sqLen B (g i)) -
        ∑ a, w a * B (g (src a)) (T a (g (dst a)))) / 2 =
      (∑ a, w a * sqLen B (g (src a) - T a (g (dst a)))) / 4 := by
  have hmass : (∑ a, w a * sqLen B (g (src a))) = ∑ i, d i * sqLen B (g i) := by
    simp only [sum_by_source src w (fun i => sqLen B (g i)), hd]
  have hrev : (∑ a, w a * sqLen B (g (dst a))) = ∑ a, w a * sqLen B (g (src a)) := by
    simpa only [hw, hsrc] using Equiv.sum_comp rev (fun a => w a * sqLen B (g (src a)))
  simp only [sqLen_sub B hsymm, hiso, mul_sub, mul_add, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, hrev, hmass]
  have hcross : (∑ a, w a * (2 * B (g (src a)) (T a (g (dst a))))) =
      2 * ∑ a, w a * B (g (src a)) (T a (g (dst a))) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [hcross]
  ring

end Paths

section SummablePaths

variable [Fintype J]

/-- A countable path list with summable weights has total weight equal to
the sum of the row masses at its finitely many retained sites. -/
theorem tsum_path_weights (src : A → J) (w : A → ℝ) (d : J → ℝ)
    (hsum : Summable w) (hd : ∀ i, (∑' a : {a // src a = i}, w a) = d i) :
    (∑' a, w a) = ∑ i, d i := by
  let e := Equiv.sigmaFiberEquiv src
  have he := (e.summable_iff.mpr hsum).tsum_sigma'
    (fun i => hsum.subtype (fun a => src a = i))
  rw [← e.tsum_eq w]
  calc
    _ = ∑' i, ∑' a : {a // src a = i}, w a := he
    _ = _ := by simp only [hd, tsum_fintype]

/-- Formula (5) for the summable list of first-return paths and the unit
boundary links of the Wilson problem. For unit data, the two endpoint
square terms both give the total path weight. The hypotheses specify the
row masses and isometric transports. -/
theorem summable_path_energy (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, B x y = B y x) (hpos : ∀ x, 0 ≤ sqLen B x)
    (src dst : A → J) (w : A → ℝ) (d : J → ℝ) (T : A → E →ₗ[ℝ] E) (g : J → E)
    (hw : ∀ a, 0 ≤ w a) (hsum : Summable w) (hunit : ∀ i, sqLen B (g i) = 1)
    (hiso : ∀ a x, sqLen B (T a x) = sqLen B x)
    (hd : ∀ i, (∑' a : {a // src a = i}, w a) = d i) :
    let cross := fun a => w a * B (g (src a)) (T a (g (dst a)))
    let deficit := fun a => w a * sqLen B (g (src a) - T a (g (dst a)))
    Summable cross ∧ Summable deficit ∧
      ((∑ i, d i) - (∑' a, cross a)) / 2 = (∑' a, deficit a) / 4 := by
  dsimp only
  let cross := fun a => w a * B (g (src a)) (T a (g (dst a)))
  have hcrossBound (a : A) : |cross a| ≤ w a := by
    have h := abs_pairing_le B hsymm hpos (g (src a)) (T a (g (dst a)))
    rw [hiso, hunit, hunit, Real.sqrt_one, one_mul] at h
    simp only [cross, abs_mul, abs_of_nonneg (hw a)]
    simpa using mul_le_mul_of_nonneg_left h (hw a)
  have hcross : Summable cross :=
    (Summable.of_nonneg_of_le (fun _ => abs_nonneg _) hcrossBound hsum).of_abs
  have hterm (a : A) : w a * sqLen B (g (src a) - T a (g (dst a))) =
      2 * w a - 2 * cross a := by
    rw [sqLen_sub B hsymm, hiso, hunit, hunit]
    dsimp [cross]
    ring
  simp only [hterm]
  refine ⟨hcross, (hsum.mul_left 2).sub (hcross.mul_left 2), ?_⟩
  rw [(hsum.mul_left 2).tsum_sub (hcross.mul_left 2), tsum_mul_left, tsum_mul_left,
    tsum_path_weights src w d hsum hd]
  ring

end SummablePaths

section OneVertex

variable {N : Type*} [Fintype N] [Nonempty N]
variable (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ)

/-- Barycenter of the neighboring retained links in the frame of the free vertex. -/
noncomputable def neighborMean (y : N → E) : E :=
  (Fintype.card N : ℝ)⁻¹ • ∑ i, y i

private theorem card_pos_real : (0 : ℝ) < Fintype.card N := by
  exact_mod_cast Fintype.card_pos (α := N)

private theorem sum_centered (y : N → E) :
    ∑ i, (neighborMean y - y i) = 0 := by
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
    ← Nat.cast_smul_eq_nsmul ℝ, neighborMean, smul_smul,
    mul_inv_cancel₀ (card_pos_real (N := N)).ne', one_smul, sub_self]

/-- Completing squares at a vertex of any positive degree. -/
theorem star_sum_sq (hsymm : ∀ x y, B x y = B y x) (y : N → E) (x : E) :
    (∑ i, sqLen B (x - y i)) =
      (Fintype.card N : ℝ) * sqLen B (x - neighborMean y) + ∑ i, sqLen B (neighborMean y - y i) := by
  let m := neighborMean y
  have hsplit (i : N) : x - y i = (x - m) + (m - y i) := by abel
  have hsum : ∑ i, B (x - m) (m - y i) = 0 := by
    rw [← map_sum, show (∑ i, (m - y i)) = 0 from sum_centered y, map_zero]
  simp only [hsplit, sqLen_add B hsymm, Finset.sum_add_distrib, ← Finset.mul_sum, hsum,
    mul_zero, add_zero, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rfl

private theorem pair_sq_sum (hsymm : ∀ x y, B x y = B y x) (y : N → E) :
    (∑ i, ∑ j, sqLen B (y i - y j)) =
      2 * (Fintype.card N : ℝ) * ∑ i, sqLen B (neighborMean y - y i) := by
  conv_lhs => enter [2, i]; rw [star_sum_sq B hsymm y (y i)]
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
    nsmul_eq_mul]
  have h (i : N) := sqLen_sub_rev B (y i) (neighborMean y)
  simp_rw [h]
  ring

/-- Ordered paths through one free vertex. Each path has weight `1 / card N`.
The sum includes the diagonal, whose contributions vanish for this star. -/
theorem star_path_energy (hsymm : ∀ x y, B x y = B y x) (y : N → E) :
    (∑ i, sqLen B (neighborMean y - y i)) / 2 =
      (∑ i, ∑ j, sqLen B (y i - y j)) / (4 * (Fintype.card N : ℝ)) := by
  rw [pair_sq_sum B hsymm]
  field_simp [(card_pos_real (N := N)).ne']
  ring

omit [Nonempty N] in
private theorem ordered_pair_sq_sum [LinearOrder N] (y : N → E) :
    (∑ i, ∑ j, sqLen B (y i - y j)) = 2 * ∑ i, ∑ j, if i < j then sqLen B (y i - y j) else 0 := by
  have hsplit (i j : N) : sqLen B (y i - y j) =
      (if i < j then sqLen B (y i - y j) else 0) + (if j < i then sqLen B (y i - y j) else 0) := by
    rcases lt_trichotomy i j with hij | rfl | hji
    · simp [hij, hij.not_gt]
    · simp [sqLen]
    · simp [hji, hji.not_gt]
  have hswap : (∑ i, ∑ j, if j < i then sqLen B (y i - y j) else 0) =
      ∑ i, ∑ j, if i < j then sqLen B (y i - y j) else 0 := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by
      rw [sqLen_sub_rev B (y j) (y i)]
  calc
    _ = (∑ i, ∑ j, if i < j then sqLen B (y i - y j) else 0) +
        ∑ i, ∑ j, if j < i then sqLen B (y i - y j) else 0 := by
          conv_lhs => enter [2, i, 2, j]; rw [hsplit i j]
          simp only [Finset.sum_add_distrib]
    _ = _ := by rw [hswap, two_mul]

/-- Checkerboard formula (3) with the six neighboring retained links
already transported to the free vertex. -/
theorem checkerboard_six (hsymm : ∀ x y, B x y = B y x) (y : Fin 6 → E) :
    (∑ i, sqLen B (neighborMean y - y i)) / 2 =
      (1 / 6 : ℝ) * ∑ i, ∑ j, if i < j then sqLen B (y i - y j) / 2 else 0 := by
  rw [star_path_energy B hsymm, ordered_pair_sq_sum B]
  have h (i j : Fin 6) : (if i < j then sqLen B (y i - y j) / 2 else 0) =
      (if i < j then sqLen B (y i - y j) else 0) * (1 / 2) := by
    split_ifs <;> ring
  simp only [h, ← Finset.sum_mul, Fintype.card_fin, Nat.cast_ofNat]
  ring

end OneVertex

section Clipping

variable [Fintype A]

/-- Energy and startup charge for one component in §5. -/
noncomputable def fullEnergy (r : A → ℝ) : ℝ := (∑ a, r a ^ 2) / 2

/-- Only discrepancies above the threshold contribute to the charge. -/
noncomputable def clippedEnergy (r : A → ℝ) (c τ : ℝ) : ℝ :=
  ∑ a, if τ < r a then r a ^ 2 / 2 - c * τ * r a else 0

private theorem clippedEnergy_nonneg (r : A → ℝ) {c τ : ℝ}
    (hr : ∀ a, 0 ≤ r a) (hc : c ≤ 1 / 4) (hτ : 0 ≤ τ) : 0 ≤ clippedEnergy r c τ := by
  refine Finset.sum_nonneg fun a _ => ?_
  split_ifs with ha
  · have h : c * τ ≤ r a / 2 := by
      calc
        c * τ ≤ (1 / 4) * τ := mul_le_mul_of_nonneg_right hc hτ
        _ ≤ r a / 2 := by linarith [hr a]
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (hr a)]
  · exact le_rfl

/-- For `0 < θ ≤ 1` the clipping loss is bounded by `θ H / 4` plus an explicit
multiple of the number of edges. The proof uses Young's inequality edgewise. -/
theorem clipping_loss (r : A → ℝ) {c τ θ : ℝ} (hr : ∀ a, 0 ≤ r a)
    (hc : c ≤ 1 / 4) (hτ : 0 ≤ τ) (hθ : 0 < θ) (hθ₁ : θ ≤ 1) :
    fullEnergy r - clippedEnergy r c τ ≤
      (θ / 4) * fullEnergy r + (Fintype.card A : ℝ) * τ ^ 2 / θ := by
  have hθτ : τ ^ 2 / 2 ≤ τ ^ 2 / θ := by
    apply (le_div_iff₀ hθ).2
    nlinarith [mul_nonneg (sub_nonneg.mpr hθ₁) (sq_nonneg τ)]
  have hedge (a : A) : r a ^ 2 / 2 - (if τ < r a then r a ^ 2 / 2 - c * τ * r a else 0) ≤
      (θ / 4) * (r a ^ 2 / 2) + τ ^ 2 / θ := by
    split_ifs with ha
    · have hcr : c * τ * r a ≤ τ * r a / 4 := by
        nlinarith [mul_le_mul_of_nonneg_right hc (mul_nonneg hτ (hr a))]
      have hYoung : τ * r a / 4 ≤ (θ / 4) * (r a ^ 2 / 2) + τ ^ 2 / θ := by
        apply le_of_mul_le_mul_of_pos_right _ hθ
        rw [add_mul, div_mul_cancel₀ _ hθ.ne']
        nlinarith [sq_nonneg (θ * r a - τ), sq_nonneg τ]
      linarith
    · have hsq : r a ^ 2 ≤ τ ^ 2 := by
        exact pow_le_pow_left₀ (hr a) (le_of_not_gt ha) 2
      nlinarith [mul_nonneg hθ.le (sq_nonneg (r a))]
  calc
    fullEnergy r - clippedEnergy r c τ =
        ∑ a, (r a ^ 2 / 2 - (if τ < r a then r a ^ 2 / 2 - c * τ * r a else 0)) := by
          unfold fullEnergy clippedEnergy
          simp only [Finset.sum_sub_distrib, div_eq_mul_inv, ← Finset.sum_mul]
    _ ≤ ∑ a, ((θ / 4) * (r a ^ 2 / 2) + τ ^ 2 / θ) := Finset.sum_le_sum fun a _ => hedge a
    _ = _ := by
      simp only [fullEnergy, Finset.sum_add_distrib, ← Finset.mul_sum, div_eq_mul_inv, ← Finset.sum_mul,
        Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      ring

/-- The comparison of the minimum over the group with the ambient minimum
supplies the strict fraction of the original energy available for absorption. -/
theorem minimum_gap_le (Hmin V H K θ : ℝ) (hV : 0 ≤ V) (hH : Hmin ≤ H)
    (hK : Hmin ≤ K * V) (hθ : 0 ≤ θ) (hθ₁ : θ ≤ 1) (hθK : θ * K ≤ 1) :
    Hmin - V ≤ (1 - θ) * H := by
  have hgap : θ * Hmin ≤ V := calc
    _ ≤ θ * (K * V) := mul_le_mul_of_nonneg_left hK hθ
    _ = (θ * K) * V := by ring
    _ ≤ V := by simpa using mul_le_mul_of_nonneg_right hθK hV
  linarith [mul_le_mul_of_nonneg_left hH (sub_nonneg.mpr hθ₁)]

/-- Exceptional absorption (12) from the two field-range inputs in §5.
The threshold is of order `card A * τ^2 / θ^2`, with `θ` of order `q⁻²`. -/
theorem exceptional_absorption (r : A → ℝ) {c τ θ Δ error : ℝ}
    (hr : ∀ a, 0 ≤ r a) (hc : c ≤ 1 / 4) (hτ : 0 ≤ τ) (hθ : 0 < θ) (hθ₁ : θ ≤ 1)
    (herr : 0 ≤ error) (hgap : Δ ≤ (1 - θ) * fullEnergy r)
    (hlow : fullEnergy r < 4 * (Fintype.card A : ℝ) * τ ^ 2 / θ ^ 2 → Δ ≤ error) :
    Δ ≤ (1 - θ / 2) * clippedEnergy r c τ + error := by
  by_cases hlowRange : fullEnergy r < 4 * (Fintype.card A : ℝ) * τ ^ 2 / θ ^ 2
  · have hc₀ := clippedEnergy_nonneg r hr hc hτ
    have hbudget := mul_nonneg (show 0 ≤ 1 - θ / 2 by linarith) hc₀
    linarith [hlow hlowRange]
  · have hlarge := (div_le_iff₀ (pow_pos hθ 2)).mp (le_of_not_gt hlowRange)
    have hcap : (Fintype.card A : ℝ) * τ ^ 2 / θ ≤ (θ / 4) * fullEnergy r := by
      apply (div_le_iff₀ hθ).2
      linarith [show θ / 4 * fullEnergy r * θ = fullEnergy r * θ ^ 2 / 4 by ring]
    have hclip : (1 - θ / 2) * fullEnergy r ≤ clippedEnergy r c τ := by
      linarith [clipping_loss r hr hc hτ hθ hθ₁]
    have hH₀ : 0 ≤ fullEnergy r :=
      div_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) (by norm_num)
    have hbudget := mul_le_mul_of_nonneg_left hclip (show 0 ≤ 1 - θ / 2 by linarith)
    have hsq : (1 - θ) ≤ (1 - θ / 2) * (1 - θ / 2) := by nlinarith [sq_nonneg θ]
    have hcomp := mul_le_mul_of_nonneg_right hsq hH₀
    linarith [show (1 - θ / 2) * (1 - θ / 2) * fullEnergy r =
        (1 - θ / 2) * ((1 - θ / 2) * fullEnergy r) by ring]

end Clipping

#print axioms scalar_discrepancy_le
#print axioms ConnectionGraph.isMin_iff_pairing_eq_zero
#print axioms ConnectionGraph.energy_eq_min_add_dirichlet
#print axioms ConnectionGraph.minimizer_unique
#print axioms ConnectionGraph.energy_eq_boundary_pairing
#print axioms ConnectionGraph.scalar_energy_le
#print axioms weighted_path_energy
#print axioms tsum_path_weights
#print axioms summable_path_energy
#print axioms star_path_energy
#print axioms checkerboard_six
#print axioms clipping_loss
#print axioms minimum_gap_le
#print axioms exceptional_absorption
#print axioms assigned_prices_le_average_charge

end WilsonDirichlet
