# Paper 23: Quantum Gravity from Finite-Capacity Local Arithmetic

This directory contains a standalone paper and companion Lean 4.36.0 / Mathlib v4.36.0 formalization of four interconnected discrete-to-continuum models motivated by recurrent finite-capacity local arithmetic (**Axiom A**).

**Scope and correction:** [Theorem 5.4(iv) correction notice](../THEOREM-5-4-NOTICE.md). The mass-to-seesaw inference is withdrawn; the archived Lean comparison assumes the printed pair rather than deriving it from the mass inequality. The public-only verifier does not currently have the private MathOS dependency.

## Contents

- **Manuscript (PDF):** [Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.pdf](Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.pdf) (24 pages, 3-pass `pdflatex`, 0 warnings, 0 overfull hboxes)
- **Manuscript (LaTeX):** [Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.tex](Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.tex)
- **Standalone Lean 4.36.0 formalization:** [lean/QuantumGravityFromArithmetic.lean](lean/QuantumGravityFromArithmetic.lean) (20 main theorems, zero `sorry`, zero `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only)
- **Axiom & Epoch V audit:** [lean/Audit.lean](lean/Audit.lean)
- **Verification script:** [lean/verify.sh](lean/verify.sh)

## Reproducing the Lean 4.36.0 Verification

From the repository root:

```bash
bash papers/23-Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic/lean/verify.sh
```

This compiles `QuantumGravityFromArithmetic.lean` into a temporary directory against `tools/lean` (Lean 4.36.0 + Mathlib v4.36.0), replays the compiled `.olean` through `lake env leanchecker QuantumGravityFromArithmetic`, and executes `Audit.lean` (`#print axioms` and `#epoch5_audit` for all 20 theorems).

To rebuild the PDF:

```bash
cd papers/23-Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic
pdflatex -interaction=nonstopmode -halt-on-error Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.tex
pdflatex -interaction=nonstopmode -halt-on-error Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.tex
pdflatex -interaction=nonstopmode -halt-on-error Quantum-Gravity-from-Finite-Capacity-Local-Arithmetic.tex
```

## Paper ↔ Lean Theorem Crosswalk

| Paper Result | Verified Lean Theorem (`QuantumGravityFromArithmetic.*`) | Formalized Content |
|---|---|---|
| Theorem 2.2 | `axiom_a_returnability_and_equal_gains` | Finite capacity ⇒ `δ = 0`; uniform visibility ⇒ `γ₁ = γ₂` |
| Theorem 2.4 | `two_angle_rigidity_D4_and_kappa` | Reciprocal two-angle capacity at `π/6, π/3` ⇔ `D = 4, κ_* = 1/√2` |
| Theorem 2.4 | `two_angle_uniform_margin_007` | Sharp cube-root bounds (`0.275 < f(3) < 0.276`) and uniform `> 0.007` margin for all `D ≠ 4, κ > 0` |
| Corollary 2.5 | `dimensional_selection_D4` | General-angle `cos^(D-2) Φ = cos² Φ ⇔ D = 4` |
| Corollary 2.5 | `self_dual_coupling_lock` | General-angle `cos(Φ/(√2 κ)) = cos Φ ⇔ κ = 1/√2` |
| Prop. 2.6, Thm. 2.7 | `lorentzian_exchange_form_and_arity_4` | Arity-4 test, signature `(1,3)`, `det = -3`, `R_i` descent, cone closure |
| Theorem 3.1 | `su2_tetrahedron_intertwiner_and_recoupling` | Explicit `(ℂ²)^⊗4` intertwiners, `6j` matrix, `Q_v = (√3/4)σ_y`, `ω³ = 1` |
| Theorem 3.1 | `spin_half_racah_6j_and_tetrahedron_operators` | Explicit Racah `M_st` (`M_st² = I₂`, probs `1/4, 3/4`), 16D derivation of `Q_v`, all 6 dihedral cosines `-1/3` |
| Theorem 3.2 | `cauchy_schwarz_and_picone_rayleigh_bounds` | Genuine Cauchy–Schwarz lower bound, Picone–Rayleigh upper bound, sharpness witness |
| Theorem 3.4 | `bekenstein_bousso_area_bound_and_immirzi_lock` | ODE-proved sandwich, `A_cell ≥ 8 G₄ ħ`, `γ_* = 2/(π√3)`, ratio `ln 2 / 2 < 1`, `e² > 2` |
| Theorem 4.1 | `symmetric_sl2_caustic_step_bound` | `SL(2,ℝ)` AM–GM inductive step `r_new ≤ cos(2a + θ)` |
| Theorem 4.2(i) | `weyl_shear_wronskian_monotonicity` | Nonlinear Weyl-shear Wronskian comparison `r(T) ≤ r₀(T)` |
| Theorem 4.2(ii) | `mots_trapped_surface_bracket` | Riccati ODE, concavity `r(u) ≤ R₀ + u`, two-sided MOTS bracket |
| Theorem 4.3 | `exact_quantum_dirac_commutator_zero_anomaly` | Edge CCR commutator cancellation, zero `ħ²` remainder, exponential decay |
| Theorem 4.3(iv) | `lattice_dirac_commutator_taylor_expansion_and_continuum_limit` | Exact midpoint `O(a²)` Taylor cancellation and analytic `a → 0` continuum limit |
| Theorem 5.1 | `four_simplex_15j_vertex_and_pauli_channel` | Direct 10-face `ε`-contraction, `7/18`, `ρ₂` spectrum, `U₄^conn = 18/49`, Pauli `R` |
| Theorem 5.1 | `simplex15j_unitary_y_basis_change_and_partial_trace` | Exact `U_y^⊗5` bridge from `simplex15jNum` to `simplex15jVolProb72`, `rho2Mat`, `ρ₁`, and `R` |
| Theorem 5.2 | `continuous_4d_efthedron_n4_n5_n6_real_bound` | Real-variable 4D EFThedron `[-26/5, 3/2]` under `N₄ = N₅ = N₆ = 0` |
| Theorem 5.3 | `walk_wall_cayley_and_efthedron_matching` | Walk–Wall Cayley duality, FTC antiderivatives, `3/4` and `-31/12` |
| Theorem 5.4 | `vacuum_decoupling_and_exponential_cosmological_hierarchy` | Null decoupling, `Λ > 0`, QCD bound; the CKN printed-pair comparison does not derive the mass inequality (see correction). |

Section 6 of the manuscript explicitly catalogues the boundary between the 20 machine-checked mathematical theorems above and the remaining prose proofs, numerical evaluations, and physical-modeling postulates outside Lean.

## Historical Provenance

This paper is 100% logically self-contained and depends on no other manuscript in `Jason1649/Math` for any proof step. For historical provenance only, the results first appeared in:

| Repository Path | UTC Timestamp | 40-Char Git Commit |
|---|---|---|
| `research/arithmetic-to-physics/clock-reconstruction/Arithmetic-Clock-Reconstruction.tex` | 2026-12-15 17:47:09; 2026-12-16 02:08:08 | `1f386a022558ee1029518107bdd6d0590e6ce616`; `0041ebd46e13904e205beda8182fb783b84a64f7` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/Self-Dual-Quantum-Gravity.md` | 2026-12-16 16:00:04 | `2c6b7eee60e5900c91f92235283742cd13565023` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/Physics-from-Bounded-Depth-Arithmetic.md` | 2026-12-16 19:56:25; 2026-12-16 20:01:45 | `8a06ac0974412875f54440eb79169d875a353001`; `f713a61e8c5cc36bf0f1feca4b9b4d741a7c0d28` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/Quantum-Gravity-from-Arithmetic.md` | 2026-12-17 02:10:53 | `28f4a5a2e6f94c917310fcff2ccf99840ce1e5fc` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/Quantum-Gravity-Completion.md` | 2026-12-17 02:53:19 | `f0d7c93cc72b05352833c67ae72bf35930e090db` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/Quantum-Gravity-Dynamics-and-Hierarchies.md` | 2026-12-17 03:07:36 | `acf958bb34776580ad9058aaef1a45e7b2f0e9f9` |
| `research/arithmetic-to-physics/self-dual-quantum-gravity/publication-consolidation/lean/EndToEndPhysics.lean` | 2026-12-16 22:40:16 | `14ebe128ee0f624afe1c87f49b4a7a878ef52030` |
