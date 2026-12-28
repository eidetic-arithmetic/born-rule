# Wilson infrared tests — 28 December 2026

**Jason Gray and Nick Etz · Eidetic Arithmetic research drafts**.

These dated source notes concern the original Wilson regulators and the explicitly named funded continuum reconstruction inputs. The [OpenAI Wilson construction](https://github.com/yang-mills-group/OpenAI-YM-20261028) supplies the indicated inputs under their stated hypotheses; no general continuum construction or physical mass-gap proof is asserted here.

- [Infrared period comparison](Wilson-periods.md) gives a mesh-upper-limit thermal entropy estimate O(L²(1+log L)²), mean energy O(L(1+log L)²), and a limiting trace function retaining short- and long-period data. A polynomial weighted destination count remains open.
- [Three-slab criterion (scoped excerpt)](Wilson-three-slab-excerpt.md) says an O(log L) bound on a particular three-period defect at time A log L would imply a gap ≥3/A under the stated reconstruction and bin-count hypotheses. The bound itself is open. This is only §1 of the corrected 28 December Wilson-infrared manuscript, not an export of §§2–6. In particular, fixed-scale anisotropic/twisted ultraviolet decoupling is not established by this release.
- [Visibility and measurement rank](Wilson-visible.md) derives sequential low-energy output tests and the associated spatial entropy gain under the stated positive measured-mass premise. The infrared rank saving is open.
- [Uniform heat trace](Wilson-quotient.md), [short-distance holonomies](Wilson-holonomies.md), [shifted seam/doubling criterion](Wilson-shear.md), [weighted destination counts](Wilson-bins.md), and the related original technical notes are retained as exact proof inputs. The short-distance defect prevents choosing an arbitrarily short physical scale for the small-defect criterion.

The [source ledger](SOURCE-BLOBS.tsv) records the exact Math pin b673abfb6d. These are original Markdown source manuscripts, without generated PDFs. Included Python and Lean sources are the corresponding finite checks, not end-to-end formalizations. No fresh Lean run is claimed. For transparency, a fresh finite-spectrum diagnostic checked 2,048 positive tent-defect examples with common energy shift and multiplicity scaling; minimum defect 0.01192859 and maximum floating-point invariance difference 8.22e−15. This does not verify any continuum implication. Relative links to unpublished or unbundled dependencies in the original notes are retained as historical locators, not claims that all private inputs are available. The external Wilson source is linked above.

**Boundary:** physical four-dimensional Yang–Mills gap, the needed infrared logarithmic estimate and compatible spectral visibility bound remain open. No Clay prize claim.

**Reason for the scoped excerpt.** The omitted general twisted comparison needs more than nonzero center flux and a flat lift to imply a finite centralizer. For SU(4) with only m₁₂=2 mod 4, use Pauli X⊗I₂ and Z⊗I₂, which have determinant +1 and commutator −I₄, and identity for the remaining generators. Their common centralizer contains I₂⊗SU(2), hence continuous toron directions remain possible. The issue does not affect the finite-spectrum identity in the excerpt; the general twisting assertions and fixed-scale reduction are not part of this release.


## Later checkpoint

[Wilson area and finite information tests](AREA-AND-FINITE-TESTS.md) removes the logarithmic losses from the thermal entropy estimate and includes separately valid finite information/matching inequalities. The required physical gap estimate is still open; the stronger array and diffusion-space claims are not included.


[Finite signed clearing and transfer-pressure tests](FINITE-CLEARING-AND-PRESSURE.md) gives a corrected exact signed-packet recursion and negative-sum count, cylinder–torus variational duality, conditional heat-trace contraction under a single hypercontractive estimate, and finite two/three-slice information bounds. It excludes the new spatial-twist and diffusion-spectrum claims; no continuum gap or uniform hypercontractivity is asserted. Source-pinned scoped derivative and fresh exact/numerical diagnostics.

[Weighted mixed-trace continuation](WEIGHTED-MIXED-TRACE.md): conditional local two-loop estimate plus a weighted counting/derivative argument gives an integrated O(log(2+β)/β) mixed-trace bound on slow gradients, including the restricted rough inverse by variational order. No pointwise gradient bound or identification with the interacting covariance is asserted. See the [pinned finite Lean replay](WILSON-LEAN-REPLAY-2026-12-28.md) and two exact source modules; the source-side replay does not check the new analytic bound or continuum claims.

[Finite Dirichlet elimination and infrared Lean replay](WILSON-ELIMINATION-LEAN-REPLAY-2026-12-28.md): the source-side 14:43 UTC replay reports 71 and 20 declarations (including generated), with only standard axioms. Exact finite ambient energy, path weights, clipping, thermal arithmetic and the pair-deficit identities are separated from unproved interacting and physical comparisons.
