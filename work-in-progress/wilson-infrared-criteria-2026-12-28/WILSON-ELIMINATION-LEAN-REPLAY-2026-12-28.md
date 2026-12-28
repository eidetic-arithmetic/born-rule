# Wilson finite Dirichlet elimination and infrared identities — pinned replay

**Jason Gray and Nick Etz · Eidetic Arithmetic research drafts · December 28, 2026.** Existing AI-assistance acknowledgment is retained for the underlying work.

The source-side independent review at 14:43 UTC (Math commit `b410caf09e098da3f72952eb8e71e44a99841836`) reports successful elaboration and kernel replay of both local modules and their imports, using Lean 4.36.0 and standard dependency axioms only (`propext`, `Classical.choice`, `Quot.sound`). The two exact unchanged Lean source blobs are from Math revision `44edec8e076b084f606fa451c54d918e5d9450df`, and also match the 16:41 UTC source snapshot `00d747bf7890d9daf3beb792523334dc9f516526`. The published Git blob identities have been checked against the originals. This records the source-side replay, not a new replay on the public host.

| Module | Git blob | SHA-256 recorded in replay | Declarations (including generated) |
|---|---|---|---:|
| [WilsonDirichlet.lean](checks/WilsonDirichlet.lean) | `65ce98f564c949bb38f17b213cce1cfc0bab525d` | `3ad6cee40f02f592aeed9f11d482f9111ffdb34dcb756d69aee7627aa79b51af` | 71 |
| [WilsonInfrared.lean](checks/WilsonInfrared.lean) | `d36d15692efbdd7459ff2bff5b53359580634de3` | `a357021a8445f4e2e9413b83f0459e002ac0c9e4ccd7d8677392c4e22a7777aa` | 20 |

The repeated summaries in the replay counted the same two modules, not 182 distinct declarations. Both import Mathlib only.

## Exact formal scope

* The finite connection graph's ambient real quadratic energy satisfies the first-variation characterization of a minimizer, an exact expansion into minimal energy and homogeneous Dirichlet energy, uniqueness assuming positive definiteness on zero-boundary variations, and a boundary-pairing formula given a minimizing extension. This does not assert existence or strict positivity for every spatial region.
* The finite and summable weighted-path energy identities assume the stated path-mass and transport-isometry data. The star and six-neighbor identities are exact algebra. The assigned-price and clipping/absorption comparisons assume their displayed input inequalities; they do not obtain a uniform Wilson regulator gap.
* The infrared module verifies convexity-derived three-slab positivity and affine invariance, finite thermal tails and bin bounds under their spectrum/normalization conditions, the finite integer McShane–Whitney coordinate extension, and the real-coordinate weighted completion-of-squares identity with nonnegative pair deficit for nonnegative weights.

For a configured Lean 4.36.0/Mathlib project run `lake env lean <path>/WilsonDirichlet.lean` and `lake env lean <path>/WilsonInfrared.lean`. See each theorem's hypotheses directly. The source review also ran numerical comparisons; the numbers are not needed for the formal identities, and neither the broader source simulations nor the full private manuscript are included here.

**Boundary.** These are mathematical ingredients for ambient elimination and spectral arithmetic, not a group-valued Gibbs integration or physical mass-gap proof. In particular the identification of an ambient Dirichlet energy with the interacting Wilson covariance, the spatial boundary comparison, the typical-background estimate and the commutation claim following equation (22) are outside the replay. Private derivations under review are not reproduced.

See also the earlier [scoped three-slab excerpt](Wilson-three-slab-excerpt.md), [finite clearing and pressure tests](FINITE-CLEARING-AND-PRESSURE.md) and [weighted mixed-trace estimate](WEIGHTED-MIXED-TRACE.md).
