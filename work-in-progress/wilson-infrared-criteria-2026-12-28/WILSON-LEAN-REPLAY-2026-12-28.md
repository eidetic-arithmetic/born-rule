# Wilson finite-inequality formalization — pinned replay record

**Jason Gray and Nick Etz · Eidetic Arithmetic · 28 December 2026.** AI assistance retained in the underlying research manuscripts (Gemini for the crossover and twist development). These formal files accompany the finite results and scoped estimates, not a certification of four-dimensional Yang–Mills.

The private research review recorded a fresh replay at 13:08 UTC on 28 December, source revision 93e3642dfba7659945097c739b6374e01ace2532. Its two local modules were pinned to Math revision f2fa1f2924d1f0dc603ccb52a499f285e1df02c9, using Lean/Mathlib 4.36.0. The exact original Lean sources are provided below, with Git blob identities and SHA-256 digests. Both SHA-256 checks were independently recomputed from the fetched original source bytes when preparing this public release and agree with the recorded replay hashes.

| Exact source | Git blob | SHA-256 |
|---|---|---|
| [WilsonTwistClearing.lean](checks/WilsonTwistClearing.lean) | a156c410da1c6588b6bf588ff2ff40af85c0ffa6 | 7463fc4354bde1939a322d46b905599a0cd186ede602ce02c34fe753c254a8dc |
| [WilsonCrossoverWalls.lean](checks/WilsonCrossoverWalls.lean) | 6df96904e6b10a930c81dfa983119756665098b1 | 2f60f8cb7c5a542ccb28cdc58511b33221bc7ae5844d3906339fdc56cd0d7ece |

Both are from the research source directory research/arithmetic-to-physics/purity-and-confinement/checks. No mathematical or credit-only edits have been applied.

The source review reports replay of both local modules and their imports, and an axiom audit after a missing cached Mathlib import was restored. It counted 10 declarations (including generated declarations) in WilsonTwistClearing and 31 in WilsonCrossoverWalls; the crossover file itself contains ten explicitly written theorems. Only standard dependency axioms were reported: propext, Classical.choice and Quot.sound. This is a report of the pinned source-side replay, not a claim of a second fresh kernel run on the public host.

To elaborate the exact files in a configured Lean 4.36.0 project with Mathlib v4.36.0 and the imported cached modules, run `lake env lean WilsonTwistClearing.lean` and `lake env lean WilsonCrossoverWalls.lean` from the directory containing the modules, or supply their full paths from the project directory. Inspect the theorem statements when assessing scope. In particular:

- Healthy-step weighted bounds, clearing exponents, finite parameter margins and interior absorption are numerical inequalities given their displayed inputs. They do not construct a Wilson spatial clearing mechanism.
- The hypercontractivity recursion assumes its one-step contraction; the continuous pressure bound starts with its heat-trace inequality. Neither establishes a uniform physical log-Sobolev inequality.
- The variational cancellation and PSD domination are local algebraic ingredients, while finite-box cancellation assumes its stated inequality. The actual geometric comparison with the diffusion is not formalized by those results.
- The remaining explicit arithmetic facts concern finite diagonal bounds, constants, telescoping and trigonometric inequalities. The physical RG and continuum interpretations are not certified.

The source review also records ten finite numerical crossover checks, including truncated character/quadrature estimates. They are diagnostic, not evidence of a continuum gap, and do not constitute Monte Carlo precision reports. We do not export that broader numerical script here; see the separately scoped exact/numerical diagnostics in [finite clearing and transfer-pressure tests](FINITE-CLEARING-AND-PRESSURE.md).

The new [weighted mixed-trace estimate](WEIGHTED-MIXED-TRACE.md) remains a mathematical research proof with explicit analytic inputs, distinct from the finite Lean module claims.
