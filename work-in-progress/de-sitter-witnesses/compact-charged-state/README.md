# The Compact Charged State

**Public research draft — 26 December 2026 UTC.** Jason Gray, assisted by OpenAI. Latest source checkpoint 10:27:15 UTC. Conditional mathematical physics; not a controlled M-theory compactification, universal no-go theorem, nor independently verified physical theory.

[Current manuscript §§1–101 (313 pages, as recorded in the source guide)](The-Compact-Charged-State.pdf) · [exact TeX](The-Compact-Charged-State.tex) · [previous 252-page PDF](The-Compact-Charged-State-252p.pdf) · [previous 252-page TeX](The-Compact-Charged-State-252p.tex) · [previous guide §§1–86](https://github.com/eidetic-arithmetic/born-rule/blob/96185dbad3cfe2d8b44171ca6709ef51a041c797/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

[The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) ([TeX](../The-Arithmetic-of-de-Sitter-Witnesses.tex), 321 pages) remains unchanged. I refers to that manuscript and II to the present sequel. Earlier versions remain available.

## New conditional mathematical results, §§87–101

- §§87–90: a single nonnegative magnetic/tensor test on the specified exterior measures a combined signed deficit for every external warp, with explicit bounds on weighted negative nonmagnetic contribution. A full positive kinetic/gauge quotient constrains the hidden directions and the spectral cost of corrections, with fixed geometric, spin and tensor hypotheses. Reflected spin caps need not preserve the wrapped circles in homology, and the relaxed exterior comparison tolerates the specified two-percent metric change. See Theorems 87.4, 88.5, 89.1, 90.2; these are not energy estimates for arbitrary compactifications.
- §§91–92 (09:18:48 UTC, `3858c6da42cfadf4b0f0c49a1d81c6b6fe95e5d6`): sixteen-spinor response algebra has a specified five-to-one diagonal ratio; interruption by a coordinate operation and three overlapping tangential tests restrict the remaining response. The common-preparation and second-response tests are additional constraints, not consequences of two measured radial products.
- §§93–96 (09:31–09:54 UTC, `33b012329bb816b591bbdf5963cb5b07d5e59908`, `9330de72acf13396a808a62084a78ef8bbe9e610`): recover eight simultaneous exterior polarizations despite an orientation-odd mass, and compute the canonical inverse pairing along electric-constraint curves. For the first odd response tested only on constrained perturbations, the neighboring gauge shifts and bounded nonlocal error assumptions recover the pairing on closed currents. The expanding reference sequence is excluded under the specified tests, not the interacting charged state in general.
- §§97–98 (10:05:56 UTC, `736bcefd43d47835bb1910584dcd7fbdde021161`): remove the distribution order bound with first spatial jet tests; classify ordered readings in one preparation without assuming a kinetic space. An explicit positive Gaussian/fermion model passes the other tests but fails the required zero square; the zero square is independent.
- §99 (10:18:53 UTC, `a6a57004b98a130448ae7305dc79f8aaf7e7652b`): infinitely many compact co-closed electric perturbations at a nonzero spinor have closed odd responses. A bare constraint annihilating the physical space cannot by itself implement the required projected commutators; a nontrivial reference response must supply scaled isometries on these probe spaces with the stated rank/stress alternative.
- §§100–101 (10:27:15 UTC, `402e279dae690316e67451d5829849410e4d5c5e`): on a symmetric regular collar, under the indicated sign/parameter and retained-equation conditions, the full negative part of the ordinary constraint is O(epsilon^(19/6)), subleading to the winding density at zero missing mode. The estimate does not determine total physical subtraction or cap-concentrated stress. Eight candidate common-cut charge readings can be made from finite sums of response words, with the I.(126) normalization to second order and zero difference square under the specified ordinary expanding exterior and ordered algebra. These have not been identified with actual dressed interacting quantum operators.

**Open:** actual interacting compact-current product I.(126), physical normalization and common domain/intermediate channels, source-dressed weighted stress and physical renormalized subtraction, existence or general obstruction for controlled positive vacua. No general physical existence/no-go claim follows from these conditional results.

## Verification and provenance

Exact paired manuscript files and five new original checkers are from Math snapshot `7d33ba0673d4e027c8ffe1d0657c0d049c215332`; latest manuscript source change `402e279dae690316e67451d5829849410e4d5c5e`. The archived 252-page edition remains byte-identical. Five original Python checks freshly passed from exact source bytes, with prior exact checker dependencies:

- [check_magnetic_cap.py](check_magnetic_cap.py): rational fitted and relaxed exterior checks, lattice upper bounds (495862876, 71967360, 122701266 in billionths) and fitted lower bound 10078109.5794; relaxed lower bound 10276129.1354 in the source normalization.
- [check_projected_forms.py](check_projected_forms.py): three cases at 59–60 labels, Jacobi ranks 589–599, mixed rank 44 modulo 17 and both interrupted rational identities.
- [check_exterior_forms.py](check_exterior_forms.py): restricted three-form Jacobi rank 217 and 64 sign-degree rank entries; only the stated integer line 9I−11ᵗ survives.
- [check_constrained_forms.py](check_constrained_forms.py): exact nullities for overlapping constrained form systems on 7 and 10 slots.
- [check_form_jets.py](check_form_jets.py): exact rank/nullity tests and all active edge characters and single inactive deletions.

These are finite identity, rank and rational checks, not independent specialist verification of the analytic proof or physical hypotheses. No fresh LaTeX rebuild or Lean formalization. No externally supplied BFSS program or private handoff is included.

| File | Source Git blob | SHA-256 |
| --- | --- | --- |
| `check_constrained_forms.py` | `ee2eb673cbf5037be7cca5ec6d7606e72c1a4b6b` | `652a3b5ef19597c569bd73cd6e6fddcbd2c618c5b24ae19cf72377b333f723ae` |
| `check_exterior_forms.py` | `61ab0b3a2cae0f35712b865d27ec4174a301da72` | `7fbec7c5e794384e702eeb00c7eda48baf6a566ba51f52f743ee07cbe3c4df30` |
| `check_form_jets.py` | `799fadd1e51f78fbfe4c9277120c51af4ca2ffe9` | `d9ec1298daca027a69eaa9279253b7fa82a1e8428d6db5efdcce242d77e22368` |
| `check_magnetic_cap.py` | `f79f35e9bbbe06007bba7a7df7134a1d9908d9ad` | `98e8cfc5ef296f99634348a85882f280964eea2f81b09b5d14c6b1b91376f70d` |
| `check_projected_forms.py` | `fa9bff43421bb32d148a1fda5e9917675520834b` | `40a9428d19896acdc8640d6e0ca6b5ce0d900d82ebc5030d5a2c60e826d82081` |
| `The-Compact-Charged-State.pdf` | `9a7310abf47dad338f62ab1b56a81e3d707eb07b` | `52d60e78322a592f852d82ca08a7165ca9215fda422c2a14632468e9a5252c98` |
| `The-Compact-Charged-State.tex` | `79f222190fbc795f7b930b0c33368a5cb9d3c1a6` | `c916c8a2e2c20dade8ade1fef4930ea751cfcb74dd8727564f297f133612352f` |
