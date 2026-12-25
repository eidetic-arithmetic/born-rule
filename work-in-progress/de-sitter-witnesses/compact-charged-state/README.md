# The Compact Charged State

**Research draft, December 2026.** Jason Gray, with OpenAI assistance. This is a conditional mathematical-physics investigation, not a completed compactification theorem. Its analytic arguments have not undergone independent peer review or Lean formalization.

[66-page manuscript, §§1–29](The-Compact-Charged-State.pdf) · [LaTeX source](The-Compact-Charged-State.tex)

Earlier edition: [54-page PDF, §§1–22](The-Compact-Charged-State-54p.pdf) · [LaTeX](The-Compact-Charged-State-54p.tex) · [original release guide](https://github.com/eidetic-arithmetic/born-rule/blob/e2a487ba153415a2eb3060c3091006227d76291d/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

The manuscript is a separate continuation of [The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) ([source](../The-Arithmetic-of-de-Sitter-Witnesses.tex), 321 pages through §137). Section or equation references prefixed “I” always refer to that version. The first manuscript and its verification files are unchanged.

## Mathematical scope

- §§3–10: a small-curvature \(E_8\) wall with the full reference character, restrictions from joint gauge and exterior stationarity, and a conditional compulsory mass deficit of order \(\epsilon/\log(2+m)\) at one charged link (Theorem 10.1). The topology alone does not imply the estimate.
- §§8 and 16: homogeneous winding tests on the two simultaneous phases, at the specified pressure grid and under the stated small-error hypotheses.
- §§12–18: response and domain tests, a lower bound on the classical negative index with free trace, and the admissible comparison cost at a de Sitter horizon. These classical and regulated domain statements do not identify the interacting physical pairing.
- §§19–21: finite-momentum and threshold comparisons for a specified projected one-image matrix Hamiltonian, with two spatial orderings of its integrated charge and a common low-energy packet family. The computed response and fluctuation depend on that model, operator and scaling regime. They do not determine the physical compact cut measurement.
- §22: a common-domain obstruction under local-net, irreducibility and proper translation-invariance hypotheses. A relational or boundary-supported representative need not satisfy these conditions.

- §§23–24: the exact least worst Ward error in positive Gram completions of measured annular differences, a four-cut cancellation test, and the limiting radial Gram form under the stated separated-product law and bounded normalized differences. No compact limiting difference operator suffices under those assumptions.
- §25: charging the same radiative excitation budget once across all shells forces a missing squared response of order at least \(n^2d\) for sufficiently large fixed \(n\) at bounded normalized energy, under the separated-product and free-channel assumptions. The missing correction cannot be confined to fixed finite dimension if it is required to approximate all these outputs to \(o(d)\). No stress cost for that residual is established.
- §§26–27: the first moment in accessible output energy controls low-energy variational levels; three matched time profiles suffice to bound absolute transfer if the additional diagonal fluctuation estimates hold. An integrated or separated charge law alone does not yield those estimates.
- §§28–29: second-order work measured at two reference energy gaps recovers the diagonal transfer for the same interaction-picture pulse. The smooth closed magnetic slice or Dirichlet collar constraint equations admit conformal solutions for prescribed compensated probe/reference energy changes under the stated fixed-form and momentum conditions. The conditional solution supplies initial fields and a flux/warp measurement, not a physical selection of the transfer amplitude.

**Open:** the physical state and compact current product I.(126), the fate of the classical negative directions, and the construction or general exclusion of actual controlled M-theory vacua with arbitrarily small positive cosmological constant. The manuscript claims neither outcome. See the hypotheses and final physical conclusion for the precise boundaries.

## Proof dependencies and finite checks

Three proof-source links in the unchanged TeX point to its original archive. Public copies are available here:

- §18 uses the subtraction-before-projection identity explained in [Matched breakup, Theorem 1](../../bfss-scattering/BFSS-Matched-Breakup.md). The optical result and the charge comparison have different domains.
- §19 adapts [Coarse geometry of BFSS positions, Lemma 1](dependencies/BFSS-Coarse-Ward.md), with the projected Clifford trace recomputed in the manuscript. The exact cited note is included for the lemma; its further cross-references belong to a separate broader BFSS program and are not needed for this adapted estimate.
- §19 also uses the oscillator and confinement argument in [Which relative SU(2) BFSS rotation sectors can escape?, Theorem 1](../../bfss-scattering/BFSS-Open-Channels.md), recalculating the projected phase rather than equating the two Hamiltonians. External sources are cited in the TeX.

Run from this folder:

```sh
python3 pressure_grid.py
python3 pressure_companion.py
python3 dependencies/checks/check_bfss_coarse_ward.py # NumPy
```

All three unchanged finite scripts were freshly replayed successfully for the December 25 continuation. The exact supplied PDF was checked to contain 66 pages. A fresh LaTeX rebuild was not completed in the verification environment because its pdflatex format was unavailable. The first isolates the interval 413.5–413.9; the second excludes an integral pressure shape after 1,999 interval boxes; the third tests noncommuting resolvents, spin curvature, recentered Cayley tests and a dyadic estimate. These are arithmetic or numerical checks, not complete proofs of the analytic results.

## Provenance

The 66-page manuscript PDF and LaTeX are byte-identical to the corresponding research files at source snapshot `4d75e74a357b45b2101b837db8ac4bef5bc356e6` (2026-12-25 UTC) of Jason Gray’s Math repository. The two pressure checks, BFSS dependency/check and earlier archived 54-page version retain the bytes of the December 23–24 source snapshot `b3add2b10568814ef4824be327fc3ba8287d01ae`. The publication does not include personal correspondence or working handoff notes. This guide records the scope and checks without changing the original PDF or TeX.

| File | Source Git blob SHA-1 | SHA-256 |
|---|---|---|
| `The-Compact-Charged-State.pdf` | `946a9a9b472a676fb52bb5a256577a59010b4756` | `e4542cdd4275f0f99796bdb38bef18ad6897e31fd3e9046aec2fa01d658f511e` |
| `The-Compact-Charged-State.tex` | `76e854f21f86713beb3f0e8b0685aab7cc99449b` | `92678c70c6a4b8d5fe6e6cb95e5e3683ee79cfb18db83a4c5bbe6686f9ddad3c` |
| `The-Compact-Charged-State-54p.pdf` | `1cca748e1b31549e8c058098a18272ee627bb08d` | `789c17043fbe49bbff3011740f730b12ae3b970e43a4bafde885a52dbaf37b2a` |
| `The-Compact-Charged-State-54p.tex` | `7874f2b1447020206ce34e593462a9c75e608252` | `006d93b6571ca440ae7a274eb8d9dc4c05ffa7a66780a82186e08c3d355bed59` |
| `pressure_grid.py` | `a7df10aeebd7b08e8de11fc7b581a7d2dd5a694f` | `f277fd53babc870e45080d3c90d51901644e97bcf101998188822cc71971c76b` |
| `pressure_companion.py` | `c64a07344ba2d70f1c06a7f447242e68427786f6` | `f3a9633399998993c7b323bf706e4df325641b9fa7c8cea7359fd768097c9d01` |
| `dependencies/BFSS-Coarse-Ward.md` | `312f09d2c4c712afe4a00dcfb5b1e30711439b30` | `1ecf4668fa9714918ce369b25394c2d7c4e27089a21537941000cdf8b7e56576` |
| `dependencies/checks/check_bfss_coarse_ward.py` | `6c32f177175c6a19f89fec04759228b2e5361fd8` | `032cc17a2ecccad45976f0308f1982ff57d09f1dc7075e81768597c66b5b8d74` |
