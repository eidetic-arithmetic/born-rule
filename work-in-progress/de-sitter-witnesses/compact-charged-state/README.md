# The Compact Charged State

**Public research draft, December 26, 2026 (UTC).** Jason Gray, with OpenAI assistance. Original research for this extension: December 25–26, 2026 UTC. This is a conditional mathematical-physics investigation, not a controlled M-theory compactification or a general no-go theorem.

[Current manuscript, §§1–56 (135 pages as recorded in the source guide)](The-Compact-Charged-State.pdf) · [Exact LaTeX](The-Compact-Charged-State.tex) · [Previous 95-page PDF](The-Compact-Charged-State-95p.pdf) · [Previous LaTeX](The-Compact-Charged-State-95p.tex) · [Detailed earlier scope and verification guide](https://github.com/eidetic-arithmetic/born-rule/blob/193bf6e5a7a69fd7f594fed7d96912aad8d55991/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

The earlier manuscript [The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) ([TeX](../The-Arithmetic-of-de-Sitter-Witnesses.tex), through §137) remains unchanged. Prefix I refers to that version. Earlier sequel pairs through §§22, 29, 34, 39 and 42 are archived in this directory.

## New proof checkpoints (UTC)

| Original date and source commit | New analysis (all subject to the hypotheses in the manuscript) |
| --- | --- |
| Dec 25, 22:53:18, `4b0a3c787beeeea2015e241dae21b6c592be56c1`; 22:56:16, `d15522e79054d496e9759653ab38c2e6ca496650` | §§43–44: constant-trace Dirichlet inverse for a smooth radial magnetic cap and a bound in terms of cumulative radial stress. At fixed charge and geometry the prescribed conserved corrections can yield either sign. Exact cancellation of integrated stress need not remove a finite negative scalar shift. |
| Dec 25, 23:11:04, `bef53a71d684306f213d6fd938bab0b7723ca8b8` | §45: finite-dimensional joint quantum exclusion test for polynomial state constraints, via exact positive tensor compressions. This is complete at a separated margin in the specified compact finite test, not a determination of the microscopic compact matrices. |
| Dec 25, 23:38:48, `fc5d2759553fae5a8e64bd56873c86c9160e3a4a` | §46: internal trace-reversed Einstein equations plus conserved total stress give the missing external residual in one mode on a connected warped region. A regular exterior energy test with explicit residual and trace errors measures that equation on the same state; the full renormalized stress and subtraction remain input. |
| Dec 25, 23:57:59, `162ff417ea19448d5c6a7ef107165dd019d22767` | §§47–49: a fixed localized wrapped reference sector, period/capacity lower bound and regular-side pressure test. The localized starting warp already exceeds the lower bound under the stated tolerances; the comparison cannot rule it out by pretending it is homogeneous. |
| Dec 26, 00:03:07, `b8ac09798b3b9b3b76344808fdd6514a7f4f43a4`; 00:09:43, `7a308d3d018d5976af5b71146d0c2ac78d12f7f7` | §§50–52: fixed relative magnetic pairing, explicit angular-cost bound at four radius-16 cuts, and a regular pressure insertion replacing the normal warp derivative at strictly mean-convex cuts. The angular cost is below 0.75; a different pressure comparison gives 0.65 and a further regulated four-form cost below 0.34, only at the specified geometry and subtraction. These are alternative tests, not additive estimates for actual compact states. |
| Dec 26, 00:16:41, `5a7c3d57789a78a1cf1c264098acbded3109d156` | §§53–54: relate the omitted equation to one sewn sphere action at fixed reference Planck coefficient, and convert hypotheses on action values to a conditional curvature-gap statement. The reference grid floor $1.26\times10^{-60}$ requires the additional physical tensor/radius coefficient and scalar-branch hypotheses. No common spherical preparation is derived. |
| Dec 26, 00:26:03, `d9bf11c3b07a0138ad693dcae918a93028440b04` | §§55–56: average over regular cuts, remove boundary jets and expose the surviving metric derivative/shape terms. On the stated comparison geometry and frozen weights, the combined bound loses less than 0.99 before the unmatched stress terms; the actual exterior metric may vary. Strong first-derivative convergence and ellipticity hypotheses do not by themselves control a single-cut second derivative. |

**Open:** the actual renormalized action and state preparation, the physical compact current product I.(126), control of the jointly subtracted energy and pressure, and an actual stable positive solution or general obstruction in M-theory. Conditional model estimates and finite-dimensional polynomial feasibility do not settle these questions.

## Exact finite checks and dependencies

New files from the source tree: [quantum_cut_witness.py](quantum_cut_witness.py) (SymPy) and [short_image_exact.py](short_image_exact.py) (Python standard library). Fresh execution with Python and assertions enabled succeeded:
- quantum example: level 2 fails the incompatible-target positive-definiteness check (determinant 0), levels 3–8 pass with determinants 16, 512, 32,256, 4,685,824, 1,653,920,000, 1,455,319,941,120; compatible and mixed-marginal checks also pass. This verifies finite illustrative matrices only.
- exact rational short-image sum and tail: Hessian enclosure $1066684414\cdot10^{-16}<1.07\cdot10^{-7}$, remainder $1501752990\cdot10^{-16}<1.51\cdot10^{-7}$.

The [earlier check and proof-dependency guide](https://github.com/eidetic-arithmetic/born-rule/blob/193bf6e5a7a69fd7f594fed7d96912aad8d55991/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md) remains authoritative for §§1–42, including the public [BFSS coarse Ward](dependencies/BFSS-Coarse-Ward.md), [Matched Breakup](../../bfss-scattering/BFSS-Matched-Breakup.md), and [open channels](../../bfss-scattering/BFSS-Open-Channels.md) notes. The added quantum test cites Lewin–Nam–Rougerie and other literature in the source. No new full analytic proof audit, Lean formalization, LaTeX rebuild or independent PDF pagination replay is asserted for this release.

## Source identity

The exact new PDF, TeX and two Python files are byte-identical Git objects at source Math snapshot `5d4b23dea4b188169d942820a78c306b69c1e422` (Dec 26, 00:41:57 UTC); latest manuscript change Dec 26, 00:26:03 UTC as above. The previous 95-page edition is retained at its exact previous blobs. The draft package does not contain private handoff or planning notes.

| File | Source Git blob | SHA-256 |
| --- | --- | --- |
| `The-Compact-Charged-State.pdf` | `5791aae65c815473216f510a0bc9b717556be95c` | `4d35ef607a6711b2d5343010d017f1cf49916ef2ea5d1e2fc1c4216bd6afc026` |
| `The-Compact-Charged-State.tex` | `2b71680a1829f6780d7d2bb87bf16d5707004ad0` | `c76f7a4f02fd0936e915c03bd08b83aead62c709dd58739b6922ba760f783c8b` |
| `quantum_cut_witness.py` | `784a5ccfb3a144833ffdef8c9c52890cda460dbc` | `d26b4df33214906aa64693892c3f9aa8a73d5dd50b28d79d3b2787c67d8354e1` |
| `short_image_exact.py` | `e94294255913eed989c6692ec452e967b45de94f` | `a89d9f091eff0a10684170642c9d32a1c23c48b336921e552bffec40c55f6d41` |
