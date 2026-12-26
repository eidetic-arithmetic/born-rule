# The Compact Charged State

**Public research draft — 26 December 2026 UTC.** Jason Gray, assisted by OpenAI. Latest source checkpoint 18:41:29 UTC. Conditional mathematical physics, not a controlled compactification, an unconditional no-go theorem, or independently verified physical theory.

[Current manuscript §§1–203 (574 pages, as recorded in the source guide)](The-Compact-Charged-State.pdf) · [exact TeX](The-Compact-Charged-State.tex) · [previous 512-page PDF](The-Compact-Charged-State-512p.pdf) · [previous 512-page TeX](The-Compact-Charged-State-512p.tex) · [previous guide §§1–173](https://github.com/eidetic-arithmetic/born-rule/blob/529fd19f154541a63d4b4116f12d32c1d968586f/work-in-progress/de-sitter-witnesses/compact-charged-state/README.md).

[The Arithmetic of de Sitter Witnesses](../The-Arithmetic-of-de-Sitter-Witnesses.pdf) remains unchanged. I refers to that manuscript and II to the present sequel.

## New conditional results, §§174–203

- §§174–182: fitted boundary and core stretch tests, relative magnetic flux and the ordinary current comparison, with true boundary, geometric and signed-work hypotheses. The optical and magnetic inequalities continue to constrain particular exterior data, rather than arbitrary exact changes of the metric or field.
- §§183–195: regular directional bulk pressure, a wrapped-circle bend in one equation with a separate residual, moving weighted volume and strain, two null tests, projected Maxwell momentum and signed boundary work. The pressure comparison uses frozen flat short-translation contributions and assumptions on optical covectors, exact field changes, sources and exterior geometry. A physical source or wall jump may alter those tests.
- §§196–198 ([short pressure difference](The-Compact-Charged-State.tex#L50716), [vertical matrix estimate](The-Compact-Charged-State.tex#L50799)): taking a difference cancels warp derivatives and common curvature under the stated basic metric hypothesis. The regular bulk deficit is large on the trial common-length relation (over 6,200 in the tight example), with a separate wall contribution.
- **The wall transmits the missing difference.** [Theorem 200.1](The-Compact-Charged-State.tex#L51342), source `9cb78b6ac`, 18:31:27 UTC, solves the nonlinear junction/pressure-difference boundary problem at the specified fixed trial field. A tiny middle change of the third length of 1.2–2.2 × 10⁻¹⁰ suffices, with first-iterate error below 1.2 × 10⁻¹⁵. [Theorem 201.1](The-Compact-Charged-State.tex#L51576) tests that **same restricted metric** on the separate fourth bulk equation, where the remaining deficit exceeds 49 even at k=0 under the stated common exact magnetic changes. This is not a contradiction: different equations constrain the same data. The earlier frozen mismatch is not a general physical obstruction; both short lengths and other fields must be allowed to respond jointly.
- [Lemmas 202.1 and 203.1, Theorem 203.2](The-Compact-Charged-State.tex#L51726), source `0c23bbc20e`, 18:40:07 UTC: the log-product and log-ratio equations have a triangular partly elliptic structure. A positive Neumann potential of the gradient square supplements the sup norm, and the second inverse controls missing derivatives and nonlinear products in a weighted Fourier algebra under the stated frequency gap and end-trace conditions. This is an inverse estimate, not a coupled solution of the physical Einstein–Maxwell boundary problem.

**Open:** the coupled short-length response with true junction conditions, Maxwell and the physical stress/charge comparison; actual nonlinear interacting dressed I.(126), absolute covariant renormalized stress/subtraction, matching and controlled positive vacua. Neither an actual interacting solution nor a general no-go follows.

## Verification and provenance

Exact PDF/TeX and two source checkers from Math snapshot `819a4e54b78d9cece8a2a90b58d3def70abfb1c3`; the 512-page edition is preserved byte-for-byte. Fresh original [optical checker](check_optical_cuts.py) and [wrapped-pressure checker](check_wrapped_pressure.py) both passed with unchanged exact [winding pressure](winding_pressure.py) dependency (Python assertions enabled; source executed in memory). The optical tests include the fitted loss below 5 × 10⁻⁷ and signed magnetic work. The wrapped tests include rational image-moment enclosures, bulk gap and wall difference/derivative, contraction and residual estimates: wall difference 15603.15081923–15603.16068295, derivative 7777.36878117–7777.45258392, fourth deficit above 49.9142980 in the stated tighter response. These check finite rational bounds, not the analytic proof, physical field identifications or full coupled boundary problem. No full independent written audit, Lean verification or LaTeX rebuild; private notes and handoffs excluded.

| File | Exact source Git blob | SHA-256 |
| --- | --- | --- |
| `The-Compact-Charged-State.pdf` | `6f2068da0af2104ee4a970b78b6b2816476df9c0` | `9174e4a1501fd1c73e5a5e30c18c5ba60fae7708408a2431c88e7219e4e04062` |
| `The-Compact-Charged-State.tex` | `5bfaa3fa3ca3862f52082fef96223eabdab896ab` | `f3805589f1aaad0d0b6dc17f48843f75dc4fc965783694c15a8f8b4a029eea14` |
| `check_optical_cuts.py` | `9ab7542372c77263fd826aa4e9c6daf930df2cde` | `a00567a9de5cea29de294754200e8667da2858faeb59df4f8a880a9e556991cc` |
| `check_wrapped_pressure.py` | `a9183e282e8d97648f22a18a0a575b505d63d45f` | `aabfad9d3addeb911edb93affcc292ce56f2e20fd08bf569c092e28d98c02a74` |
