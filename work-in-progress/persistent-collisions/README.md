# Persistent Angular Collisions and the Real Spacing Problem

**Research draft — December 2026.** Jason Gray. This is a continuation of the original nine-direction SU(3) regulator program. The unrestricted uniform gap for all sufficiently small real (t) is **open**. These are written research arguments and reductions, not an independently checked, refereed, or Lean-certified theorem of uniform expansion.

- [Full manuscript (PDF)](Persistent-Collisions.pdf) · [LaTeX source](Persistent-Collisions.tex)
- [Extended independent AI-assisted audit (PDF)](AUDIT-Spectral-Faithfulness-extended.pdf) · [LaTeX source](AUDIT-Spectral-Faithfulness-extended.tex) — includes the newer all-real investigation through §34, not just the earlier reciprocal-mesh audit.
- [Exact earlier audit source cited by Persistent Collisions](AUDIT-Spectral-Faithfulness-cited-source.tex): Git blob `08f685c101727a745771d02ccabadb56f3d95801`.

## Reading guide

1. Begin with [Spectral Faithfulness §§52–54](../spectral-faithfulness/Spectral-Faithfulness.pdf), the [original seven-page reciprocal-mesh audit](../spectral-faithfulness/AUDIT-Spectral-Faithfulness.pdf), and [Escape and Diffusion, §§1–4 and 6](../spectral-transfer/Escape-and-Diffusion.pdf) (the [exact source cited by Spectral Faithfulness](../spectral-transfer/Escape-and-Diffusion-cited-source.tex)). The reciprocal-mesh argument and its existing review remain intact.
2. Persistent Collisions §§1–6 turn persistent failure into angular and whole-rotation collision constraints; §5 isolates a sparse-cutoff cumulative slow-rank criterion. §§7–19 transfer the slow ranks to finite placed labelled graphs, and quantify path costs, generic exceptional parameters and volume exponents. The parameter-exception estimate is not a uniform all-real estimate.
3. §§20–34 investigate graph routing, shared-path costs, finite observation and entropy/rank constraints. §§35–39 quantify finer-scale crowding, shorter observation times, internal slow modes, simultaneous descent and Fourier excess on disjoint bands. The final Fourier excess is a necessary condition for the selected sparse sequences. It does not rule out duplicated positions or close the cumulative multiplicity problem.
4. The extended audit §§32–34 develops bounded weakly-null witnesses, Gaussian-column limits and ordinary path/endpoint prediction bounds. Positive finite escape rates with retention bounded below require exponentially many directions; vanishing retention is still compatible with the scalar test kernels. Those kernels are abstract limiting tests, not realized counterexamples for the actual generators.
5. The remaining step is to use actual rotation geometry and joint constraints to exclude the bad configurations with adequate uniform quantitative control. The earlier mesh formula `g(μ_{1/N}) = 4/(7N²) − 9/(28N⁴) + O(N⁻⁶)` was independently AI-audited for large integral N; the new arguments do not establish that formula at unrestricted real spacings. The compact-group walk gap is not a four-dimensional Yang–Mills physical mass gap.

The original TeX bibliography calls several sources private because that was their status when written; the public reading links above resolve the primary spectral dependencies. The mathematical proofs in the extended materials have not been separately replayed or independently audited as a whole for this release. No new formal-verification claim, license, or publication status is implied.

## Source identity

The manuscript and extended audit are exact snapshots from the December 23 research tree (private Math main snapshot `5f55c4b58c4c184373ffebab660592a9c71a0adb`). The PDF/TeX pairs are byte-preserved; the former public editions and tags are unchanged.

- Persistent-Collisions.pdf: `828300341ca43abf211d723f4887d4093f581f7c`
- Persistent-Collisions.tex: `36d03b83274d60066d06250a65cdccfda2e79d10`
- AUDIT-Spectral-Faithfulness-extended.pdf: `a1fb89f6014badfd934caa6b693192d10351fc1a`
- AUDIT-Spectral-Faithfulness-extended.tex: `e288b728feb45b472bd1ca0792e87051645548fb`
- AUDIT-Spectral-Faithfulness-cited-source.tex: `08f685c101727a745771d02ccabadb56f3d95801`
