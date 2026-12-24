# Persistent Angular Collisions and the Real Spacing Problem

**Research draft — December 2026.** Jason Gray. This is a continuation of the original nine-direction SU(3) regulator program. The unrestricted uniform gap for all sufficiently small real (t) is **open**. These are written research arguments and reductions, not an independently checked, refereed, or Lean-certified theorem of uniform expansion.

- [Full manuscript (PDF)](Persistent-Collisions.pdf) · [LaTeX source](Persistent-Collisions.tex)
- [Extended independent AI-assisted audit (PDF)](AUDIT-Spectral-Faithfulness-extended.pdf) · [LaTeX source](AUDIT-Spectral-Faithfulness-extended.tex) — includes the newer all-real investigation through §38, not just the earlier reciprocal-mesh audit.
- [Exact earlier audit source cited by Persistent Collisions](AUDIT-Spectral-Faithfulness-cited-source.tex): Git blob `08f685c101727a745771d02ccabadb56f3d95801`.

## Reading guide

1. Begin with [Spectral Faithfulness §§52–54](../spectral-faithfulness/Spectral-Faithfulness.pdf), the [original seven-page reciprocal-mesh audit](../spectral-faithfulness/AUDIT-Spectral-Faithfulness.pdf), and [Escape and Diffusion, §§1–4 and 6](../spectral-transfer/Escape-and-Diffusion.pdf) (the [exact source cited by Spectral Faithfulness](../spectral-transfer/Escape-and-Diffusion-cited-source.tex)). The reciprocal-mesh argument and its existing review remain intact.
2. Persistent Collisions §§1–6 turn persistent failure into angular and whole-rotation collision constraints; §5 isolates a sparse-cutoff cumulative slow-rank criterion. §§7–19 transfer the slow ranks to finite placed labelled graphs, and quantify path costs, generic exceptional parameters and volume exponents. The parameter-exception estimate is not a uniform all-real estimate.
3. §§20–34 investigate graph routing, shared-path costs, finite observation and entropy/rank constraints. §§35–39 quantify finer-scale crowding, shorter observation times, internal slow modes, simultaneous descent and Fourier excess on disjoint bands. §§40–43 give finite effective dimension, accelerated escape, graph-energy transport with coefficient one up to placement error, and a common positive measure testing all tensor-square probes (including the diagonal weight ray). The graph construction, child selection and covering costs still prevent the uniform conclusion.
4. §44 proposes a common spectral edge for sparse witnesses and a quantitative exit-measure decay. The forward direction takes the extended audit's §21 sparse witness theorem as input. It permits signed and complex local spectral tests; its positive-test conclusion concentrates relative mass at the selected edge and suppresses exit mass on the inverse-defect clock. Excluding that shrinking window for the actual matrices remains open.
5. The extended audit §§32–34 develops bounded weakly-null witnesses, Gaussian-column limits and ordinary path/endpoint prediction bounds. §§35–36 exhibit separated loop images inside the ordinary identity fibre on the diffusive or inverse-eigenvalue clock, respectively. §37 gives a gradient-budget identity and conjugation-charge inequality at every length. §38 exhibits a free-product tree representation paying those charges on every scale while short words remain asymptotically trivial. It is a letter-group model, not an SU(3) representation, and it cannot disprove the gap. It rules out simply summing the charges without using simultaneous compact-group relations.
6. The remaining step is to use actual rotation geometry and joint constraints to exclude the bad configurations with adequate uniform quantitative control. The earlier mesh formula `g(μ_{1/N}) = 4/(7N²) − 9/(28N⁴) + O(N⁻⁶)` was independently AI-audited for large integral N; the new arguments do not establish that formula at unrestricted real spacings. The compact-group walk gap is not a four-dimensional Yang–Mills physical mass gap.

The original TeX bibliography calls several sources private because that was their status when written; the public reading links above resolve the primary spectral dependencies. The mathematical proofs in the extended materials have not been separately replayed or independently audited as a whole for this release. No new formal-verification claim, license, or publication status is implied.

## Source identity

The manuscript and extended audit are exact paired sources from the December 24 UTC research tree (Math main snapshot `111f0fc7c6839a2a9378f3f46237720e068086a6`). The new Persistent Collisions source and PDF were committed together at `36c084bccf0fcc28f347f8ed89dfca20bd22892a`; the extended audit at `bcccbc3904e32cee95f08fc88b5f85a9b9d797b3`. They are research drafts, and their new proofs are not represented as freshly independently verified. The [previous public snapshot](https://github.com/eidetic-arithmetic/born-rule/tree/d6c33da4c3c493b51e30791d07a81096dc978190/work-in-progress/persistent-collisions) remains available by commit; tags and the original seven-page reciprocal-mesh audit have not been changed.

- Persistent-Collisions.pdf: `0603ed44fcc0478a85ede848a427f9dedf1fb300`
- Persistent-Collisions.tex: `36a83558189ccbec67941d75c6902f86fcc6cb5d`
- AUDIT-Spectral-Faithfulness-extended.pdf: `836d495c52a372dede4e56491173cfc52fb24816`
- AUDIT-Spectral-Faithfulness-extended.tex: `8d519824c7143d158840e071f94f5759b9bd80f7`
- AUDIT-Spectral-Faithfulness-cited-source.tex: `08f685c101727a745771d02ccabadb56f3d95801`
