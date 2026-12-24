# Spectral Transfer

**Research drafts — 23 December 2026.** Jason Gray. Four manuscripts extracted from the spectral-faithfulness program. The papers and source versions below are unchanged archival snapshots, not Lean certifications or refereed publications.

## Where to start

| Manuscript | Reading guide |
| --- | --- |
| [Escape and Diffusion (PDF)](Escape-and-Diffusion.pdf) · [TeX](Escape-and-Diffusion.tex) | §§1–4: angular escape, two-product counting and finite comparison. §6: the all-frequency reciprocal-mesh result and quantitative weighted algebraic rotation bounds; §7: operator-norm heat convergence and low-spectrum stability. |
| [Propagation of Spectral Failure (PDF)](Propagation-of-Spectral-Failure.pdf) · [TeX](Propagation-of-Spectral-Failure.tex) | §1: qualitative reformulation of the Varjú comparison question; §5: one-logarithm finite-frequency comparison in every compact semisimple Lie type; §§10–12: spectral independence and couplings, with precise factor hypotheses. |
| [Simultaneous Arithmetic Specialization (PDF)](Simultaneous-Arithmetic-Specialization.pdf) · [TeX](Simultaneous-Arithmetic-Specialization.tex) | §§1–3: concentration of random polynomials with large digit alphabets and common-factor inverse theorem; §§4–5: joint specialization in several variables and at several places; §6: projective dense-generation criterion. |
| [Matched Spectral Comparisons (PDF)](Matched-Spectral-Comparisons.pdf) · [TeX](Matched-Spectral-Comparisons.tex) | §§2–4: free-group spectral tails and coherent-vector estimates; §§5–6: an extremal conductance kernel and sharp Gaussian mixing profile for weighted chains. |

## How the breakthrough fits together

1. The older [Cubic Arithmetic and Physical Law excerpt](context/Cubic-Arithmetic-and-Physical-Law-regulator.tex) gives the nine original directions, their probabilities, the limiting planar heat law, and the distinction from four-dimensional quantum Yang–Mills. Set the quadratic-field element $s=\sqrt{-3}$ and use $C_t(X)=(I-tX/2)^{-1}(I+tX/2)$.
2. The [Purity and Confinement excerpt](context/Purity-and-Confinement-continuum-obstruction.tex) explains a separate fixed-lattice obstruction: changing the clock alone cannot preserve positive tension and a positive neutral gap in the specified regime. These excerpts are historical context, not separately compiled manuscripts.
3. [Spectral Faithfulness](../spectral-faithfulness/Spectral-Faithfulness.pdf), especially §§7, 39 and 43, provided the original propagation, specialization and matched-comparison ideas. Escape and Diffusion quantified its product comparisons. Spectral Faithfulness §§52–53 then applied those comparisons to a smoothed bounded phase test, avoiding cumulative losses in modulus descent. The revised Escape and Diffusion §6 reconstructs the argument and extends its consequences.
4. **Exact cited dependency:** [archived earlier Escape and Diffusion source](Escape-and-Diffusion-cited-source.tex), Git blob `17ea5bf8605c6e4d9c0b2aeac5223b47157bb01a`, is the version used by Spectral Faithfulness §§52–53, not the later all-frequency synthesis. The link in the original Spectral Faithfulness source has an extra terminal character in its commit identifier; this archived copy resolves the dependency without altering the original manuscript.

## Independent proof review

[Seven-page audit of Spectral Faithfulness (PDF)](../spectral-faithfulness/AUDIT-Spectral-Faithfulness.pdf) · [TeX](../spectral-faithfulness/AUDIT-Spectral-Faithfulness.tex). The December 23 independent AI-assisted mathematical audit reported no fatal gap in §§52–54 or the underlying product comparisons, corrected the dependency link and clarified a normalization. For sufficiently large reciprocal integers, the review derives

$$
g(\mu_{1/N})=\frac{4}{7N^2}-\frac{9}{28N^4}+O(N^{-6}).
$$

It identifies the two fundamental isotypic spaces (combined complex dimension 18), and next rescaled spectral minimum $9/7$. The audit is not independent human referee certification. The uniform gap for arbitrary sufficiently small real steps is still open, and the planar group-walk gap is not a physical four-dimensional Yang–Mills mass gap.

The weighted algebraic-rotation comparison in Escape and Diffusion concerns SU(2)/SO(3) under the stated degree, height and distance-to-nongeneration hypotheses. It is distinct from a theorem for arbitrary real gates and from the general uniform Varjú comparison question. The papers' proofs, hypotheses, and external citations remain authoritative for the precise scope.

## Source identities

- `Escape-and-Diffusion.pdf`: `f403f0eaa886de599260d65485aae6f08f2ef49c`
- `Escape-and-Diffusion.tex`: `26da5aaf1a388bcfd760040c2a2729a65ba31fa1`
- `Matched-Spectral-Comparisons.pdf`: `17d410d0103629b67ae1cfada55b855aded8ee0e`
- `Matched-Spectral-Comparisons.tex`: `775e28dac0d8cc656306688e0054a08585b246ed`
- `Propagation-of-Spectral-Failure.pdf`: `29b4ae232db579d3f7c78f8d8a12a58a7a7243ae`
- `Propagation-of-Spectral-Failure.tex`: `9cc60a3198fa02e051ed7d6d8acbe63da6902a7b`
- `Simultaneous-Arithmetic-Specialization.pdf`: `85ce9fa4ec24b1dbf4c66e43794fbce92c5367a7`
- `Simultaneous-Arithmetic-Specialization.tex`: `da8f91e849e2211eaa5808ac27839cea11ca44b3`
- `Escape-and-Diffusion-cited-source.tex`: `17ea5bf8605c6e4d9c0b2aeac5223b47157bb01a`

## Further research on arbitrary real spacing

[Persistent Angular Collisions and the Real Spacing Problem](../persistent-collisions/) collects the continuation through §39 together with the extended audit through §34 and its exact cited earlier source. The all-real spacing problem remains open; the reciprocal-mesh manuscripts and original audit above are unchanged.
