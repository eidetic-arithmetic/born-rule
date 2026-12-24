# Warped-product isoperimetry — research drafts

**Status:** Standalone mathematical research draft, 24 December 2026. These are variational geometry results, not a physical de Sitter existence theorem and not part of the Born rule proof or its Lean formalization.

- [Manuscript (PDF)](a-circle-at-every-area.pdf)
- [LaTeX source](a-circle-at-every-area.tex)
- [Numerical checks](circle_check.py)
- [Source pins and verification receipt](SOURCE-AND-CHECKS.md)

## A circle at every area (two dimensions)

For a positive continuous warp $h$ on an interval, the metric is $(d\theta^2\pm ds^2)/h(s)^2$, with angular period $2\pi$. Use the area coordinate $W'=h^{-2}$.

- In positive signature a horizontal circle minimizes length at every signed area among simple rectifiable loops separating the cylinder's ends (including overhangs) **if and only if** $h''\le h$ distributionally.
- In negative signature it maximizes spacelike length at every area among periodic 1-Lipschitz graphs, allowing null pieces, **if and only if** $h''\ge-h$ distributionally.
- The proof converts each height crossing into an exact angular price. It classifies nonslice equality curves, gives a sharp deficit coefficient under strict pinching, and reduces optimizations with fixed area and height range for an arbitrary continuous positive warp to two affine coefficients.
- For $h(s)=\cosh(\alpha s)$ with $\alpha>1$, the normalized length infimum of the two-cone sphere's separating loops is $\sqrt{t^2-(|z|-1+t)_+^2}$, where $t=1/\alpha$ and $z=\alpha m\in(-1,1)$ is the normalized signed area. The flat portion is exact and the minimum is not attained in the open cylinder. The corresponding Lorentzian $h(s)=\cos(\alpha s)$ problem has infinite supremum.

Read Sections 1–2 for the local-to-global equivalence, including the overhang argument, equality and strict pinching. Section 3 treats prescribed area and height range, without assuming the differential criterion. Section 4 gives the explicit excess-cone profile. Section 5 describes numerical illustrations; they are not a proof of the continuum results.

## Context and limitations

The comparison arose from an angular parametrization of prepared and tested directions in the separate rare-event message-counting research, then became a standalone geometric problem. The manuscript cites [D. Cant, Theorem 1.2](https://arxiv.org/abs/1610.05844), which assumes a two-sided curvature-expression bound and piecewise smooth Lipschitz radial graphs, and [B. Lambert and J. Scheuer, Theorem 1.1](https://arxiv.org/abs/1910.06696), whose hypersurface dimension is at least two. It also cites [Morgan–Hutchings–Howards](https://math.berkeley.edu/~hutching/pub/hohum2/hohum2.pdf) on least-perimeter regions in surfaces of revolution. These scope comparisons were checked at the cited sources; this is not a complete originality or literature audit.

The positive-signature theorem concerns essential separating loops rather than arbitrary disconnected regions. The higher-dimensional continuations below concern a different competitor class; deficit estimates modulo boosted equality curves remain a separate research question. No M-theory, dynamical gravity, or full formal verification claim is made.

Run `python3 -B circle_check.py` from this folder (Python standard library only). The replay passed; see the receipt for details. All manuscript and checker files are exact source copies, without changing their mathematical content.

Jason Gray mathematics programme, with AI-assisted research and preparation.

## Two caps at the same volume (higher-dimensional arbitrary sets)

[PDF](two-caps.pdf) · [LaTeX](two-caps.tex) · [cap checker](cap_check.py) · [axial search](axial_search.py)

For the radius $r=1/h$ in conformal height $s$, suppose $r$ is monotone or decreases and then increases (flat stretches allowed). The same upper curvature condition $h''\le h$, understood distributionally, suffices for every finite-perimeter set filling the lower end and missing the upper end with a compact transition. Disconnected competitors and overhangs are allowed. The general functional inequality uses only normalized spherical isoperimetric comparison on the base; the necessity statement uses the round sphere.

With a smooth pole and nondecreasing radius in meridian distance, Theorem 5.1 gives centered balls as minimizers at all volumes exactly when $K_{\rm rad}\le K_{\rm tan}$, including arbitrary relatively compact sets (finite-volume sets on a complete end). This supplies the converse to the necessary conditions in [Banerjee, Theorem 1.3(ii)–(iii)](https://arxiv.org/abs/2603.22069), for rotationally symmetric Cartan–Hadamard manifolds. The comparator is a ball **in the given manifold**, not a ball of the same volume in a constant-curvature model. Section 5 gives the weighted Euclidean corollary, and Section 6 gives rigidity by transplanting equality cases in the constant-curvature transition band. These are proposed written proofs and require further independent mathematical review.

## A quarter turn at a vertical wall (single peak, graphs)

[PDF](a-quarter-turn.pdf) · [LaTeX](a-quarter-turn.tex) · [checker](quarter_turn.py)

When the radius increases then decreases, Theorem 1.1 establishes the same comparison for **radial graphs** with no bound on their oscillation beyond compact range in the coordinate domain; the differential condition is necessary on the sphere. The preceding cap price fails at a peak, so this argument continues the rotation through a zero of the mean curvature, using a new positivity identity (Lemma 2.1) and the monotonicity of graph section volumes. The graph hypothesis is used explicitly in the derivative of the linear continuation.

Do not extend this to all arbitrary regions: Proposition 5.1 constructs smooth, reflection-symmetric, strictly stable rotational spheres in each dimension $n+1\ge3$ where two polar caps beat the equatorial slice at half volume by an arbitrarily large factor. Reflection symmetry alone is insufficient. For arbitrary sets at a peak the general classification remains open, including whether symmetry and subadditivity of the slice profile suffice under the curvature criterion. Several changes of monotonicity remain open for the graph comparison.

The exact archival LaTeX and PDF cite the private pinned predecessor; the public equivalent is [Two caps at the same volume](two-caps.pdf), included above.

## Sequel checks and prior comparisons

[Source pins and replay receipt](SEQUELS-2026-12-24.md). The three numerical scripts ran successfully with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. They contain floating-point quadrature, local optimization and derivative diagnostics, not proofs of continuum inequalities.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B axial_search.py
python3 -B cap_check.py
python3 -B quarter_turn.py
```

The cited comparisons include [Guan–Li–Wang, Theorem 1.2 and Remark 1.3](https://arxiv.org/abs/1609.08238) under the two-sided curvature bound, [Kwong, Theorem 2](https://arxiv.org/abs/1708.06682) for convex slice profiles, [Vétois, Theorem 1.2](https://arxiv.org/abs/1705.10839) for the flow with small initial half-Hölder modulus, and [OpenAI's generalized Cartan–Hadamard isoperimetry preprint](https://github.com/openai/math/tree/main/preprints/Generalized-Cartan-Hadamard-isoperimetry-and-Euclidean-equality-rigidity-September-23-2026) concerning comparisons with constant-curvature models. The named scopes were checked; no comprehensive originality claim or physical de Sitter theorem is being made.
