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

Do not extend this to all arbitrary regions: Proposition 5.1 constructs smooth, reflection-symmetric, strictly stable rotational spheres in each dimension $n+1\ge3$ where two polar caps beat the equatorial slice at half volume by an arbitrarily large factor. Reflection symmetry alone is insufficient. For arbitrary sets at a peak the general classification remains open, including whether symmetry and subadditivity of the slice profile suffice under the curvature criterion. The following all-radial-graphs sequel removes the restriction on changes of monotonicity for graphs and nonincreasing occupied section fractions.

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

## Stability of every slice suffices for all radial graphs

[PDF](all-radial-graphs.pdf) · [LaTeX](all-radial-graphs.tex) · [model checker](model_check.py)

Theorems 1.1 and 1.2 give the local-to-global criterion with **any number of radius turns**, with no size restriction beyond compact range in the height interval. For a positive continuous function F on an interval, normalized spherical measure, and every Lipschitz f on the unit n-sphere, the inequality

$$
\int \sqrt{F(f)^2+F(f)^{-2/n}|\nabla f|^2}\ge F\left(\int f\right)
$$

holds exactly when $F''\ge -n F^{-1-2/n}$ in distributions. The conformal-radius version is $h''\le h$. The sufficiency applies on bases with the normalized spherical isoperimetric comparison, and to arbitrary finite-perimeter separating sets **whose occupied section fractions are nonincreasing**. The earlier valley theorem additionally permits nonmonotone fractions when its radius-shape assumption holds. Theorem 1.3 classifies equality for smooth spherical warps via constant-curvature transition bands. The two older price bounds fail in mixtures; this sequel optimizes both a model's starting slope and the length of a wall before a cap, using the sign of the slope sensitivity at its zeros and a common-volume pairing.

Neither this nor the prior result establishes arbitrary-set isoperimetry on general single-peak or multimodal radii. The symmetric counterexamples above remain valid.

## A spacelike graph at fixed volume

[PDF](a-spacelike-graph.pdf) · [LaTeX](a-spacelike-graph.tex) · [checker](spacelike_check.py)

Theorem 1.1 gives the opposite area inequality for periodic/closed-base weakly spacelike (1-Lipschitz in optical height) graphs in $r^2(g_M-ds^2)$ with continuous positive radius $r=1/h$ and the spherical base comparison. Here $h''+h\ge0$ is sufficient and necessary on the unit sphere. The equality graphs on the sphere are constants or boosts of the displayed form inside bands where $h''+h=0$. Unlike the classical smooth null-convergence result, this argument explicitly admits corners in the warp and lightlike pieces in competitors; an extremizing rearrangement has no null part. It uses simultaneous selection of a slope at corners and a monotone flux identity through an interval of descent.

## Quantitative geometry of de Sitter graphs

These three sequels study a **given mathematical de Sitter hyperboloid of curvature one**, at fixed signed volume and modulo Lorentz changes of frame. They do not establish a physical positive cosmological constant, an interacting compact state, M-theory, or a mass-gap result.

- [The thinnest strip](the-thinnest-strip.pdf) ([source](the-thinnest-strip.tex), [checks](strip_check.py)): determines the exact feasible triples of signed area, length and least strip half-width in two-dimensional de Sitter space. For absolute signed area A the optical half-width runs from arctan(A/(2π)) to arctan(exp(A/4)); the maximal length at each width has a closed lens formula, is strictly decreasing and strictly concave in proper half-width. At every width other than the narrowest, the lengths run from zero to the maximum. At zero area the proper-width quadratic deficit has sharp leading coefficient π in unnormalized length.
- [Two points determine the sharp cost of a uniform error](two-points.pdf) ([source](two-points.tex), [peak checks](peak_check.py)): hypersurface dimension n≥2, probability measure on the unit sphere, fixed slice proper time a. The minimum deficit at small uniform distance s from the equality orbit (or small excess width s) is asymptotic to $s^2/(2\log(1/s))$ for n=2, and $C_n s^n$ for n>2 with $C_n=2\omega_{n-1}/(n\omega_n I_n^{n-1})$ and $I_n=\int_0^\infty(1+x^{2n-2})^{-1/2}dx$. Two signed contact masses of size one half are forced; either same-sign antipodes or an approaching opposite-sign pair attains the leading cost. The profile in n>2 is the normalized radial Born–Infeld potential; the paper also gives sharp local quadratic H¹ stability, greatest possible strip width, and a single-point result under a strict spectral-gap hypothesis.
- [The second logarithm](the-second-logarithm.pdf) ([source](the-second-logarithm.tex), [Green-field checks](green_check.py)): separates those two concentration geometries in dimension two. Put $R=\cosh a$, $U=\log(4/\alpha)$ and solve $s=R\alpha(U-1/2)$ on the small branch. The manuscript obtains $I_a(s)=R^2\alpha^2(U-1)/2+O_a(\alpha^{2+\xi})$ for some absolute positive ξ, in all four constraints of exact/at-least uniform distance or excess width. Thus the reciprocal deficit $s^2/(2I_a(s))$ is $U+1/(4(U-1))+O_a(\alpha^\xi)$, including the second logarithm and volume-dependent constant. Same-sign antipodal peaks survive at this precision; opposite-sign concentration has divergent excess at scale α². Near minimizers have explicit outer Green-field and inner radial limits. Exact symmetry at a fixed small positive distance remains open.

The cited radial point-charge profile has a precedent in [Bonheure–Colasuonno–Földes, proof of Proposition 3.10](https://arxiv.org/abs/1707.07517); the new proposed geometric claim concerns the signed contact balance after optimizing the Lorentz frame. Related comparisons are [Fuglede's Euclidean stability](https://doi.org/10.2307/2001401) and [Lange–Peteranderl's conical Minkowski inequalities](https://arxiv.org/abs/2510.26755). The cited smooth spacelike comparison is [Lambert–Scheuer, Theorem 1.1](https://arxiv.org/abs/1910.06696). The later manuscripts' archived links to private predecessors all have exact public counterparts in this directory.

[New source pins and replay receipt](GEOMETRY-AND-STABILITY-2026-12-24.md). All five numerical checks passed; these finite diagnostic and quadrature results are not full independent analytic proof or Lean verification.
