# A circle at every area — research draft

**Status:** Standalone mathematical research draft, 24 December 2026. This is a two-dimensional variational geometry result, not a physical de Sitter existence theorem and not part of the Born rule proof or its Lean formalization.

- [Manuscript (PDF)](a-circle-at-every-area.pdf)
- [LaTeX source](a-circle-at-every-area.tex)
- [Numerical checks](circle_check.py)
- [Source pins and verification receipt](SOURCE-AND-CHECKS.md)

## What the manuscript proves

For a positive continuous warp $h$ on an interval, the metric is $(d\theta^2\pm ds^2)/h(s)^2$, with angular period $2\pi$. Use the area coordinate $W'=h^{-2}$.

- In positive signature a horizontal circle minimizes length at every signed area among simple rectifiable loops separating the cylinder's ends (including overhangs) **if and only if** $h''\le h$ distributionally.
- In negative signature it maximizes spacelike length at every area among periodic 1-Lipschitz graphs, allowing null pieces, **if and only if** $h''\ge-h$ distributionally.
- The proof converts each height crossing into an exact angular price. It classifies nonslice equality curves, gives a sharp deficit coefficient under strict pinching, and reduces optimizations with fixed area and height range for an arbitrary continuous positive warp to two affine coefficients.
- For $h(s)=\cosh(\alpha s)$ with $\alpha>1$, the normalized length infimum of the two-cone sphere's separating loops is $\sqrt{t^2-(|z|-1+t)_+^2}$, where $t=1/\alpha$ and $z=\alpha m\in(-1,1)$ is the normalized signed area. The flat portion is exact and the minimum is not attained in the open cylinder. The corresponding Lorentzian $h(s)=\cos(\alpha s)$ problem has infinite supremum.

Read Sections 1–2 for the local-to-global equivalence, including the overhang argument, equality and strict pinching. Section 3 treats prescribed area and height range, without assuming the differential criterion. Section 4 gives the explicit excess-cone profile. Section 5 describes numerical illustrations; they are not a proof of the continuum results.

## Context and limitations

The comparison arose from an angular parametrization of prepared and tested directions in the separate rare-event message-counting research, then became a standalone geometric problem. The manuscript cites [D. Cant, Theorem 1.2](https://arxiv.org/abs/1610.05844), which assumes a two-sided curvature-expression bound and piecewise smooth Lipschitz radial graphs, and [B. Lambert and J. Scheuer, Theorem 1.1](https://arxiv.org/abs/1910.06696), whose hypersurface dimension is at least two. It also cites [Morgan–Hutchings–Howards](https://math.berkeley.edu/~hutching/pub/hohum2/hohum2.pdf) on least-perimeter regions in surfaces of revolution. These scope comparisons were checked at the cited sources; this is not a complete originality or literature audit.

The positive-signature theorem concerns essential separating loops rather than arbitrary disconnected regions. Extension to higher-dimensional spherical fibers and deficit estimates modulo boosted equality curves remain separate research questions. No M-theory, dynamical gravity, or full formal verification claim is made.

Run `python3 -B circle_check.py` from this folder (Python standard library only). The replay passed; see the receipt for details. All manuscript and checker files are exact source copies, without changing their mathematical content.

Jason Gray mathematics programme, with AI-assisted research and preparation.
