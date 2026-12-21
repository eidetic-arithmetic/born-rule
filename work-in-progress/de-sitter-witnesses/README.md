# The Arithmetic of de Sitter Witnesses

> **Working draft.** The constructions apply to the stated mathematical models. A family realizing arbitrarily small controlled positive cosmological constants in full M-theory remains open. The numerical checks are not a Lean formalization and are separate from the Born rule paper.

[Manuscript, 22 pages](The-Arithmetic-of-de-Sitter-Witnesses.pdf) · [TeX](The-Arithmetic-of-de-Sitter-Witnesses.tex) · [De Luca, Silverstein and Torroba, v1](https://arxiv.org/abs/2612.30255v1)

Can the example in the December 2026 paper be turned into a sequence of controlled positive vacua accumulating at zero? The reference model on the fixed discrete grid has a gap with any positive length floor. The same obstruction applies to relaxed minima certified by a common Casimir band. We construct three routes to accumulation in enlarged potentials. None yet supplies a family of M-theory compactifications.

The central calculation is on [pages 3–5](The-Arithmetic-of-de-Sitter-Witnesses.pdf#page=3). Stationarity makes the second flux nonzero. The fibre force removes exactly resonant windings from the estimate. At fixed fractional margin the lower bound for energy in four-dimensional Planck units is proportional to the fourteenth power of the second flux magnitude divided by the thirteenth power of Casimir weight and the thirty-first power of winding denominator. Sections 5 and 6 attain these exponents. The wall can test the very same winding that carries the force.

## Proofs by question

| Question | Result and hypotheses |
| --- | --- |
| Can three separately admissible fluxes be combined? | [Proposition 2.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L127) gives the simultaneous congruence for the two classes in Appendix A.5. [Theorem 8.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1162) computes the converse image for relative integral shifts with fixed trivializations. |
| Can anisotropy, shear or zero flux evade the gap? | [Theorem 3.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L148) covers every stationary point, either sign. [Theorem 3.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L233) gives the sharp price and rigidity at saturation. [Proposition 3.3](The-Arithmetic-of-de-Sitter-Witnesses.tex#L274) treats fixed algebraic phases. |
| How small could a certified result be? | [Theorem 3.4](The-Arithmetic-of-de-Sitter-Witnesses.tex#L300) bounds the shortest winding and the Casimir energy in Planck units for W at least one. [Corollaries 4.1–4.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L378) transfer the gap to arbitrary continuous relaxations passing the comparisons. The numerical floor of 1.26 × 10⁻⁶⁰ assumes the 405 ppm test with actual errors at most 279 ppm on each well. The source gives its estimates for one chosen sector. |
| What if the correction shifts the critical point? | [Proposition 4.3](The-Arithmetic-of-de-Sitter-Witnesses.tex#L433) gives explicit tolerances on selected directional forces. These are independent hypotheses. |
| Can one attain the price? | [Theorem 5.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L484) varies negative Casimir weight at the original phase and grid. [Section 5.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L575) varies flux resolution alone. [Theorem 6.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L673) varies the winding phase. [Section 6.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L865) realizes the joint exponents. The limiting Hessian tests include all eleven reference directions. |
| Can a small nonflat connection supply the phase? | [Section 6.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L890) proves a sharp curvature estimate for Chern–Simons periods on a flat three-torus. [Theorems 7.1 and 7.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L992) exclude escape even with arbitrary real offsets under slice or averaged matching and force bounds. |
| Are infinitely many raw labels or twists available? | [Proposition 8.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1329) reduces raw lifts by explicit wall-preserving shears. [Theorem 8.3](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1393) bounds twist under the fixed tadpole and two flat-torus period laws. |
| Can correlated uncertainty still permit tuning? | [Proposition 9.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1445) uses step bounds. [Theorem 9.2](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1480) is a general exact test using compact extrema for every correction subject to directed difference bounds. |

## Reproduction

Run from this directory with Python 3 and assertions enabled. No third-party Python packages are needed.

```sh
python3 check_floor.py
python3 check_weight.py
python3 check_winding.py
pdflatex -halt-on-error The-Arithmetic-of-de-Sitter-Witnesses.tex
pdflatex -halt-on-error The-Arithmetic-of-de-Sitter-Witnesses.tex
```

[check_floor.py](check_floor.py) checks the numerical inequalities in the explicit floor. [check_weight.py](check_weight.py) uses [casimir.py](casimir.py) for outward enclosures of the five-dimensional sum, its gradient and its Hessian. [check_winding.py](check_winding.py) certifies finite moments in the diagonal limit. The [quadrature proof](The-Arithmetic-of-de-Sitter-Witnesses.tex#L609) and [diagonal tail argument](The-Arithmetic-of-de-Sitter-Witnesses.tex#L673) are part of the verification. These tests do not rerun the external authors’ EFT or Lean supplements.

## The next question

**Can the negative winding contribution grow while the charge, tension, species scale and light spectrum remain compatible?** This is the main open problem. [Section 10](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1515) states a sufficient lifting test. At large weight the projected long warp mode shrinks, yet the allowed relative mismatch in the leading source cancellation shrinks too. A new construction must track both. For changing wall data, identify any leading transgression on the selected multiple cover in [Section 7.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L1077). Without a new contribution the averaged period argument applies.

The second open problem is to calculate signed corrections across the adjacent sectors reported after equation (5.45). A successful calculation could certify individual values below a conservative band threshold. A sequence approaching zero would still have to evade the compactness and finite-label assumptions.

For the distinction between replicating records and changing a coefficient in a physical action, see [Section 1.1](The-Arithmetic-of-de-Sitter-Witnesses.tex#L90).