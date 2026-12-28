# A weighted mixed-trace estimate for the finite Wilson diffusion

**Jason Gray and Nick Etz · Eidetic Arithmetic · 28 December 2026.** Research-draft continuation. OpenAI Codex assisted the proof under review; the underlying vertical-Hessian calculation also credits Gemini. No continuum gauge-field reconstruction, uniform physical mass gap, or comparison of the restricted rough inverse with the interacting covariance is claimed.

## 1. Statement and scale

Fix SU(N), N≥2, and the four-dimensional discrete torus with M sites per side. Use the product action-matched bi-invariant metric, the homogeneous Wilson probability measure π proportional to exp(−βS), and the finite-lattice scalar diffusion H=∇*∇. Here S is the Wilson action with unit coefficient. Suppose β is comparable to log M, b=1+β, and u is a smooth real gauge-invariant function in the spectral band 0≤H≤Bb for fixed B. Constants may depend on N, B, and the comparison constants for β, but not on M or u.

Write v=∇u in left-trivialized link tangent coordinates, let d_U be the differential of the site gauge action, and L=d_U* d_U. For a site field ξ set
\[
(B_v\xi)_e=\tfrac12[\operatorname{Ad}_{U_e^{-1}}\xi_x+\xi_y,v_e],\qquad e=(x,y).
\]
At irreducible fields, L is positive definite. For fixed N, these fields have full Wilson measure: two based loops whose holonomies have zero common infinitesimal centralizer suffice, and the corresponding failure set is the proper analytic zero set of the displacement Gram determinant. Independent adjustable links in the two loops show this determinant is not identically zero.

Let C(U) be a measurable positive semidefinite operator on link fields. Assume that its spectral projector F_μ onto [1/(2μ),1/μ) satisfies, for every dyadic μ>0,
\[
\operatorname{tr} F_\mu(e,e)\le A\mu^2
\]
at every link, almost surely, with fixed A. Zero eigenvalues cause no difficulty. With the standard uniform conditional two-loop estimate described below, the finite-lattice bound is
\[
 \boxed{\mathbb E_\pi\,\beta^{-1}\operatorname{Tr}(L^{-1}B_v^*CB_v)
 \ \le K\frac{\log(2+\beta)}{\beta}\|\nabla u\|_{L^2(\pi)}^2.}
\]
This is an estimate on an integrated quadratic expression over the actual finite Wilson probability space and does not require a pointwise bound on ∇u. We establish it under the local conditional estimate (1), explicitly retained as a proof input.

## 2. Count rare failures with variable weights

At each site choose two elementary based plaquette loops with distinct adjustable links, with all choices having bounded incidence. Put r=r₀/√b for fixed sufficiently small r₀. Call a site bad when the minimum simultaneous adjoint displacement of a unit site color by these two loop holonomies is less than δr. The local conditional input is this uniform estimate: after conditioning on all other links, for every smooth vector-valued f and 0<δ≤1,
\[
 \int_{\rm bad}|f|^2\,d\pi_{\rm cond}
 \le K_0\delta^\alpha\int|f|^2\,d\pi_{\rm cond}
       +K_0 b^{-1}\int|\nabla_{\rm two\ links}f|^2\,d\pi_{\rm cond},
 \tag{1}
\]
for fixed α>0. It is the two-loop conditional estimate of the earlier color-coercivity argument. In that argument the adjustable links map isometrically to the two loop holonomies; the log density has Hessian bounded below by −O(b), and the bad set has relative volume O(δ^α) in balls of radius r, by porosity of the proper analytic common-fixed-color locus and its linear displacement-to-distance bound. Averaging along the half-ball of nonnegative log-density derivative proves (1) by the fundamental theorem of calculus and Haar-invariant changes of variables. In using (1), the two-link derivatives are product-frame coordinate derivatives of f.

The following weighted bound is useful on its own. For q=⌈√b⌉,…,M define D_q={λ_min(L)<c₀/q²}, with c₀ sufficiently small. Then
\[
 \int_{D_q}|f|^2d\pi
 \le K M^4 e^{-c q^4}\|f\|_2^2+
 \frac{K}{bq^4}\sum_i\|X_i f\|_2^2.                       \tag{2}
\]
Here X_i is a left-invariant orthonormal configuration frame. To prove this, tile the torus by boxes with side lengths between q and 2q. On a good site, telescoping the orbit differential around each loop gives
\[
 |z_x|^2\le Kb\sum_{e\ {\rm on\ its\ loops}}|(d_Uz)_e|^2
\]
for every site field z. If at least half the sites of each box are good, the scalar Poincaré inequality applied to |z| controls the deviation from its box mean by Kq² times the internal edge energy. The good-site values and deviations control the mean. Since b≤q² and local incidence is bounded, summing gives ∥z∥²≤Kq²∥d_Uz∥². Thus D_q requires a box with at least half its sites bad.

Fix a box of n sites. Let A_l be the event of at least l bad sites and I_l=∫_{A_l}|f|²dπ. For a site j, omit all the tests reading either of its adjustable links. At most h tests are omitted, independent of M, and the event that at least l−h of the remaining tests fail is measurable off those links. Counting bad sites on A_l, then applying (1) to each such exterior event, yields
\[
 l I_l\le K_0 n\delta^\alpha I_{l-h}
       +K_1 b^{-1}\sum_{i\ {\rm near\ box}}\|X_if\|_2^2 .
\]
The derivative estimate uses bounded incidence of the adjustable links; the exterior event implies A_{l-h} regardless of their values. For l≥n/4 choose δ so 4K₀δ^α≤1/2. Iteration from ⌈n/2⌉ in decrements h to below n/4 gives an exponentially small multiple of ∥f∥² plus K/(bn) times the local derivative sum. Every box has n≥q⁴, and each coordinate derivative meets boundedly many enlarged boxes. Summation proves (2).

## 3. Control the differentiated gradient

Set R=∥∇u∥₂² and f_i=X_i u. The product Casimir commutes with each X_i. In the orthonormal action metric, skew symmetry of the structure constants gives
\[
 [X_i,H]=\beta\sum_j(X_jX_iS)X_j .
\]
Indeed the bracket term from commuting with the drift cancels the term [X_i,X_j]S when the output derivative is reindexed. The unit-coefficient action has uniformly bounded second coordinate derivatives and bounded incidence, hence the matrix (X_jX_iS) has uniformly bounded operator norm. Spectral calculus gives ∥∇Hu∥₂²≤B²b²R. Consequently
\[
 \sum_i\|Hf_i\|_2^2\le Kb^2R,\qquad
 \sum_{i,j}\|X_jf_i\|_2^2\le KbR.
\]
The second estimate follows by summing the Dirichlet forms ⟨f_i,Hf_i⟩ and Cauchy–Schwarz. The integrated scalar Bochner identity, nonnegative group Ricci curvature, and the uniform bound on ∇²S now imply Σ_i∥∇²f_i∥₂²≤Kb²R. Write G for the product-frame Hessian of u. Since G_{ji}=X_jf_i−[X_j,X_i]u/2 and constant bracket coefficients have bounded incidence within each link,
\[
 \|G\|_2^2\le KbR,\qquad \sum_j\|X_jG\|_2^2\le Kb^2R.       \tag{3}
\]

## 4. Dyadic summation and the exceptionally small orbit gap

For the site spectral projector E_λ onto [λ,2λ), heat domination gives
\[
 \operatorname{tr}E_\lambda(x,x)\le K(\lambda^2+M^{-4}).
\]
To see this, dominate the projector by e²exp(−L/λ). The heat kernel expansion as a sum over nearest-neighbor walks with isometric color transports bounds the diagonal by the scalar return kernel times the color dimension. On the scalar four-torus this return kernel at time 1/λ is at most K(λ²+M⁻⁴), by comparison of the Fourier-mode sum with a Gaussian sum.

Outside D_q, q≤M, for a nonempty site band λ the finite-volume term is absorbed into Kλ². There the squared Hilbert–Schmidt norm of F_μ B_v E_λ is bounded by K min(λ²,μ²)|v|². For the site bound drop F_μ, use the site diagonal estimate and the two endpoint terms of B_v. For the link bound drop E_λ, bound B_v*F_μ through its bounded number of incident edges and use the link diagonal estimate. Dividing by λμ and summing over dyadic μ gives a bounded geometric series for each λ, since min(λ/μ,μ/λ) has sum three over all dyadic ratios. There are O(log(2q)) nonempty site bands since L has bounded norm. It follows that outside D_q,
\[
 T(C):=\beta^{-1}\operatorname{Tr}(L^{-1}B_v^*CB_v)
 \le K\beta^{-1}\log(2q)|v|^2 .
\]

For q*=⌈√b⌉, outside D_{q*} this is the asserted scale. On D_{q*}\D_M use the q=M bound and (2)–(3) for the array (f_i)_i. The weighted mass of D_{q*} is at most K(M⁴e^{-cb²}+b⁻²)R, so its contribution is O(b⁻²)R.

On D_M, avoid the potentially singular inverse as follows. Differentiating gauge invariance yields, up to the overall sign of the orbit-generator convention, the identity Hess(u)(w,d_Uξ)=⟨B_vξ,w⟩. Thus d_UL^{-1/2} being isometric implies ∥B_v L^{-1/2}∥²_HS≤|G|². The local link counting assumption, summed over all links on any nonempty C band, implies 1≤O(M⁴ μ²), and hence ∥C∥≤KM². Using (2) and (3) for G gives
\[
 \int_{D_M}T(C)d\pi
 \le \frac{KM^2}{\beta}\big(M^4e^{-cM^4}b+bM^{-4}\big)R
 =O(M^{-2})R.
\]
The three contributions prove the claimed bound.

## 5. A covered inverse and an important limit of the result

Let A be the link operator with one copy of L+M⁻²I per direction, indexed by the terminal site. Its inverse has the required local counting bound: for a nonempty μ-band, 2μ≥M⁻², and the corresponding site projector is bounded by the one onto the interval [0,2μ] of L. Heat domination then bounds its diagonal by K(μ²+M⁻⁴)≤K'μ².

Let J be the isometric inclusion of horizontal link directions. Variational order gives
\[
 0\le J(J^*AJ)^{-1}J^* \le A^{-1}.
\]
Indeed the quadratic form of the inverse of a positive compression is the supremum of 2⟨y,z⟩−⟨z,Az⟩ over horizontal z, bounded by its supremum over all z. As T(C) is positive and monotone in C, the mixed trace with the restricted rough inverse therefore obeys the same integrated estimate, without assuming counting for the compressed inverse.

This does not identify that positive operator with the interacting horizontal covariance. The comparison with the physical covariance, the remaining signed and nonlinear terms, and the continuum gap remain unproved here.

## Provenance and verification

This is a scoped mathematical restatement of the finite weighted trace argument reviewed on 28 December 2026, source revision 5697e43dcc4d34cd3d8851c63503dccc8b76b8a0, review-source Git blob 6b33afba8d9cb9cbba7cb2c39b016d95c3ca4132a8 (not an original exported map file). The local conditional estimate is Wilson-color.md, §3 (7), and the loop telescope is §5; the vertical-Hessian input is Wilson-spin-and-twist.md, §3 (11), at Math revision 568d3981859d728ed0e73c7c48d808976dc8a9a4. The same source texts were inspected at current pin c5c6df3e85dbabc7ebd1fb72762839f08a9d29a6, with Git blobs ad1bf2beff4139d9ff4b7b4c9ab5cd6ce70eddef and a894648d318b2b07d96eed5863b5cb2ce7316d36 respectively. They are explicitly retained as proof inputs; this continuation's new part is the weighted iteration, derivative budget, dyadic split and order transfer. No full independent specialist or Lean check of this analytic proof is asserted.

See [finite clearing and pressure](FINITE-CLEARING-AND-PRESSURE.md) for earlier finite inequalities and [the two-module replay record](WILSON-LEAN-REPLAY-2026-12-28.md) for formal checks of separate, finite algebraic results. Those replayed modules do not formalize the analytic estimate in this note.
