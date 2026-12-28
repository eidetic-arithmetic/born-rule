# Physical records and thermal transitions in Wilson boxes

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proofs, source tracing and review. These are two ways to avoid comparing bare vacuum normalizations. The second allows a phase mixture. Both retain the actual Wilson tuning. The required infrared estimates are open.

## 1. A matched comparison with only one ultraviolet error

Use even distinguished period $n=2d$ and a fixed transverse rectangle. Let $q$ be the opposite-slice probability density, $S=\sqrt q$ its pointwise root, and $p_{\rm dir}$ the [directional defect](Wilson-interfaces.md#2-a-closed-test-of-transmission). Define
$$
 \alpha(q)=\arccos\|S\|_{\rm op}.
$$
This is the spherical distance of the unit vector $S$ to the roots of product laws. The top singular value maximizes the pairing over unit simple tensors and the factors can be made nonnegative. The squared singular values are the trace probabilities, so
$$
 -2\log\cos\alpha(q)\le p_{\rm dir}\le -4\log\cos\alpha(q).
$$

At each end apply the same possibly randomized boundary record independently conditional on its input. Put $q^A$ for the resulting joint law and
$$
 D=\mathbb E\|\sqrt{q(\cdot\mid X)}
           -\mathbb E[\sqrt{q(\cdot\mid X)}\mid A]\|_2^2 .
$$
Only the source is coarsened in this expression. For records on common output spaces use $\delta=\arccos\operatorname{aff}(q_{\rm fine}^A,q_{\rm ref}^A)$, using any common dominating measure. The devices can differ across cutoffs.

**Theorem 1.** One has
$$
 \alpha(q_{\rm fine})\le
 \arccos(e^{-p_{\rm dir,ref}/2})+\delta+2\arcsin\sqrt{D_{\rm fine}}.       \tag{1}
$$
No unresolved reference tail occurs.

**Proof.** Root kernels can be expressed relative to the two marginal measures by isometric changes of density. Adjoin the random records to the input at each end using their conditional laws. This too is an isometry on each side. Relative to the product of these enlarged marginals, write $s$ for the joint root and $P_1,P_2$ for the two commuting orthogonal projections onto records in their respective variables. We have $\|(1-P_1)s\|^2=D$ by the definition of conditional prediction, and the same for $P_2$ by reflection. Thus $m=P_1P_2s$ has $\|m\|^2\ge1-2D$. The lifted coarse root is $b=\sqrt{P_1P_2(s^2)}\ge m\ge0$. Hence $\langle s,b\rangle=\langle m,b\rangle\ge1-2D$. The angular distance between $s$ and $b$ is at most $2\arcsin\sqrt D$. Lifting a coarse product law gives a product on the enlarged ends, proving $\alpha(q)\le\alpha(q^A)+2\arcsin\sqrt D$.

Conversely independent channels send products to products and increase affinity by Cauchy–Schwarz. Thus $\alpha(q_{\rm ref}^A)\le\alpha(q_{\rm ref})$. The distance to the product set is 1-Lipschitz in spherical distance on a common pair of output spaces. This step can use the sums of the two output marginals as reference measures, extending roots by zero. Apply the first displayed bounds to the reference to finish.

**Numerical target.** For a fixed group find $R<\infty$ and even $4\le n\le R/a$ with the right side of (1) at most $1/256$ on each of the four rectangles preceding successive doublings. Since $-\log\cos x\le x^2$ in that range the total cost is at most $60/256^2<2^{-10}$. Use the same bare coefficient of the actual $M^4$ torus on the two auxiliary cubes and all intermediate rectangles. Require the bound at sufficiently large chosen $L=Ma$ and sufficiently fine mesh for that $L$, or on compatible mesh subsequences. Then [the physical conclusion](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions) holds under the stated continuum hypotheses. A reference could even be a product law if one directly estimates the coarse affinity angle against it.

**Where the reference enters.** In [OpenAI, sharp $O(4)$ bounds](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf), Theorem 3.1 gives preliminary mixing on weakened systems. [Theorem 8.2](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/comparison.tex#L150) controls complete terminal densities off a set small under both laws. [Proposition 9.1](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/assembly.tex#L29) cancels the common extensive term at fixed matched terminal coupling and works uniformly in the difference of depths for $(2M)^2\le e^{c_H K}$ in that paper's notation. Theorem 9.2 first lets $\log M_K=K^{3/4}+O(1)$ beat the preliminary length loss, then freezes a successful pair. In (1) the needed overlap is between sizes giving a small reference and those admitting **both** a small joint angle and a small fine tail. For example on a common good set with normalized output log density ratio bounded in absolute value by $\eta$ and omitted fine probability $\zeta$, the affinity is at least $(1-\zeta)e^{-\eta/2}$. If using unnormalized densities to obtain that ratio, the missing normalizers must still be controlled. An uncontrolled scalar depending on winding cannot be dropped from an absolute pressure comparison. Equation (1) compares normalized measurements at two specified cuts.

[Thin grids](Wilson-thin.md#5-a-relative-bound) demonstrate why matching only the measurements fails. Their entire joint laws can approach product Haar, while the estimate on their fine tail still requires essentially all the original prediction loss.

## 2. A positive force remainder on the unmodified torus

Here is a way to generate a record with an explicit price for smoothing. Write $\pi$ for the ordinary full Wilson law, $p_X$ for its slice marginal, and $F(X)=\sqrt{q(\cdot\mid X)}$ relative to target Haar. Cut the torus at $X$ and at the opposite slice $Z$. The forward and reflected backward arcs are independent and identically distributed given $X,Z$. For each spatial link $e$ on $X$ let $U_e^\pm$ be the vector gradient with respect to that link of the log weight of the incident temporal plaquette on the two respective arcs. Use orthonormal Lie algebra coordinates in the same frame. The spatial half-weight contributions are functions of $X$ and may be omitted. Define
$$
 \mathcal I=\mathbb E\sum_e\operatorname{Cov}(U_e^+,U_e^-\mid X)
           =\int p_X(x)\sum_e\|\nabla_e F(x)\|_{L^2(dz)}^2\,dx .        \tag{2}
$$
The covariances contract the vector indices. In particular they are nonnegative here after conditioning on the **whole** source. The contraction respects simultaneous frame changes. To verify the identity write $m_e(X,Z)=\mathbb E[U_e^+\mid X,Z]=\mathbb E[U_e^-\mid X,Z]$. Differentiating the normalized conditional root gives
$$
 \nabla_e F(x)(z)=F(x)(z)\,[m_e(x,z)-\mathbb E(m_e\mid x)].
$$
The factor $1/2$ cancels against the two arcs. Squaring and integrating yields (2) by conditional independence. All densities are smooth and positive at finite cutoff. On disconnected groups the gradients act within the components.

For any square-integrable vector predictors $b_e(X)$, the unconditioned measurement
$$
 \mathbb E\sum_e\langle U_e^+-b_e(X),U_e^--b_e(X)\rangle
 =\mathcal I+\mathbb E\sum_e|\mathbb E[U_e^+\mid X]-b_e(X)|^2          \tag{3}
$$
is an upper bound. This gives a precise price for restricting to local subtractions. An individual plaquette variance retains a large one-face fluctuation absent in (2).

**Proposition 2.** Given $X$, draw a full configuration conditionally from $\pi$, run reversible Langevin diffusion for time $t$ with generator $\pi^{-1}\operatorname{div}(\pi\nabla)$ in the product metric, and record the resulting slice. Use fresh independent randomness at the other end. This yields
$$
 D_t\le 2t\mathcal I .
$$
Indeed let $J$ lift slice functions to the whole configuration and $H=J^*e^{-t\mathcal L}J$ where $-\mathcal L$ is the displayed generator. This is a self-adjoint positive contraction on $L^2(p_X)$, with reverse conditional expectation also $H$. Thus $D_t=\|F\|^2-\|HF\|^2\le2\langle JF,(1-e^{-t\mathcal L})JF\rangle\le2t\mathcal I$ by spectral calculus and the Dirichlet form. The target-valued version follows by summing over an orthonormal basis. There is no assumed spectral gap of the diffusion. Its time is solely a record parameter.

**Alternative using a finite list of readings.** Suppose for smooth real gauge-invariant $g$ one has
$$
 \operatorname{Var}_{p_X}g\le\sum_j c_j|\mathbb E[g f_j]|^2+
       \gamma\,\mathbb E\sum_e|\nabla_e g|^2
$$
with bounded centered slice readings $f_j$ and nonnegative coefficients. Then
$$
 1-e^{-p_{\rm dir}}\le
   w_{\max}\sum_j c_j\operatorname{Cov}(f_j(X),f_j(Z))+2\gamma\mathcal I,   \tag{4}
$$
where $w_{\max}\le1$ is the largest trace probability. It suffices to assume the scalar estimate on the entries of the following rank-one projection. Take a real eigenbasis of $S$ on its positive spectrum, $S\phi_i=\sqrt{w_i}\phi_i$. In this basis $F_i(x)=\sqrt{w_i}\phi_i(x)/\sqrt{p_X(x)}$. For $B_x=F(x)\otimes F(x)$ one has $\|B_x\|_{\rm HS}=1$, $\mathbb E B_x=\operatorname{diag}(w_i)$ and $\|\nabla B\|^2=2\|\nabla F\|^2$ since $F$ has constant norm. The entries are smooth invariant functions. Sum the scalar inequality on them. For any such centered reading $f$,
$$
 \|\mathbb E f B\|_{\rm HS}^2
 =\sum_{i,k} w_iw_k|\langle\phi_i,f\phi_k\rangle|^2
 \le w_{\max}\sum_{i,k}\sqrt{w_i w_k}|\langle\phi_i,f\phi_k\rangle|^2
 = w_{\max}\operatorname{Cov}(f(X),f(Z)).
$$
The last identity uses $q=S^2$ pointwise, or Hilbert–Schmidt pairing with multiplication on each side. This proves (4) with all multiplicities included. A constant component label invisible to the gradient has to be detected by the readings.

The open estimate is simultaneous smallness of the measured responses and the residual. Increasing $t$ can erase the coarse signal while making $2t\mathcal I$ useless. A full-torus Langevin record can still contain fine fluctuations. A proof matching its law through mesh removal must control those too.

## 3. A parity that real Wilson loops cannot see

For opposite slices at period $n=2d$ in the defining $SU(3)$ model let $C$ be pullback by complex conjugation of all links, acting linearly on functions. On a connected spatial graph of cycle rank at least two let $A$ record the real traces of **all closed walks**, allowing repetitions and inverses. Write $K$ for the ordinary one-step transfer. Then
$$
 D(A)=\frac12\left(1-\frac{\operatorname{Tr}(CK^n)}{\operatorname{Tr}K^n}\right)>0
 \qquad(\beta>0).                                               \tag{5}
$$
Any coarsening costs at least this much. There is no assertion of a uniform positive lower bound. This illustrates a limitation of conjugation methods in [Campaign 30](../../architecture-of-walls/campaigns/30-furstenberg-exponential-packing-and-su3-multiscale/REPORT.md#L232-L298). A central law need not be determined by the distance to identity.

**Proof.** In tree gauge the remaining tuples of generators have law equivalent to product Haar. Almost every tuple acts irreducibly on $\mathbb C^3$. A first Haar generator has distinct eigenvalues almost surely (the discriminant is nonzero analytic somewhere), and a second almost surely preserves none of the finitely many proper nonzero invariant coordinate subspaces of the first. The word traces give the character of $\rho\oplus\bar\rho$ after taking twice their real parts. For two tuples consider the compact closure of their joint image of the free group in $SU(3)^2$. Equality on every word extends by continuity, so equality of the direct-sum characters on this compact group gives equivalent representations. By irreducibility the second tuple is equivalent to the first or its conjugate. A scalar adjustment makes the intertwining unitary special unitary. The converse is immediate. On the gauge quotient these countably many readings therefore distinguish precisely the $C$-orbits almost surely. The measurable quotient assertion follows by restricting to the invariant Borel irreducible locus, taking the finite involution quotient and using injectivity of the Borel record map there between standard Borel spaces.

The slice marginal is $C$-invariant, and the conditional expectation of an invariant-under-gauge function onto $A$ is $(I+C)/2$ applied to it. Since $C$ commutes with the transfer and the slice density,
$$
 D(A)=\|(I-C)S/2\|_{\rm HS}^2,\qquad S=K^{n/2}/\sqrt{\operatorname{Tr}K^n}.
$$
This gives the claimed trace. The imaginary trace of a simple loop is a nonzero odd function, and $K$ is injective on gauge invariants at positive coupling by [the convolution proof](Wilson-overlap.md#2-exact-classification-on-finite-graphs). Thus the odd trace is positive. Including imaginary traces of all words separates the original orbits by the same character argument.

## 4. Test the energy transferred by a word

This part uses the actual torus of side $M$ of either parity. It avoids the premise that the excited trace vanishes. Compare the effective state count and separated thermal probes in [The Compact Charged State, §§153–154](../de-sitter-witnesses/The-Compact-Charged-State.tex#L39930). Here we use no expansion around free oscillators. Work under exactly the [separated insertion and reconstruction hypotheses](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields) on one common limiting hierarchy. Take any fixed buffered word sum $F$ there, **without centering**, and let $A$ denote its insertion kernel across $s$ lattice steps. Use the Perron-normalized eigenvalues $\lambda_i$, $E_i=-a^{-1}\log\lambda_i$, $Z_M=\sum\lambda_i^M$, and one fixed physical $\tau>0$. Choose integer $h$ with $ah\to\tau$. Form the finite positive measure
$$
 \sigma_{a,L,F}=\frac1{Z_M}
 \sum_{i:\lambda_i>0,\ j}\lambda_i^{M-2s}|A_{ij}|^2\,
        \delta_{(\lambda_j/\lambda_i)^h}                         \tag{6}
$$
on $[0,\infty)$, assigning a zero ratio when $\lambda_j=0$. At finite cutoff the ratio can exceed one. Its underlying energy is the difference $E_j-E_i$.

**Theorem 3.** In the order of limits of the construction, (6) converges weakly to the mixed spectral measure of the prepared word under $e^{-\tau H}$, including its entire zero-energy atom. This is weak convergence only. Ratios approaching one can contribute to this atom even if their mass at exactly one is zero. More precisely for bounded continuous tests the iterated limsup of the absolute error is zero. In particular a gap at least $m>0$ throughout the supported characters is **equivalent** to
$$
 \limsup_{L\to\infty}\limsup_{a\downarrow0}
 \frac1{Z_M}\sum_{\substack{i,j:\lambda_i\lambda_j>0\\
                      u\le E_j-E_i\le v}}
        \lambda_i^{M-2s}|A_{ij}|^2=0
 \qquad (0<u<v<m) .                                             \tag{7}
$$
Here (7) must hold for every member of a total family of preparations in each component. No uniformity in the word, exponential rate in $L$, or bound on the number of states is required.

**Proof.** For each fixed nonnegative integer $r$ with $rh<M-2s$ the $r$th moment, including total mass at $r=0$, is exactly
$$
 Z_M^{-1}\operatorname{Tr}(A T^{rh} A^* T^{M-2s-rh}).
$$
This is the uncentered separated correlation at displacement $rah$. Both collars have positive physical width, including at $r=0$. For each fixed $r$ use sufficiently large $L$ first to admit it. The prescribed mesh and volume limits, with the rounding argument of the [periodic trace proof](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields), give the $r$th mixed heat moment. There is no large-time extrapolation on a fixed circle.

If the stated iterated convergence fails for one bounded continuous test, choose increasing volumes witnessing the failure and successively fine meshes keeping that error while approximating the first $k$ limiting moments to $o(1)$ at step $k$. This is possible by the finite-list limits. The masses and first moments give tightness. Along any weakly converging subsequence each fixed higher moment passes by the bound on the next one. All limiting moments are bounded by the limiting total mass because the mixed heat operator is a contraction. Hence the weak limit is supported on $[0,1]$ (use arbitrarily large moments above $1+\epsilon$), and polynomial approximation gives the unique claimed measure.

If there is a gap, the ratio interval $[e^{-ahv},e^{-ahu}]$ eventually lies inside a fixed compact subinterval of $(e^{-\tau m},1)$, so its mass vanishes by a continuous majorant supported in that open interval. Conversely use a slightly larger energy window inside $(0,m)$ about each compact subinterval, and nonnegative continuous tests there. Equation (7) gives zero mixed spectral weight. The component quadratic forms of continuous heat filters vary continuously by polynomial approximation on $[0,1]$ and uniform boundedness of component norms for this word. Full support gives zero at every supported character. Totality finishes the proof. In fact testing a total family individually suffices here because the filtered forms are nonnegative. This differs from the sign-changing quadratic forms in the [single-character test](Wilson-bridge-gap.md#7-an-exact-test-for-one-component-when-the-mixture-fails).

**Corollary 4.** A sufficient finite-torus condition is that for every $\epsilon>0$ the normalized thermal probability of $E_i>\epsilon$ tends to zero in the same iterated sense, and every compact interval in $(0,m)$ is eventually free of regulated energies. The first condition follows, for example, from
$$
 \limsup_{L\to\infty}\limsup_{a\downarrow0}
 \frac1L\log\frac{Z_{\lceil M/2\rceil}}{Z_M}=0                   \tag{8}
$$
on the same spatial box and coupling, since the tail probability is at most $e^{-a\lfloor M/2\rfloor\epsilon}Z_{\lceil M/2\rceil}/Z_M$. Fix a window $[u,v]$ in (7) and choose $\epsilon<m-v$. If $E_i\le\epsilon$ then $E_j$ would belong to $[u,v+\epsilon]$. For the remaining rows, Cauchy–Schwarz bounds their entire mass in (6) by
$$
 \sqrt{\Pr_M(E_i>\epsilon)}
 \left[Z_M^{-1}\operatorname{Tr}((AA^*)^2T^{M-4s})\right]^{1/2}.
$$
Use $(AA^*)_{ii}^2\le((AA^*)^2)_{ii}$. The bracket has bounded iterated limits by the four separated insertions. This proves (7). One can weaken spectral emptiness to vanishing of the **column** contribution of that interval for the given words.

For example with $q$ near-vacua of energies $0,o(1/L),\ldots,o(1/L)$ and a fixed finite number of states above $m$ counting multiplicity, (8) holds while the purity tends to $1/q$. Even the thermal probability premise may fail without affecting (7) if thermally numerous states are invisible in the relevant transition window. Conversely a family with many transitions of small positive energy must pay for their **sum**. A bound on any one matrix element gives no such control.

**Physical scope.** The unselected hierarchy can remember different vacuum expectations. Their contribution is at heat value one and has no cost in (7). To obtain only one character if the other phases have low-energy weight, retain the [joint finite-list selection test](Wilson-bridge-gap.md#7-an-exact-test-for-one-component-when-the-mixture-fails), keeping all ultraviolet and reconstruction conclusions on the same character. No proof of (7), the two premises of Corollary 4, or the budget in (1) for the running family is given here.
