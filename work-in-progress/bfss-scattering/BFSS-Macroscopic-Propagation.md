# Comparing finite BFSS evolution on a growing time interval

The [many-cluster wave operators](BFSS-Cluster-Wave-Operators.md) used slow point eigenfunctions satisfying a shell condition. Here we allow **arbitrary** slow motion in a separated region, including all the internal continua. We compare evolution for a time proportional to the separation. Two features are decisive: the diagonal cancellation on the whole internally commuting locus and a small complementary projection on the other side of a charge pairing.

## 1. Localization conventions

We work with a fixed finite product of relative massless BFSS systems and free abelian colors, including a single relative $\operatorname{SU}(N)$ system as a special case. The charge $Q$ of one fixed unit spinor is the graded sum and $H=Q^2$. All positions have the trace metric, and all velocities below use this metric. The abelian color dimension means the number of independent nine-vectors. Use the [direct product tube description](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius). The variables $X$ include all abelian positions. In each nonabelian factor one may split into blocks, or leave the factor unsplit. Block permutations within a splitting factor use the quotient conventions of the [cluster theorem](BFSS-Cluster-Thresholds.md#1-operator-and-channels).

Let $R\to\infty$ measure length **and** time. A patch means a fixed open set in $X/R$ with closure inside a slightly larger such set. We use invariant sets under the compact gauge action. In a separated patch the transverse configuration has the form
$$
X=\operatorname{Ad}(g)(c+Y+z),\qquad b=c+Y ,
$$
with all cross distances comparable to $R$, $|Y|+|z|\le\epsilon R$ for small fixed $\epsilon$ relative to the separations. Existing free positions pass through unchanged as additional center coordinates. They need no smallness restriction. The old center coordinates and the new ones together are denoted by $c$. The slow space of $b$ has charge $Q_s$ and Hamiltonian $H_s=-\Delta_c/2+H_{\rm int}$ with all internal dynamics. As before write $L$ for the normalized section $T_0=\chi(b)$ of the exact fast charge kernel, viewed as a map from slow inputs to flat density in the full perpendicular fiber. For a bounded patch we only need this section on a slightly larger slow base. The pullback of a physical input includes the unitary density and flag factor.

Choose smooth invariant cutoffs in the patch, equal to one on a smaller patch with positive margin, and form a map $P_R$ **from physical to slow** by cutting off, pulling back in flat density, then taking $L^*$. Use cutoffs between zero and one. They and their first derivatives are bounded by $C$ and $C/R$ in physical coordinates. We can and will use nested patches, all with margins of order $R$. The radii of the fast and internal cutoffs are small fixed multiples of $R$, independent of the state. For compact separated center supports all maps are contractions. One can also use a finite union of compact separated base supports inside the [uniform tube](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice). All the fixed cutoffs below may depend on the patches.

### Theorem 1. Local evolution comparison

Let $u$ be in $\mathbf1_{[0,K]}(H)$ for a fixed finite $K$, and let $a_R$ be a smooth invariant position cutoff in $X/R$ supported on a compact inner patch on which the comparison cutoff equals one with margin. For $|h|\le\theta R$ with sufficiently small fixed $\theta>0$,
$$
\begin{split}
\|P_R e^{-ihH}a_R u-e^{-ihH_s}P_R a_R u\|&\le C R^{-1/2}\|u\|,\\
\|(1-P_R^*P_R)e^{-ihH}a_R u\|&\le C R^{-1/2}\|u\|.
\end{split}
\tag{1}
$$
We may replace $a_R u$ by $\kappa(Q)a_R u$ for any fixed smooth compactly supported spectral cutoff equal to one on the original charge band, decreasing $\theta$ if necessary. All comparison inputs used on the slow side are in a fixed larger spectral band up to $O(R^{-1})$ in norm. The statement uses no internal spectral projections.

## 2. Speed and spectral cutoffs

For an invariant Lipschitz scalar multiplier $f$, the Clifford symbol gives
$$
\|[Q,f]\|\le 2^{-1/2}\operatorname{Lip}(f).
$$
This also holds for the product charge in the full trace metric. Thus $e^{isQ}$ has propagation speed at most $1/\sqrt2$. To see it directly, conjugate the evolution by $e^{\tau f}$ for bounded real 1-Lipschitz $f$. The product rule and the differential norm inequality bound its norm by $\exp(\tau |s|/\sqrt2)$ for $\tau>0$. Use a truncated distance from the initial invariant support for $f$ and send $\tau$ to infinity. All products preserve the charge graph by the same rule. On a product or exchange quotient use invariant distances between the corresponding saturated sets.

For $\kappa\in C_c^\infty(\mathbb R)$, Fourier integration then gives
$$
\|[a_R,\kappa(Q)]\|\le C_\kappa/R,\qquad
\|Q[a_R,\kappa(Q)]\|\le C_\kappa/R.
\tag{2}
$$
For the first use the commutator of the unitary group with $a_R$ and the finite first Fourier moment. For the second use $x\kappa(x)$ and $[Q,a_R]$. The same first estimate holds for Lipschitz cutoffs with the indicated bound.

There is $v_\kappa<\infty$ such that between sets separated by $\ell\ge v_\kappa|h|$ the operator $e^{-ihH}\kappa(Q)$ has norm $O_m((1+\ell)^{-m})$ for every $m$ when $\ell\ge1$. Indeed the Fourier kernel of $x\mapsto e^{-ihx^2}\kappa(x)$ is rapidly decreasing uniformly for $|s|>C_\kappa |h|$ by repeated integration by parts, using $C_\kappa>2\sup_{\operatorname{supp}\kappa}|x|$ with margin. Integrate only the tail beyond $\sqrt2\,\ell$ by the speed bound. This works with additional fixed charge powers by modifying $\kappa$. In particular a packet $\kappa(Q)a_R u$ stays within any prescribed larger patch with errors $O_m(R^{-m})$ in norm and in norm of its charge output throughout $|h|\le\theta R$ if $\theta$ is sufficiently small. At time zero its difference from $a_R u$ in graph norm is $O(R^{-1})$ by (2).

## 3. The small paired charge error

Denote the comparison cutoff by $\zeta_R$, so $P_R\psi=L^*(\zeta_R\psi)$ in the pullback notation. The [uniform projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) gives on the entire physical graph
$$
\|(Q_s P_R-P_R Q)\psi\|\le
 C R^{-1}(\|\psi\|+\|Q\psi\|).
\tag{3}
$$
This includes the cutoff derivative. In particular
$$
\|\kappa(Q_s)P_R\psi-P_R\kappa(Q)\psi\|
  \le C_\kappa R^{-1}(\|\psi\|+\|Q\psi\|).
\tag{4}
$$
To verify it use Duhamel on the two charge groups for graph inputs, then the integrable first Fourier moment of $\kappa$. It follows that $P_R$ applied to a bounded band has slow spectrum in a fixed larger band up to $O(R^{-1})$. The same statements hold in a product tube by the direct sum argument cited in Section 1.

When testing against a slow state $w$ we have the stronger estimate
$$
\begin{split}
|\langle w,(Q_s P_R-P_R Q)\psi\rangle|
&\le C R^{-3/2}\|w\|_{Q_s}\|\psi\|_Q
       + C R^{-1}\|w\|\|\mathbf1_{\operatorname{supp}\nabla\zeta_R}\psi\|,
\end{split}
\tag{5}
$$
where the subscripts denote graph norms. We prove the analytic gain in (5). The last term is precisely the cost of commuting the physical charge with the cutoff. For the rest put $\psi_0=\zeta_R\psi$ and move both charges onto the section applied to $w$. The pairing to estimate, up to sign, is that of $\psi_0$ with
$$
(Q^{\rm ext} L-L Q_s)w .
$$
One can cut $w$ in the base to a slightly larger region than the support under the pairing, with derivatives $O(R^{-1})$. Use the symmetric expression of [the unequal separation paper](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge), with the stated full-fiber extension agreeing on the physical support.

The full output has norm at most
$$
C R^{-1}\|w\|+ C R^{-3/2}\|p_b w\|\ \le\ C' R^{-1}\|w\|_{Q_s}.
\tag{6}
$$
Here and below derivatives of $w$ are on the enlarged cut region. The last inequality uses the slow square, the nonnegative internal potential and the linear fermion bound there. The complementary part of $\psi_0$ has norm at most $C R^{-1/2}\|\psi\|_Q$ by (1) of the projection paper. It remains to estimate the diagonal part of (6).

The [leading diagonal coefficient](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus) vanishes on all internally commuting configurations. Its first base derivatives are bounded by $C R^{-2}$. For any $Y$ in the patch compare to a nearest internally commuting tuple in each block. Their distances are at most the individual $|Y_i|$ by comparison to zero, so the segments stay inside a slightly larger admissible region if the initial radius was chosen small. By the [fourth-power bound](BFSS-Uniform-Projection.md#theorem-2-fourth-power-bound) on each internal Hamiltonian,
$$
\left\|\left(\sum_i\delta_{n_i}(Y_i)^2\right)^{1/2}w\right\|
                    \le C\|w\|_{Q_s}.
$$
Thus this coefficient costs at most $C R^{-2}\|w\|_{Q_s}$. The remaining even terms in [(8) of the comparison proof](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) cost $C R^{-3}(\|p_b w\|+\|w\|)$ or less and the odd terms have zero projection by bosonic parity. Consequently
$$
\|L^*(Q^{\rm ext}L-LQ_s)w\|\le C R^{-2}\|w\|_{Q_s}
\tag{7}
$$
on this base. These estimates extend to the product by summing over split factors. The section is independent of existing abelian positions and of unsplit factors, and is even in the fast grading. Equations (6)–(7) and the complementary estimate prove (5). All manipulations can first use compact core inputs and pass by graph continuity.

## 4. Integrating for time proportional to separation

Take $\psi(h)=e^{-ihH}\kappa(Q)a_Ru$ with the cutoff from Section 2. It and $Q\psi(h)$ have bounded charge graphs and negligible tails on the derivative support of the comparison cutoff throughout the interval. For any unit slow test in a fixed larger spectral band, evolve it by $H_s$ and differentiate its pairing with $P_R\psi(h)$. Writing $\mathcal D=Q_s P_R-P_R Q$, the derivative, up to a unit scalar, is the pairing with
$$
H_s P_R-P_R H=Q_s\mathcal D+\mathcal D Q .
$$
The first $Q_s$ is on the test by duality. Each term costs $O(R^{-3/2})\|u\|$ by (5), with an arbitrarily small inverse-power tail. Integrate through $|h|\le\theta R$. The missing high spectral parts of both compared states cost $O(R^{-1})\|u\|$ by (4). This proves the first line of (1).

For the second line the fast complement of the localized wave costs $O(R^{-1/2})\|u\|$ by the projection estimate and the part lost by $\zeta_R^2$ is negligible by Section 2. Indeed $\zeta_R^2-\zeta_R L L^*\zeta_R$ factors through the fast complement in the enlarged slice. Finally remove the auxiliary spectral cutoff at norm cost $O(R^{-1})$ by (2). This proves Theorem 1. $\square$

## 5. Scalar observables on commuting configurations

We record how to apply (1) to measurements. The labeled commuting configuration space consists of nine-vector eigenvalues in each factor, with weighted trace zero, and the free positions. Permute labels within each factor. A symmetric Lipschitz function there descends with its Lipschitz bound to the commuting tuples in the ordinary trace metric. In fact for two such tuples the squared distance in arbitrary diagonal frames is a sum of squared pair distances weighted by the doubly stochastic matrix of squared color overlaps. The minimum over the frames is attained by a permutation, by linearity and decomposition into permutation matrices. The statement for a product follows factor by factor. For a bounded function use any bounded invariant Lipschitz extension to all tuples, for example the infimum of its value plus the Lipschitz constant times distance over the commuting set, clipped to the original bounds. Use real and imaginary parts separately. Two extensions used at $X/R$ differ on a bounded spectral band by $O(R^{-1})$ in norm by the fourth-power bound and the distance to commuting tuples.

Suppose that on a neighborhood of the patch's commuting configurations the measuring function depends only on the grouped centers, as $g(c/R)$ with $g$ smooth. At any of the times in Theorem 1 it may be replaced on the localized packet by this slow multiplication after projection, with $O(R^{-1/2})\|u\|$ error in norm. Indeed on a slightly smaller patch the grouped centers are smooth in physical positions with uniformly bounded physical derivative, by (2) of the slice calculation. A commuting tuple in that patch is described with $z=0$ by grouping its diagonal entries, by uniqueness of the tube. Comparison to a nearest commuting tuple costs $C\operatorname{dist}(X,\mathcal C_N)/R$ in the single-system case, with the analogous product distance for products. If the nearest tuple is outside the margin, the same bound with a larger constant follows by boundedness. Use the fourth-power estimate, (1) and the negligible tails to conclude. The same proof applies when the scale in the measurement is $qR$ for $q$ close to one, with fixed patch margins.

A second version allows the slow measurement to depend on the full **internal** tuples. If the functions on the two commuting sets agree under insertion of the labeled internal eigenvalues into their assigned blocks, their bounded Lipschitz extensions on $X/R$ and $b/R$ agree after transfer on the same localized packets up to $O(R^{-1/2})\|u\|$. On a physical ground projection, removing $z$ costs $C|z|/R$ and the section has normal first moment $O(R^{-1/2})$. On a slow bounded-band input the distance to internally commuting matrices costs $O(1)$ in norm by the same fourth-power bound. Use (4) to discard $O(R^{-1})$ slow tails before this last estimate. The result is independent of how the functions were extended.
