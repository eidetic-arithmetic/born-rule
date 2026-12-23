# Exterior comparison for two arbitrary finite BFSS bound states

We extend the [three-color exterior construction](BFSS-Three-Color-Lift.md#theorem-1-cancellation-through-weight-five) to every pair of positive block sizes. Three uniformities matter here. A smooth coefficient can vanish on commuting tuples even at repeated eigenvalues. A product inverse must gain the required moments without a gap. A full dilation must preserve the estimates even when the internal tuple is itself near a deeper valley.

## 1. Result and inputs

Fix $N=m+b$, $m,b\ge1$, and take one normalized zero state per size from [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). For size one the internal space consists of a scalar. Use the notation and hypotheses of [the three-color lift](BFSS-Three-Color-Lift.md#1-coordinates-and-conclusion) with the following changes:
$$
c=\sqrt{mb/N}(x_m-x_b),\quad R=|c|,\quad
Y=(Y_m,Y_b),\quad w=\langle Y\rangle,\quad
\Phi=\Phi_m\widehat\otimes\Phi_b .
$$
The $Y$ variables are independent trace-orthonormal traceless tuples within the two blocks. Their joint charge $q_v$ uses the graded sum. Use the same grading also with the center and fast factors. The external normal $z$ joins the two blocks, and $t=\sqrt R\,z$ in the flat pullback. When $m=b$, impose exchange on the external waves and use the unitary conversion between labeled and quotient measures. All constants may depend on the sizes.

### Theorem 1. Two-block lift

For any fixed unit testing spinor $v_0$ there is a common differential lift $T$ of order at most two in the center variables, of [form (1) with bounds (3)](BFSS-Three-Color-Lift.md#theorem-1-cancellation-through-weight-five), such that
$$
Q_v T-TD_v
$$
has no term of center weight below six for **all** spinors $v$. With the radial, normal and internal cutoffs of that construction one has the same [unexpanded bounds and local biform (13)–(14)](BFSS-Three-Color-Lift.md#proposition-2-residual-and-local-pairing-estimates), and the [cutoff source formulas (16)–(17)](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source) for $v=v_0$. In particular for $I$ the physical cut lift, $Z=Q_{v_0} I-I D_{v_0}$, the coefficient at center derivative order $d\le3$ on a large shell has internal and normal norm bounded by $C R^{d-11/2}$. At that scale its only parts outside the fast complement are the leading internal cutoff derivative
$$
[q_{v_0}+D_{v_0},\zeta(|Y|/R)] L\Phi
\tag{1}
$$
and errors bounded by $C R^{d-6}$. The interior pairing of $I$ with $Z$ through weights six to ten uses total derivative order at most four. All these bounds include one physical dilation on the coefficients. If both blocks are singletons the internal cutoff source is absent.

## 2. Vanishing on all commuting tuples

Here is the replacement for a rank-one singular value formula. Let $Y$ be a nine-tuple in any finite product of traceless Hermitian matrix spaces. Denote the Euclidean length of the array of all its commutators by $b(Y)$. The lemma works for any fixed number of matrices.

### Lemma 2. A smooth bound through repeated eigenvalues

If $F$ is a $C^2$ Hilbert-space-valued function on a ball about zero and vanishes on all commuting tuples there, then on a closed smaller ball
$$
\|F(Y)\|\le C\|F\|_{C^2}\, b(Y).
\tag{2}
$$
One may include abelian variables as parameters, on compact subsets with room for the indicated ball in the nonabelian variables.

**Proof.** We prove the estimate with a fixed ratio of the two radii, and allow the constant to depend on the matrix sizes and that ratio. By scaling both $F$ and $Y$ it suffices to control values on the unit sphere of the nonabelian variables with $F$ defined on a slightly larger ball: $F(0)=0$, and $F'(0)=0$ since tuples supported in a single matrix coordinate are commuting and span the space. So $F(sY)/s^2$ has uniformly bounded $C^2$ norm on that larger ball for the required $s$, and $b(sY)=s^2 b(Y)$.

Induct on total nonabelian color dimension. The purely abelian case is immediate. Off a neighborhood of the commuting subset of the sphere, use the strictly positive minimum of $b$. At any commuting point of this sphere some matrix of a nonabelian factor has at least two distinct eigenvalues. In a neighborhood divide its spectrum into at least two groups separated by a fixed positive gap. At the tuple being tested make a unitary change of basis diagonalizing this matrix, and carry $F$ by the same isometry. No invariance of $F$ is required. The components of every other matrix joining different groups have joint norm at most $C b(Y)$ by the commutators with the diagonal matrix. Drop those components to obtain $Y'$ with
$$
|Y-Y'|\le C b(Y),\qquad b(Y')\le C b(Y)
$$
by boundedness of the tuple. The change in $F$ is thus controlled by (2). Restricted to the block-diagonal space, $F$ vanishes on the commuting tuples of a product of smaller traceless algebras with additional scalar parameters. The induction hypothesis bounds $F(Y')$ by $C b(Y')$. The domain margin can be kept uniform: for a fixed scalar projection of length $d\le1$, the nonabelian radius is at most $\sqrt{1-d^2}$ while the available outer radius is at least $\sqrt{(1+\epsilon)^2-d^2}$ for a fixed margin $\epsilon>0$. Their difference has a uniform positive lower bound. A finite cover of the compact commuting subset finishes the proof. $\square$

In particular the degree-$j$ Taylor term at zero of a smooth such $F$ vanishes on the entire commuting cone. For $|Y|\asymp W$, before inserting the power $R^{-j}$, its bound is $C W^{j-2}b(Y)$. The remainder starting at $j\ge2$ in $F(Y/R)$ satisfies the same bound with $R^{-j}$. For this last statement apply (2) to the Taylor remainder rescaled to a fixed ball in $Y/W$, using its $C^2$ estimate. Ordinary differentiated bounds of positive order $l$ cost $C R^{-j} W^{j-l}$ there. These are exactly the word bounds used in [the moving-section calculation (6)](BFSS-Three-Color-Lift.md#3-the-moving-section-and-coefficient-bounds) because one bracket costs $W^{1/2}$. The estimate applies in any fixed oscillator norm and after differentiation in smooth direction parameters that preserve the vanishing. This also covers a coefficient depending on the full internal tuple even where every nonabelian block has repeated eigenvalues.

## 3. Product charge inverse

For the internal product the kernel is the tensor product of the two kernel lines, since the square is the sum of the nonnegative internal Hamiltonians. Each charge norm is bounded by the product charge norm. The dual bound
$$
\|w^{-1}(1-P_\Phi)u\|\le C\|q_v u\|
$$
follows by telescoping the two projections and applying [the single-factor inequality](BFSS-Point-Gap.md#2-a-dual-hardy-estimate) with the other factor as spectator. Here and below these bounds use unit spinors.

For the exterior weighted estimate suppose both factors have nonzero color dimension. Write $s_i$ for their radii, $s^2=s_1^2+s_2^2$, $h=(s_1^4+s_2^4)/s^4$. For any $2<c<49/8$ a single-factor form has the lower bound
$$
c\|\mathbf 1_{\{s_i>L\}}u/s_i\|^2-C\|\mathbf 1_{\{s_i\le L\}}u\|^2
$$
for suitable $C,L$, using [the exterior bound](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant) and smooth inner localization. On the product localize in squares with $\chi_i=s_i^2/(s_1^4+s_2^4)^{1/2}$, and use the corresponding factor's estimate on each piece. The truncated and inner terms lose at most $C' s^{-4}$ as a pointwise weight, since on $s_i\le L$ both $\chi_i^2$ and $\chi_i^2/s_i^2$ are that small. The localization cost is
$$
\tfrac12\sum_i|\nabla\chi_i|^2=\frac{1-h}{h^2 s^2}.
$$
The lower bound after subtracting this cost is the integral against $|u|^2$ of
$$
s^{-2}\left(\frac c h-\frac{1-h}{h^2}\right)-C's^{-4}
                 \ \ge\ c s^{-2}-C's^{-4}
$$
since $1/2\le h\le1$ and $ch\ge1$. Thus every constant below $49/8$ is allowed sufficiently far out on the product too. With only one nontrivial factor no localization is needed.

Consequently the inverse in [the internal equation (4)](BFSS-Three-Color-Lift.md#2-a-weighted-inverse-on-the-internal-continuum) exists on the same weighted orthogonal inputs with the same range $0\le\alpha<5/2$. The elliptic word proof applies to both sets of scaled letters at once: the kinetic and commutator squares add, and letters of different blocks commute. The internal product zero state itself is in $\mathcal B_0$: on each large shell some factor has radius comparable to the joint radius, so use the [all-size binary tail bound](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm) on that factor and unit norm on the other. The scaled derivative estimates follow by the product elliptic argument.

## 4. A dilation estimate in every finite valley

For a physical state of any single relative system or finite product with unit charge $q$, let $s$ be its full radius and $A$ its unitary dilation generator. Then
$$
\boxed{\qquad\|A u\|\le C\big(\|u\|+\|\langle s\rangle q u\|\big).\qquad}
\tag{3}
$$
The estimate includes free center factors. First work on compact smooth invariant functions. For products it suffices to prove the assertion on each factor with its own radius. Indeed $\|q_i(\langle s\rangle u)\|\le\|q(\langle s\rangle u)\|$ and both product rule errors are bounded by $C\|u\|$. A free factor follows from its Euclidean gradient bound. We induct on nonabelian color dimension, using the product assertion for smaller factors.

On a single system use the angular and radial cover of [the exterior lower bound](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) with shell radius $L$. It suffices to prove the bound with $L\|q u\|+\|u\|$ on each large localized input. The gradients of the localizers cost $O(L^{-1})$, so both product rules are summable in squared norm; bounded regions use local ellipticity. Away from commuting tubes the quartic form dominates the full kinetic norm up to a fixed factor, proving the local bound. On a tube all cross distances are comparable to $L$. Use the moving neutral fast section and split the flat pullback as
$$
u=L_0\eta+u_\perp
$$
where here $L_0$ denotes the exact section for the chosen charge on this patch. By [the uniform projection and complementary coercivity](BFSS-Uniform-Projection.md#3-projection-and-the-complementary-estimate),
$$
\|Q_s\eta\|+\|p_b^H u_\perp\|+\|p_z u_\perp\|
        \le C\big(\|q u\|+L^{-1}\|u\|\big).
\tag{4}
$$
In this display $Q_s$ is the slow charge, $b$ the slow variables and $z$ the normal ones. For the last term use the complementary oscillator bound and comparability of the frequencies, after subtracting the lifted section as in [the proof of (7) in the dilation argument](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius).

Dilation in these flat homogeneous coordinates is the sum of slow and normal unitary dilations. Along the slow radial direction the normal planes are fixed. On $u_\perp$ within a fixed enlargement of the tube, (4) controls the two derivatives multiplied by $C L$. On the rest of the extended fiber $u_\perp=-L_0\eta$, where the normal dilation uses bounded oscillator moments and the slow derivative uses the same argument as on the projected piece. More explicitly the slow radial derivative on the entire complement is bounded directly by $C L\|p_b^H u_\perp\|$ plus its norm, and only the normal derivative needs this split. On $L_0\eta$ differentiating the section by full dilation is bounded in fiber norm by its scaled derivative estimates. For the slow dilation on $\eta$ apply the inductive estimate with the smaller system and free factors, using the slow support $|b|\le C L$ and (4). This proves (3). It passes to states with the indicated right side finite by radial truncation and local graph approximation; the weighted truncation commutator is bounded by the norm on the escaping shell.

Apply (3) to internal solutions in Section 3 after a shell cutoff. A coefficient of class $\mathcal B_d$ whose charge has class $\mathcal B_{d-1}$ has one internal dilation of the same shell size, and all its scaled words are controlled by [the differentiated equation argument](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual). This provides the required dilation for the internal zero product and every inverse step.

## 5. The lift and pairing

We verify the transfer of the remaining steps of the three-color proof. For this outer split there is just one external separation scale, even when the internal color dimensions are large. The [symmetric slice expression](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge) and [coefficient table](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) apply to the joint internal tuple. The normal fast space is taken neutral for the block central action, and all section operations are block equivariant. At scalar centers its oscillator gap is uniform after division by $\sqrt R$. There is one even line by [OpenAI Lemma 4.3](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). At jointly commuting internal tuples both blocks can be diagonalized, giving the same product line for every $v$. The [diagonal compression](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus) treats also the orbit-spin terms of the larger blocks. By Lemma 2 here all gains used in items 2–4 of [the section calculation](BFSS-Three-Color-Lift.md#3-the-moving-section-and-coefficient-bounds) hold unchanged.

In particular the raw residual at weight $\lambda$ has class index at most $\lambda-1$ and the projected defect from the initial section and fast corrections at most $\lambda-5/2$. The terms from previous internal solutions have the same indices $\lambda-1-\delta_i$ as before. Apply [the fast and internal recursions (8)–(11)](BFSS-Three-Color-Lift.md#4-formal-recursion-with-two-different-complementary-spaces) using Section 3 here. They compare the common square of the sixteen physical charges, the common square of the leading neutral oscillators, and the common internal square. Their compatibility proofs use no bound on the dimensions of those fibers. At either step a complement is taken only in the indicated fiber, and all operations preserve the residual gauge action and equal-size exchange. If there are no internal variables the internal complement is zero, the same recursion keeping only the compression onto the scalar.

The resulting slow spin algebra is still the irreducible Clifford algebra on sixteen generators in nine relative dimensions. Thus [the lower-weight division and highest-derivative cancellation](BFSS-Three-Color-Lift.md#5-removing-the-slow-charge-defects-and-the-third-derivative) apply: the center metric correction on two derivatives starts at weight five by the identical slice formula. The argument is local on oriented centers also for equal sizes, since a test can be completed on the antipodal patch by exchange. This gives the vanishing through $11/2$ and center order two. Finally the bounds of Section 4 here permit exactly the [residual shell sums (15)](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual). The projected bound uses $W^{-3/20}$ at weight six, and the unprojected one uses $W^{1/2}$. Pairing with the lift through weight ten has a summable internal tail $W^{-13/20}$ or better. Thus the same remainder, direct biform and cutoff analysis prove Theorem 1, including (1). $\square$

[Checks](checks/check_bfss_composite_lifts.py) test the product localization, the spectral-gap step of the commuting estimate and the growth indices. No uniformity as the color dimensions tend to infinity is asserted.
