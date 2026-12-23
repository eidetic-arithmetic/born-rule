# Many-cluster wave operators for finite BFSS matrices

A threshold formula determines where breakup is energetically possible. Here we construct the actual states that separate at large positive or negative times. We include internal positive point energies, keep equal-cluster exchange, and identify all sixteen asymptotic supercharges.

## 1. Statement

Use the [full relative physical operator and channel conventions](BFSS-Cluster-Thresholds.md#1-operator-and-channels) at fixed finite $N$. For each $n\ge2$ let $\mathcal B_n$ be the closed span of eigenvectors of $H_n$ satisfying the shell condition
$$
\sum_{l\ge0}\|\mathbf1_{\{2^l\le1+|Y|<2^{l+1}\}}\phi\|<\infty.
\tag{1}
$$
Take $\mathcal B_1=\mathbb C$. The restriction is only on a spanning set. Any positive polynomial moment in norm suffices by Cauchy–Schwarz. In particular the [moment bounds](BFSS-Cluster-Moments.md#theorem-1-bounds-on-internal-states) include every threshold state, every positive two-body eigenstate of fixed type, and every level below its own rotation sector's essential spectrum.

For each unordered proper partition $\pi=(n_1,\ldots,n_k)$ write
$$
\mathcal K_\pi=\left[
 L^2(Z_\pi;\mathcal S_\pi)\widehat\otimes
 \widehat{\bigotimes}_{a=1}^k\mathcal B_{n_a}\right]^{\mathfrak P_\pi},
\qquad H_\pi=-\tfrac12\Delta_{Z_\pi}+\sum_a H_{n_a}.
$$
The center space has metric $\sum n_a|dc_a|^2$ with $\sum n_ac_a=0$. In particular a center momentum written as a vector using that metric equals the corresponding velocity. The slow charge $Q_v^\pi$ is the graded sum of the free center charge and the individual internal charges. For a unit real spinor $v$, $(Q_v^\pi)^2=H_\pi$. The invariance of the internal spaces under these charges is verified below.

### Theorem 1. Scattering states

There is a bounded time-independent identification $J_\pi$ given by the uncorrected **scalar-center** fast line on a tube about the separated stratum. The strong limits
$$
\boxed{\quad W^\pi_\pm=\lim_{\tau\to\pm\infty}
             e^{i\tau H_N}J_\pi e^{-i\tau H_\pi}\quad}
\tag{2}
$$
exist on $\mathcal K_\pi$. For either fixed sign the direct sum over $\pi$ is an isometry into $\mathcal H_N^{\rm ac}$. It intertwines rotations, grading, the energy evolutions and, on the corresponding charge domains,
$$
Q_v W^\pi_\pm=W^\pi_\pm Q_v^\pi\qquad(v\in\mathbb R^{16}).
\tag{3}
$$

In particular the construction includes **all** proper point-cluster channels for $N=3$, including the channel with a pair in any of its positive normalizable levels. At every finite size it includes the states built from arbitrary numbers and sizes of threshold clusters. The later [completeness theorem](BFSS-Completeness.md#theorem-1-all-scattering-channels) removes (1) and proves exhaustion at every fixed finite size. For $N=2$ see the [two-body completeness result](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic).

## 2. Center identification and dense packets

Put $b=c+Y$ with block centers $c$ and traceless internal tuples $Y$. Use the [intrinsic normal coordinates](BFSS-Cluster-Thresholds.md#2-an-intrinsic-neighborhood-of-a-commuting-stratum)
$$
X=\operatorname{Ad}(g)(c+Y+z),\qquad
z\in\mathfrak n^9,\qquad\sum_i[c_i,z_i]=0
\tag{4}
$$
where $\mathfrak n$ is off-block color and $i$ indexes spatial components. For separated $c$, $|c|>1$, take a tube of radius $a(c/|c|)|c|$ in $(Y,z)$ with smooth positive invariant $a$ on separated shapes, small enough for the map to be injective modulo block gauge and permutations. Such a radius follows from a tubular neighborhood of the separated conical submanifold on the sphere, shrinking on a compact exhaustion away from coincidences. More explicitly, normal displacements can be normalized to the sphere, where the map is the spherical normal exponential with angle $\arctan(|(Y,z)|/|c|)$. Uniqueness there fixes the center direction and this angle, and the ambient length fixes $|c|$. One may take a smaller smooth radius by partition of unity and compact symmetry averaging under an invariant lower envelope.

In the unitary flat density of this tube take the normalized transverse Gaussian and spin section at scalar centers times the slow function. Multiply by a smooth invariant cutoff, one through half the tube radius, zero near its edge, and a radial cutoff to $|c|>1$ equal to one for $|c|>2$. Return by the inverse density and coordinate change. This defines $J_\pi$, a contraction with the quotient norm. We use center Lebesgue measure divided by $|\mathfrak P_\pi|$ on labeled invariant functions, or equivalently one representative on disjoint permutation patches. Starting with the undivided measure requires multiplying the quotient representative by $\sqrt{|\mathfrak P_\pi|}$. The phase convention of [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), §4.2, gives exactly the exchange in the slow space. This identification respects the full massless rotation action, as in [the annulus proof](BFSS-Infrared-Spectrum.md#2-passing-the-whole-annulus-problem-to-the-center-spaces). Decreasing the positive radius function or changing the indicated cutoffs will give the same limits.

Use packets $F_\tau=e^{-i\tau H_\pi}f$ made of finite sums of products of internal eigenvectors as in (1) with smooth compactly supported Fourier amplitudes in the centers. Avoid coincidence of any two velocities and average the permutations. Such packets are dense, also in the form norm for the charge domain, by spectral truncation of the internal pure point factors and ordinary momentum approximation. On each eigenspace the charge is bounded and preserves (1). In fact the identity
$$
\|Q_v(m\phi)\|^2=E\|m\phi\|^2+\tfrac12\|\,|\nabla m|\phi\|^2
\tag{5}
$$
for a real cutoff and an eigenstate of energy $E$ shows by a slightly enlarged shell cutoff and the product rule that the shell norms of $Q_v\phi$ are bounded by a constant times the neighboring ones of $\phi$. The image belongs to the same eigenspace by the charge square of OpenAI, Proposition 2.1 and Lemma 2.3. This proves the claimed invariance, including reduction by self-adjointness on each eigenspace. Both $Q_v^\pi f$ and $H_\pi f$ are again finite packets of the indicated kind.

Subdivide the momentum supports into small patches. Fix a time sign. On each patch choose a spatial axis $e$ that separates all the projected velocities. Shrink the patch and choose $q>1$ close enough to one that the corresponding projected positions $c_e/R$ have disjoint fixed windows for
$$
R\le|\tau|\le qR,\qquad c/\tau\ \text{in the velocity patch}.
\tag{6}
$$
Use finitely many patches for a compact support and a common $q$. This is a local calculation on one ordered representative with its quotient normalization. Choose a smooth cutoff $\eta(c/R)$ supported on a slightly larger separating patch, equal to one on a neighborhood of the indicated rays. For every fixed power $L$ the $L^2$ norms of $(1-\eta)F_\tau$ and of $F_\tau$ on the derivative support are $O_L(R^{-L})$, also with any fixed center derivatives. Indeed outside the ray neighborhood the phase derivative $c-\tau p$ has size at least $c_0(R+|c|)$, so repeated integration by parts gives this bound after integration in $c$. All assertions hold also for the charge images.

## 3. A summable charge comparison

Use the exact $e$-slice of OpenAI Lemma 4.2 on this patch. For sufficiently small fixed $\epsilon$, $|Y|\le 2\epsilon R$ keeps the spectra of $b_e/R$ inside the windows. Cut the internal variable there by $\xi(Y/R)$ equal to one on $|Y|\le\epsilon R$. In this slice $z_e=0$ and we put $t=\sqrt R z$, a transverse variable. Use the positive square root of the slice density and the unitary change to $t$. In flat measure the **physical** charge is exactly
$$
Q_v=\sqrt R\,E_v(b/R)+Q_v^\pi+
      R^{-1}B_v(b/R,t,p_t)+R^{-3/2}\sum_\alpha C_{v,\alpha}(b/R,t)p_{b_\alpha}.
\tag{7}
$$
Indeed dilating the configuration by $R$ gives $R^{-1}D_v(R^3,0)$, and (4.8)–(4.10) there give (7) after returning to physical $b$. The $B_v$ terms are of types $1,t^2,tp_t$, the $C_{v,\alpha}$ are linear in $t$, with smooth bounded coefficients and derivatives on the scaled patch. The slow charge includes all the internal bracket multipliers.

Write $B=b/R$ for the scaled argument. Let $\chi_v(B)$ be the even unit neutral kernel section of $E_v(B)$, $P_v$ its fiber projection. We take a neighborhood and fixed finite number of oscillator moments and parameter derivatives as in OpenAI Lemma 4.3, large enough for the products below (order twelve suffices). In particular the reduced inverse gains one oscillator derivative. Write $Q_v^\pi=\sum_\alpha A_{v,\alpha}p_{b_\alpha}+M_v(Y)$. Define maps on the slow spin fiber by
$$
\begin{split}
K_v(B)&=-i\sum_\alpha A_{v,\alpha}\partial_{B_\alpha}\chi_v(B)
                         +B_v(B,t,p_t)\chi_v(B),\\
D_v^{\rm corr}(B)&=E_v(B)^{-1}_{\perp}(1-P_v(B))K_v(B).
\end{split}
\tag{8}
$$
As in OpenAI (5.8), the inverse has the sign of the full graded module. It acts after the orthogonal projection and includes no slow differential operator. The diagonal cancellation in OpenAI Lemma 4.5 is essential:
$$
P_v(c/R)K_v(c/R)=0,\qquad
\|P_v(B)K_v(B)\|\le C |Y|/R .
\tag{9}
$$
This cancellation includes the scalar density and orbit spin terms even for traceless internal colors. Merely estimating the uncorrected charge error by $O(R^{-1})$ would give a divergent time integral.

Define $I_R$ on this packet by lifting $\eta(c/R)\xi(Y/R) F$ via
$$
\chi_v(B)-R^{-3/2}D_v^{\rm corr}(B),
\tag{10}
$$
then cutting smoothly at $|z|\le 2\epsilon R$ and returning by the unitary slice map. The operator is fixed throughout (6). Put $U=\eta\xi F_\tau$. The internal products have a common nonnegative summable sequence $a_l$ bounding the joint shell norms in $1+|Y|$ for both $F_\tau$ and $Q_v^\pi F_\tau$. Indeed at least one block has norm comparable to $|Y|$, while all other factors can be bounded by their full norms. Enlarge the sequence by any fixed number of adjacent shells as needed.

There is a nonnegative function $b(R)$, summable on the geometric progression $R=q^j$ for $j\ge0$, such that
$$
\begin{split}
\|\,|Y| U/R\| &\le C b(R),\\
R^{-1/2}\left(\|U\|+\|p_b U\|+\|V_{\rm int}^{1/2}U\|\right)&\le C b(R),\\
\|[Q_v^\pi,\eta\xi]F_\tau\|&\le C R^{-1} b(R).
\end{split}
\tag{11}
$$
Here $V_{\rm int}=\sum_a V_{n_a}$. One can take
$$
b(R)=R^{-1/2}+\sum_{2^l\le C_0 R}(2^l/R)^{1/2} a_l
\tag{12}
$$
with a sufficiently large fixed $C_0$. For the second line of (11) use the bounded slow charge norm after cutoffs, and the internal fermionic bound $C|Y|$ in the physical slow square. Thus the squared derivative and bracket norms cost at most $C(1+\int|Y||U|^2)$. For the third line use (6) for the center derivative and the shell with $|Y|\asymp R$ for the other derivative. Summability of (12) follows by summing over $j$ first for each $l$. With a finite half moment in norm one can take $b(R)=C R^{-1/2}$ directly by (11) and the tail bound. These estimates apply equally to $F_\tau$ replaced by $Q_v^\pi F_\tau$.

For $\mathcal D_R=Q_v I_R-I_R Q_v^\pi$ we obtain
$$
\boxed{\quad
\|\mathcal D_R F_\tau\|+\|\mathcal D_R Q_v^\pi F_\tau\|
                 \le C R^{-1} b(R).
\quad}
\tag{13}
$$
In fact the section $\chi_v$ commutes with the slow multiplier in the sense of an even fast factor. Acting on $\chi_v U$ gives the slow output, $R^{-1}K_v U$ and the last derivative term of (7). Acting on the correction by the first term of (7) cancels exactly $R^{-1}(1-P_v)K_v U$. The remaining diagonal term is bounded by (9) and (11). The slow derivative and commutator multipliers applied to the correction, as well as the last term of (7) on the leading lift, are bounded by
$$
C R^{-3/2}(\|U\|+\|p_b U\|+\|V_{\rm int}^{1/2}U\|).
$$
Here one estimates the matrix products separately, without asking a corrected spin vector to belong to an internal eigenspace. A derivative of a coefficient in $B$ costs another $R^{-1}$. The terms with $B_v$ and $C_{v,\alpha}$ acting on the correction obey the same bound by oscillator regularity. Subtraction of the corrected slow output costs also $O(R^{-3/2})$ on these packets, apart from the leading slow term already canceled. Derivatives of the cutoffs give (11) and a fast cutoff error supported where $|t|\gtrsim R^{3/2}$, of size $O(R^{-2})$ or smaller by the fixed oscillator moments and (7). This proves (13). On each such patch the lift belongs to the graph domain by the distributional product rule, cutoffs and OpenAI Lemma 2.3. The same is true with the slow charge applied first.

## 4. Summing the comparisons

There are two points about changing identifications.

**Switching scales.** For each patch keep its chosen axis, center and internal cutoffs as functions of the scaled arguments, and take $R_j=q^j$. At the common endpoint $|\tau|=q R$ the leading scalar-center lift in the $e$-slice, in physical normal measure $dz$, has section
$$
R^{d_f/4}\chi_0(c/R)(\sqrt R z),\qquad d_f=8\dim\mathfrak n .
$$
This is independent of $R$ by oscillator homogeneity, with phase fixed by the direction section. The slice density in physical variables is also identical on the overlap. Replacing (10) by this lift on the cut packet costs at most $C b(R)$ by smoothness in $Y/R$ and (11). The two center cutoffs differ on a negligible free tail. The two internal cutoffs differ only on $|Y|\asymp R$, controlled by (12), and the fast Gaussian cutoffs have smaller errors. On the common support both window choices select the same blocks, since both separate the projected rays with margin and the internal cutoff is small. If needed discard the negligible part outside a smaller common neighborhood of the endpoint rays first. It follows that
$$
\|(I_{qR}-I_R)F_\tau\|\le C\big(b(R)+b(qR)\big).
\tag{14}
$$
This estimate uses a **shell** at each switch. For fixed packets the full discarded tail need not be summable. All estimates are on one representative and its permutation translates.

**Recovering (4).** Uniformly for times (6),
$$
\|I_R F_\tau-J_\pi F_\tau\|\to0,\qquad \|J_\pi F_\tau\|\to\|f\|.
\tag{15}
$$
For the second assertion use concentration of $c/\tau$ on compact separated velocities, the fixed internal $L^2$ tails, and the normalized Gaussian of width $O(R^{-1/2})$. For the first, drop the correction and replace $\chi_v$ by $\chi_0$ as above. The internal cutoff can now be compared at a cost tending to zero with no summation. We explain the chart comparison for the moving packet.

On a common scaled patch change from the $e$-slice to (4). The off-block gauge generator is $O(|z|/R)$ by the implicit function theorem applied to the perpendicular condition, since the derivative at $Y=z=0$ is invertible by the center gap. The first variation of $b$ under off-block conjugation is off-block. Thus
$$
b'=b+O(|z|^2/R),\qquad
z'=L_{c/R}z+O\big((|Y|+|z|)|z|/R\big)
$$
where $L$ is projection along infinitesimal gauge directions onto the perpendicular slice. The density ratio has the leading positive unitary Jacobian of this linear map. This is the change of slice in OpenAI Lemma 5.3, here allowing the target slice to be perpendicular. Both maps start with the same Euclidean volume and flag measure. The spin action of the small gauge rotation tends to identity. The projected Gaussian and its equivariant spin section agree exactly at leading order.

To justify convergence in norm, first approximate each fixed internal eigenfunction by a compactly supported smooth function and truncate to bounded $t$ with a smooth cutoff transported by the linear change. The omitted norms are uniformly small by the unitary pullbacks and the fast tails. On the retained set the displacement in $b$ is $O(R^{-2})$, and the displacement of $t$ from $L_{c/R}t$ tends uniformly to zero. The slow translations cost $o(1)$ by the fundamental theorem of calculus and the uniformly bounded first derivative norm of the truncated packet, including the center plane-wave integral. Indeed for fixed bounded $t$ the interpolated maps in $b$ have Jacobians bounded above and below, by differentiating the smooth scaled chart and the quadratic error. The smooth section and densities converge in the corresponding fiber norms. This proves (15) by approximation, including for $Q_v^\pi F_\tau$. No summable rate for a change of axis is required.

**Evolution.** For $P_M=\mathbf1_{[0,M]}(H_N)$, differentiate on each interval against an arbitrary physical test in this energy range. The form identity
$$
H_N I_R-I_R H_\pi=Q_v\mathcal D_R+\mathcal D_R Q_v^\pi
\tag{16}
$$
has the first charge on the right acting by duality. Consequently the variation in norm of $P_M e^{i\tau H_N}I_R F_\tau$ over (6) is at most $C(1+\sqrt M)b(R)$. Indeed the physical evolution is differentiable on the test space, $I_R$ is fixed and bounded, and (13) bounds the derivative of every pairing uniformly over unit tests. The interval length is $(q-1)R$. By (14) the jumps are summable too. This proves convergence after $P_M$ for every $M$. Moreover
$$
\|(1-P_M)e^{i\tau H_N}I_R F_\tau\|
 \le M^{-1/2}\|Q_v I_R F_\tau\|\le C_f M^{-1/2}
$$
by (13) and uniform boundedness of the lift on the slow charge packet. This proves strong convergence without the projection. By (15) the limit is precisely (2), linear and independent of the auxiliary axes, patches, spinor and allowed cutoffs. Finite sums and density extend it to all of $\mathcal K_\pi$, and (15) gives isometry.

## 5. Different partitions and supersymmetry

For two distinct unordered partitions the compact sets of commuting configurations with the indicated velocity supports and multiplicities are disjoint in the gauge quotient. Their distance is positive. In the physical variables divided by $|\tau|$, the packet norms concentrate in arbitrarily small neighborhoods of these sets, with the time sign applied to the velocities. This follows from (6), the fixed internal tails and the fast Gaussian. Hence the cross inner products vanish in the limit, first on packets and then by continuity.

The time-shift identity in (2) gives energy intertwining. Each channel evolution is absolutely continuous by the free Euclidean center energy and the pure point internal sum. Using (4) gives rotation and parity intertwining. For any chosen unit $v$ use its own corrected maps. On a packet, $e^{i\tau H_N}I_R F_\tau$ tends to $W^\pi_\pm f$ and its physical charge tends to $W^\pi_\pm Q_v^\pi f$ by (13), (15) and strong commutation of the charge with its square. Closedness proves (3) on the packets, then on the domain by graph density. Real linearity gives all spinors. This proves Theorem 1. $\square$

The proof also supplies a time-tail estimate with constants uniform under a long-wavelength dilation of **zero-energy** internal clusters. This feature is used in the infrared scattering calculation.
