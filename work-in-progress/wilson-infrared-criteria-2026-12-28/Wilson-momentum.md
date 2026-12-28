# Counting thermal transitions at spatial volume order

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proof development and independent review. We gain a factor $L^{-3}$ in the four-word estimate of [Wilson count](Wilson-count.md#1-count-the-destination-states-once-per-source-bin) by counting the source momenta in each bin. At the borderline of this gain a second argument with two distant preparations excludes low masses. The counting hypothesis on the actual Wilson family remains open.

## 1. A count that can grow like spatial volume

Use the homogeneous isotropic Wilson torus of side $M$, spacing $a$, $L=Ma$, and the [separated-field and reconstruction hypotheses](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields). We use exact lattice translations, the signed coordinate reflections on the local labels and convergence on smooth compact tests off **all** diagonals. In a spatially reflected array two words may occupy the same times but have disjoint spatial supports. Use reflection positivity and the vacuum projection in every coordinate direction in each Euclidean covariant component. Keep additional field and short-distance conclusions on their specified character and refinement.

Let $T$ be the Perron-normalized time transfer, $Z=\operatorname{Tr} T^M$. Jointly diagonalize spatial translations on its positive spectrum. Write $\lambda_i=e^{-a E_i}$ and $p_i$ for the spatial momentum in $(2\pi/L)\mathbb Z^3$ modulo $(2\pi/a)\mathbb Z^3$. Null eigenvalues are excluded from the counts. For $0<u<v$ use the disjoint source energy bins $B$ of [the earlier test](Wilson-count.md#1-count-the-destination-states-once-per-source-bin), with $b_B=\inf B$. Choose any retained rows. Let $K_B$ be the number of distinct momenta among retained rows in $B$. Put
$$
 R_{\rm mom}=\frac1Z\sum_B K_B e^{-Lb_B}\,d(B+[u,v]),\qquad
 \eta=\frac1Z\sum_{i\ \rm omitted}\lambda_i^M.                    \tag{1}
$$
Here $d$ counts destination states with multiplicity. One can use singleton bins on the occupied energy set, discrete in every bounded interval. Then $R_{\rm mom}$ is at most the thermal expectation of $d(E_i+[u,v])$ restricted to retained rows.

**Theorem.** Use compatible limits, mesh first at each chosen volume and then the prescribed volume sequence. The following hypotheses suffice for the indicated gaps in every supported component.

* If $\eta\to0$ and $R_{\rm mom}=o(L^3)$, the gap is at least $v$.
* If for every $\epsilon>0$ one can arrange $\limsup\eta\le\epsilon$ and $\limsup R_{\rm mom}/L^3<\infty$, the gap is at least $v/2$. The finite bound can depend arbitrarily on $\epsilon$.

Compatible further subsequences giving the same limiting hierarchy suffice. Choices can depend on the regulator. For example, under [thermal concentration at zero](Wilson-physical.md#4-test-the-energy-transferred-by-a-word), it suffices for the second assertion that $d([u,v+\delta])=O(L^3)$ for some $\delta>0$. Retain $E_i\le\delta$ and use singleton bins. Many near-vacua at identical momenta are allowed. For many different source momenta (1) can be more expensive than the original test.

## 2. The finite inequality with translated pairs

Fix a finite list of smooth buffered word sums $F_j$ prepared in the same $s$-step slab of fixed physical width with fixed positive buffers. Apply to each member an outer spatial difference
$$
 D=\prod_{\alpha=1}^3(\tau_{\delta e_\alpha}-1)^q,\qquad q\ge4,\quad\delta>0 .
$$
Use $F_j$ henceforth for the result. Round each step to a whole number of sites once, then take multiples. Use insertion kernels $A_j$ as in [thermal measure (6)](Wilson-physical.md#4-test-the-energy-transferred-by-a-word). Write $A_{j,y}=U_y A_j U_y^*$ for spatial translation. Average each preparation over lattice points $y$ uniform in $Q=[0,L/32]^3$, averaging squares, so every transition weight is unchanged. Let $P_{B,p}$ project to the retained rows with bin and momentum indicated and $Q_B$ to the destinations of the bin. Put
$$
 W=\sum_{B,p}\operatorname{Tr}\left(Q_B
      \sum_j\mathbb E_y A_{j,y}^* T^{M-2s}P_{B,p} A_{j,y}\right)/Z .
$$
This covers all desired transitions and can include extra ones.

Set $r=\lfloor(M-4s)/2\rfloor$, $r'=M-4s-r$. For two independent differences $x,z$ of pairs of independent uniforms in $Q$, put
$$
 B_{jk}(x)=A_j A_{k,x}^*,\qquad
 C_{jk}(x,z)=Z^{-1}\operatorname{Tr}\left(
 T^{r'} B_{jk}(x) T^r U_z B_{jk}(x)^* U_z^*\right).
$$
Then
$$
 W^2\le R_{\rm mom}\sum_{j,k}\mathbb E_{x,z} C_{jk}(x,z).        \tag{2}
$$
Indeed apply weighted Hilbert–Schmidt Cauchy–Schwarz once across all $(B,p)$ as in [Wilson count (1)](Wilson-count.md#1-count-the-destination-states-once-per-source-bin). In the second factor a pair $i,l$ of retained rows in the same bin and at the same momentum occurs at most once. Its coefficient is bounded using
$$
 e^{Lb_B}\lambda_i^{M-2s}\lambda_l^{M-2s}
 \le \lambda_i^{r'}\lambda_l^r.
$$
After expansion it multiplies $|(A_{j,y}A_{k,y'}^*)_{il}|^2/Z$. Replace the row restriction by the larger nonnegative weight
$|\mathbb E_{y\in Q} e^{i(p_i-p_l)\cdot y}|^2=\mathbb E_z e^{i(p_i-p_l)\cdot z}$.
Translating both preparations by $-y$ leaves the modulus unchanged. This gives (2) with $x=y'-y$. Finite truncation and nonnegative summation justify the calculation. For fixed $x$ the expansion also gives
$|C_{jk}(x,z)|\le C_{jk}(x,0)$.

**Lower bound.** Take a continuous $0\le f\le1$ compactly supported in $(u,v)$. Define
$$
 c_j=\int\langle F_j,f(H_\xi)F_j\rangle_\xi\,d\nu(\xi),\qquad
 b_j^2=\lim Z^{-1}\operatorname{Tr}((A_j A_j^*)^2 T^{M-4s}).
$$
For $\limsup\eta\le\epsilon$,
$$
 \liminf W\ge\sum_j (c_j-\sqrt{\epsilon}\, b_j).                 \tag{3}
$$
This is the [thermal limit and omitted-row Cauchy bound](Wilson-physical.md#4-test-the-energy-transferred-by-a-word).

## 3. A uniform four-word bound

Write
$$
 d(x,z)=\max_\alpha \min\{|x_\alpha|,|z_\alpha|,
                |x_\alpha+z_\alpha|,|x_\alpha-z_\alpha|\}.
$$
We prove, with constants depending on the **fixed** preparations,
$$
 |C_{jk}(x,z)|\le C(1+d(x,z))^{-q},\qquad
 \mathbb E_{x,z}|C_{jk}(x,z)|\le C' L^{-3}.                     \tag{4}
$$
These estimates hold for large chosen volumes on sufficiently fine meshes at each volume. The argument keeps the original period and the original partition function throughout.

**Reflection on either parity.** In any coordinate, cut at two opposite free planes. To each half kernel attach transfer powers measured from its outer slab faces to the cuts. One can take one cut at a site and one through a bond for odd $M$. The half powers on a free step are defined by positive spectral calculus. On gluing, the distances add to the original integer gaps. Hilbert–Schmidt Cauchy–Schwarz bounds the expectation by the geometric mean of the two reflected expectations. Each square has integer gaps, twice the respective padding distances, and total period $M$. This only uses half powers away from insertions. A reflected pair of copies of a slot $B$ of width $b$ has numerator
$$
 \operatorname{Tr}(T^{M-2b-h} B T^h B^*).
$$
This is convex in $h$ by the spectral sum, with possible extra nonnegative endpoint terms from zero eigenvalues. Thus the two slots can be moved together in either order at an upper bound given by the larger endpoint. Slots include buffers so that adjacent slots still have disjoint insertions.

**A four-slot bound.** Consider four consecutive time slots of width $s$ in two pairs, separated by $r,r'$ free steps. Each slot can be empty or a fixed word at any spatial translate. We also allow each occupied slot to contain that word together with its mirror in one common spatial plane normal to $\alpha$. In this case the two packets lie in opposite halves with positive fixed spatial buffers at the two cuts. All such expectations are uniformly bounded.

Indeed place the first slot at zero. Cut time at $s$ and $s+M/2$, within half a step of both interfaces inside the pairs. The buffers allow these cuts. In either reflected half there are at most two clusters around those planes, each made of one slot and its reflection. Cut again at opposite planes between the two clusters, for instance at $s+\lfloor M/4\rfloor$ and its opposite. Each new square is a reflected pair of a single cluster. Collapse the long time gaps by convexity as above. When spatial mirrors are present, time reflections and translations preserve the common spatial reflection, including the conjugation rules. Each endpoint now consists of one compact packet and its spatial mirror. Collapse their spatial separation in the same way. The final tests are at most eight copies in a fixed bounded region, separated by their time or spatial buffers. Empty halves cost one.

The resulting finite list of local moments is bounded in the prescribed order of limits. Rounding errors and translations in a compact set are harmless by uniform boundedness on smooth tests supported in a common compact subset off the diagonals, first for the mesh limit and then the volume limit. A global translation can be removed exactly. No operator norm for the bare insertions is used.

**Isolating one corner.** The four slots of $C$ have spatial centers $0,x,x+z,z$. When $d=d(x,z)$ is large choose a maximizing axis $\alpha$ and its leftmost center. All centers along this axis lie in an interval of length $L/16$ or less. Expand all differences except the $q$ differences along $\alpha$ at the isolated center. Use the transfer in direction $\alpha$, still denoted by $T$ and normalized in that direction, so all normalized traces are the same physical expectations. Let $B$ be the isolated undifferenced slab of width $b$ sites and $U$ the other three slots enclosed in a slab of width $l$ sites. Both have fixed positive physical buffers. Before shifting $B$ the trace is
$$
 Z^{-1}\operatorname{Tr}(T^{M-b-l-g} B T^g U)
$$
where $ag\ge d-O(1)$, $g,l<M/4$ and $b=O(1/a)$. Orient or shift the base of the difference so its steps $h$ move toward $U$, $ah\to\delta$. For large $d$ the two gaps remain positive. The spectral coefficient multiplying $B_{ij}U_{ji}$ after differencing is
$$
 \lambda_i^{M-b-l-g}\lambda_j^g
       \big[(\lambda_i/\lambda_j)^h-1\big]^q .
$$
Only positive eigenvalues need be used. Apply Cauchy–Schwarz with the second squared weight $\lambda_i^{M-2l}$ on $|U_{ji}|^2$. This gives precisely a reflected three-slot expectation after normalization, bounded by the four-slot bound above. Its two spatial halves meet across a buffered face of $U$.

The other squared weight is
$$
 \lambda_i^{M-2b-2g}\lambda_j^{2g}
       |(\lambda_i/\lambda_j)^h-1|^{2q}
 \le C d^{-2q}(\lambda_i^{M-2b}+\lambda_j^{M-2b}).
$$
Indeed factor out the larger eigenvalue to power $M-2b$, put $y=|\log(\lambda_i/\lambda_j)|$ and use
$(hy)^{2q}\exp[-(\min(2g,M-2b-2g)-2qh)y]$.
The remaining two sums are reflected single-slot norms with fixed buffers. This proves the first estimate of (4). For bounded $d$ use the four-slot bound directly.

Each coordinate difference has maximum atom at most $32a/L$. Condition on one variable when testing a sum or difference of two. The three coordinate pairs are independent, so
$$
 \Pr\{d(x,z)\le t\}\le C((t+a)/L)^3 .
$$
Dyadic summation proves (4) and bounds $L^3\mathbb E[|C_{jk}|\,;\,d>D_0]$ by $C D_0^{3-q}$ for $D_0\ge1$.

**Subvolume conclusion.** Equations (2)–(4) prove the first assertion of §1. In detail, any joint spectral point of positive energy below $v$ can be boosted to energy in $(u,v)$, by the forward cone and Lorentz covariance. Some smooth buffered word then detects this interval by totality. Applying $D$ preserves positive mass there. Indeed on $E>0$ no spatial momentum plane $p_\alpha=c$ has a nonzero joint spectral projection. Its boosts along $\alpha$ are disjoint since $p_\alpha\cosh t-E\sinh t$ is strictly decreasing on the positive-energy cone as a function of $t$. Covariance would give uncountably many orthogonal nonzero subspaces in a separable component. The zeros of the difference multiplier are a countable union of such planes. Choose $f$ so the detected mass is positive. Continuity of the corresponding form in the character, by polynomial approximation in heat time, and full support give $c_j>0$. This contradicts (2)–(4).

## 4. What survives at spatial volume order

There is a bound with **no list-dependent constants** on the right other than the displayed component correlations. Put
$$
 I_{jk}=\int_{\mathbb R^3}\int
      |\langle F_j,U_x F_k\rangle_\xi|^2\,d\nu(\xi)\,dx.
$$
Then
$$
 \limsup L^3\mathbb E_{x,z}|C_{jk}(x,z)|\le 32^3 I_{jk}.        \tag{5}
$$
The position of the conjugate or the sign of $x$ can be reversed without changing this integral.

**Bounded $x$.** Use $|C(x,z)|\le C(x,0)$ and convexity in $r$ with $r+r'$ fixed. Move to the larger of the values at time gaps $t$ and $L-4as-t$, rounded in steps, for a fixed physical $t>0$. For bounded $x$ these are separated tests in a compact region. As $t\to\infty$ after the two limits, both tend to the same mixed squared inner product by the [ground projection between the two whole pairs](Wilson-bridge-gap.md#7-an-exact-test-for-one-component-when-the-mixture-fails). The vacuum expectations of the two orders are conjugate. On each bounded $x$ set the continuum expressions are dominated independently of large $t$ by the fixed short-time reflected norms, by heat contraction. The measure $L^3\Pr(x\in dx)$ converges locally to $32^3 dx$ by the triangular lattice weights. This proves (5) on bounded sets, using the uniform compact-test convergence in §3.

**Escaping $x$.** For $|x|\to\infty$ the same bound with $z=0$ tends uniformly to zero in the iterated limits. Here is the additional argument needed because $x$ varies with the torus. First fix $t$ as above. At either time endpoint the two occurrences of $j$ form one spatial column and the two of $k$ form another. Each column is compact for fixed $t$. In the coordinate of greatest separation put the two columns in opposite halves, with each facing the nearer cut at distance at least $S$ in physical units. This is possible eventually for every fixed $S$. Reflect by Cauchy–Schwarz and use convexity of the two gaps of each reflected column to reduce to a gap $S$ on one side or the other. The resulting arrays are compact after removing their common translations. Take the mesh and volume limits, then $S\to\infty$. Spatial vacuum projection bounds each reflected term by the limiting integral of the squared component expectation of its single column. Each such expectation is a two-word correlation with time gap at least $t$ up to a fixed offset. It vanishes as $t\to\infty$ since each individual word has a spatial difference, including after reflection. Heat contraction and compact character bounds justify dominated convergence. This proves the stated uniform vanishing, equivalently by taking the supremum outside increasing compact sets in this argument.

On $d\le D_0$ the scaled probability is bounded by $C(D_0+1)^3$, so the escaping part of this set contributes zero for fixed $D_0$. The rest costs at most $C_{jk}'D_0^{3-q}$ by §3. Send $D_0$ to infinity **for each fixed list**. This proves (5). Consequently, writing $B_\epsilon$ for a finite upper limit of $R_{\rm mom}/L^3$ in the second hypothesis,
$$
 \left(\sum_j (c_j-\sqrt\epsilon\, b_j)\right)_+^2
 \le 32^3 B_\epsilon\sum_{j,k} I_{jk}.                           \tag{6}
$$

## 5. Two distant preparations force more than spatial volume

Suppose a supported component has spectrum in $(0,v/2)$. By boosts, totality and the momentum-plane argument of §3, choose a buffered word sum $G$ with the three spatial differences $D$ and positive spectral mass in a compact subinterval of $(u/2,v/2)$. Use a continuous nonnegative filter on that interval. Thus the condition persists on a set of positive character measure. Let $H$ be a copy translated later in Euclidean time by $b>0$ so their positive-time supports are disjoint with fixed buffers. Put $e=(1,1,1)$ and for $1\le j\le N$ use
$$
 F_j=D\big(G\,\tau_{jR e}H\big).
$$
The outer difference moves both factors together. Use one fixed time slab for all these preparations. First (6) applies with $N,R$ fixed. Only afterwards send $R\to\infty$ and finally $N\to\infty$.

**Mass in the interval.** Write $\rho_\xi$ for the joint energy-momentum law of the vector $G$ in the component. For any fixed heat time and fixed translation of the whole product, the two spatial columns separate as $R\to\infty$. In a spatial transfer direction along a coordinate, vacuum projection gives the product of the two component correlations. The relative translations in the other coordinates can grow with $R$ since they are unitary, commute with that transfer and fix the vacuum. Expand the outer differences. The limiting heat moments are those of the energy sum under
$$
 |D(p+p')|^2\,d\rho_\xi(E,p)\,e^{-2bE'}d\rho_\xi(E',p'),\qquad
 D(p)=\prod_{\alpha=1}^3(e^{i\delta p_\alpha}-1)^q .
$$
This includes the zeroth moment. Approximation in the heat variable gives the limit for $f$. Choose it to equal one on the sum of the two compact subintervals above. The multiplier is nonzero almost everywhere on that product of intervals by fixing $p'$ and using the momentum-plane assertion. By Fatou the $\liminf$ of every $c_j$ is at least a common $c>0$. Also $b_j\le C$ uniformly for large $R$ and every $j$. Indeed its four-copy expression, after expanding the outer differences, consists of two compact columns separated in the first spatial direction. Reflection and heat contraction bound it by fixed reflected column norms. The internal times in each column are separated because of the original buffers.

**Uniform overlap bounds.** We show
$$
 \sup_{j\ge1,\ R\ge R_0} I_{jj}<\infty,\qquad
 \lim_{R\to\infty} I_{jk}=0\quad(j\ne k).                       \tag{7}
$$
The four spatial centers before bounded shifts in the component correlation are $0,jR e,x,x+kR e$. They occupy four disjoint fixed time slots, the reflected copies of $H,G$ and the positive-time copies of $G,H$. Write
$$
 d_*=\max_\alpha\min\{|x_\alpha|,|x_\alpha+kR|,
                         |x_\alpha-jR|,|x_\alpha+(k-j)R|\}.
$$
For large $d_*$ choose a maximizing coordinate $\alpha$. In increasing order along it, take the initial run belonging to one preparation. It has one or two centers and is separated from the rest by at least $d_*$ before the bounded shifts. For one center retain its individual $\alpha$ difference, for two retain their common outer $\alpha$ difference. Expand the others. Moving the whole initial run changes only the intervening transfer distance by translation invariance. Across the gap use
$$
 \|e^{-hH_{\xi,\alpha}}(1-e^{-\delta H_{\xi,\alpha}})^q\|
 \le C_q(\delta/h)^q
$$
by spectral calculus with $h\ge d_*-O(1)$, reserving fixed buffers and the full difference range. Here $H_{\xi,\alpha}$ is the continuum generator in that spatial direction.

The vector norms on either side are bounded uniformly in $R,j,k,x,\xi$. In a reflected norm at most three original centers occur, duplicated by $\alpha$ reflection. If three occur, two come from the same preparation, separated by at least $R$ in another spatial coordinate $\gamma$, apart from bounded shifts. One of the two successive gaps there is at least $R/2-O(1)$. Cauchy–Schwarz in $\gamma$ splits the centers into groups of at most two, retaining their $\alpha$ mirrors. For two remaining centers split by the time coordinate using the disjoint fixed slots. The terminal arrays consist of one original word and its copies under reflections in distinct orthogonal coordinates. By heat contraction shorten each reflected separation to fixed positive buffers. These shortenings preserve the other reflection relations because the planes are orthogonal. The resulting fixed separated moments are bounded on the compact character space. This argument also bounds the undifferenced correlation when $d_*$ is small. Split first across a spatial gap of length at least $R/3-O(1)$ among the four centers, then use the same norm argument.

We have obtained a uniform bound $C(1+d_*)^{-q}$. The volume of $d_*\le t$ is at most $(8t)^3$ by taking a union of four intervals in each coordinate. This proves the diagonal bound and uniform integrability of the squared tails in $d_*$. For $j\ne k$ the four target numbers $0,-kR,jR,(j-k)R$ are distinct and at least $R$ apart. On $d_*\le t$ for fixed $t$, in the first coordinate at most one cross pair is close. All other separations are at least $R-t$. There is an extreme singleton isolated by this distance, so its individual difference gains $O((R-t)^{-q})$ for large $R$. This proves (7).

Choose $\epsilon$ small enough that the lower limit per preparation in (6) is at least $c/2$. The right side after taking $R\to\infty$ is at most a constant times $B_\epsilon N$ by (7). The left side costs at least $c^2N^2/4$. This is impossible for large $N$ and proves the second assertion.

**Scope.** The proof allows a zero-energy mixture. No uniform clustering rate, count on an auxiliary rectangle, or number of underlying microscopic fields was assumed. In particular, persistent spectrum below $v/2$ forces the momentum-resolved count divided by spatial volume to escape every fixed bound even after a sufficiently small fixed thermal discard. This does not prove the count for Wilson theory.
