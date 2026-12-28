# Which Wilson interface tests measure propagation?

**Jason Gray and Nick Etz**

OpenAI Codex assisted with derivations, source searches and proof review. Checked at `aca0da80f`. We prove an obstruction to the [packet exchange estimate](Scale-recovery.md#a-physical-version-that-permits-rare-bad-cells) and a four-dimensional finite-volume criterion. Smallness of the finite-volume quantity on the running family remains open.

## 1. A seam can force a spurious crossing

Take periodic isotropic four-dimensional Wilson measure on an $M^4$ lattice, $M\ge4$, with product Haar reference and compact simple group in a faithful unitary representation of dimension $N$. Use
$$
 \exp(-\beta S),\qquad S=\sum_p h(U_p),\qquad h(g)=1-N^{-1}\mathrm{Re\,Tr}(g).
$$
Draw two independent copies. Retain a deterministic subset of original links including source and target slices. Integrate out any others exactly and group retained links into disjoint packets. Use original link frames. Under the [exchange construction](Scale-recovery.md#a-wilson-disagreement-experiment-with-one-connectivity-record) connect packets in every open factor. Wire source packets together for bookkeeping. This does not change whether the target touches the source. A retained plaquette has all four links retained.

**Theorem 1.** Uniformly in volume, packet layout and exact positive refactorization, the probability that a given retained plaquette meets two distinct wired components is $O((1+\log\beta)/\beta)$ as $\beta\to\infty$. The estimate applies to any flags preserving the law under exchanging the two copies on a component selected from the flags away from the source.

**Proof.** Write $\epsilon_\beta=E h(U_p)$. By relative entropy against product Haar, $\beta E S\le-\log Z$ for the integral of the displayed weight. Restrict all links to operator-norm balls of radius $\beta^{-1/2}$ at identity. Each plaquette has $h\le8/\beta$ by telescoping unitary products and $2Nh(g)=\|I-g\|_{\rm HS}^2$. Each ball has mass at least $c\beta^{-\dim G/2}$ for large $\beta$. Counting $4M^4$ links and $6M^4$ equivalent plaquettes gives $\epsilon_\beta\le C(1+\log\beta)/\beta$.

Let $H$ be the sum of the two deficits on this plaquette. For any fixed nonempty proper subset of its edges, replacing those edges by their partners gives a mixed holonomy which is Haar **conditional on $H$**. At a vertex where the copy changes, a gauge change in one replica inserts a single Haar factor and preserves both deficits. Integrate this rotation independently. By local Haar volume, $\nu\{h\le t\}\le C t^{\dim G/2}\le C' t$ for Haar $\nu$, since $\dim G\ge3$ and the representation is faithful.

On disconnection choose by the flags a non-source component meeting the plaquette and exchange it. Else do nothing. The flag density is invariant by the exchange proof, since each open factor sees a full swap or none and each closed factor permits any subset. Denote the new sum by $H'$. The transformation is an involution preserving disconnection. Hence at least half the disconnected mass has $H'\le H$. There the first transformed plaquette is among 14 mixed masks and has deficit at most $H$. Thus
$$
 \Pr(\text{disconnected})\le 2\cdot14\,E\,\nu\{h\le H\}\le C''\epsilon_\beta.
$$
No Haar claim is made after conditioning on flags. The same argument works for any fixed simple loop bounding a fixed tiled disk. Multiply based conjugates of its $s$ plaquettes and telescope to bound the expected deficit by $s^2\epsilon_\beta$.

**Consequence.** A deterministic chain of $o(\beta/(1+\log\beta))$ retained plaquettes, consecutive ones using a common packet, joining source to target forces crossing with probability tending to **one** by a union bound. In particular the length can be bounded at each fixed physical size $L$, with no uniform bound in $L$. Example: retain a time-running coordinate sheet and group its spatial rows by physical time intervals, with separate terminal rows. One plaquette straddling each row-packet transition suffices. The sheet may be part of a larger retained skeleton. Therefore on such layouts at arbitrarily large $L$ the old path-product bound with $Du<1$, polynomially many physical starts and minimum path length proportional to $L$ is impossible. Its path sum would tend to zero in the second limit.

When a straddling plaquette is itself a factor, its opening probability tends to one in mean. In the notation of the exchange proof, $m_b/W_b\le\min(1,e^{\beta(H-h_{\rm mixed})})$. Split at $h_{\rm mixed}=2H$ and bound the second part by the Haar integral of $e^{-\beta h/2}$, which is $O(\beta^{-\dim G/2})$. This already rules out a small one-factor bound. The component argument survives elimination and refactorization.

**Common source grid.** Drawing a common orbit record then independent conditional source links preserves independent gauge rotations in the two copies. If the actual fine links along a subdivided grid are shared, independent rotations still hold off its vertices. The argument works on loops avoiding shared links where every proper mask has a switch at a free vertex, for example a temporal plaquette starting at a source edge with at least one endpoint off the grid. Such a plaquette has at most one constrained vertex and every proper mask has at least two switches. Do not count deleted common pins as connectors. No assertion is made for arbitrary adaptive frames, orbit-valued packets, or skeletons without these chains.

This obstruction concerns the probability certificate. It gives no lower bound on the prediction error. Relative gauge frames alone can force a crossing.

## 2. A closed test of transmission

Use the [positive Wilson transfer](Wilson-bridge-gap.md#2-why-the-experiment-controls-all-transfer-eigenvalues) in each coordinate. Let $\mathcal Z(B)$ be the partition function **before Perron normalization** on an integer rectangular periodic box $B$, with the same action and Haar convention in every box. Set $f(B)=\log\mathcal Z(B)/|B|$. Write $C_n$ for the four-cube of side $n$ and
$$
 \Delta(n)=16\log\mathcal Z(C_n)-\log\mathcal Z(C_{2n})
           =(2n)^4[f(C_n)-f(C_{2n})].
$$
Any bulk term proportional to volume cancels. We extend [OpenAI, Sharp mass bounds for the two-dimensional O(4) model, §2, Lemma 2.1 and Proposition 2.2](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf) using monotonicity of pressure on intermediate rectangles. The Wilson proof needs no spin comparison.

Fix a transverse box and let $p(t)=2\log\mathcal Z(t)-\log\mathcal Z(2t)$ in the remaining direction. It is minus the log purity of the trace weights of the transfer to power $t$. If $s(t)=\sum_{i>0}(\lambda_i/\lambda_0)^t$ is the excited trace, then
$$
 \log(1+s(t))\le p(t)\le2\log(1+s(t)),\qquad
 p(2t)\le4p(t)^2\quad (p(t)\le1/4).
$$
The purity is at most the largest weight and at least its square. Use $s(2t)\le s(t)^2$ and $2(e^x-1)^2\le4x^2$ in the stated range. Also $f$ is nonincreasing separately in every side since the $\ell^t$ norm of the transfer spectrum decreases with $t$. All sides here are at least four.

**The interface meaning.** At even $t$, cut the periodic box into two equal slabs. If $q$ is their joint endpoint density, the kernel $S=\sqrt q$ is the half-transfer divided by its Hilbert–Schmidt norm. Hence
$$
 1-e^{-p(t)}=\tfrac12\int
 [S(x,z)S(y,w)-S(x,w)S(y,z)]^2\,dx\,dy\,dz\,dw .
$$
Expand the square and use $\|S\|_{\rm HS}=1$. Independent one-end factors alone give zero. More precisely the ratio of the two products is invariant under multiplication by separate positive functions at the ends. The sampling weights can still change. This test glues **whole closed cuts**. It never swaps a fraction of a small plaquette along a seam. It measures every transfer sector. Doubling the four directions successively expresses $\Delta$ as the sum of the four resulting $p$'s with weights $8,4,2,1$.

## 3. One small defect suffices in four dimensions

**Theorem 2.** If $\Delta(n)\le1/1024$, then at the same bare coupling
$$
 \Delta(2n)\le512\Delta(n)^2.
$$
For any integer $M\ge n$, $k=\lfloor\log_2(M/n)\rfloor$, the excited trace in the $M$-cube satisfies
$$
 \log(1+s(M))\le \frac1{512}\,2^{-2^k}.
$$

**Proof.** Let $B_j$ have its first $j$ sides $4n$ and the rest $2n$. Put $x_j=n^4[f(C_n)-f(B_j)]$, so $x_0=\Delta(n)/16$. To pass from $j$ to $j+1$ use direction $j+1$, keeping its transverse sides fixed. First shorten this side to $n$. By monotonicity the pressure there is at most $f(C_n)$, so
$$
 p(n)\le 2^{4+j}x_j,\qquad
 x_{j+1}-x_j=2^{-5-j}p(2n)\le2^{5+j}x_j^2.
$$
For the last inequality check $p(n)\le1/4$ inductively. If $x_0=0$ all increments vanish. Otherwise $1/x_{j+1}\ge1/x_j-2^{5+j}$, so $x_j\le x_0/(1-480x_0)$ since $\sum_{j=0}^3 2^{5+j}=480$. This bound times $128$ is below $1/4$ for $x_0\le1/16384$, closing the induction. Therefore
$$
 \Delta(2n)=256(x_4-x_0)
 \le\frac{480\Delta(n)^2}{1-30\Delta(n)}\le512\Delta(n)^2.
$$
Iteration gives $\Delta(r)\le 2^{-2^k}/512$ for $r=2^k n$. At transverse sides $M,M,M$ with $r\le M<2r$, the pressure difference between time lengths $r$ and $2r$ is at most $f(C_r)-f(C_{2r})$. Multiply by $2r M^3\le(2r)^4$ to get $p(r)\le\Delta(r)$. Now $s(M)\le s(r)$ in this same transverse box, proving the result. No divisibility of the actual torus is necessary.

**Physical consequence.** At each mesh and actual volume use **its own** bare coefficient for both test cubes. If for some fixed $R>0$ one can choose $4\le n\le R/a$ with $\Delta(n)\le1/1024$ on all sufficiently fine meshes at each sufficiently large chosen volume, then $2^k>M/(2n)\ge L/(2R)$. Thus the [separated-insertion argument](Wilson-bridge-gap.md#3-removing-the-periodic-time-boundary-with-separated-fields) gives a gap at least $(\log 2)/(2R)$ in every supported component under its reconstruction hypotheses. Only the large actual torus uses continuum convergence. The auxiliary boxes are finite lattice integrals. A strictly smaller mesh limsup than the threshold suffices. The test can fail for a nonclustering mixture even if a single component is gapped.

**What remains.** Prove smallness at one bounded physical scale uniformly in the running family. A small per-site pressure error is insufficient after multiplication by the number of sites. [OpenAI §9, Proposition 9.1](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf) compares matched O(4) trajectories at two cutoffs with the bulk term removed, controlling exceptional sets under both measures. A corresponding Wilson comparison would have to control the absolute error of this two-box combination and supply a small reference value. The [Wilson construction](https://github.com/yang-mills-group/OpenAI-YM-20261028#the-public-challenge) supplies separated observable limits. The partition-function normalization cancels from those observables.

## 4. A test using only two opposite layers in a single copy

One can bypass absolute partition normalization. Unlike the [bond interpolation in OpenAI §3.12.3, equations (3.69)–(3.70)](https://github.com/openai/math/blob/main/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf), the following test never compares single plaquette means to precision $o(n^{-4})$. It uses only cross covariances in the same periodic box.

Fix any of the four rectangles preceding a directional doubling in §2, with even length $n=2d$ along that direction. Keep the bulk Wilson coefficient $\beta$ unchanged. Vary only the plaquettes spanning one time step at each of two opposite locations, distance $d$ apart. Call their sums of deficits $H_1,H_2$. Let $Z(u,v)$ be the integral with respective coefficients $u,v$ on these layers, all other plaquettes at $\beta$. Define
$$
 C(u,v)=\operatorname{Cov}_{u,v}(H_1,H_2),\qquad
 \ell=\int_0^\beta\sqrt{C(u,u)}\,du .
$$

**Theorem 3.** $C(u,u)\ge0$. For $\ell<\pi/2$ the directional defect obeys
$$
 p(n)\le 2\int_0^\beta\int_0^\beta C(u,v)\,du\,dv
 \le -4\log\cos\ell .
$$
In particular $\ell\le1/256$ on each of the four boxes at one even $n$ implies Theorem 2's smallness condition. There is no requirement about individual pairs of plaquettes having nonnegative covariance.

**Proof.** Write $K$ for the unnormalized transfer and $K_u$ for a single step with modified crossing coefficient, preserving the two half spatial weights. $K_0$ has rank one since after deleting the crossing terms the endpoints are independent. For $P=K^{(d-1)/2}$ by positive spectral calculus put $W_u=P K_u P$. These are real symmetric Hilbert–Schmidt operators with nonzero norm. Indeed gluing gives the strictly positive Gram kernel
$$
 Z(u,v)=\operatorname{Tr}(K_u K^{d-1}K_v K^{d-1})
       =\langle W_u,W_v\rangle_{\rm HS}.
$$
Positive here means positive values and positive semidefinite Gram matrices. All derivatives under the integral are legal at finite volume since the sums are bounded. With $w_u=W_u/\|W_u\|_{\rm HS}$ the mixed derivative of $\log Z$ is $C(u,v)$ and at the diagonal equals $\|w'_u\|_{\rm HS}^2$. This follows by subtracting $\langle W_u,W'_u\rangle^2/\|W_u\|^4$ from $\|W'_u\|^2/\|W_u\|^2$. Only propagation to the opposite layer remains. A derivative of an arbitrary scalar normalization of either half cancels exactly.

Integrating the mixed derivative gives
$$
 I=\log\frac{Z(\beta,\beta)Z(0,0)}{Z(0,\beta)^2}
   =-2\log\langle w_0,w_\beta\rangle .
$$
The spherical distance between these unit vectors is bounded by their path length $\ell$ (differentiate the angle to the initial vector and use Cauchy–Schwarz). Since $w_0$ is a unit rank-one projection and $W_\beta=K^d$, the top squared singular value of $w_\beta$ is at least $e^{-I}$. Its squared singular values are precisely the normalized trace weights at $n$. Their purity is at least $e^{-2I}$. This proves both inequalities. Finally $-\log\cos x\le x^2$ for $0\le x\le1/256$ by $\cos x\ge1-x^2/2$. The weight sum is $15$, and $60/256^2<1/1024$.

**What has to be measured.** Write $A$ for the number of sites in a transverse layer and $h_i(x)$ for the sum of the three crossing deficits based there. By spatial translation symmetry
$$
 C(u,u)=A\sum_y\operatorname{Cov}_{u,u}(h_1(0),h_2(y)).
$$
This is the zero spatial momentum response. The signed sum matters. An individual local variance, a bound for each fixed smooth test without the layer normalization, or convergence at every fixed $u$ without control of the growing integration interval does not suffice. A sufficient condition is a majorant $\beta^2 C(\beta s,\beta s)\le b(s)^2$ on $0<s<1$ with $\int_0^1 b(s)\,ds\le1/256$, uniformly at the chosen physical size. Alternatively one can bound $I$ directly. A poor choice of path can overestimate the endpoint angle.

**Scope of the source transfer.** In OpenAI's [Gibbs derivative](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/BETA_TRANSPORT/Gibbs.lean#L19-L29) the normalized derivative subtracts the mean. The [vacuum scalar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SectorNext/VACUUM_NORMALIZATION/Stripped.lean#L67-L84) is fixed by the flat density in a lawful representation. The [tree-ball bound](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SectorNext/VACUUM_NORMALIZATION/Thermal.lean#L64-L91) bounds the stripped integral from below. These passages give no matching small two-box remainder. The two-dimensional preliminary mixing proof uses transverse currents and conditional ferromagnetic systems (§§3.2, 3.11 of the O(4) paper). The four-dimensional Wilson model still needs a neutral response estimate with weakened layers.

## 5. A sharper uniform bound at the seams

Here is a further application of OpenAI's [pivot integration](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SectorNext/VACUUM_NORMALIZATION/Depletion.lean#L95-L124). Instead of disjoint pivots in alternate layers one can integrate a triangular system of plaquettes. This sharpens the obstruction, without assuming continuum flatness.

Let $V=M^4$, $r=3V+1$ and $b=\dim G$. Set a spanning tree to identity. The other $r$ links retain product Haar reference, by recursive vertex changes along the tree and left and right Haar invariance. There is a list of $r-4$ plaquettes in which each successively introduces one new free link appearing once, all other links already known. Start with four free variables regarded as known. To see this in dimension $j$, use the tree of all nonwrapping vertical edges together with a tree on the base layer. In dimension one keep the wrap link. Inductively generate the horizontal links on the base with $j-1$ initial variables. Generate the horizontal links at successive levels by vertical plaquettes, then the vertical wrap links along the base tree starting from one designated wrap link. This uses exactly the stated $j$ initial variables. The torus relations on other plaquettes need not be solved.

Dropping all other nonnegative deficits, integrate in reverse order. Each pivot gives the same one-link integral, bounded by $C\beta^{-b/2}$ at coefficient $\beta/2$ by Haar volume. Conversely restrict all $r$ free links to small balls as in §1. Thus
$$
 Z_{\beta/2}\le(C\beta^{-b/2})^{r-4},\qquad
 Z_\beta\ge e^{-C'V}(c\beta^{-b/2})^r .
$$
Convexity of $\log Z$ gives $(\beta/2) E_\beta S\le\log Z_{\beta/2}-\log Z_\beta\le C''(V+\log\beta)$. Consequently the disconnection bound in §1 improves to $O((1+(\log\beta)/V)/\beta)$. On logarithmically running meshes even chains of $o(\beta)$ plaquettes force crossing with probability tending to one.
