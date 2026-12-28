# Restoring Wilson collars modulo changes of basis

**Jason Gray and Nick Etz**

OpenAI Codex assisted with proof development. This attacks the [signed integral (3)](Wilson-collars.md#3-the-remaining-comparison-is-supported-on-shrinking-slabs). The large-coupling estimate remains open.

## 1. A one-sided budget of two thirds

Take a connected group as in the [slab bound](Wilson-collars.md#1-a-nonabelian-slab-bound), $n=32d$, with $d$ even. Use the four homogeneous transverse rectangles preceding the successive axis doublings. Choose $k=\max(1,\lceil140\beta D_G^2\rceil)$, $J$ even, $w=Jk<d$. In the distinguished direction repeat **one** cell of length $d$. Use $\beta$ everywhere except on the interior spatial slices of the central $w$-step slab of that cell, where the coefficient is $u$. No other direction is modified in this experiment. Let
$$
 W(u)=\text{one-cell transfer},\qquad X=W/\|W\|_{\rm op},\qquad
 t(u)=\left(\sum_{i>0}x_i(u)^{32}\right)^{1/32}
$$
with decreasing eigenvalues $1=x_0>x_1\ge\cdots$ of $X$. The cell has the ordinary half spatial weights at its outer ends. Reflection about its middle gives $W=L^*L$ by splitting the central spatial weight equally. Strict kernel positivity gives a simple top eigenvalue. The path is smooth in Hilbert–Schmidt norm, including the Perron normalization, at every finite cutoff. At $u=\beta$ we have precisely $W=K^d$.

Allow any piecewise continuous bounded skew-adjoint generator $B(u)$ on the slice Hilbert space. For self-adjoint $Y$ write $Y_+$ for its positive spectral part. Use the Schatten norm $\|Y\|_{32}=(\operatorname{Tr}|Y|^{32})^{1/32}$. Define
$$
 v_B=\|(X'-[B,X])_+\|_{32}.
$$

**Theorem 1.** For any starting value $a_0\in[0,\beta]$,
$$
 t(\beta)\le t(a_0)+\int_{a_0}^\beta v_B\,du .                   \tag{1}
$$
If the right side is at most $2/3$ on each rectangle then the original four-collar integral (3) is less than $2^{-11}$, using the original reference of [Theorem 2](Wilson-collars.md#2-one-reference-for-all-four-directions). One need not estimate all the mixed orientations of weakened plaquettes.

**Proof.** Differentiate $t^{32}=\operatorname{Tr}X^{32}-1$. A commutator contributes zero by cyclicity and the Perron diagonal of $X'-[B,X]$ vanishes. With $P$ the Perron projection, the derivative is bounded above by
$$
 32\operatorname{Tr}((X^{31}-P)(X'-[B,X])_+)\le32 t^{31} v_B
$$
by Schatten Hölder. Regularize the root by adding a positive constant to $t^{32}$ if necessary. At full coupling the directional defect is exactly
$$
 2\log(1+t^{32})-\log(1+\sum_{i>0} x_i^{64})\le 2 t^{32}.
$$
Thus the signed restoration integral, which equals $\Delta(n)-\Delta_0(n)$ regardless of the intervening path, is at most
$$
 30(2/3)^{32}+15[-\log(1-2^{-16})]<0.000299<2^{-11}.
$$
Use the original $J$ of the four-collar reference there, independently of the choice in this note, requiring its width to be less than $n$. No recurrence on inhomogeneous boxes occurs.

**What actually contributes.** At any fixed $u$ the infimum of $v_B$ equals
$$
 \left(\sum_\lambda\operatorname{Tr}[(P_\lambda X'P_\lambda)_+^{32}]\right)^{1/32},       \tag{2}
$$
with the distinct spectral projections of $X$, including the kernel if present. Pinching is contractive for the positive-part norm by its dual formula as a supremum against positive Schatten $32/31$ unit-ball tests. This gives the lower bound. On any finite family of distinct eigenspaces put $P_\lambda B P_\mu=P_\lambda X' P_\mu/(\mu-\lambda)$ for distinct values, zero elsewhere. This bounded skew operator cancels the selected off-diagonal blocks. Exhausting the spectral values gives convergence of the residual in Hilbert–Schmidt norm by orthogonality of matrix blocks. The same dual formula gives continuity. No uniform bound on inverse level spacings is required for the pointwise statement. The infimum is upper semicontinuous as an infimum of continuous functions for fixed generators. One can use (2) directly in the differential inequality. In particular rotations at a boundary and negative changes of normalized eigenvalues have no cost in this upper bound. A large positive variation can still overprice a later reversal.

## 2. Uniform control of the initial positive variation

A bound on an endpoint need not control positive variation. Here the Wilson derivative structure gives that stronger estimate. Put $a_0=\min(\beta,1/(560k))$, $\delta=6A\,2^{-J}$ with $A$ transverse sites. For $\delta\le1/16$ throughout $[0,a_0]$ we have
$$
 t(u)\le 2\delta,\qquad
 \int_0^{a_0} v_{[P',P]}(u)\,du
       \le C(\delta+a_0 A w\sqrt{\delta}).                         \tag{3}
$$
In particular take $J$ the next even integer above $40\log_2 n$. For logarithmic running and fixed positive physical side, $w<d$ eventually, and the entire initial positive variation is $O(n^{-15}\log n)$ or smaller. This uses no limiting field estimates.

**Proof.** The cross-ratio bound (1) of the slab proof survives both exterior collars by integrating the two inequalities against the two independent pairs of outer kernels, interchanging upper dummy variables on the crossed side. Fix one row and column of $W$ and form the rank-one kernel $V(x,z)=W(x,z_*)W(x_*,z)/W(x_*,z_*)$. Pointwise $|W-V|\le\epsilon W$ with $\epsilon=\delta/(1-\delta)$. Best rank-one approximation therefore gives
$$
 \|X-P\|_2\le \epsilon\|X\|_2\le\epsilon/\sqrt{1-\epsilon^2}\le2\delta,
$$
where $\|\cdot\|_2$ denotes Hilbert–Schmidt norm. This proves the first bound and gives uniform spectral separation of the Perron projection.

The summed variable deficit lies between zero and $H=6Aw$. Hence $|W^{(j)}|\le H^j W$ pointwise for $j=1,2$. Dividing by $\|W\|_{\rm op}$ gives Hilbert–Schmidt bounds $2H^j$. The simple eigenvalue has first derivative bounded by $\|W'\|_{\rm op}$ and second derivative bounded in absolute value by $\|W''\|_{\rm op}+2\|W'\|_{\rm op}^2/\mathrm{gap}(W)$, by differentiating its unit eigenvector equation on the orthogonal complement. Thus $\|X^{(j)}\|_2\le C H^j$. The same bounds hold for $P^{(j)}$ by differentiating the contour integral of the resolvent on the circle of radius $1/2$ about one, whose operator norm is uniformly bounded there.

Write $E=X-P$. Taylor's formula in either available direction over distance $h=\min(a_0/2,\sqrt\delta/H)$ gives $\|E'\|_2\le4\delta/h+CH^2 h$ for positive $a_0$. Since $[[P',P],P]=P'$, the residual for $B=[P',P]$ is $E'-[B,E]$, with the commutator bounded by $CH\delta$ in Hilbert–Schmidt norm. This controls its positive Schatten norm and proves (3). A zero-length interval is immediate.

## 3. The unsolved estimate

With the choice of $J$ in §2 and logarithmic running at fixed positive physical side, (3) eventually gives $t(a_0)<2/3-0.66$. It now suffices that the integral of (2) from $a_0$ to $\beta$ be at most $0.66$ on each rectangle for one even-cell scale $4\le32d\le R/a$ at the inherited coupling and in the [required mesh and volume order](Wilson-interfaces.md#3-one-small-defect-suffices-in-four-dimensions). The pointwise calculation is at fixed cutoff. The constants on the initial interval are uniform. Beyond it the resolvent argument has no established uniform separation and the raw score estimate pays $Aw$. A possible direct test there is to construct skew operators on the cell boundaries and bound only the positive part of the remaining derivative. The three-state example of the collar proof warns that a true second phase can grow even after all eigenvector motion has been removed.

## 4. A square-root bound up to the full Wilson coefficient

There is also control from the strong end. The useful estimate is on the entire normalized operator derivative, before minimizing over rotations. Let $A$ be the transverse site count, $m=w-1$, $V=Am$, and put
$$
 f(u)=\tfrac1{32}\log\operatorname{Tr}W(u)^{32},\qquad
 Y=e^{-f} W .
$$
All derivatives below are at fixed mesh with the crossing coefficient fixed at $\beta$. For $\beta\ge1$, $\log\beta\le nA$, and any measurable $E\subset[3\beta/4,\beta]$,
$$
 \int_E\|Y'\|_{32}\,du\le C_G\sqrt{V|E|/\beta}.                  \tag{4}
$$
On the portion where $t\le1$, this bounds the integral of (2) as well, with an absolute extra factor. In particular **any** exceptional set of total width $o(\beta/V)$ in the strong range has negligible cost before the first budget crossing. On the full strong interval the estimate costs order $\sqrt V$. It still grows with the mesh.

**One cell from the full pressure.** Let $H_i$ be the affected deficit in cell $i$ of the repeated 32-cell path. At parameter $u$, $-f'(u)=\mathbb E H_i$. For any real $z$ with $u+z\ge0$, Schatten Hölder gives
$$
 \mathbb E\exp[-z(H_1-\mathbb E H_1)]
 =e^{-z f'(u)}\frac{\operatorname{Tr}W(u+z)W(u)^{31}}{\operatorname{Tr}W(u)^{32}}
 \le\exp[f(u+z)-f(u)-zf'(u)] .
$$
This step allows one cell to move even though the pressure on the right changes all 32 cells. Also
$$
 \|Y'\|_{32}^{32}=\mathbb E\prod_{i=1}^{32}(H_i-\mathbb E H_i)
 \le \mathbb E|H_1-\mathbb E H_1|^{32}.
$$
Indeed $Y'$ is self-adjoint and the trace of its 32nd power glues one centered derivative in each cell. The inequality uses ordinary Hölder. In particular an estimate on the centered score retains the scalar cancellation.

**Curvature without a uniform susceptibility assumption.** For a convex $f$ on an interval $I$ let $K=\int_I f''$, and $M$ be the uncentered interval maximal function of $f''\mathbf1_I$. For $u$ at distance at least $b$ from the boundary, the exponent above is at most $z^2 M(u)$ for $|z|\le b$. With $s=\min(b,1/\sqrt{M(u)})$, both exponential moments at $\pm s$ are at most $e$. Thus
$$
 \|Y'\|_{32}\le (2e\,32!)^{1/32}\left(\sqrt{M(u)}+b^{-1}\right).
$$
The weak maximal estimate $|\{M>h\}|\le 3K/h$ follows by selecting disjoint intervals of average greater than $h$ whose triples cover a finite cover of any compact subset of the level set (longest first). Integration of $\min(|E|,3K/y^2)$ over $y>0$ now gives
$$
 \int_E\|Y'\|_{32}\le C(\sqrt{K|E|}+|E|/b).                    \tag{5}
$$
In particular narrow susceptibility peaks need no separate pointwise bound.

**The Wilson input.** Take $I=[\beta/2,3\beta/2]$, $b=\beta/4$. Convexity and monotonicity give $K\le4[f(\beta/4)-f(\beta/2)]/\beta$. To bound the difference let $C$ denote the positive one-step temporal convolution including the gauge projection, $D_q$ multiplication by the spatial Boltzmann weight at coefficient $q$, and $U_q=C^{1/2}D_q C^{1/2}$. At a trace each spatial slice contributes one such factor by cyclicity. Generalized Schatten Hölder with exponent $n$ for each of the $n$ factors gives
$$
 f(\beta/4)-f(\beta/2)\le f(\beta/4)-f(\beta)
 \le \frac{m}{n}\log\frac{\operatorname{Tr}U_{\beta/4}^{n}}{\operatorname{Tr}U_{\beta}^{n}} .
$$
There are $32m$ changed slices. In the numerator reducing the temporal coefficient also to $\beta/4$ only increases the integral. The [triangular pivot estimate](Wilson-interfaces.md#5-a-sharper-uniform-bound-at-the-seams) bounds the resulting homogeneous log ratio by $C_G(nA+\log\beta)$, using the same tree on a rectangle (each axial recursion uses its own side). The proof there applies at fixed factor four by the same Haar-ball bound. For bounded $\beta$ the elementary volume bound suffices. Thus $K\le C_G V/\beta$. Equation (5) proves (4).

**Returning to the requested variation.** Write $s_0=\|Y\|_{\rm op}=(1+t^{32})^{-1/32}$. Then $|s_0'|\le\|Y'\|_{32}$ and $X=Y/s_0$, so $\|X'\|_{32}\le(s_0^{-1}+s_0^{-2})\|Y'\|_{32}$. Until the first accumulated cost $0.66$ in (2), (1) and §2 give $t<1$ for sufficiently fine meshes. Thus (4) controls the original positive variation on that stopped interval. In particular if the preceding cost stays a fixed amount below budget, restoring the final $o(\beta/V)$ cannot exhaust the budget. No assertion about the unstopped $t$ is necessary.

On the entire range $[0,\beta]$ one can use (5) with $I=[-1,\beta+1]$, $b=1$, $K\le6V$, since bounded real spatial potentials still give a positive reflected cell. This yields $C(\sqrt{\beta V}+\beta)$, for the integral of $\|Y'\|_{32}$. The conversion to (2) still uses the stopping condition. The outstanding loss is collective fluctuation of many spatial plaquettes. Bounding a single local variance and summing absolute values would miss even the square-root saving.

## 5. Two opposite collars control the positive speed

There is a direct estimate of (2) by an ordinary connected correlation, with no same-collar variance. Keep the transverse rectangle of §1 but repeat its cell **twice**. Let $H_1,H_2$ be the sums of spatial deficits in the two weakened regions. Their supports are separated on both sides by full material of length at least $d-w$. Write
$$
 C(u)=\operatorname{Cov}_{2d,u}(H_1,H_2),\qquad
 \ell(b)=\int_{a_0}^b\sqrt{C(u)}\,du .
$$
Let $v$ be (2) and $q=\|X(a_0)-P(a_0)\|_2$. As long as $\arctan q+\ell(b)<\pi/2$,
$$
 \int_{a_0}^b v(u)\,du
 \le \tan(\arctan q+\ell(b))-q .                                 \tag{6}
$$
In particular $\ell(\beta)\le0.58$ suffices for the requested $0.66$ on all sufficiently fine meshes with §2's choice of $J$. Indeed $q\le2\delta\to0$ and $\tan(0.58)<0.656$. The shorter torus occurs only in an inequality of finite matrices or compact kernels. It requires no continuum construction on a modified rectangle.

**Proof.** Normalize $D=W/\|W\|_2$. Glue two differentiated cells and use reflection. With $m=\mathbb E H_1$ this gives
$$
 C(u)=\frac{\operatorname{Tr}(W'+mW)^2}{\operatorname{Tr}W^2}
     =\|D'\|_2^2\ge0 .
$$
Equivalently, given the two joining slices, the two interiors are independent and exchanged by reflection. Thus $C$ is exactly the variance of the conditional mean of $H_1$. All fluctuations centered given the joining slices disappear. This is the independence step suggested by [Orders, Theorem 3](../../intrinsic-eidetic-renormalization/Orders.md#4-loss-of-the-obstruction-in-the-field-limit). Its pixel independence and calibration estimates have no Wilson counterpart assumed here.

Put $R=X-P$, $r=\|R\|_2$, $s=(1+r^2)^{-1/2}$, so $D=s(P+R)$. Pinch at the spectral projections of $X$ and denote the pinched $X'$ by $U$. Its Perron entry vanishes. Orthogonal projection in Hilbert–Schmidt space gives
$$
 C\ge\|sU+s'X\|_2^2
   =s^2\|U\|_2^2-s^4\langle R,U\rangle^2
   \ge s^4\|U\|_2^2 .
$$
Here $\langle R,U\rangle=\langle X,X'\rangle$ and $s'=-s^3\langle X,X'\rangle$. Also $v\le\|U\|_2$ and $|r'|\le\|U\|_2$ almost everywhere by differentiating $r^2=\operatorname{Tr}X^2-1$ where positive and using local Lipschitz continuity on the zero set. Hence $\arctan r\le\arctan q+\ell$ and $v\le\sec^2(\arctan q+\ell)\ell'$. Integration proves (6).

**Remaining estimate.** The same proof works with $C$ replaced by the squared Hilbert–Schmidt norm of the pinched $D'$, discarding rotations. The unpinched version permits direct measurement by two separated local sums. It can be stronger than necessary because it charges rotations and uses a shorter period. Bounding the integral uniformly by $0.58$ remains open. In particular no estimate of individual plaquette variances supplies the decay across $d-w$ needed here.
