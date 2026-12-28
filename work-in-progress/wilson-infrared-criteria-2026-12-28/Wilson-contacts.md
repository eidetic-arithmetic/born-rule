# Close plaquettes and a uniform interval of Wilson restoration

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proofs, source tracing and checks. We use the actual Wilson family and notation of [the response theorem](Wilson-response.md#1-the-uniform-estimate). A budget $D_N\ge1$ is subpower if $\log D_N=o(\log(1/a))$. Subpower budgets below are independent of the period index and can be enlarged a finite number of times. Dependence on a fixed finite collection of templates is allowed.

## 1. A bound valid at all separations

Let $r_m=a_m/a_N$ be the lattice side of a level $m$ tile at cutoff $N$, $0\le m\le N$. For a bounded gauge-invariant function supported inside a tile $B$, let $\rho_B$ denote the [reflected product root][root] on the tiling by translates of $B$. Thus one reflects the contents into every tile of this grid, conjugating on odd reflections, takes the absolute value of the normalized expectation and then takes the root of order the number of tiles. We use cuts between sites. Orienting $B$ back to the reference tile gives the same number by the copy formula. In all root estimates include both ends of every link in the indicated interiors.

**Moving-scale estimate.** Choose $m_0$ sufficiently large but fixed. There is a subpower budget $D_N$ such that for every $m_0\le m\le N$, every tile $B$ of side $r_m$, and every literal template $f$ as in the response theorem,
$$
 \rho_B(f_x-\mathbb E f_x)\le D_N r_m^{-4}                         \tag{1}
$$
if $x$ has margin at least $r_m/8$ to the faces of $B$ and the template fits. We use a numerical margin only for convenience.

**Proof.** We need the quantitative estimates *before* taking a fixed-level eventual bound in [prepared_rows][prepared]. Put $s_i=\log(1/a_i)$, $s=s_N$, and let $k=k(m)$ be the [least open level][open] for factor one. The same data as in [Wilson-response §2](Wilson-response.md#2-from-the-raw-plaquette-to-calibrated-coordinates) are used.

For clarity the additional factorial estimate $\mathrm{Mix.paidL}$ for that family is available too. Apply [Run.bought][run] exactly as in [ahead][ahead]. In [Unlatched][unlatched] the first conjunct is the same $\mathrm{Chateau}$ whose [reception][reception] includes this estimate. No new history or change of coupling is involved.

* With $w=a_m/a_k\ge1$, [Tabs.pay][open] gives $w^4 b_k=o(s_k)$ as $m\to\infty$. Here $b_k$ is the quantity called fiat, which is at least one and dominates the vacuum cost treasury eventually by [the schedule calculation][ratio] and [treasury_stage][treasury]. Thus $s_k-s_m=\log w=o(s_k)$ and $s_k/s_m\to1$. Also [Tabs.cheap][cheap] gives $\log(a_i/a_{i+1})=o(s_{i+1})$ since the cover size is at least one and the same $b_{i+1}$ occurs. In particular
$$
 \max_{i<N}\log(r_i/r_{i+1})=o(s),\qquad
 \max_{m_0\le m\le N}(s_{k(m)}-s_m)=o(s).                         \tag{2}
$$
For the second maximum first bound the difference by $\eta s_m$ on a sufficiently late tail, and then include the finitely many initial values.
* For $k<N$, [tent][tent] applied to any fixed basis vector and [coastwise][coast] give the centered-tile root bound $\exp(4s_m+o(s))$ for its degree-four primary. Here and below a centered tile refers to the anchor in the middle of the tile. Enlarge the budget for finitely many initial levels. In particular the threshold $N>k$ in tent is explicit. Its other inputs are the same room, bank and $\mathrm{Scrim}$ data with $\zeta=\mathrm{fly}$ as in [ahead][ahead].
* For $F=a^{-4} f$ the [preparation argument][prepared] uses [newPersist][persist] to get a subpower cost $E_N$ and then [pudding][pudding] to choose $v$. The [joint witness][prepared] satisfies $\|T^{-1}v\|_\infty\le 2 E_N$, where we take a common subpower upper envelope over $p$. That choice works **simultaneously** for all open pairs $m,k$ with $k<N$ and $m\ge m_0$. The root bound on $F-\mathcal O(v)$ at this level, with $\gamma=1/8$, is
$$
 E_N\exp\{w^4\operatorname{treasury}(k)+5\}
 \frac{4a_k^{-4}}{\zeta(4,k)}
 \exp\{-\gamma(s-s_k)\}.
$$
This is the displayed cost cider times the cutoff factor in pudding. See also [stakes][stakes], [alto][alto], [gamma][gamma]. By [the definition of fly][fly] and [fog][fog], $1/\zeta(4,k)$ is a fixed power of [the affine function of $s_k$][beta]. The last exponential is at most one. Thus the bound is $\exp(4s_m+o(s))$.

Use [the nonconstant coefficient estimate](Wilson-response.md#3-the-nonconstant-coefficients) on the same $v$. After dropping a scalar, $F$ is now bounded in the centered-tile root by $\exp(4s_m+o(s))$ by the [root triangle inequality][triangle]. Its expectation after dropping the scalar is bounded by this same quantity by the [one occupied tile inequality][plant]. Subtracting the actual expectation and multiplying by $a^4$ costs at most $2\exp(o(s)) r_m^{-4}$. This argument applies whenever both fixed stencils fit. When either stencil fails to fit in the centered tile, $r_m$ is bounded, so use the constant supremum bound on the centered raw template whenever it fits. When $k\ge N$, (2) gives $r_m\le\exp(o(s))$ and the same supremum bound suffices.

For the offset in (1), use the first finer level $l$ with $r_l\le r_m/24$. If none exists or a stencil fails to fit at that level, $r_m$ is subpower by (2) and we are done as before. Otherwise $r_l\mid r_m$, the margin is at least $3r_l$, and $r_m/r_l$ is subpower. [FullVolume.staff][staff] carries the centered bound to the offset in the actual tile with all reflections respected. This proves (1).

For example, if $n$ fixed translated templates have smallest mutual separation $R$ in lattice units, their centered product has expectation bounded in absolute value by
$$
 D_{N,n}\,(1+\min(R,a^{-1}))^{-4n}.                               \tag{3}
$$
Choose a tile side just below $\min(R,a_{m_0}/a)$ and a finer level of side less than $1/(10n)$ times that side. Both losses are subpower by (2). Unless the minimum is subpower, the fixed stencils fit at this finer level. As in [cohort][cohort] choose an offset with all anchors at margin three times the finer side, so the tiles are distinct, apply staff from that finer centered scale and then the occupied tile inequality. If either required side is too small, the supremum bound works. In particular for one spatial layer of lattice volume $A$ this gives variance at most $D_{N,2}(A+A^2 a^8)$ by summing distances in three dimensions. Higher moments of the sum need more than the minimum separation alone.

## 2. Nested reflection and exponential moments

**Theorem.** Take any deterministic sum
$$
 H=\sum_{i=1}^V c_i\,(f^{(i)}_{x_i}-\mathbb E f^{(i)}_{x_i}),
$$
with real templates from a fixed finite list, $c_i\in\mathbb R$, $|c_i|\le1$ and at most a fixed number of terms per anchor. There is a subpower budget $D_N$ such that on every actual period
$$
 \log\mathbb E e^{zH}\le D_N V(z^2+a^4 |z|),\qquad z\in\mathbb R.     \tag{4}
$$
Consequently, enlarging the budget if necessary,
$$
 \log\mathbb E e^{zH}\le D_N (V+a^8 V^2) z^2 .                     \tag{5}
$$
At fixed $L$ the second term is negligible even for full four-volume sums. Both assertions allow arbitrary occupied sites and coincident plaquettes. There is no separation assumption.

**Multiplication across scales.** If $B$ is divided into equal subtiles $b$ in an aligned finer tiling, then
$$
 \rho_B\Big(\prod_{b\subset B} F_b\Big)\le\prod_{b\subset B}\rho_b(F_b)
                                                                    \tag{6}
$$
for bounded gauge-invariant functions interior to their respective tiles. Indeed replicate the product across the full grid of $B$'s. All subtiles are carried to subtiles by those reflections. Apply the chessboard inequality on the finer grid. The finer root on every transported copy is the same as on its original, by transporting the entire finer grid by that symmetry of the Wilson law. In one coordinate this uses the reflection $x\mapsto r-1-x$ in tile coordinates of side $r$, which reverses the order of the smaller intervals and reflects each. The schedule sides are odd, so one may recenter the grid on the middle site of the transported subtile and apply [center_price][orient], including conjugation. Complex conjugation preserves the absolute root. Take the root of order the number of coarse tiles. We also use $\rho_B(1)=1$, the triangle inequality, and $\rho_B(F)\le\|F\|_\infty$.

**Grids used for the sum.** Start with $r_{m_0}$. Retain the next smaller schedule side as soon as the ratio to the last retained side is at least $e^{\sqrt{s}}$. Continue while the new side is at least $e^{\sqrt{s}}$, then stop. There are $J\le1+\sqrt s$ retained levels. By (2) their largest consecutive ratio $Q$ and smallest retained side $r_*$ are subpower. In fact the overshoot in taking a step is at most the largest single schedule ratio, and $r_*$ is at most that ratio times $e^{2\sqrt s}$. All retained sides divide the preceding side. They support the [link tilings][tiling] with even tile counts required for reflection.

Choose one common uniform lattice translation for the nested grids. Retain a site when it has margin at least one eighth of the tile side at **every** retained level. Its probability $\alpha$ is independent of location and $\alpha^{-1}$ is subpower. In one coordinate the residue modulo the smallest side lands in its middle half with probability at least $1/3$ for large $N$. Conditional on that residue, the next digit is uniform over as many choices as the integer side ratio. At least a third of these choices put the residue in the middle half of the next side, independently of the lower digits. Repeat in four coordinates to get $\alpha\ge 3^{-4J}$. All fixed stencils fit in their assigned tiles for large $N$.

If $H_g$ retains just the terms at these sites for translation $g$, then $H=\mathbb E_g H_g/\alpha$ pointwise. Use Jensen in $g$ to bound $\mathbb E e^{zH}$ by the grid average of $\mathbb E e^{(z/\alpha)H_g}$. This step is only for the scalar expectation.

**Summing the collisions.** Fix a grid and absorb the sign of $z$ into the coefficients. Use $t=|z|/\alpha$. Take a common subpower $P\to\infty$ dominating $J,Q^4,r_*^4,\alpha^{-1}$, the budget in (1) and all fixed bounds on the templates and their multiplicity. Constants written $C$ below are independent of $P$. The case $t=0$ is immediate. When $t>P^{-20}$ the trivial bound $|H_g|\le C V$ gives (4) with a subpower cost. Suppose $0<t\le P^{-20}$. Stop at the largest retained side $r\le t^{-1/4}$, which exists since $r_*^4\le P$.

In a tile $B$ at or below this stopping side let $n_B$ be the number of retained terms, $H_B$ their signed sum and $r_B$ the side. Then $n_B\le C r_B^4\le C/t$. By (1),
$$
 \rho_B(H_B)\le P n_B/r_B^4 .
$$
Number the levels upwards from $l=1$ at the smallest side. We claim
$$
 D_B:=\rho_B(e^{tH_B}-1-tH_B)\le l P^6 t^2 n_B .                  \tag{7}
$$
At the bottom use the ordinary supremum bound $C t^2 n_B^2 e^{C t n_B}$ and $n_B\le C P$. At a parent let $b$ denote the common child side. Expand the product of $1+tH_{B'}+(e^{tH_{B'}}-1-tH_{B'})$ over the children. The constant and all single linear terms are removed exactly. By (6),
$$
 D_B\le \sum_{B'}D_{B'}+\tfrac12 U^2 e^U,\qquad
 U=\sum_{B'}(t\rho_{B'}(H_{B'})+D_{B'})
 \le (Pt/b^4+P^7t^2)n_B.
$$
Here products with at least two nonconstant children are bounded by the exponential series. As $r_B^4/b^4\le P$, we have $U\le C(P^2t+P^7t)$ and
$$
 U^2\le C t^2 n_B(P^3+P^{14} t).
$$
These bounds prove (7) by induction for all sufficiently large $N$.

Apply the chessboard inequality directly over the tiles of the stopping side. Using $1+x\le e^x$,
$$
 \log\mathbb E e^{t H_g}
 \le\sum_{B}\left(t P n_B/r^4+D_B\right)
 \le V(tP/r^4+P^7t^2).
$$
If the stopping side is the largest retained one, $r^{-4}=a^4/a_{m_0}^4$. Otherwise $r^{-4}\le Q^4 t$. Substituting $t=|z|/\alpha$ proves (4). In particular no factor depending exponentially on the four-volume has been left outside the estimate.

**Removing the linear term for small $z$.** For $V>0$ put $z_0=(\sqrt{D_N V}+D_N Va^4)^{-1}$ with the budget in (4). It gives $\mathbb E e^{z_0|H|}\le 2e^2$. For $|z|\le z_0$, use $\mathbb E H=0$ and bound the absolute Taylor series from order two onward by $(z/z_0)^2 e^{z_0|H|}$. For $|z|\ge z_0$ the right side of (4) is at most $2(z/z_0)^2$. This gives (5), also immediate for $V=0$. For finitely many small cutoffs enlarge the budget in (4) using $|H|\le C V$ and then use the same argument for (5).

## 3. Consequence for a restoration interval

Use a symmetric collar repeated $r$ times around the **original torus**, for fixed even $r\mid M$. Denote by $H_i$ the raw deficit in one copy, with at most $V$ terms of bounded coefficients in each. Let $m$ be its thickness in slices, $m a=o(1)$, and assume that distinct copies have a fixed positive physical separation. Write
$$
 Y(u)=W(u)/(\operatorname{Tr}W(u)^r)^{1/r},\qquad
 B_N=\sqrt{D_N(V+a^8 V^2)}
$$
with a sufficiently large budget from (5). Then at every $u=\beta-z$ with $|z|\le B_N^{-1}$,
$$
 \|Y'(\beta-z)\|_r
 \le C_{\epsilon,r} mL^3 a^{1-\epsilon}+C_r |z| B_N^2.              \tag{8}
$$
An empty collar is trivial. All operators here use the symmetric transfer convention of [Wilson-flow §4](Wilson-flow.md#4-a-square-root-bound-up-to-the-full-wilson-coefficient). In particular $r=2$ controls the square root of the opposite covariance and $r=32$ controls the Schatten norm used for the positive variation whenever those subdivisions are available.

**Proof.** Denote the full-law centered $H_i$ by $G_i$. The tilted density is
$$
 \exp(z\textstyle\sum_i G_i)\big/\mathbb E\exp(z\textstyle\sum_i G_i).
$$
The denominator is at least one. By (5) its $L^2$ norm as a density is bounded by a constant depending on $r$ for $|z|\le B_N^{-1}$. The homogeneous exponential bound for each $G_i$ gives $\mathbb E |G_i|^k\le C_k B_N^k$ for each fixed $k$. Hence under the tilt the centered variables $J_i=H_i-\mathbb E_z H_i$ have moments of order $k$ bounded by $C_{k,r} B_N^k$ by Cauchy–Schwarz. For $f=(\log\operatorname{Tr}W^r)/r$ we get
$$
 f'(u)=-\mathbb E_z H_i,\qquad
 f''(u)=r^{-1}\operatorname{Var}_z(\textstyle\sum_i H_i)\le C_r B_N^2.
$$
In the cell integral for $Y''$ the extra factor is $J_i^2-f''(u)$. Glue $r$ copies and use self-adjointness and even parity. Ordinary Hölder gives
$$
 \|Y''(u)\|_r^r=\mathbb E_z\prod_{i=1}^r(J_i^2-f''(u))
 \le C_r B_N^{2r}.
$$
At $\beta$ glue the first derivatives instead. The separated theorem gives the first term of (8) as in [the 32-cell proof](Wilson-response.md#4-opposite-responses-and-the-actual-spectral-variation). Integration gives (8). For $r=2$ one also has exactly $\|Y'\|_2^2=\operatorname{Cov}_z(H_1,H_2)$.

For $r=32$ on any portion of this interval where the excited Perron-normalized norm is at most one, [the same conversion](Wilson-flow.md#4-a-square-root-bound-up-to-the-full-wilson-coefficient) bounds the pinched positive variation on the final width $b\le B_N^{-1}$ by
$$
 C_{\epsilon} mL^3 a^{1-\epsilon}b + C b^2 B_N^2 .                  \tag{9}
$$
With $L$ fixed and a logarithmically growing thickness as in restoration, any $b=a^\eta/\sqrt V$ with fixed $\eta>0$ has vanishing cost. This improves the sufficient width $o(\beta/V)$ for these original periods. One can also take $b=c/B_N$ with a small constant to spend a prescribed small positive amount of the budget. For $r=2$ the corresponding length bound follows without stopping.

**Limit of the argument.** The proof controls nonlinear changes up to a width set by the square root of the number of plaquettes, allowing subpower losses. Its second derivative estimate still includes scalar fluctuations coming from two insertions in one cell. For a larger window one needs their cancellation after normalizing, or control at another coupling. The rectangular tori and shorter periods needed by the full test are also different from the original torus for which the source estimates hold. The full $0.66$ bound and the gap remain open.

[root]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Tiling.lean#L218-L228
[prepared]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Paid.lean#L35-L51
[open]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Prior.lean#L61-L112
[run]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L33-L71
[ahead]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Forge.lean#L53-L70
[unlatched]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Unlatch.lean#L25-L36
[reception]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Almandine.lean#L24-L36
[ratio]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Prior.lean#L139-L176
[treasury]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Vac/Treasury.lean#L111-L121
[cheap]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Prior.lean#L15-L22
[tent]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Balloon.lean#L20-L29
[coast]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Baskets.lean#L36-L70
[persist]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Forward.lean#L14-L23
[pudding]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Biscuit.lean#L49-L56
[stakes]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Strudel.lean#L21-L24
[alto]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Cashew.lean#L54-L56
[gamma]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Estimate.lean#L68-L69
[fly]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Stove.lean#L36-L39
[fog]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Tender.lean#L11-L12
[beta]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L81
[triangle]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/EXTRACTION/Basis.lean#L27-L51
[plant]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Embedded.lean#L17-L34
[staff]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L17-L30
[cohort]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L38-L67
[tiling]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Packing.lean#L34-L43
[orient]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Placement.lean#L132-L160
