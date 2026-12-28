# How many Wilson destinations must survive a weighted bin count?

**Jason Gray and Nick Etz**

OpenAI Codex assisted with the proof, source tracing and independent review. Work on the actual homogeneous Wilson tori with the funded [continuum construction][funded], [character certificate][selection] and [all-character reconstruction][every] used in [Wilson polynomial](Wilson-polynomial.md). Keep the original coupling, period, extraction and transfer normalization.

## 1. A polynomial upper bound on any positive fraction suffices

Take $0<u<v<\infty$. Use physical energies $E_i$, Perron-normalized transfer $T$, mesh $a$, physical side $L$, site period $M=L/a$, $Z=\sum_i e^{-LE_i}$ and $\pi_i=e^{-LE_i}/Z$. For the [bins of Wilson count §1](Wilson-count.md#1-count-the-destination-states-once-per-source-bin) let
$$
 R=Z^{-1}\sum_B e^{-L b_B}d(B+[u,v]),\qquad
 \eta=\sum_{i\ \mathrm{discarded}}\pi_i .
$$
Use any disjoint bounded source intervals $B$ with retained rows, $b_B=\inf B$. Retain arbitrary rows in each. The count $d$ includes all destination eigenvectors with multiplicities, once per bin irrespective of the number of sources. Let $m_\xi$ be the infimum of the positive spectrum of the physical Hamiltonian in character $\xi$, with empty infimum $+\infty$. Use the character measure $\nu$ of the same reconstruction.

**Theorem.** For each fixed $n\ge1$ and $0<\gamma<3$,
$$
          R=o(L^{\gamma n})\quad\Longrightarrow\quad
          \liminf\eta\ \ge\ \nu\{m_\xi<v/n\}.                     \tag{1}
$$
Use the mesh limit first, then the prescribed period limit. The premise means $\lim_{L\to\infty}\limsup_{a\downarrow0}R/L^{\gamma n}=0$ and the conclusion uses consecutive lower limits in that order. Compatible subsequences suffice throughout.

Thus a polynomial upper bound retaining probability at least $\epsilon>0$ forces at least that fraction of gapped characters. Conversely, under gaplessness almost everywhere, for every fixed power $p$ and fixed retained fraction the lower limit of $R/L^p$ is infinite. Indeed any bounded subsequence would meet the premise for large enough $n$. This includes the case of an upper bound on a compatible sequence of inner lower limits by choosing the minimizing subsequences first. The actual upper estimate is open.

The new uniform bound is (3) on the Schatten fourth moment of a whole stack of preparations. The [finite matrix obstruction](Wilson-polynomial.md#6-the-source-multiplicity-in-the-binned-count) lacks a property of the Wilson insertions. For two equal-time layers the terms at different spatial positions are smooth and even after averaging through the exchange of the two times. Convexity of the **entire** fourth moment transfers this to a bound at fixed separation using only coincidences. At a coincidence we move the repeated points slightly inward, split them off as short operators and use the lower-arity estimate. Time differences on every nonempty subset of centers ensure the remaining tuple always has the derivatives needed in the induction.

## 2. Prices at a fixed small physical separation

Write $K^x=T^{x/a}$ with $T$ the actual Perron-normalized transfer. A point insertion with a fixed list of lattice time derivatives has width $O(a)$ with a chosen center. Notation $K^x F K^y$ for a centered insertion subtracts its two half widths from the indicated powers. Between two insertions do this at both ends. All uses have room. Real endpoints can be rounded, and positive fractional powers through free gaps are allowed. All bounds below may first use a fixed $L$, then pass through the mesh before taking $L$ large.

We need these consequences of the funded estimates. Use a fixed finite list of calibrated point labels of degrees at most $\Delta$. Each can be taken invariant under reflection in its own time slice followed by complex conjugation, by splitting into real and imaginary parts for this antilinear involution. Equivalently perform the splitting on the calibrated stencil and its reflected conjugate. The templates and their time differences have bounded lattice radii for fixed difference orders.

* For $p$ such points with a fixed total of $r$ time differences in physical units, the absolute expectation at separation at least $b$, with $0<b<1$, is at most $C_{p,r} b^{-2((\Delta+1)p+r)}$ for all sufficiently fine meshes depending on $b$. The bound is uniform in period. It applies to arbitrary fixed orders, including the corresponding derivatives after the mesh limit.
* For $F$ one such point with $r$ time differences and $s=a_k$ a sufficiently small fixed schedule side,
$$
      Z^{-1/q}\|K^{s/2}F K^{s/2}\|_q\le C_r s^{-2(\Delta+1+r)},
      \qquad q=L/s .                                                \tag{2}
$$
Use centered differences, or any fixed sum of translates of ordinary forward differences.

Here is the quantitative detail. In [Run.financed][run], the projected coefficient after $r$ hops has degree at most $\Delta+r$. In [the proof of improved][money] its norm is bounded by a fixed constant, and the two residual root costs are each at most one eventually at each fixed sufficiently fine schedule level. [Funded.primaries][rent] prices the bounded component at $A a_k^{-(\Delta+1+r)}$. Thus the same root price plus two works for the literal difference. In [cohort and staff][cohort] choose a tile side below $b$ and a finer centered side below that side divided by $12p$. For small $b$ both can be chosen $\ge b^2$ by the [schedule ratio bound](Wilson-contacts.md#1-a-bound-valid-at-all-separations), $\log(a_i/a_{i+1})=o(\log(1/a_{i+1}))$. This gives the first assertion. For (2) glue the even number $q$ of copies. The centers are $s$ apart on a single time line, so all are at the same offset in their respective tiles of side $s$. A common offset gives margin at least $s/4$. Apply staff with a centered side between $s^2$ and $s/24$, then the occupied tile inequality, exactly as in [Wilson sectors (2)](Wilson-sectors.md#1-the-price-of-conditioning), now for the calibrated derivative. Reflected or translated copies obey the same root bounds. No constant for arity $q$ is used. Single mesh translations of a forward difference fit the margin and one may sum the Schatten norms.

By [the fixed-period limit on separated patches](Wilson-stress.md#51-actual-cutoff-values-including-spatial-ties), convergence at fixed period extends to all these differences. On each compact separated patch uniform bounds of every order give equicontinuity of each order by the next difference and telescoping. Every subsequential limit is identified by discrete summation by parts against smooth tests using convergence of the undifferentiated kernel. This gives ordinary smooth derivatives, also at ties. In particular a simultaneous time derivative on a subset may be discretized either by a simultaneous centered difference or the sum of individual differences, with identical mesh limits in separated arrays. This observation also permits (6) of Wilson polynomial for arrays of these derivatives, by approximating them by fixed physical differences with uniform next-order error.

## 3. The fourth moment and a convexity lemma

Choose $m\le n$ of the ordered cubes of [Wilson polynomial §3](Wilson-polynomial.md#3-preparations-and-a-dyadic-subdivision-at-the-original-period), with independent uniform integer positions $y_j$ in the cubes. For each center choose a fixed nonempty product $J_j$ of the above labels at distinct spatial offsets of length less than $1/8$ from it, all at common time $t_j$. Round the offsets consistently for that template. Use one template at each center, possibly different. Let $P$ be a fixed real polynomial and
$$
 D_m(X)=\prod_{\varnothing\ne I\subseteq[1,m]}\Big(\sum_{j\in I}X_j\Big)^h,
 \qquad
 B_y= P(\partial)D_m(\partial)\prod_{j=1}^m J_j(t_j,y_j)\big|_{t=0}.
$$
Here $h$ is a fixed positive integer chosen below. One uses actual centered lattice differences in the insertions. The integral positions are exact in physical units. A tuple occupies one nearly instantaneous slot. Write $[A_y]_y$ for vertical stacking with entries multiplied by square roots of their sampling probabilities. Define
$$
 X_m(t)=[K^{L/4-t/2} B_y K^{t/2}]_y,\qquad
 g_m(t)=Z^{-1}\|X_m(t)\|_4^4 ,\qquad 0<t<L/2.
$$
We will show, in mesh upper limit for all large $L$, that
$$
              g_m(t)\le C L^{-\gamma m}
       \quad(L^{-\kappa_m}\le t\le D),\qquad
              D=L^d,\quad d=(3-\gamma)/8.                          \tag{3}
$$
Here $4hd>3n$ and $\kappa_m>0$ can depend on the fixed data including $P$. For zero sites use $g_0=1$. Prove this for every monomial $P$ and use the Schatten triangle inequality to add them. Thus each $B$ has a definite reflection sign. The same induction allows different monomials at lower arities. Use the [funded divisibility][four] $4\mid M$ throughout.

On the mesh the definition is valid away from $O(a)$ endpoint layers. The function is convex by three-lines, since imaginary translations of $t$ multiply the stack by unitaries on left and right on the positive transfer space. At grid $t$ its trace is an average over $y,z$ of the four slots
$$
 B_y(-t/2),\quad B_z^*(t/2),\quad
 B_z(L/2-t/2),\quad B_y^*(L/2+t/2).                                \tag{4}
$$
After common translation these are integer placements. Every pair term is nonnegative by the squared Hilbert–Schmidt norm of its block in $X_m X_m^*$. At grid arguments tending to any fixed interior $t$ the mesh limit is the corresponding smooth Euclidean expression. Convexity passes by grid approximation, or use local boundedness from neighboring grid values and convexity for equicontinuity on interior subintervals. The function at $D$ satisfies $g_m(D)\le C D^{-4h}$. Indeed omit the derivative on the full set and move the entire tuple by complex displacement $z$, changing the two exterior powers oppositely. Use real endpoints near $\pm D/8$ on the grid. The stack with just this derivative omitted has normalized Schatten four norm bounded on both boundary lines, by unitarity and the separated estimates in (4). The entire strip has spare positive powers. For this estimate realize the full-set difference by shifting the entire tuple at each step, as permitted by §2. Three-lines, the Cauchy derivative estimate and the integral formula for the $h$ centered differences of mesh step $a$ give the assertion. This works at nearby grid arguments, including either rounding of $D$.

Call $g$ the mesh limit. Write $g=f+c$ at small positive $t$ where $f$ in (4) is the contribution from $y_j\ne z_j$ for **every** $j$. This extends to a smooth even function on $[-1/4,1/4]$ with each fixed derivative bounded independently of $L$. Indeed the two nearest slots always have spatial separation bounded below by a fixed positive constant between any two distinct points in the close pair of slots, including points within one template. Opposite slots remain far apart in time. Reversing the sign of $t$ exchanges $y,z$ and the reflection signs cancel. The smoothness is that of the *Euclidean* kernel through the ordering change.

Here is the useful convexity observation. For each integer $r\ge1$ there are finitely many constants $a_j\ge 2$ such that for any small $\delta>0$ with $2a_j\delta\le1/4$,
$$
    \max_{\delta\le t\le D}g(t)\le
       C_r\left[g(D)+\frac D\delta
       \left(\delta^{2r+2}+\max_{b\in\mathcal B}|c(b\delta)|\right)\right],
    \quad\mathcal B=\{1,2,a_j,2a_j:1\le j\le r\}.                 \tag{5}
$$
Assume $D\ge1$ and $g\ge0$ convex. Let $S(x)=(g(x)-g(2x))/x$ and $S_f$ similarly. For $a_j=Aj$, polynomial interpolation on $j^2$ gives
$$
 S_f(\delta)=\sum_{j=1}^r w_j S_f(a_j\delta)+O_r(\delta^{2r+1}),
 \qquad w_j=\ell_j(A^{-2})/(Aj)
$$
where $\ell_j$ are the Lagrange basis polynomials at $1^2,\dots,r^2$. This is Taylor's formula since $S_f(x)$ through degree $2r$ is $x$ times a polynomial of degree $r-1$ in $x^2$. Fix $A$ large so $\sum|w_j|\le1/2$. Convexity gives $-2g(D)/D\le S(a_j\delta)\le S(\delta)$. Replacing $f$ by $g$ and absorbing half of $S(\delta)_+$ bounds that positive part by $O_r(g(D)/D+\delta^{2r+1}+\max|c|/\delta)$. Use $g(\delta)\le g(D)+D S(\delta)_+$ and convexity to conclude. Arbitrarily high powers in this estimate are important because $\kappa_m$ may be tiny.

## 4. Splitting off the coincidences

Assume (3) at all smaller arities, and put $\delta=L^{-\kappa_m}$. At $t=b\delta$ for any fixed $b\ge1$ we claim
$$
       0\le c(t)\le C_b\,\delta^{-A_0}
                   \sum_{k=1}^m L^{-3k-\gamma(m-k)} + O(L^{-4n}).  \tag{6}
$$
The exponent $A_0$ is fixed by the polynomial insertions, independent of $\kappa_m$ and of $b$. We require only that $\kappa_m$ be sufficiently small.

Sum over nonempty subsets $S$ of size $k$ on which the positions coincide. Drop the requirement that all *other* positions differ by nonnegativity of the original pair contributions in (4). For this bound one can overcount by summing all nonempty $S$. The probability of these $k$ coincidences is $O(L^{-3k})$. Given the common positions, their conditional contribution is the fourth moment for the stack indexed by all the remaining positions. Expand the polynomial in the variables of $S$ and use the Schatten triangle inequality on this stack before taking the fourth powers. Expand common-time differentiations within the coinciding templates by the product rule. Each summand has one fixed single-point derivative (possibly order zero) at each point of those templates and a remaining tuple $B'$ of the form in §3. Indeed all factors of $D_m$ entirely outside $S$ were untouched. We give estimates uniform in the common positions. These operations on derivatives inside separated arrays can equally be made in the mesh limit as in §2.

We must factor a co-timed insertion without inserting an unjustified product of its equal-time transfer operators. Order the $k'$ individual points of the $k$ common templates and move them by $x,2x,\ldots,k'x$ toward the short right buffer in each unreflected stack entry. In its reflected adjoint this moves the copies in the opposite direction. Denote the resulting conditional fourth moment by $G(x)$. Choose a schedule side $s$ with
$$
                     \delta^5\le s\le\delta^4 .
$$
Such a side exists for large $L$ by the schedule ratio bound. We estimate $G(0)$ by polynomial extrapolation from $G(s),\dots,G(js)$ for a fixed integer $j$ as large as needed. Throughout $0\le x\le js$ the minimum separation of the actual points in the four-slot expression is at least $\delta/2$ for large $L$. Within a single slot different centers are in disjoint cubes and the offsets inside each template have fixed positive minimum separation. By §2 the $j$th derivative of $G$ costs $O_j(\delta^{-A_1-2j})$ with $A_1$ depending only on the insertions. The extrapolation error is $O_j(\delta^{2j-A_1})$. Choose $j$ after $\kappa_m$ so this is $O(L^{-4n})$.

At $x=ls$, $1\le l\le j$, split off each common insertion $F$ as the operator $K^{s/2}F K^{s/2}$ of width $s$. These factors act on the right of the stack. Between them and at the end insert the remaining nonnegative free powers. Start with the shorter stack
$$
       Y=[K^{L/4-t/2} B' K^{s/2}] .
$$
Thus its assigned width is $w=L/4-(t-s)/2$. These factors multiply exactly to the displaced stack, since the first center follows $B'$ by at least $s$ and $k'x+s/2<t/2$. All widths add to $L/4$. Hölder with reciprocal exponents equal to assigned widths divided by $L$ (and normalization $Z^{-1/p}$ for each Schatten $p$) gives
$$
                 G(x)\le C\delta^{-A_0}
             \big(Z^{-1/p}\|Y\|_p\big)^4,\qquad 1/p=w/L,           \tag{7}
$$
by (2), with $A_0$ independent of $j$. Free powers have normalized norm one. This is an inequality before taking mesh limits, with grid approximations to $t$, and the same conclusion in upper limit. All exponents can be fractional. A half step on each side of a short operator presents no difficulty since the doubled free gaps in its even Schatten power are integers.

For the norm of $Y$ interpolate the width between $L/4$ and $L/8$ keeping the right buffer fixed at $s/2$. At $L/4$ its normalized fourth power is $O(L^{-\gamma(m-k)})$ by (3) at $s$. Choose $5\kappa_m$ smaller than all positive lower-arity exponents required by these finitely many expansions. At $L/8$ the normalized eighth norm is bounded by a fixed power of $s^{-1}$ by the eight separated copies and §2. For nonintegral cuts one can use [dyadic rounding](Wilson-polynomial.md#3-preparations-and-a-dyadic-subdivision-at-the-original-period), or note that twice each free padding is integral here when $4\mid M$. The interpolation is ordinary Schatten three-lines applied to the analytic left heat power times the fixed stack with the right buffer. Imaginary powers act componentwise on its left, and $1/p$ interpolates linearly. The weight at $L/8$ is $4(t-s)/L$, so this loses just a bounded factor, indeed $\exp(O((t/L)\log L))$. With no sites left the assertion holds directly by free heat powers. This proves (7) with final bound $C\delta^{-A_0}L^{-\gamma(m-k)}$. Extrapolating and summing gives (6).

Choose $\kappa_m>0$ also so small that $d+(A_0+1)\kappa_m<3-\gamma$. Then choose $r$ sufficiently large in (5) that $(2r+1)\kappa_m>d+3n$. The estimate at $D$, (5) and (6) prove (3). All Taylor and interpolation orders are fixed before the mesh limits. In particular at every fixed $L$ the mesh limit of the finite stack is taken before applying (5). No simultaneous estimate on kernels at physical separation tending to zero with the mesh is used.

## 5. Detection on one time slice

In each character the linear span of the templates in §3 placed at time one, together with the vacuum, is dense. All degrees and finite arities are allowed in this assertion. There is a **common countable list**, using rational offsets and bases in each degree, split for the reflection involution as above.

Here is the detail at equal times. A separated Euclidean array is real analytic in all its coordinates locally. Rotate once so all the projected times are distinct. This is possible since there are only finitely many differences. The [selection certificate][selection] gives Euclidean covariance in the character, with fixed linear changes in the labels. In the rotated neighborhood the strictly ordered analytic continuation follows from [the contour][contour] and the spectral condition, exactly as in [the open ball argument](Wilson-bridge-gap.md#one-fixed-open-region-suffices). This also applies to a reflected array paired with a positive-time array, since all points of the combined list are distinct near equal positive times within each half.

Fix distinct offsets and vary the positive times independently along a line from the common time one. The resulting vector is norm real analytic by the two-variable Gram argument in that same proof. Each Taylor coefficient is in the span of equal-time words at those offsets. Indeed [the derivative labels][diff] in this very character represent every single coordinate derivative, using permutation symmetry, and can be iterated. Taking pairings with arbitrary positive-time words proves the vector identity, since their reflections lie in the opposite open half. Orthogonality to the templates therefore implies orthogonality along the entire line as long as the times stay positive. By continuity this gives all ordered words in a small open ball about time one, so the open ball result proves density. Continuity at distinct points also permits the countable restriction.

Let $\rho_{\xi,l}$ be the energy measure of the vector for template $l$ at time one, including any vacuum atom. Its Laplace transform at time $t\ge0$ is the corresponding reflected pair value with centers $2+t$ apart. In particular $\int e^E\,d\rho_{\xi,l}$ is bounded uniformly in $\xi$ for each fixed $l$, by moving each template to time $1/2$, using the heat semigroup and compactness of [the character resolution][resolution]. For $m_\xi<v/n$ some $\rho_{\xi,l}$ charges $(u/n,v/n)$. Indeed by positive-energy Poincaré covariance a joint spectral point with energy in $(0,v/n)$ can be boosted into that interval. Use density and the fact that the vacuum has no weight there. The reverse implication follows from the definition of $m_\xi$.

## 6. Spectral weight on retained sources

Take $m=n$ and a fixed polynomial $P$. Pad $B_y$ symmetrically to physical width $2$, writing $A_y$ for the resulting insertion and $s_*=2/a$ for its width in steps. The balanced fourth moment in [Wilson count (1)](Wilson-count.md#1-count-the-destination-states-once-per-source-bin) is $g_n(2)$. In fact $K^{(L-8)/4} A_y=K^{L/4-1} B_y K^1$. The trace in that inequality, with $r=(M-4s_*)/2$ and weights absorbed into the stack, is the trace of $(X_n(2)X_n(2)^*)^2$ divided by $Z$. Thus the averaged thermal mass of transitions in $[u,v]$ from retained rows is at most
$$
                        \sqrt{R g_n(2)}=o(1).                      \tag{8}
$$
This holds separately for each fixed choice of templates and $n$ distinct ordered cubes, hence also after summing over any fixed finite list of templates and averaging over choices from $N\ge n$ fixed cubes.

Use the joint character law $\Gamma_N$ and common marginal $\nu$ of [Wilson polynomial §4](Wilson-polynomial.md#4-which-phases-can-occupy-distant-cubes). These are obtained along joint cluster points, with no assumption of independence. For a chosen tuple of indices and templates $l_i$ the limiting averaged transition measure is the sum-energy pushforward of
$$
         |P(E)D_n(E)|^2\,\prod_{i=1}^n d\rho_{\xi_i,l_i}(E_i)       \tag{9}
$$
averaged over the corresponding characters. Absorb the common derivative sign in the coefficients of $P$. To see (9), take nonnegative integer moments in the variable $\exp[-(E_{\rm dest}-E_{\rm source})]$. Each center contributes one pair of templates with an extra heat gap equal to the moment order. Take the time derivatives by first using fixed physical differences and applying the joint character law, then shrinking those differences. The error on the Wilson side is uniform by §2. On the character side only the common time of each of the two templates moves. Their Laplace representation with the spare positive buffer and the exponential moment above give uniform convergence of the differentiated pairs over characters. The reflected insertion contributes the conjugate polynomial. The same calculation with no extra gap gives the mass of each adjacent pair. As in [Wilson polynomial §5](Wilson-polynomial.md#5-a-row-estimate-without-a-phase-concentration-hypothesis), one higher moment controls each tail and the limiting moments determine a measure on $[0,1]$ in the exponential variable. This proves weak convergence there, with no loss at zero.

**Filtering without adding time slots.** Fix an initial segment of the countable list, with $\rho_\xi$ denoting the sum of its measures. Use all choices independently at the $n$ centers and sum the resulting masses. This replaces the individual measures in (9) by $\rho_{\xi_i}$. Choose a nonnegative continuous $\phi$ positive throughout $(u/n,v/n)$ and zero elsewhere, scaled so that $b(\xi)=\int\phi^2\,d\rho_\xi\le1$. Approximate $\prod_i\phi(E_i)/D_n(E)$, extended by zero near the coordinate faces, by real polynomials in the norm $\sup |f(E)|e^{-\sum E_i/4}$ on the positive orthant. For density, annihilation of all weighted polynomials by a finite signed measure implies the Laplace transform of the exponentially weighted measure is analytic near zero with all derivatives zero. On the connected tube of convergence it is identically zero, hence Fourier uniqueness gives the zero measure. Apply Hahn–Banach and the representation of the dual of $C_0$. Since $D_n$ is fixed and the one-factor exponential moments are uniform, this approximation makes the $L^2$ error in the amplitude of (9) arbitrarily small uniformly over all character tuples. It controls the total variation of the measures by Cauchy–Schwarz. The ideal measure has no leakage outside $(u,v)$ and total mass $\prod_i b(\xi_i)$.

Finally write $w_i$ for the relative total row weight averaged over the preparations on this regulator as in [Wilson polynomial §5](Wilson-polynomial.md#5-a-row-estimate-without-a-phase-concentration-hypothesis). Relation (8) and the leakage bound make $\sum_{i\text{ retained}}\pi_iw_i$ arbitrarily small in upper limit. For fixed even $p\ge 2$ apply the consecutive-slot Jensen inequality (8) there. On expanding, repeated cube indices cost $O_{p,n,P,\mathrm{list}}(1/N)$ by fixed time buffers. For all distinct indices insert (9) and replace its masses by the ideal ones with arbitrarily small error. Sampling with replacement instead also costs $O_{p,n}(1/N)$. Thus with $x=N^{-1}\sum_{j=1}^N b(\xi_j)$,
$$
 \limsup(1-\eta)\le \int (1-x^n)^p\,d\Gamma_N+
        O_{p,n,P,\mathrm{list}}(1/N)+\text{arbitrarily small errors}
$$
by $(1-w)^p\ge1-pw$ on $w\ge0$. For any $c\in(0,1)$ and $\epsilon\in(0,1)$, the integral is bounded by
$$
      \frac{\nu\{b<c\}}{1-\epsilon}
             +(1-(\epsilon c)^n)^p .
$$
Indeed if $x<\epsilon c$, more than a fraction $1-\epsilon$ of the indices have $b<c$, so use the marginals. Choose $p$ large, then the approximating polynomial, then $N$ large, all before taking limits. Let $\epsilon,c$ decrease to zero. This gives $\limsup(1-\eta)\le\nu\{b=0\}$ uniformly over the joint cluster points. As the initial segment increases, the sets $\{b=0\}$ decrease to $\{m_\xi\ge v/n\}$ by §5. This proves (1).

[Finite checks](checks/check_wilson_bins.py) replay the stack, collision and weighted count estimates and test the interpolation and volume exponents with exact fractions.

[run]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L24-L33
[money]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Moneys.lean#L65-L78
[rent]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L120-L128
[cohort]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L17-L66
[contour]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L50-L121
[diff]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L57-L68
[selection]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L148
[resolution]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L64-L116
[every]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L79
[funded]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L50-L66
[four]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L76
