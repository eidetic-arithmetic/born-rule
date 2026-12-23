# Uniform energy projection and transverse confinement in BFSS

The [minimum-separation comparison](BFSS-Unequal-Separations.md) lifted prescribed center states. Here we go in the opposite direction. The input is **any** physical state in the charge domain, allowed to have large fast excitations and unbounded internal coordinates. We also give a global fourth-power bound in distance to commuting matrices.

## 1. Statement on a cluster tube

Use the [perpendicular slice and its unitary density](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) at fixed finite size and proper partition. Write $d=(\sum_p r_p^{-2})^{-1/2}$ for the smooth minimum of pair distances $r_p$, $b=c+Y$, and $z$ for the perpendicular fast coordinate. Let $\Psi$ have physical support inside
$$
d\ge D,\qquad |Y|+|z|<\epsilon d.
$$
Here $D$ is sufficiently large and $\epsilon$ sufficiently small depending only on the size. Write $\psi$ for the flat pullback, extended by zero in the fiber, $T_0=\chi$ for the normalized neutral kernel section of the [fast charge $E$](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes) at $b$, $P=T_0 T_0^*$ and $\eta=T_0^*\psi$. Denote by $\widehat Q\psi$ the pulled-back physical charge output for the same fixed unit spinor, and by $Q_s$ the slow charge including the full internal factors.

### Theorem 1. Uniform projection

The projection belongs to the slow physical charge domain, and
$$
\begin{split}
\|(1-P)\psi\|&\le C D^{-1/2}
           \big(\|Q_v\Psi\|+D^{-1}\|\Psi\|\big),\\
\|Q_s\eta-T_0^*\widehat Q\psi\|&\le C D^{-1}
           \big(\|\Psi\|+D^{-1/2}\|Q_v\Psi\|\big).
\end{split}
\tag{1}
$$
The largest pair distance is unrestricted. The estimates hold for compactly supported core tests in this tube and their graph limits, in particular for cutoffs with support a positive margin inside a slightly larger such tube. We may use the slightly larger tube when treating boundary support.

## 2. Coercivity despite large frequency ratios

First suppose $D\le d\le 2D$ and use compact base support. Use [the symmetric expression (3)–(4)](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge). Extend all the remainder coefficients $\mathcal V$ with a smooth cutoff in $|z|/d$ as there, now also cutting the bracket term, unchanged on the physical support under consideration. Enlarge the allowed tube by a fixed factor for these cutoffs. Write
$$
Q^{\rm ext}=E+Q_s^H+\mathcal V
$$
for this differential expression on the full neutral fast fibers with block equivariance. Only its action on regular tests is needed. In particular $\widehat Q\psi=Q^{\rm ext}\psi$ on inputs as above.

In variables $t_p=\sqrt{r_p}\,z_p$ let $W^1$ include one fast derivative and one coordinate multiplier in norm, integrated also over $b$. Write $a_p$ collectively for the ordinary annihilation operators of the normalized oscillators. By the scalar-center number identity [(5) in the comparison proof](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes), the perturbation estimate there and absorption,
$$
\begin{split}
\|\psi\|_{W^1}&\le C(D^{-1/2}\|E\psi\|+\|\psi\|),\\
\sum_p\|\sqrt{r_p}\,a_p\psi\|&\le C(\|E\psi\|+\sqrt D\,\|\psi\|).
\end{split}
\tag{2}
$$
Indeed $\|(E-E_0)\psi\|\le C\epsilon\sqrt D\,\|\psi\|_{W^1}$ and $E_0^2$ dominates the weighted sum of annihilation squares. On $P\psi=0$ the $\sqrt D\,\|\psi\|$ term is controlled by the gap of $E$, and $\|\psi\|_{W^1}\le C D^{-1/2}\|E\psi\|$.

**Remainder bound.** For a constant independent of small $\epsilon$ in the leading term,
$$
\|\mathcal V\psi\|
 \le C\epsilon\big(\|p_b^H\psi\|+\|E\psi\|+\sqrt D\,\|\psi\|\big)
        + C_\epsilon D^{-1}\|\psi\|_{W^1}.
\tag{3}
$$
The horizontal coefficient in (4) of the comparison proof is $O(\epsilon)$ and its divergence is $O_\epsilon(D^{-1})$. The spin term costs $C/D$. On the cut region $|z|^2\le C\epsilon\sqrt D\,|t|$, giving the bracket bound. It remains to justify the vertical estimate on first-order inputs. For the coefficient $V_\xi$ there, the inverse formula (2) of that proof gives
$$
|V_\xi|\le C\epsilon,\qquad
\sum_p\sqrt{r_p}\, |(V_\xi)_p|\le C D^{-1}|t|,\qquad
|\partial_{z} V_\xi|\le C_\epsilon D^{-1}.
\tag{4}
$$
For the middle bound use $\|w_\xi-w_\xi^0\|_*\le C|z|/d$ with $\|w\|_*=\max_p r_p|w_p|$, and the triangle inequality [(9) there](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) on $[w_\xi,z]$. The derivative bound follows by one differentiation of the inverse at fixed physical $b$. For one component $h$ of $(V_\xi)_p$, the annihilation identity and product rule give
$$
\|h\partial_{z_{p,i}}\psi\|\le C\left(
 \|h\sqrt{r_p}\,a_{p,i}\psi\|
 +\|(\partial_{z_{p,i}} h)\psi\|+\|\sqrt{r_p}\,h\psi\|\right).
$$
Indeed apply the one-dimensional oscillator energy identity to $h\psi$. Now use (2) and (4) to obtain (3). In particular the large ground-state derivative of a distant pair is never estimated by a multiple of $\sqrt D$ on its own.

**Slow square.** The following bound is needed because a block-equivariant full wave can carry block gauge charge in its fast coordinates:
$$
\|Q_s^H\psi\|^2\ \ge\
 \tfrac12\|p_b^H\psi\|^2+\|V_{\rm int}^{1/2}\psi\|^2
 -C(\epsilon D+D^{-2})\|\psi\|_{W^1}^2.
\tag{5}
$$
To check it repeat the massless square in [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), proof of Proposition 2.1 through (2.5). The internal fermion multiplier costs $C|Y|$. Before gauge cancellation the extra first-order term and its spin partner are the slow gauge generator contracted with the color $\sum_i(v^t\gamma^i v)b_i$. Its center acts trivially in the slow representation. On the full equivariant function the internal generator is the negative of the fast generator for that same internal color. The fast spin has bounded matrices and the orbital generator rotates the colors of each pair with coefficients bounded by $C|Y|$. It preserves that pair's frequency, so its quadratic form is bounded by $C\epsilon D\|\psi\|_{W^1}^2$ from Cauchy–Schwarz on $t$ and $\partial_t$. The only other change in the square is the commutator of horizontal derivatives. The pairwise perpendicular connection has curvature $P_\perp[dP_\perp,dP_\perp]P_\perp$ of size $C/r_p^2$ on pair $p$. Its fiber action is a rotation of $z_p$, again bounded in form by $C D^{-2}\|\psi\|_{W^1}^2$. This proves (5).

In the anticommutator of $E$ and $Q_s^H$ all slow Clifford terms cancel except differentiation of $E$. At fixed parallel physical $z$ the resulting coefficients on first oscillator words are bounded by $C/\sqrt D$ by the pairwise scaling in Section 4 of the comparison proof. Thus the cross form costs $C D^{-1/2}\|\psi\|_{W^1}\|\psi\|$. Combining (2), (3), (5), first taking $\epsilon$ small then $D$ large, gives
$$
\begin{split}
\|E\psi\|+\|p_b^H\psi\|+\|V_{\rm int}^{1/2}\psi\|
    &\le C(\|Q^{\rm ext}\psi\|+\sqrt D\,\|\psi\|),\\
\sqrt D\,\|\psi\|+\|p_b^H\psi\|
    &\le C\|Q^{\rm ext}\psi\|\qquad(P\psi=0).
\end{split}
\tag{6}
$$
For the second line use the improved (2) on the complement throughout (3), (5) and in the cross form, absorbing all the resulting small multiples of $\|E\psi\|^2$. These estimates apply also to a smooth compact-base wave minus its projected part by fast truncation and convergence in the displayed norms. For fixed compact base every frequency is bounded, and the section has the requisite oscillator moments.

## 3. Projection and the complementary estimate

Differentiating $T_0^*$ in the slow terms costs $C/D$. The projection of $E$ is zero. For $\mathcal V$ transfer fast derivatives onto the section by integration by parts and use the [coefficient estimates](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) on that section. Thus
$$
\|Q_s\eta-T_0^*\widehat Q\psi\|\le
 C D^{-1}\|\psi\|+C D^{-3/2}\|p_b^H\psi\|.
$$
The first line of (6) gives the desired second estimate in (1). Also $\|p_b\eta\|\le\|p_b^H\psi\|+C D^{-1}\|\psi\|$. Acting in the forward direction with the same coefficient bounds gives
$$
\|(Q^{\rm ext}T_0-T_0 Q_s)\eta\|
 \le C D^{-1}\|\eta\|+C D^{-3/2}\|p_b\eta\|.
$$
Subtract $T_0\eta$ from $\psi$ and apply the second line of (6). The norm of $Q^{\rm ext}(\psi-T_0\eta)$ is at most $C(\|\widehat Q\psi\|+D^{-1}\|\psi\|)$ by these bounds. This proves the first estimate in (1).

For unbounded $d\ge D$, use smooth localization in dyadic $d$ intervals with finite overlap, derivatives bounded by $C/d$ also in physical coordinates by (2) of the comparison proof. Squared summation of the first estimate is valid since $P$ commutes with these cutoffs. For the second, either use the same localization and the charge product rules, or use the first line of (6) localized to control $d^{-3/2}p_b^H\psi$ directly. The additional errors are bounded by $C D^{-1}\|\psi\|$. Approximation and closedness give the theorem. $\square$

## 4. Global confinement transverse to the commuting locus

For $1\le k\le N$ let $\mathcal C_k$ be the closed cone of commuting traceless tuples with at most $k$ distinct joint eigenvalue vectors, and put
$$
\delta_k(X)=\operatorname{dist}(X,\mathcal C_k).
$$
These are gauge-invariant, rotation-invariant, decreasing in $k$ and 1-Lipschitz. In particular $\delta_1=|X|$.

### Theorem 2. Fourth-power bound

For each fixed finite $N$ there are constants $a_N>0$ and $C_N<\infty$ such that on the entire physical form domain
$$
\boxed{\qquad H_N\ge a_N\delta_N(X)^4-C_N .\qquad}
\tag{7}
$$

First we prove by induction on $N$ that unit compact tests supported in $\delta_N\ge L$ have form energy at least $c_N L^4$ for sufficiently large $L$. Size one is vacuous. Otherwise suppose there is a sequence there with $L\to\infty$ and energy $o(L^4)$. Localize in dyadic $|X|$ shells and in the [finite invariant angular covering of the commuting locus](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound). Take the tubes small enough for Theorem 1. The localization cost is $O(L^{-2})$ since $|X|\ge L$. Choose one normalized localized piece still of energy $o(L^4)$, and pass to a fixed angular patch. Denote its radius by $R$.

The [finite-size commuting approximation](BFSS-Zero-Channels.md#3-a-rotation-cost-before-fermionic-cancellation) gives $V_N(X)\ge c'_N\delta_N(X)^4$. The fermion energy is bounded below by $-C R$ there. Hence $R\ge c L^4$. A patch separated from the commuting locus is impossible since there $V_N\ge c R^4$. In a remaining tube for a proper partition, $d\asymp R$. Theorem 1 gives $\|\eta\|\to1$ and $\|Q_s\eta\|=o(L^2)$. Also the pulled-back wave has negligible norm on $|z|>L/2$ by the first line of (1) and $\||z|T_0\eta\|\le C R^{-1/2}\|\eta\|$.

In these coordinates
$$
\delta_N(X)^2\le |z|^2+\sum_a\delta_{n_a}(Y_a)^2
\tag{8}
$$
by taking a nearest commuting approximation separately within each block. Thus the mass of $\eta$ on $\sum_a\delta_{n_a}(Y_a)^2\ge 3L^2/4$ tends to one. Indeed the indicator of the other slow region commutes with $P$ and there the original support requires $|z|>L/2$. This is impossible if there are only singletons. Otherwise apply the inductive form bound (7) to the internal factors. The slow square is the sum of those factors and nonnegative center energy, so its expectation is at least $c L^4-O(1)$. This contradicts the projected charge bound and proves the exterior assertion.

To pass to (7) use a partition in squares on $\delta_N$ into an interior piece and dyadic shells starting at a sufficiently large constant. The squared gradients sum to a bounded function. The exterior assertion on each shell bounds its energy below by a fixed multiple of the integral of $\delta_N^4$ there. Interior energy is nonnegative and the weight bounded there. The localization identity proves (7). Lipschitz cutoffs are legitimate by the charge product rule, or by invariant smoothing with slightly enlarged supports. This completes the induction. $\square$

In particular a bounded-energy family is uniformly tight in the distance to commuting matrices even when its diameter escapes to infinity. The quartic power in a global estimate of this form cannot be increased. To see this, take a fixed nonzero invariant smooth test on a compact region away from commuting configurations and dilate the whole region by $L$. Its energy is $O(L^4)$ while $\delta_N\ge cL$. For existence of such a test one may use a nonzero smooth scalar bump of $|X|$ and $V_N$ times the gauge-invariant empty vector of the exterior polarization.
