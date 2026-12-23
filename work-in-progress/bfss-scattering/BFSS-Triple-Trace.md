# A spatial threshold estimate specific to the three-particle output

Let $Q$ be one unit charge of the physical relative size-three model of [OpenAI, Proposition 2.1 and Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Use $w=\langle X\rangle$, $L_a=w^{-a}L^2$ and the outgoing normalization of [the threshold transform](BFSS-Threshold-Transform.md). Write $T_3$ for the projection of $T_+$ onto $1+1+1$.

### Theorem 1. Triple trace up to weight nine

For $1\le a<9$ and sufficiently small positive $k$,
$$
             \boxed{\|kT_3(k)h\|\le C_a k^a\|w^a h\|.} \tag{1}
$$
The bound includes all angles. We use the usual almost-everywhere convention.

## 1. A radiation identity

Project further to one eigenvalue $\lambda=\pm k/\sqrt2$ of $kd_3$. Write $U$ for this projection of $kT_3$. Thus $UQ=\lambda U$ on the weighted graph domain. Use the order-two [physical binary lift](BFSS-Three-Color-Lift.md#7-the-physical-cutoff-and-its-source) $I$ with $Z=QI-ID$. On a center shell of radius $R\ge1$ with fixed enlargements understood, (13), (15), (16) of that lift give
$$
  \|I b\|_R\le C\sum_{j\le2}\|(R\partial)^j b\|_R,\qquad
  \|Z b\|_R\le C R^{-11/2}\sum_{j\le3}\|(R\partial)^j b\|_R .
 \tag{2}
$$
The image lies on a comparable physical shell. On rescaled smooth annuli $I$ differs from the scalar lift by $O(R^{-1})$ by the coefficient bounds, section smoothness in $Y/R$ and finite first moment of the pair state.

For cut outgoing spherical waves and outgoing free solutions of $(D-\lambda)b=f$ for smooth compact $f$,
$$
                U (Q-\lambda)I b=0 .                         \tag{3}
$$
Take $k'=(k^2+2i\eta)^{1/2}$ with positive imaginary part and $\lambda'$ of the same sign choice. The outgoing continuation $b'$ converges locally through three derivatives with shell bounds $C_k R^{1/2}$ at infinity for unscaled derivatives uniformly as $\eta\downarrow0$. This follows from the Hankel formula below or convolution with the nine-dimensional outgoing Helmholtz kernel. The compact right sides converge smoothly on fixed support. Thus $h'=(Q-\lambda')I b'$ converges in $L_1$ by (2). At positive height
$$
       (Q+\lambda')(H-k^2/2-i\eta)^{-1}h'=I b'.
$$
Test against smooth triple data in this sign supported off coincidences. In [stationary formula (9)](BFSS-Threshold-Transform.md#4-fixing-the-two-phases) write $A$ for the comparison wave and $G=(Q-\lambda)A$. The resolvent term is the pairing of $G$ with the left side in the limit. Replacing $\lambda$ by $\lambda'$ costs $o(1)$ by the boundary bounds there, which also permit varying $h'$ in $L_1$. On the right the pairing tends to $\langle G,I b\rangle$ by the first line of (13) of [the binary lift](BFSS-Three-Color-Lift.md#6-one-physical-dilation-and-the-unexpanded-residual) and the $O_k(R^{-5/2})$ decay from (8) of the stationary argument. Indeed the coefficients on **unscaled** derivatives through two are bounded, so $\|I b^\prime\|_R=O_k(R^{1/2})$ uniformly in the height and the dyadic product costs $O_k(R^{-2})$. This equals the direct term $\langle A,(Q-\lambda)I b\rangle$. Indeed the cutoff commutator costs $O(1/R)$ and both waves cost $O_k(R^{1/2})$ in shell norm. In a sufficiently thin binary cone $A$ gains arbitrary powers by nonstationary phase and normal moments. Outside it $I b$ has norm $o_k(R^{1/2})$ by the pair tail and (3) of the binary lift on $W\asymp R$ even after paying $R^j$ for $j\le2$ derivatives, together with normal moments. Thus the cutoff error vanishes. The terms cancel, proving (3) by density.

## 2. Continuing the missing directions

By [the weighted charge theorem and exact sequence (16)](BFSS-Weighted-Charge.md#5-the-index-jump-and-the-generalized-kernel) the roots of the domain weight in $[7/2,8)$ at size three are solely binary,
$$
                 \delta=7/2+\ell,\qquad 0\le\ell\le4 .
$$
A basis of exterior solutions has the form $b_0=R^{-8-\ell} C(\widehat c)Y_\ell(\widehat c)$, where $D=-i C(\partial)/\sqrt2$ and $Y_\ell$ is the restriction of a homogeneous monogenic. Continue it by
$$
 \begin{split}
   h_\ell(s)&=c_\ell s^{\ell+7/2}H^{(1)}_{\ell+7/2}(s),\qquad h_\ell(0)=1,\\
   b_k&=\frac{\sqrt2}{i(7+2\ell)}(D+\lambda)
             \left(R^{-7-\ell}Y_\ell(\widehat c)h_\ell(kR)\right).
 \end{split}                                                   \tag{4}
$$
Cut the resulting wave off near zero for every $k$, including zero. The Bessel equation gives the exterior equation, and the polar charge formula with angular eigenvalue $-\ell$ gives the asserted limit. For $s=kR\le1$ the shell norms, including three scaled derivatives, of $b_k$ and $(b_k-b_0)/\lambda$ are bounded respectively by $C R^{-\delta}$ and $C R^{1-\delta}$. For $s>1$ the bound on $b_k$ with $j$ scaled derivatives is $C k^\delta s^{1/2+j}$. These also follow by the finite half-integer Hankel formula.

Put $E(k)=I b_k$ and $h(k)=(Q-\lambda)E(k)$, with $h(0)=Q E(0)$. For $a<9$,
$$
 \mathbf1_{w\le1/k}h(k)\longrightarrow h(0)\quad\text{in } L_a,\qquad
 \| (1+kw)\mathbf1_{w>1/k} h(k)\|=O(k^{\delta+11/2}).
                                                               \tag{5}
$$
Indeed the near shell majorant is $R^{a-\delta-11/2}$, and the far one after removing the indicated power of $k$ is $s^{1+1/2+3-11/2}=s^{-1}$. Fixed changes of the dividing radius are harmless. When $\delta\ge9/2$ the same statements hold for the difference quotient of $h$ at zero with far power decreased by one and limit $Q\dot E(0)-E(0)$, the dot denoting differentiation in $\lambda$ along the chosen sign. The extra $R$ in the near bound is paid by the larger $\delta$.

## 3. The bound-state direction

Write $\Psi=\Phi_3$. There is a finite sum using only $\delta\ge9/2$ such that
$$
              \Psi=V+\sum E(0),\qquad V\in L_a,\quad QV=-\sum h(0)
                                                               \tag{6}
$$
for any fixed $a<9$. Coefficients are included in the summands. Start just below $9/2$ with the [physical binary tail](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm). At each root below nine subtract its leading lift by [the asymptotic quotient](BFSS-Weighted-Charge.md#lemma-3-the-asymptotic-quotient), including $\ell=5$ in (4) if needed. Use $I$ on the binary modes since it has the same scalar leading term with an extra inverse power on the difference. By (2) the remaining charge is always in $L_{b+1}$ for $b<9$, since $9/2+11/2=10$. Here one must also check the triple root at **eight**. A decaying free triple monogenic there would require constant invariant spin data. We discuss this root below.

Here are the details. Between roots one improves the weight by nesting and unchanged kernel and cokernel, as in [the matching proof](BFSS-Matched-Breakup.md#2-excluding-the-missing-internal-powers). At each root the actual leading coefficient is the same for every charge. Indeed use the scalar lifts in the weighted quotient and compare on dilated annuli, where their norms tend to the free norms and the better remainders tend to zero after restoring the critical power. Hence each coefficient solves every free equation. For binary coefficients the **same** $I$ works for all labels by Theorem 1 and the coefficient proof (15) of the binary lift. The edge estimate also holds for every label by the scalar commutator formula there. Thus the induction preserves the simultaneous charge bounds.

At triple weight eight the angular coefficient would be $C_v(n)u_v$ for each unit label $v$, with constant spinor $u_v$, by the free polar formula. It is a single linear polynomial on the unit sphere. Restrict it to three orthonormal directions of one Jacobi vector with values $P_1,P_2,P_3$. Write $c(a)$ for Clifford multiplication in that spin factor, $a=\gamma_1v$ and $J_j=\gamma_j\gamma_1$. Then
$$
                 P_j=c(J_j a)c(a)P_1\qquad(j=2,3)
$$
for **every** real unit $a$. Put $J=J_2$, $K=J_3$, which anticommute. Choose unit vectors $b,d$ such that the three quaternionic lines generated by $a,b,d$ under $J,K$ are orthogonal. This is possible in real dimension sixteen. The two differences
$$
  c(Ja)c(a)-c(Jb)c(b),\qquad c(Ka)c(a)-c(Kd)c(d)
$$
kill $P_1$. Their commutator is $-2c(Ja)c(Ka)$ since even products on orthogonal planes commute. It is invertible. Hence $P_1=0$, forcing all $u_v=0$. This disposes of the only triple root encountered in (6).

Now set
$$
              h_*(k)= V-\sum (h(k)-h(0))/\lambda .
$$
This is killed by $U$ by (3) and (6), since it equals $-((Q-\lambda)V+\sum h(k))/\lambda$. Here we use $a>9/2$, so $V$ belongs to the required weighted graph domain. Its near truncation has limit
$h_*(0)=\Psi-\sum Q\dot E(0)$ in $L_a$ by (5). This expression is understood as the combined difference. Its pairing with $\Psi$ is one since each $\dot E(0)$ belongs to the unweighted charge domain. The far part has $(1+kw)L^2$ norm $O(k^a)$ by (5) and $V\in L_a$.

## 4. Closing the weighted estimate

Take $9/2<a<9$ with $a-1$ off the roots. In $L_a$ the range of $Q:\mathcal D_{a-1}\to L_a$ together with $h_*(0)$ and the vectors $h(0)$ for $\delta<a-1$ spans the entire target. Indeed before the first jump the sole condition is pairing with $\Psi$. At each jump the kernel of the map to the previous cokernel is spanned by the classes of $Q E(0)$ by the exact sequence. All representatives continue to belong to $L_a$ by (5). Redundancy at the state jump is allowed. By closed range this augmented map has a bounded right inverse, preserved with uniform bound on replacing the extra columns by their near truncations at $k$ by norm convergence in the finite list.

Each replacement column has $U$-image $O(k^a)$ by the far estimates, (3), and the common bound $\|U h\|\le C\|kw h\|$. On the range term $Qu$ use $UQu=\lambda Uu$ and (1) at $a-1$. This proves (1) by induction in unit steps starting with the [common estimate through weights below $9/2$](BFSS-Threshold-Transform.md#theorem-1-norm-comparison-on-all-open-channels), first avoiding half-integers. Interpolation between neighboring admissible exponents supplies omitted exponents. Both signs give the result. $\square$

[Finite checks](checks/check_bfss_triple_trace.py) verify the weight margins and the Clifford commutator. This argument leaves the endpoint $a=9$ open.
