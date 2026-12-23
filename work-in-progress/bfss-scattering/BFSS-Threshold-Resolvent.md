# Uniform boundary values on shrinking energy intervals in SU(2) matrix theory

Write $H=Q^2$ for the relative physical two-body BFSS operator with any one real unit-spinor charge $Q=T+M$. Keep the unitary dilations $V_t=e^{itA}$ and $Q(t)=V_{-t}QV_t$ of [the resolvent regularity argument](BFSS-Dilation-Regularity.md#1-the-first-derivative-as-a-form). In particular $M(t)=e^{-2t}M$ is its quadratic multiplier. The estimates here are uniform as the energy decreases to the continuum threshold.

## Theorem 1. Scaled limiting absorption

For $1/2<s\le1$ there are $k_0>0$ and $C_s<\infty$ such that
$$
\left\|\langle A\rangle^{-s} (H-k^2 z)^{-1}
                         \langle A\rangle^{-s}\right\|\le C_s k^{-2},
\quad 0<k<k_0,\quad 1/4\le\operatorname{Re} z\le 1,\quad
0<|\operatorname{Im} z|\le 1 .
\tag{1}
$$
The weighted resolvents have norm-continuous one-sided boundary values at all the real points of these intervals. The zero eigenprojection is included. The norm of its unweighted contribution has exactly the displayed scale.

## 1. The scaled resolvent and its kernel part

We show that the bounded operators
$$
U_t=k(Q(t)-ik)^{-1},\qquad K_t=k^2(Q(t)^2+k^2)^{-1}
$$
are uniformly $C^{1,1/7}$ in the operator norm on $|t|\le1/2$, $0<k\le1$. Uniformity concerns the dilation variable. We use the [bilinear charge estimate, (6)](BFSS-Point-Gap.md#3-a-bilinear-estimate-across-different-dilations). Its right side is homogeneous in charge norms: after replacing each charge and multiplier by $1/k$ times itself it has the same constant. Thus [the two-domain calculation](BFSS-Dilation-Regularity.md#1-the-first-derivative-as-a-form) gives a uniform Lipschitz bound and
$$
U'_t=-U_t(Q(t)-3M(t))U_t/k .
\tag{2}
$$
The derivative for each fixed $k$ also follows by the unscaled norm regularity and the resolvent identity. The contribution $U_tQ(t)U_t/k=U_t+iU_t^2$ is uniformly Lipschitz.

Let $P_t=V_{-t}P_0 V_t$ project onto the exact zero state of $Q(t)$ from [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Then $P_t$ is twice continuously norm differentiable. In fact the state belongs to $D(A^2)$. On a shell of radius $R\ge1$, each derivative through order two costs $O(\sqrt R)$ per derivative on the enlarged shell by [the scaled elliptic estimate (14)](BFSS-Unequal-Separations.md#8-internal-regularity-and-cutoffs). Two applications of $A$ thus cost $O(R^3)$, summable in squared norm by [the zero-state moments](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate), and the domain follows by radial cutoff approximation. Differentiate $U_t P_t=P_t U_t=iP_t$. All terms of $U'_t$ with $P_t$ on at least one side are uniformly Lipschitz, by these identities and the uniform Lipschitz bound for $U_t$.

Put $D_t=U_t(1-P_t)$. It remains to estimate $D_t M(t)D_t/k$. With $w=1+|X|$, we have for $D=D_t$ or $D_t^*$
$$
\|D\|\le1,\quad \|Q(t)D\|+\|w^{-1}D\|\le Ck,\quad
\|D(t)-D(t')\|\le C|t-t'|.
\tag{3}
$$
The weighted term follows from [the dual Hardy estimate](BFSS-Point-Gap.md#2-a-dual-hardy-estimate) and bounded changes of scale. The exact removal of $P_t$ in this estimate is essential.

## 2. Variation of the quadratic multiplier

Write $\Delta=|t-t'|$. On a ball of radius $2L$, $L\ge1$, $M(t)$ and its derivative are bounded by $C L^2$. To compare the two pairings replace one factor at a time. The undifferenced localized $D$ factor costs at most $C k L$ by (3). This gives
$$
\text{interior variation after division by }k\ \le C\Delta L^3.
\tag{4}
$$

Use a smooth partition in squares on the exterior into dyadic shells $R\gtrsim L$, with a tube about commuting matrices and a noncommuting patch as in [the dilation proof](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius). Denote the fixed cutoff for a piece by $\zeta$ and a characteristic function of the patch containing its support and derivatives by $1_R$. Use slightly enlarged patches of bounded overlap. For arbitrary inputs $a,b$, put
$$
u=\zeta D_t^*a,\quad v=\zeta D_t b.
$$
The bounds below use factors $n_t(a),n_t(b)$ square summable over pieces with squared sums bounded by $C\|a\|^2,C\|b\|^2$. For $a$ take the sum of the norms of $1_R a,1_R P_t a,1_R D_t^* a,(kR)^{-1}1_R D_t^* a$ and use $D_t$ for $b$. This works by (3). We display the bounds for the first input, using the corresponding bounds also for the second. The product rule gives
$$
\|u\|\le \min(1,kR)n_t(a),\qquad
Q(t)u=k\zeta(1-P_t)a-ik u+[Q(t),\zeta]D_t^* a,\qquad
\|Q(t)u\|\le C k n_t(a).
\tag{5}
$$
The commutator is a multiplier of size $O(R^{-1})$ with the same bound on its $t$ derivative. On the noncommuting patch the quartic lower bound gives $\|u\|\le C k R^{-2} n_t(a)$ for large $R$. There the whole pairing divided by $k$ costs at most $C k R^{-2} n_t(a)n_t(b)$.

On a tube use the neutral section $L_t$ and $C_t=(1-L_tL_t^*)\partial_t L_t$ of [the fast derivative identity (4)](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius). The letter $L_t$ refers to a fiber map, while $L$ alone is the chosen interior radius. In the flat coordinates extend by zero as in that proof. Use
$$
u=L_t\eta+u_\perp,\quad v=L_t\xi+v_\perp,\qquad
E_t C_t=3M_{\mathrm{lin}}(t)L_t ,
$$
where $M_{\mathrm{lin}}(t)$ is the part linear in the normal variable and $E_t$ the fast charge. The slow system consists of the free relative center alone. The [projection and complement bounds](BFSS-Uniform-Projection.md#3-projection-and-the-complementary-estimate), with $\|Q(t)u\|+R^{-1}\|u\|\le C k n_t(a)$, give
$$
\|p_c\eta\|+\sqrt R\,\|u_\perp\|
    +\|Q^{\rm ext}(t) u_\perp\|+\|M(t)u_\perp\|
        \le C k n_t(a).
\tag{6}
$$
For the last two terms subtract the lifted section using the forward charge estimate and then the complementary oscillator estimate, exactly as in [the derivation of (7) there](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius). The extension in this computation is the symmetric full-fiber extension, agreeing with the physical expression on the support of the localized inputs.

We detail which terms need to be retained when dividing by $k$. Here the unscaled error $O(R^{-1})$ on a section alone could be too large.

* Two complementary inputs cost $C k^2 R^{-1/2} n_t(a)n_t(b)$ before division. The projected-projected term uses $L_t^*M(t)L_t$, a multiplier of size $O(R^{-1})$ with the same estimate on its $t$ derivative. The linear part vanishes by bosonic reflection and the quadratic part uses two normal moments. There is no internal multiplier.
* In the mixed term with $u_\perp$, the quadratic normal multiplier on $L_t\xi$ costs $C R^{-1}\|\xi\|$. The linear part gives
  $$
  \tfrac13\langle Q^{\rm ext}(t)u_\perp,C_t\xi\rangle
                   +O(k^2 R^{-1/2})n_t(a)n_t(b).
  \tag{7}
  $$
  Indeed the difference $Q^{\rm ext}(t)-E_t$ on $C_t\xi$ costs $C(\|p_c\xi\|+R^{-1}\|\xi\|)\le Ck n_t(b)$ by the smooth section estimates. Move the fast operator by symmetry and use (6).
* In (7) insert $Q^{\rm ext}(t)u_\perp=Q(t)u-Q^{\rm ext}(t)L_t\eta$ and (5). The map $C_t^* Q^{\rm ext}(t)L_t$ has zeroth-order coefficient $O(R^{-1})$, also for its $t$ derivative, and first-order coefficient $O(R^{-3/2})$. To check this, $E_t L_t=0$, the free derivative coefficient on the slow spinor passes through the even section and has zero contraction with $C_t$. Differentiating the section in the base costs $C/R$. The remaining estimates follow from [the slice coefficients (8)](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) applied to the section. The fixed dilation factors are smooth, and $L_t,C_t$ have bounded fixed derivatives in scaled oscillator norms. Thus the first-order term costs $C k R^{-3/2}n_t(a)n_t(b)$ before division and can be discarded. Retain the zeroth-order term. The reversed mixed term has the adjoint estimates.

After division by $k$, the discarded terms sum to at most $C L^{-1/2}\|a\|\|b\|$. In the retained terms of (5) with explicit factor $k$ all maps are uniformly Lipschitz, including the section maps, the projections, and the localized $D$ factors. Their differences sum with bound $C\Delta\|a\|\|b\|$ by bounded overlap. Every other retained term has the form of a pairing of two localized $D$ outputs with a fiber map of size and $t$ derivative $O(R^{-1})$, divided by $k$. This includes the commutator in (5). Replace one of the three factors at a time. A factor of $D$ which stays unchanged absorbs $(kR)^{-1}$ by (3), and the varying factor gives $C\Delta$ in the ordinary squared-sum norm. These terms have the same Lipschitz bound. All localization can be done first on compact graph approximants, using the bilinear estimate and (5)–(6) to pass to the limit.

Together with (4) we get
$$
\|D_t M(t)D_t/k-D_{t'} M(t')D_{t'}/k\|
              \le C(\Delta L^3+L^{-1/2}).
$$
Choose $L=\Delta^{-2/7}$ for small $\Delta$. This proves the asserted uniform regularity for $U_t$ by (2), and for $K_t=(U_t-U_t^*)/(2i)$.

## 3. A uniform positive derivative

At small positive $\lambda$ the [charge interval estimate (3)](BFSS-Point-Gap.md#1-result) gives $B_Q=Q-3M\ge\lambda/2$ on a neighborhood of relative width independent of $\lambda$, and the reverse negative bound near $-\lambda$. For $u$ in a sufficiently narrow relative spectral interval of $H$ about $\lambda^2$, split $u=u_++u_-$ by the sign of $Q$. Write $Qu_\pm=\pm\lambda u_\pm+e_\pm$, with $\|e_\pm\|\le C\epsilon\lambda\|u_\pm\|$ and $\|Qe_\pm\|\le C\epsilon\lambda^2\|u_\pm\|$ for interval width $\epsilon\lambda^2$. Then [the Hamiltonian dilation form](BFSS-Dilation-Regularity.md#theorem-1-a-norm-hölder-derivative) satisfies
$$
B_H[u]=2\lambda(B_Q[u_+]-B_Q[u_-])
          +O(\epsilon\lambda^2)\|u\|^2
        \ge \tfrac12\lambda^2\|u\|^2 .
$$
The leading mixed terms cancel, and the errors use the homogeneous bilinear bound. Choose $\epsilon$ fixed small enough. Thus with $K=K_0$, $G=-A$ we have
$$
[K,iG]=k^{-2}K B_H K
$$
bounded below by a fixed positive constant in compression to an interval of fixed size about each $(1+x)^{-1}$, $1/4\le x\le1$, for all small $k$. Here $\lambda=k\sqrt x$.

Apply [the bounded positive-commutator calculation (8)–(10)](BFSS-Spectral-Type.md#5-resolvent-boundary-values-from-a-positive-commutator). All its constants are uniform by Sections 1–2 and the last compression. A finite cover supplies the claimed boundary bounds for $K$; away from the real line use the ordinary resolvent bound. The identity
$$
(H-k^2 z)^{-1}
 =-k^{-2}\big((1+z)^{-1}I+(1+z)^{-2}(K-(1+z)^{-1})^{-1}\big)
$$
proves (1). $\square$
