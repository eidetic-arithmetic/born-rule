# Real-energy infrared resolution at every finite matrix size

The [global infrared resolution](BFSS-Infrared-Resolution.md#theorem-1-operator-norm-comparison) compares resolvents off the spectrum. We pass to **both boundary values on the positive continuous spectrum**. This step permits source terms of a collision to visit other channels at the same real energy. All constants here may depend on the fixed matrix size.

## 1. Result

Use the relative physical $H=Q^2$ at any fixed $N\ge2$ and a real unit-spinor charge $Q$. Use $J,\mathscr K,D_*,H_*=D_*^2$ from [the infrared resolution](BFSS-Infrared-Resolution.md#1-statement-and-interpretation), including the exact kernel and every proper partition with internal zero states of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). Put $A$ equal to the physical dilation generator, and $A_*$ equal to ordinary center dilation on each channel and zero on the scalar. Denote $W=\langle A\rangle^{-1}$, $W_*=\langle A_*\rangle^{-1}$.

### Theorem 1. Boundary comparison

Let $(B_k,B_{*,k})$ denote either
$$
(Q/k,D_*/k)\qquad\text{or}\qquad(H/k^2,H_*/k^2).
$$
For a fixed compact interval $I\subset(0,\infty)$, or also $I\subset(-\infty,0)$ for the charge, there are $C,\beta>0$ such that for small $k>0$, $x\in I$ and $0\le y\le1$,
$$
\begin{split}
\|W(B_k-x\mp iy)^{-1} W\|&\le C,\\
\boxed{\displaystyle
\left\|W\left((B_k-x\mp iy)^{-1}
       - J(B_{*,k}-x\mp iy)^{-1}J^*\right)W\right\|}
         &\le C k^\beta .
\end{split}
\tag{1}
$$
The expressions with $y=0$ use norm-continuous one-sided limits of the weighted operators. The limits in $y$ are uniform in small $k$. For the comparison term, the outside weights act through $J^* W$ into $D(A_*)$. No unweighted on-spectrum inverse is used.

## 2. Regularity at a variable scale

We extend the [uniform two-body dilation argument](BFSS-Threshold-Resolvent.md#1-the-scaled-resolvent-and-its-kernel-part) by induction on total nonabelian color dimension. Include products of relative compact special unitary systems and any number of free abelian colors. Write $V_t=e^{itA}$ for full unitary dilation and $Q(t)=V_{-t}Q V_t=e^t T+e^{-2t}M$ with $M(t)=e^{-2t}M$. We prove uniform $C^{1,1/7}$ in $t$ for
$$
U_t=k(Q(t)-ik)^{-1},\qquad 0<k\le1,\quad |t|\le1/2.
\tag{2}
$$
This is immediate for free colors by Fourier multiplication. Use [the homogeneous bilinear inequality](BFSS-Point-Gap.md#3-a-bilinear-estimate-across-different-dilations) and [the two-domain derivative](BFSS-Dilation-Regularity.md#1-the-first-derivative-as-a-form) on the product. As for two colors, the Lipschitz estimate for $U_t$ is uniform, and we need the variation of $U_t M(t)U_t/k$.

Let $P_t$ be the product of the dilated nonabelian zero projections tensored with identity on the free variables. It is twice norm differentiable by [the moment and derivative argument](BFSS-Threshold-Resolvent.md#1-the-scaled-resolvent-and-its-kernel-part) at each size. It reduces the charge and $U_t P_t$ is the scaled free resolvent times $P_t$ because those zero states are even. Thus the two off-diagonal and the $P_t,P_t$ parts of $U'_t$ are uniformly Lipschitz by differentiating $U_tP_t=P_tU_t$. Write $D_t=U_t(1-P_t)$. With $w=1+|X_{\rm na}|$ using only the nonabelian tuple,
$$
\|D\|\le1,\qquad \|Q(t)D\|+\|w^{-1} D\|\le C k,\qquad
\|D(t)-D(t')\|\le C\Delta,\qquad\Delta=|t-t'|
\tag{3}
$$
for $D=D_t$ or $D_t^*$. For the middle estimate expand $1-P_t$ by telescoping the nonabelian factors. On the term with the complement of a particular kernel use the [dual Hardy estimate](BFSS-Point-Gap.md#2-a-dual-hardy-estimate) for that factor. The full weight is smaller and the charge norm dominates each factor's charge norm.

Use the same partition and notation as [the exterior variation calculation](BFSS-Threshold-Resolvent.md#2-variation-of-the-quadratic-multiplier), now in the nonabelian radius. On a dyadic shell $R\gtrsim L$ with cutoff $\zeta$, write
$$
u=\zeta D_t^*a,\qquad v=\zeta D_t b,\qquad
\|u\|\le\min(1,kR)n_t(a),\qquad
Q(t)u=k\zeta(1-P_t)a-ik u+[Q(t),\zeta]D_t^*a .
\tag{4}
$$
Here $n_t(a)$ is the sum of the localized norms of $a,P_t a,D_t^*a,(kR)^{-1}D_t^*a$ on a slightly enlarged patch, with $D_t$ used on the other input. They are square summable with uniform bounds by (3). Thus $\|Q(t)u\|\le C k n_t(a)$, and similarly on the other side.

As before the ball through $2L$ costs $C\Delta L^3$ in the variation of $D_t M(t)D_t/k$ by (3). The noncommuting patches outside have cost at most $C L^{-2}$ by quartic confinement. We make one more cut in the estimate, **without any new derivative**. Drop from the comparison every exterior shell for which $kR\le\sqrt\Delta$. Indeed the homogeneous bilinear bound directly gives
$$
k^{-1}|\langle u,M(t) v\rangle|
          \le C kR\, n_t(a)n_t(b)
$$
there by (4). The same estimate holds at $t'$, so the total error is $O(\sqrt\Delta)$ for unit inputs. On each remaining shell
$$
\Delta/(kR)\le \sqrt\Delta .
\tag{5}
$$
This will allow us to vary a localized source of the smaller system.

## 3. The projected charge equation with a variable source

On a tube from [the product cover](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius), at least one nonabelian factor splits. All cross distances there are comparable to $R$. Denote the slow charge by $Q_s(t)$, its multiplier by $M_s(t)$ and the scaled resolvent by $U_{s,t}$. The slow system has smaller nonabelian color dimension. Write $L_t$ for the smooth fast section and $C_t=(1-L_t L_t^*)\partial_t L_t$. In flat density, extending the localized inputs by zero,
$$
u=L_t\eta+u_\perp,\qquad v=L_t\xi+v_\perp .
$$
All section maps and estimates are those in the product cover. In particular $\|Q_s(t)\eta\|\le C k n_t(a)$ by [the projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection). We will use
$$
\begin{split}
\|p_b\eta\| &\le C(k n_t(a)+\sqrt R\,\|u\|),\\
\|Q^{\rm ext}(t)u_\perp\|+\|M(t)u_\perp\|+
\|p_b^H u_\perp\|+\sqrt R\,\|u_\perp\| &\le C k n_t(a).
\end{split}
\tag{6}
$$
The slow derivative estimate uses the slow square with the linear spin term bounded by $CR$ on the support in nonabelian variables. The free positions do not enter the spin term. Subtract the lifted slow section with the forward estimate, then use [complementary coercivity (6)](BFSS-Uniform-Projection.md#2-coercivity-despite-large-frequency-ratios) and the oscillator multiplier bound as in (7) of the product cover. This proves (6). The input-independent extension $Q^{\rm ext}(t)$ on the full normal fibers is symmetric and used only inside the local estimates.

We claim
$$
Q_s(t)\eta=L_t^*Q(t)u+F_t u+O(k R^{-3/2})\,n_t(a)
\tag{7}
$$
in norm, with $F_t$ a fiber map of size $C/R$ and the same bound for its $t$ derivative. It is important that the derivative part of the error on a section is smaller than the elementary $R^{-3/2}\|p_b\eta\|$ estimate.

Indeed, after transferring normal derivatives to the section, the [symmetric slice formula](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge) gives a zeroth-order map $O(R^{-1})$ and a coefficient on $p_b^H u$ of size $O(R^{-3/2})$ for the projection defect. All slow multipliers commute through the even section, and the fast charge has zero projection. On $u_\perp$ the derivative term costs $C k R^{-3/2} n_t(a)$ by (6). On $L_t\eta$ absorb the differentiated section into the zeroth-order map. The coefficient on $p_b\eta$ is now $O(R^{-3})$: the leading odd part in the normal variable integrates to zero between the two even sections, by [the coefficient table (8)](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients). From (4) and (6),
$$
R^{-3}\|p_b\eta\|\le C k R^{-3/2} n_t(a).
$$
This proves (7). The smooth bounds for the dilation derivatives follow by the same estimates on scaled section derivatives. We also obtain
$$
C_t^* Q^{\rm ext}(t)L_t\eta=G_t\eta+O(k R^{-3/2}) n_t(a)
\tag{8}
$$
with $G_t$ of the same size and regularity as $F_t$, since $C_t$ is even under normal reflection, perpendicular to $L_t$, and the fast charge kills $L_t$. Both estimates include the terms from the horizontal connection.

Define the slow source $a_t=(Q_s(t)/k+i)\eta$ and similarly $b_t=(Q_s(t)/k-i)\xi$. Thus $\eta=U_{s,t}^* a_t,\ \xi=U_{s,t} b_t$. Their norms are bounded by $C n_t$ on the respective inputs. By (7) and (4), after errors bounded in squared-sum norm by $C L^{-3/2}\|a\|$, the source $a_t$ is a sum of terms built from $\zeta(1-P_t)a$, $u$, $\eta$, and the localized $D_t^*a$ times fiber maps. The latter maps, including the commutator in (4), cost at most $C/(kR)$ with the same bound on their $t$ derivatives. Hence
$$
\left(\sum_{\rm retained\ tubes}\|a_t-a_{t'}\|^2\right)^{1/2}
 \le C\left(\sqrt\Delta+L^{-3/2}\right)\|a\|.
\tag{9}
$$
For the terms containing $1/(kR)$ use (5) and ordinary norm Lipschitz continuity of $D_t$ with bounded overlap. All other factors have uniform Lipschitz bounds. The estimate for $b$ is identical. This argument permits shell radii of the same order as the infrared wavelength.

## 4. Closing the induction

We now bound the variation of $k^{-1}\langle u,M(t)v\rangle$ on the retained tubes. Unless otherwise indicated the following errors are multiplied by $n_t(a)n_t(b)$.

* The term with two complementary inputs is $O(k R^{-1/2})$ by (6). The projected pair gives
  $$
  k^{-1}\langle a_t,U_{s,t}M_s(t)U_{s,t} b_t\rangle
       + k^{-1}\langle\eta,B_t\xi\rangle .
  $$
  Here the linear normal multiplier compresses to zero, and $B_t$ comes from the quadratic normal multiplier on the section, of size $O(R^{-1})$ with the same derivative bound. The first term has variation after summation at most $C(\Delta^{1/7}+\sqrt\Delta+L^{-3/2})\|a\|\|b\|$ by the induction hypothesis in (2), its derivative formula and (9). For the second term vary one factor at a time. A factor kept fixed absorbs $1/(kR)$ by (3)–(4); the varying factor costs $C\Delta$ in the ordinary squared-sum estimate after extracting the indicated coefficient bound.
* In the mixed term with $u_\perp$, the slow multiplier preserves the projection and the quadratic normal multiplier on $L_t\xi$ costs $C R^{-1}\|\xi\|$. By (6) the latter pairing divided by $k$ is $O(R^{-3/2})$. For the linear part use the [identity $E_t C_t=3M_{\rm lin}(t)L_t$](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius) to get
  $$
  \frac1{3k}\langle Q^{\rm ext}(t)u_\perp,C_t\xi\rangle
                           +O(k R^{-1/2}).
  $$
  To bound the error, $Q^{\rm ext}(t)-E_t$ on $C_t\xi$ costs $C(\|Q_s(t)\xi\|+R^{-1}\|\xi\|+R^{-3/2}\|p_b\xi\|)\le C k n_t(b)$. Here the slow charge passes through the even fast map up to section derivatives. The mixed pairing with $u_\perp$ then uses (6).
* In that leading mixed term substitute $Q^{\rm ext}(t)u_\perp=Q(t)u-Q^{\rm ext}(t)L_t\eta$, (4) and (8). Up to $O(R^{-3/2})$ errors this gives only uniformly Lipschitz factors and terms with multipliers of size and derivative $C/(kR)$ on localized $D$ outputs. These have the same variation estimate as the $B_t$ term above. The opposite mixed term has the adjoint bounds.

All estimates sum by bounded overlap and Cauchy–Schwarz. As in [the unscaled proof](BFSS-Dilation-Regularity.md#3-the-leading-derivative-on-a-tube), make the calculations first on graph approximants cut off in any free positions, and use the product rule, (3)–(6) and the bilinear bound to take the limits. There are only finitely many smaller product types for a fixed starting system. Thus the variation is bounded in norm by
$$
C\left(\Delta L^3+L^{-1/2}+\sqrt\Delta+\Delta^{1/7}\right)
      \le C'\Delta^{1/7}
$$
with $L=\Delta^{-2/7}$ for small $\Delta$. This proves (2) by induction, including all free spectators.

## 5. Weighted boundary values

For a single relative system the [charge interval estimate](BFSS-Point-Gap.md#1-result) holds at every fixed size. Apply [the uniform positive derivative argument](BFSS-Threshold-Resolvent.md#3-a-uniform-positive-derivative) to $(1+H/k^2)^{-1}$, now uniformly $C^{1,1/7}$ by (2). The same computation works on any fixed compact positive interval for the scaled energy, by taking $\lambda=k\sqrt x$ there. It yields the first bound of (1) for the Hamiltonian. For the free comparison operators either use the identical bounded calculation with free charge and exact dilation derivative or their unitary center scaling. The scalar summand has its pole at zero outside the interval.

We record uniform continuity up to the boundary with an exponent. In the [bounded positive-commutator calculation (9)–(10)](BFSS-Spectral-Type.md#5-resolvent-boundary-values-from-a-positive-commutator), use $s=1$ and the regularization parameter $\eta$. The error of the regularized weighted resolvent is bounded uniformly by $C\eta^{1/7}$ by integration of (10) there; its Lipschitz constant in the spectral parameter is at most $C\eta^{-2}$ by (9) and the inverse identity. Hence spectral increments $h$ in one closed half-plane cost $C |h|^{1/15}$ by taking $\eta=|h|^{7/15}$. The fixed smooth changes of resolvent parameter on our interval preserve this bound. Large imaginary parts use the ordinary spectral estimate.

For $q=Q/k$ use
$$
(q-z)^{-1}=\left(1+(1+z^2)(q^2-z^2)^{-1}\right)
                                  (q+z)(1+q^2)^{-1}.
$$
The rightmost factor is a linear combination of (2) and its adjoint at $t=0$ with bounded coefficients for $z$ on a compact set. Thus it preserves $D(A)$ uniformly by the bounded dilation commutator. This proves the same boundary statements for the charge on either real sign away from zero. The free comparison works with $A_*$. Also $J^* W$ maps boundedly into $D(A_*)$: simultaneous dilation of the input and output of the fixed lift $J$ has bounded strong derivative on test data with an $L^2$ bound. In the flat conical tube, dilation acts separately on the center, internal and normal variables. Internal factors have one dilation derivative by the shell estimate for the kernel used in Section 2. On the scalar-center Gaussian the normal and center changes amount to a fixed scaled oscillator dilation, uniformly bounded on the section after one differentiation. The distant tube cutoff depends on homogeneous ratios and the radial transition has bounded derivative. The scalar summand uses the kernel derivative. These facts bound the commutator $A J-J A_*$ on cores, hence also the adjoint commutator by duality, giving the stated mapping.

## 6. Comparison on the continuous spectrum

Write $U=(Q/k-i)^{-1}$ and $U_*=(D_*/k-i)^{-1}$. The [norm comparison at $i$](BFSS-Infrared-Resolution.md#theorem-1-operator-norm-comparison) gives $\|U-J U_* J^*\|\le C k^\alpha$ for some $\alpha>0$. We also have, decreasing $\alpha$ if necessary,
$$
\|U_*(J^*J-1)U_*\|\le C k^\alpha .
$$
Indeed use [almost orthogonality (14)](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces) with free momentum cutoff $k^{1/2}$; on the remainder $\|U_*\|\le C k^{1/2}$.

For $z=x\pm i y$, $0<y\le1$, let $R,R_*$ denote the corresponding charge resolvents at $z$. With $d=z-i$, the inverse identity gives
$$
R-JR_*J^*=(1+dR)
       \left(U-JU_*J^*+d(UJ-JU_*)R_*J^*\right).
$$
In the last difference insert and subtract $JU_*J^*J$ and use $R_*=U_*(1+dR_*)$. The two estimates just proved give the unweighted bound $C k^\alpha y^{-2}$. For the Hamiltonian use the difference of the two charge resolvents at $\pm\sqrt z$ divided by $2\sqrt z$ on compact positive intervals, with comparable imaginary parts. These estimates are also valid with $W$ on either side.

Take $y\ge k^{\alpha/4}$ first. For smaller $y$, including zero, compare with height $k^{\alpha/4}$ using the uniform $1/15$-Hölder bound from Section 5 on both sides and boundedness of $\langle A_*\rangle J^* W$. This proves (1), for example with $\beta=\alpha/60$. $\square$

[Checks](checks/check_bfss_boundary.py) test the scales and the two-space inverse identity including a nonisometric identification. The result uses weights on the dilation variable. It is compatible with a physical zero eigenvalue and does not give an unweighted estimate for real-energy scattering states.
