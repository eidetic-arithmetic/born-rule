# Resolvent regularity under dilation in the BFSS valleys

Let $V_t u(X)=e^{mt/2}u(e^t X)$ be unitary dilation, with $m$ the real configuration dimension. Write $Q=T+M$ for a massless unit-spinor charge on gauge-invariant states, in the [conventions of the point gap proof](BFSS-Point-Gap.md#1-result). The separate multiplier $M$ is unbounded even on the unit ball of the charge graph in general. A derivative of the fast section allows us to estimate the full resolvent derivative in operator norm.

## Theorem 1. A norm Hölder derivative

For every finite relative $\operatorname{SU}(N)$ system the maps
$$
t\longmapsto V_{-t}(Q\pm i)^{-1}V_t,\qquad
t\longmapsto V_{-t}(H+1)^{-1}V_t,\qquad H=Q^2,
$$
are continuously differentiable in operator norm with locally $1/5$-Hölder derivatives. This holds also for the charge of any finite orthogonal sum of these compact color algebras and abelian colors, with the graded tensor convention and Gauss symmetry for each compact factor.

Set $A=-i(X\cdot\partial_X+m/2)$, so $V_t=e^{itA}$. The derivative of the bounded Hamiltonian resolvent at zero is
$$
-(H+1)^{-1} B_H (H+1)^{-1},
\quad
B_H(u,w)=2\langle Qu,Qw\rangle
 -3\big(m_Q(Qu,w)+m_Q(u,Qw)\big),
\tag{1}
$$
where $m_Q(u,w)=\langle u,Mw\rangle$ is the [bounded graph pairing](BFSS-Point-Gap.md#3-a-bilinear-estimate-across-different-dilations). The form $B_H$ is defined on $D(H)$ in both entries. For a product of independent blocks this is the sum of their forms with the free contribution $2H_{\rm center}$.

## 1. The first derivative as a form

Put
$$
Q(t)=V_{-t}QV_t=e^t T+e^{-2t}M,\qquad M(t)=e^{-2t}M,\qquad
R_t=(Q(t)-z)^{-1},\quad z=\pm i.
$$
Take $|t|,|s|\le1/2$ for the local argument. By [the bilinear dilation inequality](BFSS-Point-Gap.md#3-a-bilinear-estimate-across-different-dilations), $M$ pairs $D(Q(t))$ and $D(Q(s))$ boundedly with a uniform bound in their graph norms. Indeed apply the two dilations to the inputs, leaving a relative dilation of size at most one. For direct sums apply that inequality one factor at a time with the remaining dilations on spectators. The charge square is the sum of nonnegative Hamiltonians by the graded tensor rule. Thus each individual charge norm is bounded by the joint one.

On the two domains, in the sense of pairings,
$$
Q(t)-e^{t-s}Q(s)=(e^{-2t}-e^{t-3s})M .
$$
This follows first on the common compact core, then by graph approximation on the two sides, keeping the charge on its own domain. Inserting $R_t^*$ and $R_s$ as the two inputs gives
$$
\|R_t-R_s\|\le C|t-s|,\qquad
R'_t=-R_t\big(Q(t)-3M(t)\big)R_t
\tag{2}
$$
with derivative initially weak. To justify the weak limit, the respective dilated graph inputs are continuous in the common graph norm after transport to $Q$: for instance $V_t R_t f=(Q-z)^{-1}V_t f$. The mixed multiplier pairing is continuous for such inputs by the uniform bound and core approximation as in (6) of the point gap proof. In (2) the term $R_t Q(t) R_t=R_t+z R_t^2$ is Lipschitz. It remains to prove Hölder continuity in norm of
$$
F(t)=R_t M(t)R_t .
\tag{3}
$$
We do this by induction on the sum of the dimensions of the nonabelian color algebras. In the abelian case $M=0$. Only uniform local estimates in $t$ are used.

## 2. Localization at a large nonabelian radius

Use the radius of the tuple of **nonabelian** variables alone. On a shell of this radius comparable to $R\ge1$ use the [finite cover by commuting tubes and a noncommuting patch](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound). In the direct sum this is the product commuting locus on its joint unit sphere. At least one nonabelian factor at any commuting point splits into distinct centers. In each factor take its actual multiplicities there, leaving a zero factor unsplit. The slow algebra therefore has strictly smaller nonabelian dimension. For its abelian factor retain both the new centers and all previously present abelian coordinates. No fast color joins two previously independent systems. Every actual cross separation on a given angular patch is comparable to $R$.

We give details on using [the uniform projection estimates](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) in these charts. Use the direct product of the perpendicular changes of coordinates on splitting systems and the identity on unsplit factors. Their flag measures and unitary densities multiply. The neutral fast line is the graded product of the even lines and $E^2$ is the sum of the fast squares. The smallest gap of this sum on the complement is at least $c R$. The bound for $\|p_b^H\|$ and the complementary estimate [(6) there](BFSS-Uniform-Projection.md#2-coercivity-despite-large-frequency-ratios) follow by the same square calculation: the new free derivatives contribute nonnegative squares, the unsplit factors have $|Y|\le\epsilon R$ and have no fast gauge charge, and the remainders are sums of the displayed ones on the splitting systems. No bound on the free positions occurs. The same statements hold for $Q(t)$ uniformly on the compact $t$ interval, by dilation of these homogeneous coordinates and the fixed-factor change of radius.

On the patch denote the fast section map by $L_t$ and projection by $P_t=L_t L_t^*$, using the charge $Q(t)$. The fast operator is
$$
E_t=e^t T_{\rm fast}+e^{-2t}M_{\rm lin},
$$
where $M_{\rm lin}$ is the bracket multiplier linear in $z_{\rm f}$, the physical normal variable. Here the spectral parameter is denoted by $z$, distinct from $z_{\rm f}$. All section derivatives through any prescribed finite order in $t$ are bounded uniformly in fixed scaled oscillator norms, and each additional base derivative costs $C/R$. This follows also by direct fast dilation: up to normalization of phase, $L_t$ is obtained from $L_0$ by dilating the normal oscillator at fixed $b$ by the factor that balances $e^t$ with $e^{-2t}$. Explicitly its section is $V^{\rm fast}_{-3t/2}\chi(b)$ since $p$ scales by $e^{-3t/2}$ on that input and the linear multiplier by $e^{3t/2}$. We use this smooth phase. Define $C_t=(1-P_t)\partial_t L_t$. Then
$$
E_t C_t=3e^{-2t}M_{\rm lin} L_t .
\tag{4}
$$
Indeed differentiate $E_t L_t=0$ using $\partial_t E_t=E_t-3e^{-2t}M_{\rm lin}$. The map $C_t$ is perpendicular to the fast kernel and has even fast fermion grading. This identity treats the term that could otherwise prevent regularity at infinity.

Let $\zeta$ be a summand of the spatial partition in squares on this patch, $|\nabla\zeta|\le C/R$. For the inputs of (3) set
$$
u=\zeta R_t^*a,\quad w=\zeta R_t b',\quad
a_0=\zeta a,\quad b_0=\zeta b'.
$$
The prime on $b'$ distinguishes a Hilbert-space input from a slow position. Use flat coordinates where appropriate, with all four inputs extended by zero. Let $n_t(a)$ on this piece be the sum of the norms of $a$ and $R_t^* a$ on its support, using the corresponding resolvent on the right for $n_t(b')$. These quantities are square summable over the partition with bounds $C\|a\|^2,C\|b'\|^2$ on their squared sums. The product rule gives
$$
(Q(t)-\bar z)u=a_0+O(R^{-1})n_t(a),\qquad
(Q(t)-z)w=b_0+O(R^{-1})n_t(b').
\tag{5}
$$
We use norm errors throughout. Put $\eta=L_t^*u$, $\xi=L_t^*w$, and use $R_{s,t}$ for the resolvent of the slow charge $Q_s(t)$ at $z$. The subscript $s$ here stands for slow. Projection gives
$$
\begin{split}
\eta&=R_{s,t}^* L_t^*a_0+O_{\rm graph}(R^{-1})n_t(a),\\
\xi&=R_{s,t} L_t^*b_0+O_{\rm graph}(R^{-1})n_t(b').
\end{split}
\tag{6}
$$
The graph norm is that of $Q_s(t)$, since (5) projects with error $O(R^{-1})$ and the nonreal resolvent maps into the graph. Write $u_\perp=u-L_t\eta$ and similarly for $w$. Then
$$
\|u_\perp\|\le C R^{-1/2}n_t(a),\qquad
\|Q^{\rm ext}(t)u_\perp\|+\|M(t)u_\perp\|\le C n_t(a),
\tag{7}
$$
and similarly for the other side. Here $Q^{\rm ext}$ is the symmetric full-fiber extension in the projection proof, used solely for estimates. Its bound follows by subtracting the section with [the forward estimate](BFSS-Uniform-Projection.md#3-projection-and-the-complementary-estimate). For the multiplier bound, (6) of the projection proof bounds $\|E_t u_\perp\|$, $\|V_{\rm int}^{1/2}u_\perp\|$ by $C n_t(a)$ since $\sqrt R\|u_\perp\|\le C n_t(a)$. The linear multiplier is bounded by $C\sqrt R$ times the first oscillator norm, controlled on the complement by the gap and the oscillator estimate. The quadratic normal multiplier is bounded the same way in the tube by $|z_{\rm f}|\le C R$. Beyond the tube only the subtracted section occurs, with bounded oscillator moments. This proves (7).

## 3. The leading derivative on a tube

Let $M_s(t)$ denote the slow bracket multiplier, including its factor $e^{-2t}$. We claim the following local expression up to an error bounded by $C R^{-1/2}n_t(a)n_t(b')$:
$$
\begin{split}
\langle u,M(t) w\rangle
={}&\langle R_{s,t}^*L_t^*a_0,\ M_s(t) R_{s,t}L_t^* b_0\rangle\\
 &+\tfrac13\langle a_0,\ C_t R_{s,t}L_t^* b_0\rangle
  +\tfrac13\langle C_t R_{s,t}^*L_t^*a_0,\ b_0\rangle
  +\mathrm{error}.
\end{split}
\tag{8}
$$
All operators carrying the fast section can be restricted to the patch base and extended by zero as bounded fiber maps for this formula.

For the two projected inputs the linear multiplier vanishes by reflection in $z_{\rm f}$ and the quadratic normal term costs $O(R^{-1})$. Use (6) and the induction-size graph pairing for the slow term. Two complementary inputs cost $O(R^{-1/2})$ by (7). For a mixed term the slow multiplier preserves the fiber projection and the quadratic term costs $O(R^{-1})$ on the section. The remaining term on the first complementary input is by (4)
$$
\tfrac13\langle u_\perp,E_t C_t\xi\rangle
=\tfrac13\langle Q^{\rm ext}(t)u_\perp,C_t\xi\rangle
   +O(R^{-1/2})n_t(a)n_t(b').
\tag{9}
$$
Indeed the slow part acting on $C_t\xi$ is $C_t Q_s(t)\xi$ plus the section derivative at cost $O(R^{-1})\|\xi\|$. The even fast factor passes through the entire slow spin operator. The remaining coefficient error is bounded by $C R^{-1}\|\xi\|+C R^{-3/2}\|p_b\xi\|$ using the [section estimates on the remainders](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients). Here $\|p_b\xi\|\le C\sqrt R\,n_t(b')$ by the projected slow square on this support. These bounds pair against the small norm in (7), giving (9).

Subtract $Q^{\rm ext}(t)L_t\eta=L_t Q_s(t)\eta+O(R^{-1})n_t(a)$ from (5). The leading slow output is orthogonal to $C_t\xi$, as is $L_t\eta$. Thus the right side of (9) has main term $\langle a_0,C_t\xi\rangle/3$, with the remaining $\bar z u_\perp$ negligible by (7). Use (6) once more. The mixed term with the other complementary input is its adjoint version. This proves (8). All these calculations are on compactly localized graph inputs initially, with fiber integrations justified by (6)–(7) and the available section moments. Free coordinates can be cut off and the cutoff removed by (5) and the charge product rule.

## 4. Hölder regularity and the Hamiltonian

For $0<|t-t'|=\delta\ll1$ split the nonabelian radius with a partition in squares into an interior through $2L$ and angular dyadic pieces beyond $L$, $L=\delta^{-2/5}$. Use the same partition for both terms of $F(t)-F(t')$.

In the interior $M$ costs at most $C L^2$ in operator norm. The difference of the two localized pairings therefore costs $C L^2\delta\|a\|\|b'\|$ by (2). On an exterior noncommuting patch the norm of each cut resolvent input costs $C R^{-2}$ times the corresponding $n_t$ by quartic confinement and (5). Thus the entire pairing there is $O(R^{-2})n_t(a)n_t(b')$. On a tube (8) has error $C R^{-1/2}n_t(a)n_t(b')$. The three main terms change by at most
$$
C\delta^{1/5}\|a_0\|\|b_0\|
$$
by the induction hypothesis for (3) on the slow algebra, the Lipschitz bounds for its resolvents, and uniform boundedness of the first derivatives of $L_t,C_t$ in the fixed chart. These constants are independent of the shell. Summing all differences and errors by bounded overlap and Cauchy–Schwarz gives
$$
\|F(t)-F(t')\|\le C\left(L^2\delta+L^{-1/2}+\delta^{1/5}\right)
                 \le C'\delta^{1/5}.
$$
This proves the induction. Only a fixed finite cover for each algebra and the finitely many smaller decompositions occur.

The weak derivative in (2) is now norm Hölder, so integration gives the asserted norm derivative. The identity
$$
(H+1)^{-1}=\frac{(Q-i)^{-1}-(Q+i)^{-1}}{2i}
$$
proves the Hamiltonian regularity. Inserting (2) and using $(Q\mp i)^{-1}=(Q\pm i)(H+1)^{-1}$ gives (1) by expansion of the two pairings. For a direct sum the cross terms of distinct odd factors cancel in this anticommutator. This holds first on compact smooth product tests and then on the full $H$ graph by the [operator core argument](BFSS-Cluster-Thresholds.md#5-lifting-a-slow-spectral-packet) and the graph bound for each term. The proof of Theorem 1 is complete. $\square$
