# A long-distance scattering phase of the exact SU(2) BFSS Hamiltonian

We compute a nonzero coefficient of the physical collision operator. We work in a simultaneous large-distance and large-momentum limit in which the fast motion is adiabatic. This particular window allows a norm error smaller than the leading phase using only a short central encounter, plus estimates on the two infinite tails. No path-integral expansion or truncation of the Hamiltonian is assumed.

## 1. Statement

Use the undeformed relative operator and trace coordinates of [the two-color tube](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives). On the free relative space with center vector $c\in\mathbb R^9$ let
$$
h=-\tfrac12\Delta_c,\qquad \psi(-c)=\Pi\psi(c),\qquad
\mathbb S_2=W_+^* W_- ,
$$
where the wave operators use the same scalar-center identification on both ends as in [the two-body scattering theorem in position space](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic). Write $\omega=\sqrt2$. Choose orthogonal unit vectors $e_1,e_2$, a unit slow spinor $a\in\mathcal S$ and a scalar envelope $f$ with $\widehat f\in C_c^\infty(\mathbb R^9)$, $\|f\|=1$. For $b,P>0$ put
$$
g(c)=e^{i P e_2\cdot c} f(c-b e_1)a,\qquad
F_{b,P}(c)=2^{-1/2}\big(g(c)+\Pi g(-c)\big),\qquad
\eta=\frac{P}{\omega b^2}.
\tag{1}
$$
The two Fourier supports are disjoint for sufficiently large $P$, so $\|F_{b,P}\|=1$.

### Theorem 1. The leading phase in a joint limit

Suppose
$$
b\to\infty,\qquad \eta\to0,\qquad b\eta^5\to\infty .
\tag{2}
$$
Then
$$
\boxed{\quad
\|(\mathbb S_2-e^{i\eta^3})F_{b,P}\|
 \le C_f\big(\eta^4+b^{-2/3}\eta^{-1/3}\big)=o(\eta^3).
\quad}
\tag{3}
$$
The constant is uniform in the unit spinor and in the directions for a fixed envelope. In particular $\|(\mathbb S_2-I)F_{b,P}\|/\eta^3\to1$. The probability off the incoming free ray in the outgoing representation is $o(\eta^6)$.

The joint eigenvalue separation of the two traceless diagonal entries is $\omega c$. Thus in terms of the physical impact parameter $B=\omega b$ and difference of velocities $v=\omega P$ the phase in (3) is
$$
\eta^3=\frac{v^3}{B^6}
       =\int_{-\infty}^\infty
             \frac{15}{16}\frac{v^4}{(B^2+v^2 t^2)^{7/2}}\,dt .
\tag{4}
$$
For example $P=b^{15/8}$ satisfies (2), and the error is $O_f(b^{-1/2})$ against a phase of order $b^{-3/8}$. Equation (4) identifies a line integral, without fixing a unique local effective Lagrangian. The theorem does not take $P$ fixed, nor does it assert a result for arbitrary block sizes.

## 2. Extracting the principal terms of the full Hamiltonian

We recall the precise differential expression to track the velocity coefficient. Use the largest singular value $r=|c|$, $n=c/r\in S^8$, color direction $u\in S^2$ and normal matrix $Y:n^\perp\to u^\perp$. Thus $X=r u n^t+Y$ on the tube, with simultaneous sign identification on $u,n$. Work in the product measure $dc\,du\,dY$, using the density conjugation of [equations (5)–(6) of the tube proof](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives) followed by division of the wave by $r^4$. Use the same unitary orientation normalization as the free identification. At $u=e_3^{\rm col}$ the fast operator is
$$
H_f=-\tfrac12\Delta_Y+\tfrac12(\omega r)^2 |Y|^2+
                   i\omega r\,\theta^1\gamma(n)\theta^2.
$$
The slow $c$ derivative is horizontal, using the Euclidean normal connection at fixed $u$ and the trivial ambient spin frame. Denote $-\tfrac12\Delta_c^H$ by $h^H$. At other $u$ use color transport. Besides $H_f+h^H$, the Hamiltonian has the following terms:

* The linear spin multiplier $B(Y)$, bounded by $C|Y|$, the normal quartic bounded by $C|Y|^4$, and a scalar density potential of size $C/r^2$ (including $-6/r^2$ from the radial measure change).
* The horizontal quadratic form $\tfrac12\nabla_{u,n}^* \mathcal T^{-2}\nabla_{u,n}$ with the free $n,n$ term $r^{-2}I$ already included in $h^H$ and thus subtracted. Here the sphere derivatives use the normal connection and
  $$
  \mathcal T=\begin{pmatrix}r I_2&-Y\\-Y^t&r I_8\end{pmatrix}.
  $$

On $|Y|\le\epsilon r$ its inverse square has expansions
$$
\begin{split}
(\mathcal T^{-2})_{nn}&=r^{-2}I+3 r^{-4}Y^tY+O(r^{-6}|Y|^4),\\
(\mathcal T^{-2})_{un}&=O(r^{-3}|Y|),\qquad
(\mathcal T^{-2})_{uu}=O(r^{-2}).
\end{split}
\tag{5}
$$
This is the power series $(1-D)^{-2}=\sum_{l\ge0}(l+1)D^l$ with $D$ the off-diagonal matrix divided by $r$. The coefficients are parallel under the horizontal sphere derivatives as tensors with $Y$ parallel; in local sphere frames differentiated estimates have the same orders. Work in finitely many regular frames, or use covariant derivatives for these estimates. On the gauge-equivariant extension of a neutral wave the $u$ derivatives are bounded spin actions and normal frame rotations: transport a fixed color frame horizontally, then use the smooth gauge action. Fixed numbers of such differentiations cost bounded oscillator moments whenever $Y$ has size $O(r^{-1/2})$ in the scaled oscillator norms. There is no center plane-wave phase in $u$.

In particular on a modulated wave $e^{i p\cdot c}$ the $nn$ correction evaluated with both derivatives on the phase contributes
$$
\frac{3}{2r^2}|Y p_\perp|^2,\qquad p_\perp=p-(p\cdot n)n ,
\tag{6}
$$
plus a multiplier bounded by $C|p|^2r^{-4}|Y|^4$. The factor 3 uses the inverse **square**. The terms with fewer phase derivatives will be bounded below.

## 3. The two infinite time tails

Let $\chi(c)$ denote the uncut frequency-$\omega r$ Gaussian and parallel spin section in the tube. In the following formulas it acts by multiplication on the slow spinor, with the usual equivariant extension in $u$. We construct a differential lift $J_1$ for large $r$. Before cutoffs set
$$
J_1 f_0=\chi f_0-
 H_f^{-1}\big|_{\chi^\perp}
 \left(B(Y)\chi f_0-\sum_i(\nabla_i^H\chi)\partial_i f_0\right).
\tag{7}
$$
The inverse acts only in the fast variables at fixed $c,u$. The two terms in parentheses are perpendicular to the fast zero space by oddness of the normal variable and the zero Berry form, respectively. The latter holds for the real normalized Gaussian and the equivariant spin section of [OpenAI §4.2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The inverse costs $C/r$ by [the oscillator gap](BFSS-Open-Channels.md#3-the-true-transverse-ground-space). Denote the two coefficient orders after applying the inverse by $D_0$ and $D_i$. In scaled oscillator norms they are $O(r^{-3/2})$ and $O(r^{-2})$, respectively. Each horizontal Cartesian derivative through any fixed order adds a factor $r^{-1}$. Indeed the change $Y\mapsto\sqrt{\omega r}Y$ makes $H_f$ equal to $r$ times a direction-dependent fixed oscillator, smooth by rotations. The input coefficients are finite oscillator polynomials times the Gaussian, and their direction dependence is smooth on compact frames. These estimates include the changes of variable in differentiating at fixed parallel $Y$.

Cut (7) to $r\ge r_0>1$ and $|Y|\le\epsilon r$, equal to the original expression past $2r_0$ and through half the tube width. Use $J$ for the uncorrected lift in the same convention. Its wave operators coincide with those in (1), since at large $r$ changing the cut Gaussian normalization gives only exponentially small errors. With $\langle r\rangle=(1+r^2)^{1/2}$, the estimates on smooth exchange-allowed inputs are
$$
\begin{split}
\|(J_1-J) f_0\|&\le C\big(\|\langle r\rangle^{-3/2}f_0\|
                           +\|\langle r\rangle^{-2}\nabla f_0\|\big),\\
\|(H_2J_1-J_1h) f_0\|
 &\le C\sum_{j=0}^3\|\langle r\rangle^{-\beta_j}\nabla^j f_0\|,
 \qquad(\beta_0,\beta_1,\beta_2,\beta_3)=(2,5/2,3,5).
\end{split}
\tag{8}
$$
To verify the second line, $H_f$ on the correction cancels the two leading errors in (7). The second derivative of $\chi$ costs $O(r^{-2})$. Commuting $h^H$ through $D_0 f_0$ or $D_i\partial_i f_0$ cancels the highest pure slow derivatives against $J_1 h$. The remaining coefficients cost an additional $r^{-1}$ per derivative on $D$, giving the listed orders. The linear multiplier on those corrections costs an additional $r^{-1/2}$. Quartic and density terms cost $r^{-2}$. For the remaining horizontal form in (5), each sphere center derivative can use $r\nabla_c$ on $f_0$ or a bounded angular derivative on a section. Its zeroth, first and second slow derivative coefficients on $\chi f_0$ are bounded by $C r^{-2}, C r^{-5/2}, C r^{-3}$ respectively, using $|Y|=O(r^{-1/2})$ in oscillator moments. On the derivative correction the resulting third derivative costs $r^{-3}r^{-2}$. The other terms are no larger. Derivatives of the normal cutoff are harmless to every fixed power by the Gaussian tail, and the compact radial transition allows bounded coefficients. The orientation condition is respected in (7) since all the operations are equivariant. These calculations place the cut outputs for Schwartz inputs in the operator domain by integration by parts or graph approximation.

Write $F_t=e^{-ith}F_{b,P}$. On either lobe and with $P$ large, for fixed $\beta>0$ and $j\le3$ we have
$$
\|\langle r\rangle^{-\beta}\nabla^j F_t\|
 \le C_{f,\beta} P^j (b+P|t|)^{-\beta}.
\tag{9}
$$
Indeed the positive lobe is a plane wave times $(e^{-ith}f)(c-b e_1-P t e_2)$ up to a scalar phase. Where $|c|$ is a small fraction of $b+P|t|$ the translated Fourier phase has derivative bounded below by a fixed multiple of $b+P|t|$ for every momentum in the fixed compact support, since $P$ grows. Repeated integrations by parts and the volume of that ball give any inverse power. Outside it use the ordinary derivative norms. The other lobe is identical after reflection.

Choose $S\ge1$ and $t_0=bS/P$. By the Duhamel derivative of $e^{itH_2}J_1 F_t$ and (8)–(9), the distances of $e^{\pm it_0 H_2}J F_{\pm t_0}$ from $W_\pm F_{b,P}$ are bounded by
$$
C_f\left((P b S)^{-1}+(bS)^{-3/2}
                  +P(b S)^{-2}+P^2(bS)^{-4}\right).
\tag{10}
$$
Each time integral uses $\int_{t_0}^\infty (b+Pt)^{-\beta}\,dt\le C_\beta P^{-1}(bS)^{1-\beta}$. The endpoint lift change has the same bound, and the lift difference at infinity tends to zero by (8). This controls the two tails in physical Hilbert norm.

## 4. The central encounter

Use the positive lobe first. Put
$$
p=P e_2,\quad c_*(t)=b e_1+p t,\quad s=Pt/b,\quad
r_*=b w(s),\quad n_*=c_*/r_* .
$$
In the interaction interval $|t|\le t_0$ we will have $t_0\le1$, $P\le C b^2$. All fixed Schwartz norms of the freely evolved **unmodulated** envelope are then bounded uniformly. Restrict $c$ to $|c-c_*|\le r_*/4$ with smooth cutoff equal to one through $r_*/8$. In this region use the parallel frame of [the fast phase calculation](BFSS-Fast-Phase.md#1-a-one-parameter-fast-equation) at $n_*$ and transport it to $n=c/r$ by the shortest spherical geodesic. Use the resulting frame to express the fast $Y$ components. At $u=e_3^{\rm col}$ keep spinors in the **fixed** ambient frame, and extend over $u$ by gauge transport. The center packet is
$$
g_t(c)=e^{i p\cdot c-it|p|^2/2}(e^{-ith}f)(c-c_*)a.
$$
Form a trial wave in flat tube density by replacing the scalar-center section on $g_t$ by
$$
G(t,c,Y)=(\omega b)^4\,\Psi_\eta(s)(\sqrt{\omega b}\,Y)
\tag{11}
$$
in these coordinates. Include the center cutoff and the normal cutoff of (7), and add the reflected lobe required by the simultaneous orientation rule, with the normalization in (1). The construction is neutral under the residual color action since the vector of the fast theorem is neutral. The two position cutoffs are disjoint. Reflection is the unitary relabeling of the two descriptions of the same tube, so all estimates for the second lobe are identical. Call the resulting physical wave $\Xi(t)$.

We prove
$$
\int_{-t_0}^{t_0}\|(i\partial_t-H_2)\Xi(t)\|\,dt
                   \le C_f(\eta^4+t_0).
\tag{12}
$$
We give the error estimates in detail. On the indicated support $r\asymp r_*$, and $Y$ has size $O(r_*^{-1/2})$ in every fixed scaled oscillator moment of (11). The same bounds hold after a fixed number of normal frame rotations. The spread in $c-c_*$ is bounded in fixed polynomial moments, also for any fixed number of derivatives on the unmodulated envelope.

**Moving frame.** Horizontal derivatives of $G$ in $c$ of order one or two cost $C/r_*$ and $C/r_*^2$ in scaled oscillator norms, since the dependence is only through the frame. In the product $g_t G$, $i\partial_t-h^H$ cancels the free wave equation, leaving the material derivative $i(\partial_t+p\cdot\nabla_c^H)G$ and terms using either the second derivative of $G$ or a first derivative on the envelope and one on $G$. The latter terms cost $O_f(1)$ in norm. In the material derivative the change of the normal frame beyond the explicit $s$ derivative in (11) is bounded by
$$
 C P\,|c-c_*|/r_*^2 .
\tag{13}
$$
Indeed the tangential frame derivative is zero at $c=c_*$ along this material curve by parallel transport of the original frame. Off the curve the geodesic map and its derivatives are bounded on the compact set of nearby direction pairs. Their time and advective derivatives involve $\dot n_*$ and $(I-nn^t)p/r$, bounded by $C P/r_*$. Differentiating once more in $c$ costs $C/r_*$. The mean value estimate gives (13). It acts by a bounded number of $Y\partial_Y$ rotations. Thus its contribution is $O_f(P/r_*^2)=O_f(1)$. Spin is kept in ambient spatial coordinates so there is no extra rotation of the slow spinor.

**Principal fast terms.** Replacing $c$ by $c_*$ in $H_f$ on (11) costs at most $C|c-c_*|$ in fiber norm: for the bosonic multiplier use $|r^2-r_*^2|\le C r_* |c-c_*|$ and the second normal moment. The spin multiplier is linear. In (6) replace $r,n$ and the parallel frame by their central values. The resulting norm error is bounded pointwise in the base by
$$
 C P^2 r_*^{-4}|c-c_*|
$$
on the fast section, by one derivative of the coefficient and the normal second moment. This too gives a bounded cost in the full norm. At $n_*$ the projected momentum has length $P/w$ in the first tangent direction. In the variables $y=\sqrt{\omega b}Y$ the sum of $H_f(c_*)$ and the central value of (6) is exactly
$$
\omega b\left[
 \tfrac12(-\Delta_y+w^2 |y|^2+3\eta^2 w^{-4}\textstyle\sum_a y_{a1}^2)
    +i\theta^1\gamma(e_1+s e_2)\theta^2
 \right]=\omega b\,\mathcal L_\eta(s).
$$
And $ds/dt=P/b=\omega b\eta$. Thus the remaining material derivative minus this operator uses exactly the fast residual. Since $dt=ds/(\omega b\eta)$, its integrated norm is at most $C\eta^4$ by [the fast theorem](BFSS-Fast-Phase.md#theorem-1-fast-transport-through-the-encounter).

**Other terms.** The linear spin multiplier in $Y$ costs $O(r_*^{-1/2})$, and the density and quartic multipliers cost $O(r_*^{-2})$. The remainder with two phase derivatives in (5)–(6) costs $O(P^2 r_*^{-6})$. For the $nn$ correction with fewer phase derivatives use $O(r_*^{-5})$ for the leading tensor in scaled moments, a factor $O(r_*P)$ for a phase derivative, and $O_f(1+r_*)$ for a sphere derivative on the frame or envelope. A differentiated phase with two sphere derivatives on its argument costs $O(r_*P)$ in addition to the double-phase term already treated. These estimates bound all such terms by $C_f(1+P)r_*^{-3}$. The mixed $un$ term costs $C_f(1+P)r_*^{-5/2}$ and the $uu$ term costs $O(r_*^{-2})$ by color transport. Every bound here is $O_f(1)$ under the two inequalities at the start of this section. Normal cutoff derivatives cost arbitrarily small inverse powers of $b$ by the scaled Gaussian tails. Derivatives on the center cutoff likewise have negligible contribution since they are supported at $|c-c_*|\ge r_*/8$, with at most fixed powers of $P,r_*$ lost to differentiation. The uniform Schwartz bounds hold for $|t|\le1$. This proves (12) by integration. The cut trial wave is in the Hamiltonian domain by the smooth tube formula, and is differentiable in the physical Hilbert norm.

## 5. Matching, choice of scales and sign

The [endpoint bounds on the fast state](BFSS-Fast-Phase.md#theorem-1-fast-transport-through-the-encounter) give
$$
\begin{split}
\|\Xi(-t_0)-J F_{-t_0}\|
 +\|\Xi(t_0)-e^{i\eta^3}J F_{t_0}\|
         \le C_f(\eta S^{-2}+b^{-1}) .
\end{split}
\tag{14}
$$
In matching, the normalized initial or final Gaussian of frequency $\omega r_*$ and the parallel spin section at $n_*$ differ from the actual ones at $c$ by $C|c-c_*|/r_*$ in fiber norm. This follows by differentiating the normalized frequency ratio and the smooth spin section. The real Gaussian is frame independent. The reflected lobe has the same phase by the ordinary fast exchange rule. The envelope tails and normal cutoff changes have the bounds above.

Choose
$$
S=(b\eta^2)^{1/3},\qquad
t_0=\omega^{-1} b^{-2/3}\eta^{-1/3}.
$$
By (2), $S\to\infty$, $t_0\to0$, and $\eta S^{-2}=b^{-2/3}\eta^{-1/3}$. The four terms of (10) are bounded by $C b^{-2/3}\eta^{-1/3}$ using $P=\omega b^2\eta$ and $b\eta^5\to\infty$. In particular the last term is the square of the small third term. Combining (10), (12) by unitarity, and (14), gives
$$
\| W_- F_{b,P}-e^{i\eta^3} W_+ F_{b,P}\|
      \le C_f(\eta^4+b^{-2/3}\eta^{-1/3}).
$$
Apply $W_+^*$ and use $b^{-2/3}\eta^{-1/3}/\eta^3=(b\eta^5)^{-2/3}$. This proves (3) with its stated sign. The integral (4) uses $\int_\mathbb R(1+s^2)^{-7/2}ds=16/15$. $\square$

The argument controls the collision operator on the indicated translated and boosted packets. It makes a specific test of the inverse-seventh-power gravitational velocity term. Further terms, including spin dependence and quantum corrections, can enter outside this precision. The physical Hilbert norms in (3) include all the outgoing angular channels.
