# The infrared annulus spectrum of finite BFSS matrices

At large radius, the threshold of the Hamiltonian can be zero in many rotation sectors. The next question is how much energy survives **on the scale of the inverse squared radius**. There is an exact answer for every finite matrix size. In the physical singlet, the first level comes from degree two and its multiplicity counts unordered two-block partitions. The result gives a sharp exterior inequality and a bound on the size of the unique threshold bound state.

## 1. An explicit spectrum

Use the [physical space, rotation action, trace norm and proper cluster partitions](BFSS-Cluster-Thresholds.md#1-operator-and-channels) of the undeformed relative Hamiltonian $H_N$, $2\le N<\infty$. Put $r=|X|$, $\mathfrak q_N[F]=\|Q_v F\|^2$ for any unit spinor $v$. For $0<A<\infty$ impose Dirichlet conditions on both sides of
$$
R<r<e^A R.
$$
Let $\Lambda$ specify a single physical $\operatorname{Spin}(9)$ type, or all types. Consider the successive min-max values in that space of
$$
\mathcal L_R[F]=\frac{\mathfrak q_N[F]}{\|F/r\|^2}.
\tag{1}
$$
This is the eigenvalue problem $H_N F=\lambda r^{-2}F$ on the annulus. It has compact resolvent in the indicated weighted norm by ellipticity on each fixed bounded annulus. Count dimensions of physical spaces, including magnetic multiplicities. A missing level has value $+\infty$.

For a proper unordered partition $\pi=(n_1,\ldots,n_k)$ put $d_\pi=9(k-1)$ and
$$
m_{\pi,\ell}^{\Lambda}
=\dim\left(
 \left[\mathcal Y_\ell(Z_\pi)\otimes\mathcal S_\pi\right]^{\mathfrak P_\pi}
 \right)_\Lambda,\qquad
a_{\pi,\ell}=\ell+\frac{d_\pi-2}{2}.
\tag{2}
$$
Here $\mathcal Y_\ell$ denotes the degree $\ell$ spherical harmonics, $\mathcal S_\pi$ the center Clifford module, and $\mathfrak P_\pi$ acts by the equal-block exchanges of the cluster theorem. All the internal zero spaces are one-dimensional even singlets. Their tensor product adds no representation factor.

### Theorem 1. Annulus levels

As $R\to\infty$, **each** min-max value tends to the corresponding member of the ordered multiset
$$
\boxed{\quad
\frac12\left(a_{\pi,\ell}^2+\frac{j^2\pi_{\rm circ}^2}{A^2}\right),
\qquad j=1,2,\ldots,\quad\ell=0,1,\ldots,\quad
\text{multiplicity } m_{\pi,\ell}^{\Lambda}.
\quad}
\tag{3}
$$
We write $\pi_{\rm circ}$ for the circle constant to distinguish the partition index. The union is over proper partitions. For the ordinary Dirichlet problem with quotient $R^2\mathfrak q_N[F]/\|F\|^2$ the limiting spectrum is that of the direct sum of $-\Delta_{Z_\pi}/2$ on $1<|c|<e^A$, with the same fibers, symmetries and boundary conditions.

### Theorem 2. Exact exterior Hardy constant

As a consequence,
$$
\boxed{\quad
\lim_{R\to\infty}\inf_{\substack{0\ne F\ \mathrm{in}\ \Lambda\\
                         \mathrm{supp}\, F\subset\{r>R\}}}
 \frac{\mathfrak q_N[F]}{\|F/r\|^2}
=C_\Lambda=\frac12\min_{m_{\pi,\ell}^{\Lambda}>0}a_{\pi,\ell}^2 .
\quad}
\tag{4}
$$
Compact form tests suffice. The empty minimum gives $+\infty$. In particular, for all finite $N\ge2$,
$$
C_{\rm all}=\frac{49}{8},\qquad
C_{\rm singlet}=\frac{121}{8}.
\tag{5}
$$
In the singlet the lowest level of (3) has multiplicity $\lfloor N/2\rfloor$. An arbitrarily small loss in (4) is allowed for fixed exterior radius. Equality at a particular finite radius is a separate issue.

## 2. Passing the whole annulus problem to the center spaces

We use [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Theorem 1.1, Propositions 5.2, 6.3 and 6.5, and Lemmas 5.3 and 6.4. Work at mass zero. Under the unitary dilation $X=R x$ the charge becomes $R^{-1}D_v(h,0)$ with $h=R^3$, and the denominator in (1) acquires the same $R^{-2}$ as the numerator. We now work on the fixed annulus in $x$.

**Compactness and lower bound.** Take a finite family of test sequences with bounded norm and bounded scaled energy, extended by zero. The weighted and ordinary norms are uniformly equivalent on this annulus. Use the fixed spinor of OpenAI's extraction. After simultaneous subsequence extraction each vector has profiles $f_\pi$ on the proper commuting strata with
$$
\begin{split}
\lim\|F/R_x\|^2&=\sum_\pi\|f_\pi/|c|\|^2,\qquad R_x=|x|,\\
\lim\|F\|^2&=\sum_\pi\|f_\pi\|^2,\qquad
\liminf\|D_v(h,0)F\|^2\ \ge\ \tfrac12\sum_\pi\|\nabla_c f_\pi\|^2 .
\end{split}
\tag{6}
$$
Indeed the polarized norm measures of Proposition 6.3 exhaust the annulus, which is compact and avoids full collapse. They can be tested against $R_x^{-2}$ on the annulus. The lower bound follows by charge duality in Proposition 6.5 and the abelian Clifford square. The resulting functions are in full $H^1$ across coincidences by Lemma 6.4. They vanish outside the closed annulus, hence have Dirichlet traces on both components of its boundary. The statements hold also for linear combinations of the finite family: use the polarized norm assertion and test the combined charge by duality on the same extraction.

The rotation projection here may use **all** of $\operatorname{Spin}(9)$. To see this extension of the massive subgroup statement in Lemma 5.3, rotate the separating axis and the slice together at mass zero. The center fast section constructed under **A compatible phase** in OpenAI §4.2 is $\operatorname{Spin}(9)$-equivariant on each cross-block plane, and the product lines are even. Every internal kernel is a rotation singlet. The same change of slice therefore gives, for each fixed $g$, leading lifts $J_h$ with
$$
\|U_g J_h f-J_h U_g^{\rm cen} f\|\to0
\tag{7}
$$
on smooth tests off coincidences. One may choose the lifts bounded on the whole $L^2$ space of the compact, rotation-saturated test support using finitely many charts, cutoffs, normalized fast sections and normalized rescaled internal kernels. Thus the character integral for the isotypic projector passes through (7) by dominated convergence. The test overlaps (6.4) of OpenAI consequently give profiles of the same type whenever the physical sequence has that type. This use of symmetry concerns the leading lift. An individual corrected lift can depend on the chosen spinor.

**Upper bound.** Conversely smooth center tests compactly supported in the open annuli and off the collisions are a form core. One may remove tubes of width $\epsilon$ about each coincidence in a smooth test at squared gradient cost $O(\epsilon^7)$ by codimension nine, then project to the exchange and rotation symmetries. Internal kernels are the actual normalized zero states. Use the corrected lifts of OpenAI Proposition 5.2 on a fixed finite family of such tests. Their mass and energy matrices converge to those in (6), with equality for the energy limit by the graph-output estimate there. The leading measures concentrate at the prescribed center supports. Choose small fixed slice cutoffs, or multiply by a scaled smooth radial cutoff equal to one on a neighborhood of those supports and supported in the open annulus. In the latter construction the derivative error tends to zero by concentration, and the output concentrates there too. This enforces the Dirichlet condition.

Project to the required physical type if necessary. Equation (7) and norm closeness to the leading lifts show that this changes each lifted vector by $o(1)$ in norm, also in the weighted norm. The energy can only decrease on every linear combination, since the massless **square** commutes with the projection. This gives the upper min-max bound.

For the reverse inequality take the first $p$ orthonormal eigenvectors in the denominator norm on a subsequence with bounded $p$th value tending to its lower limit. By (6) they give $p$ orthonormal profiles, and every combination has limit form at most this lower limit times its squared norm. This proves the lower min-max bound, including divergence if there are too few limiting states. The same proof works with ordinary norm in place of weighted norm.

## 3. Separation and optimality

In the weighted problem expand in center harmonics. For $s=|c|$, $d=d_\pi$, a radial coefficient has the form $s^{-(d-2)/2}u(\log s)$. Its denominator is $\int_0^A|u|^2 dx$ and its energy is
$$
\frac12\int_0^A\left(|u'|^2+
  \left[\frac{(d-2)^2}{4}+\ell(\ell+d-2)\right]|u|^2\right)dx .
$$
The cross term integrates to zero by the two Dirichlet boundaries. This proves (3).

For (4) use a partition in squares on $\log r$ by smooth functions supported on intervals of length $A$, with total squared derivative at most $C/A^2$. The kinetic localization loss is at most $C\|F/r\|^2/(2A^2)$. For fixed $A$ every piece meeting an exterior test starts at a radius at least $e^{-A}R$. Thus all pieces obey the first-level lower bound from Theorem 1 up to any prescribed error when $R$ is large. Take $R\to\infty$ then $A\to\infty$. The upper bound uses a single annulus arbitrarily far out and then lets $A\to\infty$. This also deals with an infinite minimum.

For two blocks $d=9$. The center spin module is $44\oplus84\oplus128$, with the first two summands even. The [spherical harmonic computation](BFSS-Open-Channels.md#6-finite-representation-rule) gives precisely one singlet through $\ell=2$ and the $44$, with or without equal-block exchange. Its $a$ is $11/2$. All higher block counts have $d\ge18$ and $a\ge8$. There are exactly $\lfloor N/2\rfloor$ unordered two-block partitions. Without rotation restriction the constant spherical harmonic times an even spinor is allowed for two blocks and gives $a=7/2$. This proves (5). $\square$

The [cluster moment theorem](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate) uses the singlet value. The precise count in (3) also distinguishes the energy cost of a small radial interval from that of the entire exterior.
