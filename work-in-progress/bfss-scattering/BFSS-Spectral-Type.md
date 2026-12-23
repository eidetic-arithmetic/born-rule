# Spectral type of the relative BFSS Hamiltonian at every finite size

This paper removes the restriction to two colors in the exclusion of singular continuous spectrum. We use the supersymmetric dilation form and induction over the **actual point spectra** of smaller blocks. An excited normalizable pair can therefore contribute a new threshold even if it is embedded in the continuum of its own system.

## 1. Thresholds and results

For the massless relative physical Hamiltonians $H_N$ use the [cluster space conventions](BFSS-Cluster-Thresholds.md#1-operator-and-channels), including $H_1=0$. Define
$$
\begin{split}
\mathcal T_N&=\bigcup_{\pi\ {\rm proper}}
  \left\{\sum_{a=1}^{k}e_a:e_a\in\sigma_{\rm p}(H_{n_a})\right\},\\
\mathcal S_N&=\mathcal T_N\cup\sigma_{\rm p}(H_N),\qquad
\mathcal T_1=\varnothing,\quad \mathcal S_1=\{0\}.
\end{split}
\tag{1}
$$
No rotation type is fixed. These threshold sets serve the positive-commutator estimate. The first continuum in a prescribed type still uses the [type and exchange test](BFSS-Cluster-Thresholds.md#6-reducing-the-threshold-to-normalizable-subclusters).

### Theorem 1. Spectral decomposition

At every fixed finite $N\ge2$:

1. The singular continuous subspace is zero. The absolutely continuous spectrum as a closed set is $[0,\infty)$.
2. Both sets in (1) are closed and countable. Eigenvalues outside $\mathcal T_N$ have finite multiplicity and can accumulate at finite energies only in $\mathcal T_N$. In particular the number of eigenstates through any bounded energy at **size two** is finite even after summing over all rotations, by [the point gap at zero](BFSS-Point-Gap.md#theorem-1-gap-in-the-point-spectrum).
3. For any compact interval in $(0,\infty)\setminus\mathcal S_N$ and $s>1/2$, the weighted resolvent
   $$
   \langle A\rangle^{-s}(H_N-z)^{-1}\langle A\rangle^{-s},\qquad
   A=-i\big(X\cdot\partial_X+9(N^2-1)/2\big)
   $$
   has norm-continuous boundary values from either half-plane there. Here $\langle A\rangle=(1+A^2)^{1/2}$.

In particular some punctured interval $(0,E_N)$ is purely absolutely continuous. This is a statement about spectral type. The [separate propagation argument](BFSS-Completeness.md#theorem-1-all-scattering-channels) identifies this subspace by freely separating bound clusters.

### Theorem 2. Lower bound on the dilation form

For any closed subset $S$ of $[0,\infty)$ containing zero write
$$
d_S(E)=E-\max(S\cap[0,E]).
$$
Let $B_N$ denote the Hamiltonian dilation form [(1) of the regularity theorem](BFSS-Dilation-Regularity.md#theorem-1-a-norm-hölder-derivative), avoiding any use of the unbounded generator on a spectral packet. For $E\ge0$, $\|u_j\|=1$ and $\|(H_N-E)u_j\|\to0$,
$$
\begin{split}
\liminf_j B_N[u_j]&\ge 2d_{\mathcal T_N}(E)
                      &&\text{if }u_j\rightharpoonup0,\\
\liminf_j B_N[u_j]&\ge 2d_{\mathcal S_N}(E)
                      &&\text{in general}.
\end{split}
\tag{2}
$$
The lower bound measures the distance to the nearest threshold **from below**. We prove both theorems by induction, including the closedness assertions.

## 2. Passing the estimate to slow products

Size one has the trivial second estimate of (2). Suppose the results are available at all smaller sizes. In (1) we may use $\mathcal S_{n_a}$ in place of $\sigma_{\rm p}(H_{n_a})$ with no change of the union. Indeed a threshold of a block is itself a sum of smaller point energies and its insertion refines the proper partition. The resulting sums form a closed countable set because every summand is nonnegative, each smaller set is closed and countable, and there are finitely many partitions. Hence $\mathcal T_N$ has these properties.

For a slow channel $H_s=h_c+\sum_a H_{n_a}$ write
$$
B_s=2 h_c+\sum_a B_{n_a},\qquad h_c=-\Delta_{Z_\pi}/2 .
$$
This form identity is [the direct sum rule](BFSS-Dilation-Regularity.md#4-hölder-regularity-and-the-hamiltonian). We may work on the labeled channel before imposing exchange. We claim
$$
\liminf_j B_s[f_j]\ge 2d_{\mathcal T_N}(E)
\tag{3}
$$
for unit vectors $f_j$ spectrally supported in $[E-\epsilon_j,E+\epsilon_j]$ of $H_s$, $\epsilon_j\to0$.

Here are the details for the joint spectral localization. Put $d_a=d_{\mathcal S_{n_a}}$. These functions are nonnegative and lower semicontinuous, since a convergent sequence of preceding thresholds has a limit in the closed set. On $[0,E+1]$ approximate them from below by increasing continuous functions $d_{a,l}$, for example by taking the infimum of $d_a(y)+l|x-y|$ over that interval. For fixed $l$ and any $\tau>0$, the induction hypothesis implies on every sufficiently short energy interval in $[0,E+1]$
$$
B_{n_a}\ \ge\ 2d_{a,l}(H_{n_a})-\tau
\tag{4}
$$
as a form on its spectral range. Otherwise shrinking intervals and unit violating vectors give, after taking a subsequence of centers, an approximate eigenvector contradiction to (2) and continuity of $d_{a,l}$. This includes zero and singleton factors.

For factor $a$ diagonalize its spectator energy $h_c+\sum_{b\ne a}H_{n_b}$. At almost every value the remaining spectral interval has width at most $2\epsilon_j$, so (4) applies, including with multiplicity. The integral of the forms is justified by the bounded total energy support and graph continuity of the individual forms. Thus $B_s[f_j]$ is at least the integral of $2e_c+2\sum_a d_{a,l}(e_a)$ in the joint spectral measure, minus $k\tau$. After a subsequence the probability measures converge weakly on a compact cube to a measure on $e_c+\sum e_a=E$. Let $\tau\to0$ and $l\to\infty$. At each limiting energy tuple,
$$
e_c+\sum_a d_a(e_a)
 =E-\sum_a\max(\mathcal S_{n_a}\cap[0,e_a])\ \ge\ d_{\mathcal T_N}(E)
$$
by the refinement observation. This proves (3) on a subsequence realizing the lower limit.

## 3. Weakly null charge packets

Use a unit spinor and the charge $Q$ with $Q^2=H_N$. Write $M$ for its quadratic multiplier and
$$
B_Q(u,w)=\langle u,Qw\rangle-3m_Q(u,w).
$$
This is continuous on the charge graph by the [bilinear bound](BFSS-Point-Gap.md#3-a-bilinear-estimate-across-different-dilations). We first prove that for a real $\lambda\ne0$ and unit $u_j\rightharpoonup0$ with $\|(Q-\lambda)u_j\|\to0$,
$$
\liminf_j 2\lambda B_Q[u_j]\ \ge\ 2 d_{\mathcal T_N}(\lambda^2).
\tag{5}
$$

**Localization.** The norm on each fixed ball tends to zero by local ellipticity and compactness. We may remove an interior cutoff at radii increasing sufficiently slowly with $j$ with an error tending to zero in graph norm, by the charge equation and product rule. Use the [invariant angular and radial partition in squares](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) at large radius. The sum of the squared localized residuals tends to zero by the $O(1/r)$ derivative bound. Also the sum of the localized $B_Q$ is exactly the original one since all commutator terms from the cutoffs sum to zero. These identities hold by the charge product rule and approximation. The bound
$$
|B_Q[u]|\le C\|u\|\|Qu\|
$$
ensures absolute summability. Thus it suffices to prove (5) for normalized pieces on single shells and angular patches with residuals tending to zero. In detail, discard pieces with relative residual exceeding a tolerance tending to zero more slowly than the root of the squared residual sum. Their mass and summed form contribution tend to zero by Cauchy–Schwarz. If (5) failed a normalized remaining piece would still violate it by a fixed amount.

A patch away from commuting matrices is impossible by quartic growth. On the remaining patch all cross separations are comparable to the shell radius $R\to\infty$. Apply [the physical projection](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) with notation $\psi=T_0\eta+\psi_\perp$. We obtain
$$
\|\eta\|\to1,\qquad \|(Q_s-\lambda)\eta\|\to0,\qquad
\|\psi_\perp\|=O(R^{-1/2}).
$$
The complementary estimate gives more in this setting. By the forward charge estimate on $T_0\eta$ in [the same proof](BFSS-Uniform-Projection.md#3-projection-and-the-complementary-estimate),
$$
Q^{\rm ext}\psi_\perp=\lambda\psi_\perp+o(1),
\qquad
\sqrt R\,\|\psi_\perp\|+\|M\psi_\perp\|=o(1).
\tag{6}
$$
For the first assertion note that $\|p_b\eta\|=O(\sqrt R)$ by the bounded slow charge and the linear fermion bound on this patch. For the second use [complementary coercivity](BFSS-Uniform-Projection.md#2-coercivity-despite-large-frequency-ratios) and the multiplier estimate as in [(7) of the regularity proof](BFSS-Dilation-Regularity.md#2-localization-at-a-large-nonabelian-radius). More explicitly the internal bracket norm and the first fast oscillator norm times $\sqrt R$ now tend to zero. The polynomial extension of the quadratic normal term on the part outside the tube acts only on the subtracted ground section and costs $O(R^{-1})$ there.

By (6) all terms of the multiplier pairing containing a complementary component vanish. On the ground projection the linear normal term vanishes by parity and the quadratic term costs $O(R^{-1})$. Consequently
$$
B_Q[u_j]=B_{Q_s}[\eta]+o(1).
\tag{7}
$$
Keep in $\eta$ only the slow charge spectrum in $[\lambda-\epsilon_j,\lambda+\epsilon_j]$, choosing $\epsilon_j\downarrow0$ slowly enough that the deleted part tends to zero in the slow charge graph. This is possible by the small residual. Normalize the retained part to $f_j$. Then (7) is unchanged up to $o(1)$, and
$$
2\lambda B_{Q_s}[f_j]=B_s[f_j]+o(1)
$$
since $(Q_s-\lambda)f_j$ now tends to zero in the charge graph. The slow squared energies lie in shrinking intervals about $\lambda^2$. Equation (3) proves (5) for either sign of $\lambda$.

## 4. Returning to the Hamiltonian

For $E>0$ set $\lambda=\sqrt E$ and decompose a weakly null approximate Hamiltonian eigenvector into
$$
u^\pm=\tfrac12(u\pm Q u/\lambda).
$$
Then $u^\pm$ are weakly null since $Qu$ is bounded and converges weakly to zero by testing on $D(Q)$. They satisfy $(Q\mp\lambda)u^\pm=\pm(H_N-E)u/(2\lambda)$, and their squared norms sum to $1+o(1)$. The exact identity
$$
B_N[u]=2\lambda\big(B_Q[u^+]-B_Q[u^-]\big)
$$
follows by expanding $B_Q(Qu,u)+B_Q(u,Qu)$. Apply (5) on each part whose norm stays bounded below along a subsequence. Parts tending to zero vanish in graph norm. This proves the first line of (2) for $E>0$. At $E=0$ the norms of $Qu,H_Nu$ tend to zero and the graph pairings in (1) of the regularity paper give $B_N[u]\to0$.

Consequently no infinite orthonormal sequence of eigenvectors can have energies tending to a point outside $\mathcal T_N$. Indeed every eigenvector has $B_N[u]=0$: for $E>0$ use [the charge virial identity](BFSS-Point-Gap.md#4-the-virial-identity) on the two charge components, and for $E=0$ use $Qu=0$. This proves finite multiplicity and the asserted restriction on accumulation. Separability makes the point spectrum countable, and now $\mathcal S_N$ is closed.

For the second line of (2) pass on a subsequence attaining the lower limit to a weak limit $u$. It belongs to the eigenspace at $E$ or is zero, by the approximate equation. Subtract it. The difference converges weakly to zero also in the Hamiltonian graph, so the cross terms with $u$ tend to zero. Its squared norm tends to $1-\|u\|^2$. The first estimate of (2) applies after normalization if this is positive, and otherwise the difference tends to zero in graph norm. Since $B_N[u]=0$ and $d_{\mathcal S_N}(E)=0$ if the weak limit is nonzero, this proves (2) in all cases and completes the induction.

## 5. Resolvent boundary values from a positive commutator

For $E>0$ outside $\mathcal S_N$, (2) implies a strictly positive lower bound for $B_N$ on the spectral range of a small interval about $E$. Otherwise shrinking intervals would give a contradiction. Use the bounded operator
$$
K=(H_N+1)^{-1}
$$
and generator $G=-A$. By [the norm Hölder derivative theorem](BFSS-Dilation-Regularity.md#theorem-1-a-norm-hölder-derivative), the derivative $F=[K,iG]$ of $e^{-itG}K e^{itG}$ at zero is $K B_N K$, in the sense of (1) there. It has norm Hölder dependence under this conjugation. On the spectral range of a sufficiently small interval about $e=(E+1)^{-1}$,
$$
P F P\ge c P,\qquad c>0 .
\tag{8}
$$
We include the positive-commutator argument to specify precisely the regularity used.

**Abstract calculation.** Suppose $K$ is bounded self-adjoint, $G$ self-adjoint, and the conjugates of $K$ have a norm derivative given by the conjugates of a bounded $F$ with Hölder exponent $\gamma>0$. Suppose (8) holds on an open interval. For $x$ in a compact inner interval and $0\le y\le1$ set $z=x+iy$. Smooth $F$ along the unitary group at scale $\epsilon$ by convolution with a real smooth compactly supported probability density. Call the result $F_\epsilon$. By subtraction of the value at zero in the differentiated kernels,
$$
\|F_\epsilon-F\|+\epsilon\|\partial_\epsilon F_\epsilon\|
       +\epsilon\|[F_\epsilon,iG]\|\le C\epsilon^\gamma .
$$
For all sufficiently small $\epsilon>0$ we have
$$
F_\epsilon\ge c_0-C_0(K-x)^2
$$
uniformly in $x$, by splitting at $P$ in (8), absorbing the mixed term and bounding the complement by the squared distance from $x$. Consider $L=K-z-i\epsilon F_\epsilon$. For $g=Lu$,
$$
\|(K-x)u\|^2\le 2\|g\|^2+C\epsilon^2\|u\|^2
$$
by $\|(K-z)u\|\ge\|(K-x)u\|$. The imaginary part of the pairing with $u$ now gives after absorption
$$
\|u\|^2\le C\left(\epsilon^{-1}|\langle u,g\rangle|+\|g\|^2\right).
\tag{9}
$$
This also holds for the adjoint, with the opposite imaginary sign. Thus $L$ is invertible by closed range and trivial adjoint kernel, and $\mathcal R=L^{-1}$ has norm at most $C/\epsilon$.

Take $1/2<s\le1$ and set $W_\epsilon=\langle G\rangle^{-s}\langle\epsilon G\rangle^{s-1}$, $Y_\epsilon=W_\epsilon\mathcal R W_\epsilon$. Functional calculus gives
$$
\|W_\epsilon\|\le1,\quad
\|G W_\epsilon\|+\|\partial_\epsilon W_\epsilon\|\le C\epsilon^{s-1}.
$$
By (9),
$$
\|\mathcal R W_\epsilon\|+\|\mathcal R^* W_\epsilon\|
   \le C(1+\epsilon^{-1/2}\|Y_\epsilon\|^{1/2})=:J_\epsilon .
$$
Differentiating $\mathcal R$ gives $i\mathcal R(F_\epsilon+\epsilon\partial_\epsilon F_\epsilon)\mathcal R$. Use
$$
[\mathcal R,iG]=-\mathcal R\big(F-i\epsilon[F_\epsilon,iG]\big)\mathcal R
$$
to replace the middle $F$. This identity follows by differentiating bounded conjugates and the inverse, and the commutator paired with the two weights costs at most $2\|G W_\epsilon\|J_\epsilon$. The result is
$$
\|\partial_\epsilon Y_\epsilon\|\le
 C\left(\epsilon^{s-1}J_\epsilon+\epsilon^\gamma J_\epsilon^2\right)
 \le C\big(\epsilon^{s-3/2}+\epsilon^{\gamma-1}\big)(1+\|Y_\epsilon\|).
\tag{10}
$$
Both powers are integrable. Starting at a fixed small positive $\epsilon$ the integral inequality gives a uniform bound on $Y_\epsilon$, then norm convergence as $\epsilon\downarrow0$, uniformly over the closed rectangle of $z$. For fixed $\epsilon$ the function is norm continuous there. For $y>0$ the limit is $\langle G\rangle^{-s}(K-z)^{-1}\langle G\rangle^{-s}$, since $W_\epsilon$ converges in norm to $\langle G\rangle^{-s}$ and the unsmoothed resolvent exists. This proves norm-continuous boundary values. Adjoint gives the other side. Bounded additional weights cover $s>1$.

**Conclusion.** Use the elementary identity
$$
(H_N-z)^{-1}=-(1+z)^{-1}I-(1+z)^{-2}
                       (K-(1+z)^{-1})^{-1}.
$$
This transfers the boundary values to the interval in Theorem 1, with either half-plane allowed. The associated spectral measures on that interval are absolutely continuous on the dense range of $\langle A\rangle^{-s}$ by the Poisson kernel formula, hence on the whole space by closure. The exceptional set $\mathcal S_N$ is countable, so cannot carry singular continuous measure. Finally the [threshold-cluster wave operators](BFSS-Cluster-Wave-Operators.md#theorem-1-scattering-states) have nonzero free center channels with absolutely continuous spectrum $[0,\infty)$ at every size $N\ge2$. This proves Theorem 1. $\square$

The [forward comparison for arbitrary internal eigenfunctions](BFSS-Completeness.md#2-forward-comparison-for-every-internal-eigenstate) includes positive-energy eigenstates without imposing spatial moment bounds.
