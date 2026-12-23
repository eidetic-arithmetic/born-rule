# A global infrared resolution of the finite BFSS Hamiltonian

We compare the full low-energy resolvent in operator norm with a direct sum indexed by the integer partitions of $N$. This includes the completely collapsed particle. No position cutoff or tightness hypothesis on the incoming sequence is imposed. In particular the comparison has to see a state whose different pair distances grow at entirely different speeds.

## 1. Statement and interpretation

Use the massless [physical relative Hamiltonian and cluster conventions](BFSS-Cluster-Thresholds.md#1-operator-and-channels), at any fixed $N\ge2$. For each size $n$ choose a unit vector in the unique even singlet kernel from [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Theorem 1.1. For size one use $1\in\mathbb C$. Put
$$
\mathscr K=\mathbb C\ \oplus\
 \bigoplus_{\pi\ {\rm proper}} L^2(Z_\pi;\mathcal S_\pi)^{\mathfrak P_\pi},
\qquad
H_* = 0\ \oplus\ \bigoplus_\pi -\tfrac12\Delta_{Z_\pi}.
$$
The sum uses unordered partitions and equal-size exchange on each summand. For a real unit spinor $v$ let $D_*$ be zero on $\mathbb C$ and the corresponding free center charge on each proper summand. Thus $D_*^2=H_*$. Define $J:\mathscr K\to\mathcal H_N$ by adding the following fixed identifications:
* On $\mathbb C$ insert the exact normalized zero state of size $N$.
* On a proper summand tensor with the product $\Phi_\pi$ of internal zero states and use the [uncorrected scalar-center lift](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation), with cutoff at small $d$ and tube radius a sufficiently small fixed multiple of $d=(\sum_{a<b}|c_a-c_b|^{-2})^{-1/2}$.

This is bounded by the finite number of partitions. It is independent of $v$ and of the scaling parameter.

### Theorem 1. Operator norm comparison

There are $C<\infty$, $\alpha>0$ depending on the fixed size and identifications such that for $\rho\ge2$,
$$
\boxed{
\begin{split}
\|(\rho Q_v\pm i)^{-1}-J(\rho D_*\pm i)^{-1}J^*\|&\le C\rho^{-\alpha},\\
\|(\rho^2 H_N+1)^{-1}-J(\rho^2 H_*+1)^{-1}J^*\|&\le C\rho^{-\alpha}.
\end{split}}
\tag{1}
$$
The estimates are uniform in the unit spinor by rotation covariance (the spinor sphere is a single orbit), or by the uniform fast estimates. In particular for every continuous function $g$ vanishing at infinity on $[0,\infty)$,
$$
\|g(\rho^2 H_N)-J g(\rho^2 H_*)J^*\|\longrightarrow0 .
\tag{2}
$$
After the center dilation $U_\rho$ dividing momenta by $\rho$ and acting trivially on $\mathbb C$, the comparison in (2) reads $(JU_\rho)g(H_*)(JU_\rho)^*$. Thus the same simple free operator describes the entire infrared window. Sharp spectral projections at positive energies and the spectral type of each finite-scale operator are separate questions.

The main work is to show that normalized states with $\|Q_v\Psi\|\le1/\rho$ are uniformly represented by slow packets, including when their norm escapes every fixed scaled ball. We first prove an estimate for the mass between distances to successive lower-dimensional parts of the commuting locus.

## 2. Distances and a weighted estimate on a tube

Let $\mathcal C_k$ consist of commuting tuples with at most $k$ distinct joint eigenvalue vectors, and $\delta_k(X)$ their Euclidean distance from $X$. Thus $\delta_1=|X|$ and $\delta_N$ is distance to all commuting tuples. We use the [uniform projection and fourth-power bound](BFSS-Uniform-Projection.md).

For $k\ge2$, on $\delta_k\le\epsilon_0\delta_{k-1}$ with $\delta_{k-1}>0$ and $\epsilon_0$ small, the nearest tuple has exactly $k$ distinct joint centers and lies in a unique unordered partition stratum. In its perpendicular coordinates,
$$
\delta_k^2=|Y|^2+|z|^2,\qquad d\asymp\delta_{k-1}.
\tag{3}
$$
Indeed a nearest tuple exists by closedness, and merging its nearest two centers gives $\delta_{k-1}\le\delta_k+C_N d$. Conversely its own distance to $\mathcal C_{k-1}$ is at least $c_N d$, since a tuple closer than one third of the minimum pair separation must have a distinct center near each original center by the [color-vector comparison](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice). A minimizer has normal displacement and hence gives the stated coordinates. Two minimizers would be close compared to both minimum gaps, so the same projection argument matches their ranks and the tube injectivity gives equality. These arguments also prove (3) for a point specified in advance by a sufficiently small such normal displacement. Ties at coincident centers never enter the tube.

### Lemma 1. Joint internal exterior estimate

Let $R_Y=|Y|$ in the product of the internal spaces of a partition with at least one nonsingleton. On the slow physical space, with center variables as spectators in internal estimates,
$$
\|\eta\|\le C\big(\|R_Y Q_s\eta\|+\|\mathbf1_{R_Y\le B}\eta\|\big)
\tag{4}
$$
for fixed $B,C$. It suffices to consider compactly supported tests.

First, on sufficiently large $R_Y$ the slow form dominates $2\|\eta/R_Y\|^2$. Here are details to keep the constant above $1/2$ regardless of the number of factors. Put $u_i=|Y_i|/R_Y$ for the nonsingletons, so $\sum_i u_i^2=1$. Choose a smooth cutoff $\theta$ zero through $1$ and one beyond $2$, between zero and one. Normalize $b_i=u_i^2\theta(u_i/\epsilon)$ by the Euclidean length of the list to get a partition in squares $\chi_i=b_i/|b|$. For sufficiently small fixed $\epsilon$, $|b|$ is bounded below by a positive constant depending on the number of factors. On the support of $\chi_i$ the $i$th radius is at least $\epsilon R_Y$. By [the all-types exterior inequality](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant), the form of $\chi_i\eta$ is at least $5\|\chi_i\eta/|Y_i|\|^2$ there for sufficiently large $R_Y$, by using the $i$th factor only. The estimate is on labeled slow variables before imposing permutations, since a particular $\chi_i$ may distinguish equal blocks.

The squared gradients satisfy
$$
\sum_i|\nabla\chi_i|^2
 \le\frac{\sum_i|\nabla b_i|^2}{|b|^2}
 \le4\sum_i\frac{\chi_i^2}{|Y_i|^2}+\frac{C_N\epsilon^2}{R_Y^2}.
$$
Indeed $|\nabla u_i|\le R_Y^{-1}$, and on the transition $u_i\le2\epsilon$ the entire differentiated square is $O(\epsilon^2/R_Y^2)$. The kinetic localization costs half this bound and $\sum_i\chi_i^2/|Y_i|^2\ge R_Y^{-2}$. Taking $\epsilon$ small proves the claimed exterior inequality. Apply it to $R_Y\eta$ for exterior support, commuting $R_Y$ past $Q_s$ at norm cost $\|\eta\|/\sqrt2$ by the Clifford symbol. This gives (4) there. A fixed inner cutoff gives (4) in general.

### Lemma 2. A separated annulus of internal sizes

There are constants $L_0,B_0,C$ depending only on $N$ such that physical tests supported in
$$
L\le\delta_k\le U,\qquad \delta_{k-1}\ge B_0 U,\qquad U\ge L\ge L_0
$$
obey
$$
\|\Psi\|\le C\|\delta_k Q_v\Psi\|.
\tag{5}
$$
For $k=1$ omit the second restriction. The constant is independent of $U/L$.

For $k=1$ use the [exterior Hardy constant](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant) on $r\Psi$ and the same commutator argument. For $k\ge2$ use (3) on each component. The partitions are locally constant there and we can use a slightly larger open tube, so restricting to a partition introduces no derivative errors. Set $S=\|\delta_k Q_v\Psi\|$ on that component. The charge output is supported there as well and $\|Q_v\Psi\|\le S/L$. In [the uniform projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) take $D=c_N B_0 U$ with sufficiently small fixed $c_N>0$. For $\eta=T_0^*\psi$ it gives
$$
\begin{split}
\|(1-P)\psi\|&\le C D^{-1/2}(S/L+D^{-1}\|\Psi\|),\\
\|R_Y Q_s\eta\|&\le S+C(U/D)\big(\|\Psi\|+D^{-1/2} S/L\big).
\end{split}
$$
For the second line $R_Y$ passes through the fast projection, is at most $\delta_k$ on the original support and is at most $U$ on the slow support. Where $R_Y\le B$ the original support requires $|z|\ge L/2$ for $L$ large. Thus the norm of $\eta$ there is at most $C (L\sqrt D)^{-1}\|\Psi\|$ by the first moment of the fast section. Apply (4), or just this last bound on the whole slow space if all blocks are singletons. In $\|\Psi\|\le\|\eta\|+\|(1-P)\psi\|$ absorb the terms proportional to $\|\Psi\|$ by taking $B_0,L_0$ successively large. This proves (5). Compact approximation extends both lemmas to graph cutoffs, with a harmless enlargement of the intervals.

## 3. Excluding intermediate sizes with a power bound

For $\|\Psi\|\le1$, $\|Q_v\Psi\|\le1/\rho$ set
$$
M_k(L,U)=\|\mathbf1_{\{L\le\delta_k\le U\}}\Psi\|,
\qquad M_0(L,U)=0 .
$$
There is $\beta>0$, uniform at fixed matrix size, for which
$$
\boxed{\qquad M_k(L,U)\le C_N\left(L^{-\beta}+(U/\rho)^\beta\right)
           \qquad(0<L\le U).\qquad}
\tag{6}
$$
Thus no logarithmically broad interval of diverging but submacroscopic distances carries a fixed fraction of the norm.

Choose $q>1$ large. Use a cutoff to $L/q\le\delta_k\le qU$ equal to one through the target interval, with $\delta_k$ times its gradient bounded by $C/\log q$. For $k\ge2$ also cut to $\delta_{k-1}\ge B_0 qU$, equal to one from $2B_0 qU$ on, with gradient bounded by $C/(B_0 qU)$. The distances are invariant and Lipschitz, so the charge product estimates apply. If $L\ge qL_0$, (5) and the product rule give
$$
M_k(L,U)\le C qU/\rho+\frac{C}{\log q}M_k(L/q,qU)
                 +C M_{k-1}(L/q,2B_0 qU).
\tag{7}
$$
The last term includes both the excluded part of the target and the derivative of the second cutoff since $\delta_{k-1}\ge\delta_k$. For $k=1$ there is only the first cutoff.

Fix $q$ with $\vartheta=C/\log q<1/2$, then $0<\beta<1$ with $\vartheta q^\beta<1$. Induct on $k$, taking the last term of (7) from the preceding bound. Iterate the middle term until the lower endpoint falls below $qL_0$ or the upper exceeds $\rho$. The geometric ratio for the proposed bound is $\vartheta q^\beta<1$, and at the stopping interval the trivial bound one is at most a fixed multiple of the expression in (6). The source $qU/\rho$ is bounded by $q(U/\rho)^\beta$ while $U\le\rho$. This proves (6). The use of the previous distance in (7) avoids a separation assumption in (6).

## 4. Uniform exhaustion by slow packets

We need an internal estimate modulo each exact kernel projection $P_n$. For a physical state of size $n$,
$$
\|(1-P_n)u\|\le C_n\|(1+|X|)Q_v u\|.
\tag{8}
$$
In fact the $k=1$ exterior estimate in Lemma 2, with fixed inner cutoff, bounds $\|u\|$ by the right side plus the norm on a fixed ball. The estimate extends to finite right side by cutting off at infinity: the weighted derivative error is bounded by a constant times the escaping $L^2$ tail. Subtract the kernel component. If (8) failed there would be unit vectors orthogonal to the kernel with weighted charge tending to zero. Local ellipticity and the charge bound give precompactness on every fixed ball, and the preceding inequality on differences gives global precompactness. Closedness forces a unit kernel vector orthogonal to itself. This proves (8), also with arbitrary spectators by integration.

Let $P_*$ be the projection on $\mathscr K$ keeping the scalar summand and center momenta $|p|\le\rho^{-2/5}$ on each proper partition. We claim that for every $\Psi$ as in Section 3,
$$
\exists f\in\operatorname{ran} P_*,\qquad
\|f\|\le C,\qquad\|\Psi-J f\|\le C\rho^{-\alpha_0}
\tag{9}
$$
for some $\alpha_0>0$. Write $L=\rho^{1/2}$, $U=\rho^{3/4}$ and use sufficiently large $\rho$. Localize by
$$
m_k=\xi(\delta_k/L)\big(1-\xi(\delta_{k-1}/U)\big)
$$
with the second factor omitted for $k=1$. Here $0\le\xi\le1$ equals one through 1 and vanishes from 2 on. The supports are disjoint since $2L<U$. If $\delta_N\le L$ and none of the distances is between $L$ and $2U$, exactly one multiplier is one, by taking the first distance $\le L$. The [fourth-power bound](BFSS-Uniform-Projection.md#theorem-2-fourth-power-bound) bounds the norm on $\delta_N>L$ by $C L^{-2}$. Thus for $\Psi_k=m_k\Psi$,
$$
\left\|\Psi-\sum_k\Psi_k\right\|\le C \rho^{-\beta/4},\qquad
\|Q_v\Psi_k\|\le C\left(\rho^{-1}+L^{-1}\rho^{-\beta/4}+U^{-1}\right).
\tag{10}
$$
Here we used (6) also on the first derivative support, and bounded the derivative of the second factor directly.

For $k=1$, (8) on $|X|\le 2L$ and (10) approximate $\Psi_1$ by the scalar summand with error $C\rho^{-\beta/4}$. For $k\ge2$ use (3) and split into unordered partition tubes. On each, $d\ge c_N U$. By Theorem 1 of the projection paper the fast error is $O(\rho^{-\beta/4})$ and
$$
\|Q_s\eta\|\le C\left(\rho^{-1}+L^{-1}\rho^{-\beta/4}+U^{-1}\right).
\tag{11}
$$
The support of $\eta$ satisfies $|Y|\le2L$. We may replace $T_0$ by the scalar-center line at cost $C L/U$ by [the fast section estimate](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes). The tube cutoff used by $J$ is one on the support of the original wave for large $\rho$, so cutting both sides of the approximation only decreases its error.

On the labeled slow space apply (8) to one internal factor at a time. Since the slow square is the sum of the nonnegative internal squares and the center kinetic term, this gives
$$
\|\eta-f_\pi\Phi_\pi\|\le C(1+L)\|Q_s\eta\|,\quad
 f_\pi=\langle\Phi_\pi,\eta\rangle_{\rm int},\qquad
\|\nabla_c f_\pi\|\le\sqrt2\,\|Q_s\eta\|.
\tag{12}
$$
For the first estimate use the orthogonal projections on the different factors, which commute, and the support bound for their individual charge outputs before any projection. The product projection respects exchange. Thus the tube identification of $f_\pi$ gives the required approximation before momentum cutoff. By (11)–(12) the norm lost above $\rho^{-2/5}$ is at most $C\rho^{2/5}/L$. This proves (9), with $\alpha_0=\min(\beta/4,1/10)$.

## 5. Almost orthogonality of the comparison spaces

For a center function supported in Fourier space on $|p|\le h$, $0<h\le1$, we use
$$
\|\langle d\rangle^{-a}\nabla^j f\|\le C_{a,j} h^{a+j}\|f\|,
                    \qquad 0<a<9/2 .
\tag{13}
$$
For each pair choose orthonormal Jacobi coordinates $(x,y)$ with $x$ proportional to that difference. Partial Fourier integration and Cauchy–Schwarz give an $L_x^\infty L_y^2$ bound $C h^{9/2+j}\|f\|$. Integrate $|x|^{-2a}$ through $h^{-1}$ and use the ordinary derivative bound outside. Summing the pair estimates proves (13).

For $P_h$ defined as $P_*$ with cutoff $h$, we have
$$
\|P_h(J^*J-1)P_h\|\le C h^{1/2}.
\tag{14}
$$
To see this discard center distances $d<h^{-1/2}$ at cost $C h^{1/2}\|f\|$ by (13) with $a=1$. Also discard $|Y|+|z|>h^{-1/4}$ at this norm cost by the [second moment of each kernel](BFSS-Cluster-Moments.md#theorem-1-bounds-on-internal-states) and the fast Gaussian. On the remainder the tube cutoff is one for small $h$. For the scalar summand discard $|X|>h^{-1/4}$ by its second moment. The retained supports are pairwise disjoint across distinct partitions. Indeed by (3) each has $\delta_k\le h^{-1/4}$ and $\delta_{k-1}\ge c_N h^{-1/2}$ for its own $k\ge2$, with unique multiplicities, while the scalar has $\delta_1\le h^{-1/4}$. Within a summand the uncut product norm is precisely its center norm. Comparing squared norms and using self-adjointness on the compressed space proves (14).

## 6. From the lifts to the operator norm

Let
$$
R=(\rho Q_v-i)^{-1},\qquad R_*=(\rho D_*-i)^{-1},
\qquad h=\rho^{-2/5},\quad P_h=P_*.
$$
Both resolvents are contractions. On proper summands use the [corrected lift $I$](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation), summed over partitions, and on the scalar summand use $J$ itself. By (13) and the two estimates of that theorem,
$$
\|(I-J)P_h\|\le C h,\qquad
\|(Q_v I-I D_*)P_h\|\le C h^3.
$$
The estimates hold for all band-limited inputs by smooth approximation and closedness, using a slightly larger frequency ball in the approximation if needed. Since $R_*$ commutes with $P_h$, the resolvent identity gives
$$
\|(R J-J R_*)P_h\|\le C(h+\rho h^3).
\tag{15}
$$
Indeed with $I$ in place of $J$ the difference is $-R\rho(Q_v I-I D_*)R_*P_h$. The same holds with both imaginary signs reversed, hence
$$
\|P_h(J^*R-R_*J^*)\|\le C(h+\rho h^3).
\tag{16}
$$

For a unit physical $u$, $R u$ has norm at most one and charge norm at most $\rho^{-1}$. Write $R u=J f+e$ as in (9), so $P_h f=f$. By (14) and (16),
$$
\begin{split}
\|f-P_h R_* J^*u\|
&\le \|P_h(1-J^*J)P_h f\|+\|J^* e\|
                  + C(h+\rho h^3)\\
&\le C(h^{1/2}+\rho^{-\alpha_0}+h+\rho h^3).
\end{split}
$$
The discarded part of $R_*$ has norm at most $\sqrt2/(\rho h)$ since $D_*^2=H_*$. Multiplying back by the bounded $J$ proves the first estimate of (1), with $\alpha=\alpha_0$ for example. Taking the difference of the two signs divided by $2i$ proves the Hamiltonian estimate by the charge squares.

Finally set $B=(\rho^2 H_*+1)^{-1}$. Then $\|B(J^*J-1)B\|\to0$ by (14) and the same high-frequency bound. Thus products of the comparison resolvents have the expected limits, by telescoping, including every fixed positive integer power of the Hamiltonian resolvent. Approximate $g(x)$ uniformly by polynomials without constant term in $(1+x)^{-1}$ to obtain (2). This proves Theorem 1. $\square$

## 7. Evolution on the infrared window

For any continuous $g$ vanishing at infinity and $T<\infty$, (2) holds uniformly for the functions $x\mapsto e^{-itx}g(x)$, $|t|\le T$, by compactness of this family in the uniform norm. Thus it also describes the exact physical time evolution for times of order $\rho^2$ on the smoothed energy window of order $\rho^{-2}$. Unlike the [scattering comparison](BFSS-Infrared-Scattering.md#theorem-1-low-relative-velocities), this is uniform over all physical inputs. The scattering comparison instead integrates the two infinite time tails for fixed smooth incoming packets.
