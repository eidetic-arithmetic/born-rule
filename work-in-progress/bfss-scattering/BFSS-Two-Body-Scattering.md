# Complete two-body scattering for the relative SU(2) matrix Hamiltonian

The [angular test](BFSS-Open-Channels.md#theorem-1-a-necessary-and-sufficient-escape-test) locates the essential spectrum. A Weyl sequence alone says little about long time evolution. We now identify all continuous states by wave operators, keeping the entire gauge-invariant Hamiltonian. The off-diagonal coupling of order $r^{-1/2}$ between the ground channel and its complement is significant. Returning through the confined complement supplies the additional inverse power needed in the proof.

## Theorem 1. Wave operators and spectral type

Use exactly the relative, undeformed SU(2) Hamiltonian $H$ of [OpenAI, *Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf), (1.1), with the oscillator exchange convention of [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), §4.2. Adopt the [rank-one tube, normalized cut Gaussian isometry $\mathcal J$ and channel space $\mathcal C$](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement). Let
$$
\mathcal K=L^2((R,\infty),dr;\mathcal C),\qquad h_D=-\tfrac12\partial_r^2
$$
with Dirichlet boundary at any fixed sufficiently large $R$. Then:

1. Both limits
   $$
   \mathcal W_\pm=\operatorname*{s-lim}_{t\to\pm\infty}
   e^{itH}\mathcal J e^{-it h_D}
   \tag{1}
   $$
   exist on all of $\mathcal K$ and are isometries onto the full absolutely continuous subspace of $H$.
2. The singular continuous spectrum is empty. The orthogonal complement of the two common ranges is the closed span of the normalizable eigenstates, including the unique threshold state and the unbounded positive point spectrum in the two cited papers.
3. On each fixed $\operatorname{Spin}(9)$ isotypic subspace, the absolutely continuous multiplicity at almost every positive energy is $\dim\mathcal C_\lambda$, given by the [finite character rule](BFSS-Open-Channels.md#6-finite-representation-rule). There are only finitely many eigenvalues counting multiplicities in every compact subinterval of $(0,\infty)$ **in that type**. No uniform local count over all types is needed here.

The radial comparison fixes a half-line phase convention. It uses the entire exchange-allowed angular and slow-fermion space. The theorem concerns the relative two-body operator at matrix size two. For all finite matrix sizes see [the complete channel decomposition](BFSS-Completeness.md#theorem-1-all-scattering-channels).

## 1. Localization of the resolvent difference

Fix a rotation type with nonempty channel. All constants in the proof through Section 4 may depend on that type. Suppress $\lambda$. Thus the radial input has **finite** multiplicity. Let
$$
P=\mathcal J\mathcal J^*,\quad Q=1-P,\quad w=1+r,\quad
s=2/3,\qquad W=P w^{-s}+Q .
$$
Here $r$ is the largest singular value on the whole matrix space, Lipschitz with constant one in Frobenius distance. The projection commutes with radial multipliers. No derivative of the jump of $P$ at $R$ will be used.

For a sufficiently large constant $c>0$ define the bounded self-adjoint operators
$$
G=(H+c)^{-1},\qquad G_D=(h_D+c)^{-1},\qquad G_d=\mathcal J G_D\mathcal J^* .
$$
In particular $G_d$ is zero on $Q$. We prove the factorization
$$
G-G_d=W K W,\qquad K\ \text{compact and self-adjoint},\qquad
\|w^{4/3}\mathcal J^* W K\|<\infty .
\tag{2}
$$
The final bound acts into radial $L^2$. The extra exponent beyond one will turn a potential boundary singularity of the inverse into an actual eigenvector.

Take $F\in\mathcal H$, $u=G F$, $f=\mathcal J^*u$ and $g=Q u$. Put
$$
M=\|W F\|,\qquad F_P=\mathcal J^* F,\qquad F_Q=Q F.
$$
The first estimates are
$$
\|w^{-s}u\|_{\rm form}+\|w^{-s} f\|_{H^1(R,\infty)}\le C M .
\tag{3}
$$
Here $\|v\|_{\rm form}^2=\mathfrak q[v]+\|v\|^2$ for the physical form. Test $(H+c)u=F$ against $w^{-2s}u$. The product rule for a real scalar $m$ gives
$$
\operatorname{Re}\mathfrak q(u,m^2u)=\mathfrak q[mu]-\tfrac12\|\,|\nabla m|u\|^2 .
\tag{4}
$$
For $m=w^{-s}$ the gradient error is absorbed by the shift since $|\nabla m|\le s m$. Also $\|w^{-s} F\|\le M$. These products are legitimate on the form domain: bounded Lipschitz radial multipliers with bounded gradient preserve it by the supercharge product rule on the core and closure. Lipschitz multipliers can equivalently be smoothed by invariant convolution before taking the form limit. The local gradient and exterior tube radial derivative bounds from [the confinement proof](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement) applied to $w^{-s}u$, together with $\|\partial_r\mathcal J_r\|\le C/r$, prove the second part of (3). This controls also the trace $f(R)$.

### 1.1 The gain from the closed part

We claim
$$
\|w^{5/6} g\|\le C M .
\tag{5}
$$
On $r>R$ use [the block identities (11)–(12)](BFSS-Open-Channels.md#5-the-radial-block-and-essential-spectrum):
$$
H\mathcal J f=\mathcal J(h_D+V_P) f+T f,\qquad
T f=D_1 f'+D_0 f,\qquad
\|V_P\|\le C w^{-2},\ \|D_1\|\le C w^{-1},\ \|D_0\|\le C w^{-1/2}.
\tag{6}
$$
For weak tests in $Q$ supported away from the endpoint the first summand pairs to zero, so the equation for $g$ has source $F_Q-T f$ on these tests. This statement follows first with smooth radial $f$, then by approximation in local $H^1$ using the form bound of (6) and the boundedness of the two coefficients in $T$. In particular it holds on a radial cutoff times $g$ vanishing near $R$: there $g=u-\mathcal J f$, and after cutoff this difference belongs to the form domain. For an unbounded interval first use compact cutoffs or ordinary $H^1$ approximation of the cutoff $f$, which is available for each $F\in L^2$ by the unweighted form estimate.

Take $m=\zeta(r)\min(w^{1/3},N)$ with $\zeta$ vanishing near and below $R$ and equal to one beyond $R+1$. Test against $m^2g$. The [closed-space estimate (10)](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement) for $mg$ and (4) give
$$
c_1\|w^{1/2}m g\|^2
\le \|w^{-1/2}m(F_Q-T f)\|\,\|w^{1/2}m g\|
 + C\|w^{-s}g\|^2.
$$
Indeed $|\nabla m|\le C_R w^{-2/3}$, and $c$ is chosen larger than the fixed negative constant in the closed-space estimate. The first factor is at most $CM$ by $w^{-1/2}m\le w^{-1/6}$, (6), and (3). The last term is bounded by (3) since $Q$ commutes with $w$. Increase $N$ and use (3) on the bounded remainder to prove (5). This argument has used no spectral gap above zero for the full $H$.

### 1.2 The gain on returning to the radial equation

For tests in the radial space supported away from $R$, (6) now gives, distributionally,
$$
(-\tfrac12\partial_r^2+c)(f-G_D F_P)=-V_P f-D_0^*g+\partial_r(D_1^*g).
\tag{7}
$$
Each of the three functions before the indicated differentiation has $w^{4/3}$-weighted $L^2$ norm bounded by $C M$, since $2-2/3=4/3$ and $1/2+5/6=4/3$. The trace at $R$ is $f(R)$. Consequently
$$
\|w^{4/3}(f-G_D F_P)\|_{H^1(R,\infty)}\le C M .
\tag{8}
$$
Indeed the shifted Dirichlet inverse kernel is
$$
\frac{e^{-\sqrt{2c}|r-r'|}-e^{-\sqrt{2c}(r+r'-2R)}}{\sqrt{2c}} .
$$
Its first derivatives have exponential bounds and its mixed derivative has in addition a bounded multiple of the diagonal delta. These kernels act boundedly after conjugation by the stated polynomial weight, by the integral test for operator norms. The boundary term is $f(R)e^{-\sqrt{2c}(r-R)}$. This proves (8) without imposing an artificial Dirichlet condition on the physical solution.

### 1.3 Compactness

For $M\le1$ the family $w^s(f-G_D F_P)$ is precompact in $L^2$ by (8), local Rellich and the extra power at infinity. The family $g$ is precompact as well: (5) gives the tail, and on every bounded set $u$ is precompact by (3) and local form compactness. The same holds for the subtraction $\mathcal J f$ there since restriction to $r$ in a bounded interval commutes with the shell projection. Thus $W^{-1}(G-G_d)F$ has precompact range on this set. Define $K$ initially by $K W F=W^{-1}(G-G_d)F$ on the dense range of $W$. The estimates give its compact extension. Symmetry follows by pairing against $W F'$ there, and (8) gives the last bound in (2). This proves (2).

## 2. Boundary values, embedded eigenstates and spectral type

Use the sine transform in $r-R$. On the radial part the multiplier of $G_d$ is
$$
d(k)=(c+k^2/2)^{-1},\qquad 0<k<\infty .
$$
Take a compact interval inside $(0,c^{-1})$. The boundary values from each half-plane of
$$
D(z)=W(G_d-z)^{-1}W
$$
exist in norm and are norm-continuous there. On $Q$ this is just $-1/z$. In the radial part use
$$
(G_D-z)^{-1}=-z^{-1}I-z^{-2}(h_D+c-z^{-1})^{-1}.
$$
The last Dirichlet kernel is the difference of the direct and reflected exponentials with the decaying choice of square root. Near this interval it is uniformly bounded and pointwise continuous up to either edge. Sandwiched between $w^{-s}$ on the two sides, its convergence is Hilbert–Schmidt by $s>1/2$ and finite multiplicity.

For nonreal $z$,
$$
W(G-z)^{-1}W=D(z)(1+K D(z))^{-1}.
\tag{9}
$$
This follows from (2) and the resolvent identity. The inverse exists by compactness and injectivity: a null vector $v$ would give $(G_d-z)^{-1} Wv$ in the kernel of $G-z$. We next prove that every failure of invertibility on either real edge at $e\in(0,c^{-1})$ gives a genuine eigenvalue.

Choose $v\ne0$ with $v=-K D(e\pm i0)v$. Self-adjointness of $K$ implies
$\operatorname{Im}\langle v,D(e\pm i0)v\rangle=0$.
In the sine transform the absolute value of this imaginary part is
$$
\frac{\pi}{|d'(k_e)|}
\left|(\mathcal F_{\sin}\mathcal J^*W v)(k_e)\right|^2,
\qquad d(k_e)=e .
\tag{10}
$$
Use the unitary sine transform and the Poisson kernel on the strictly monotone spectral variable. The transformed radial input is continuous since it is the transform of an $L^1$ vector by $s>1/2$. In fact (2) and $v=-K Dv$ put the radial input in $w^{-4/3}L^2$, so its sine transform belongs to $H^1$ by odd extension and Plancherel. It vanishes at $k_e$ by (10). The one-dimensional Hardy inequality gives
$$
\left\|\frac{\widehat a}{d(k)-e}\right\|_2\le C\|\widehat a\|_{H^1},
\qquad \widehat a(k_e)=0,
\tag{11}
$$
uniformly on the compact energy interval. Indeed near $k_e$ the denominator is comparable to $|k-k_e|$ and one applies the inequality separately to the two sides. Away from it the inverse is uniformly bounded.

It follows by dominated convergence in the transform that $u=(G_d-e\mp i0)^{-1}Wv$ exists in the **ordinary Hilbert space**. Its $Q$ part is $-Qv/e$. Then $Wu=D(e\pm i0)v$ and $(G-e)u=W(v+K Wu)=0$. Since $W$ is injective, $u\ne0$. This proves the assertion.

There are only finitely many eigenvalues counting multiplicity on the compact interval. Otherwise take orthonormal $u_j$ with $G u_j=e_j u_j$ there and put $v_j=-K W u_j$. Then $v_j\to0$ by compactness, and the radial part of $Wv_j$ is bounded with weight $w^{4/3}$ by (2). Interpolation implies that its norm with weight $w$ tends to zero. The radial equation $(G_d-e_j)u_j=Wv_j$ forces the continuous transformed source to vanish at $k_{e_j}$ by square integrability. Apply (11); both the radial and the $Q$ parts of $u_j$ tend to zero, a contradiction.

On compact subintervals avoiding these eigenvalues, (9) has bounded continuous boundary values by the compact-operator alternative and continuity of inversion. The spectral measures of the dense range of $W$ are absolutely continuous there by Stieltjes inversion. The exceptional eigenvalues and the endpoints of $[0,c^{-1}]$ form a countable set, which cannot support a continuous singular measure. This proves absence of singular continuous spectrum, also for $H$ by the spectral change of variables. It proves the asserted local eigenvalue finiteness in a fixed type.

## 3. Local time estimates

We give the time argument to specify which identification in (1) the resolvent comparison implements. Let $\eta$ be a smooth function with compact support in positive $H$ energies avoiding the eigenvalues of this type. Equation (9), Stieltjes inversion and the change $e=(E+c)^{-1}$ give a bounded operator density for
$$
W\,\eta(H)\,dP_H(E)\,\overline\eta(H)\,W ,
$$
where $P_H$ is the spectral measure. Consequently
$$
\int_{\mathbb R}\|W\eta(H)e^{-itH}u\|^2 dt\le C_\eta\|u\|^2 .
\tag{12}
$$
Indeed pair with a smooth time test of finite-dimensional range and take the adjoint. The squared norm of the time integral of $e^{itH}\overline\eta(H)W$ applied to the test is bounded by the density bound times the integral of the squared Fourier transform of the test, up to the Fourier convention. Plancherel and density give (12). The same argument from the free kernel gives
$$
\int_{\mathbb R}\|w^{-s}\eta(h_D)e^{-it h_D} f\|^2dt\le C_\eta\|f\|^2.
\tag{13}
$$
Both estimates apply also when the cutoff is multiplied by energy plus $c$.

Use real smooth cutoffs $\eta_1,\eta_0$ of the indicated kind for the physical and radial spaces and write $B=\eta_1(H)\mathcal J\eta_0(h_D)$. As a bounded identity,
$$
H B-B h_D=
-(H+c)\eta_1(H)\, W K\mathcal J\, w^{-s}(h_D+c)\eta_0(h_D).
\tag{14}
$$
Indeed $G\mathcal J-\mathcal J G_D=W K\mathcal J w^{-s}$ from (2). This is why resolvent comparison suffices even though the uncut channel identification has a boundary at $R$.

Integrate the time derivative of $e^{itH}B e^{-it h_D}$. Pair with a unit vector on the physical side and apply Cauchy–Schwarz in time to (14). The physical factor is bounded by (12) on the whole line. The radial factor tends to zero on time tails by (13) for each fixed radial input. Taking the supremum over unit vectors gives strong Cauchy convergence at each end of time. Interchanging the sides proves the same assertion for the adjoints. This is a two-space smooth scattering argument with both time estimates supplied by the compact comparison.

## 4. Removing the cutoffs and exhausting the continuous states

For every smooth compactly supported $\eta$ on the physical energy axis,
$$
\eta(H)-\mathcal J\eta(h_D)\mathcal J^*
\quad\text{is compact}.
\tag{15}
$$
Use the compact difference $G-G_d$ and continuous functional calculus on $[0,c^{-1}]$ with the function $\eta(e^{-1}-c)$ extended by zero at $e=0$. Polynomial approximation proves the assertion.

Start with a radial vector supported spectrally on a compact positive interval avoiding the physical eigenvalues. Choose both cutoffs equal to one there. By (15) the difference between the cut and uncut time-dependent identifications on this input tends to zero: a compact operator applied to $e^{-it h_D}f$ tends to zero since that vector tends weakly to zero by absolute continuity. Such inputs span a dense subspace by the sine transform and Section 2. The uncut identifications are isometries, so (1) exists on every radial input. The same argument gives the reverse limits
$$
\operatorname*{s-lim}_{t\to\pm\infty}
e^{it h_D}\mathcal J^* e^{-itH}u
$$
on the whole absolutely continuous subspace. They preserve the norm there since $Q\,\eta(H)$ is compact by (15), and hence $Q e^{-itH}u\to0$ first on cutoffs and then by density.

Time translation in (1) proves intertwining of the unitary groups. Therefore its range lies in the absolutely continuous subspace and the reverse limits are the restricted adjoints by pairing. An isometry whose adjoint is isometric on the whole target is onto. This proves completeness for the fixed type. The sine transform gives the claimed multiplicity.

For the absent types use [compact confinement](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement). The physical space and $\mathcal K$ are countable orthogonal sums of their isotypic subspaces. On finite type sums all assertions follow from the fixed-type proofs. Since the time-dependent identifications have norm one, the strong limits extend to the full sum and their ranges exhaust the full absolutely continuous part. A countable direct sum cannot introduce a continuous singular component. This proves Theorem 1. $\square$

**Consequence.** The scattering operator $\mathcal W_+^*\mathcal W_-$ is unitary. It commutes with rotations and radial energy, so the collision at almost every energy is described by finite unitary multiplicity matrices in each fixed rotation type. The [charge calculation](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic) reduces these matrices to scalar phases in a momentum-dependent spin basis. The wave-operator theorem allows embedded eigenstates in a type with open channels.

[Checks](checks/check_bfss_scattering.py) verify the normal metric and density, the radial weights in (2), and the resolvent intertwining identity in a finite noncommuting model. The spectral and time-limit conclusions are analytic.
