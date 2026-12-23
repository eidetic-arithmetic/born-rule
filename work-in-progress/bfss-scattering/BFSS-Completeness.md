# Asymptotic completeness of finite relative BFSS systems

We give the full channel decomposition for every fixed finite size. All normalizable internal states enter, including the unique threshold states, positive eigenvalues below breakup in a rotation sector and embedded positive eigenstates. The proof needs no decay assumption on internal eigenfunctions. The comparison for the subspace with summable shells in [the earlier construction](BFSS-Cluster-Wave-Operators.md) is recovered with the same identification.

## 1. Statement

Use the undeformed relative physical operators $H_N$, the trace metric, grading and equal-block convention of [the cluster theorem](BFSS-Cluster-Thresholds.md#1-operator-and-channels). Let
$$
\mathcal P_n=\mathcal H_{\rm pp}(H_n),\quad \mathcal P_1=\mathbb C,
\qquad
\mathcal K_\pi^{\rm p}=\left[
 L^2(Z_\pi;\mathcal S_\pi)\widehat\otimes
 \widehat{\bigotimes}_{a=1}^k\mathcal P_{n_a}\right]^{\mathfrak P_\pi}.
$$
Here $\mathcal P_n$ is the closed span of all normalizable energy eigenvectors. For every unordered proper partition $\pi$ put
$$
H_\pi=-\tfrac12\Delta_{Z_\pi}+\sum_a H_{n_a},
\qquad Q_{\pi,v}=\text{graded sum of the center and block charges}.
$$
On $\mathcal K_\pi^{\rm p}$ take the [scalar-center Gaussian identification $J_\pi$](BFSS-Cluster-Wave-Operators.md#2-center-identification-and-dense-packets), with any of the indicated invariant cutoff conventions. Its norm is at most one. The quotient normalization is used on labeled configurations.

### Theorem 1. All scattering channels

For either time sign $\sigma=\pm1$ all the limits
$$
W^\pi_\sigma=\operatorname*{s-lim}_{t\to\sigma\infty}
       e^{itH_N} J_\pi e^{-itH_\pi} \big|_{\mathcal K_\pi^{\rm p}}
\tag{1}
$$
exist and their direct sum is a unitary
$$
\boxed{\qquad
W_\sigma:\bigoplus_{\pi\ {\rm proper}}\mathcal K_\pi^{\rm p}
            \ \xrightarrow{\ \simeq\ }\ \mathcal H_N\ominus\mathcal P_N .
\qquad}
\tag{2}
$$
It intertwines the energy groups, the grading, the physical $\operatorname{Spin}(9)$ action and all sixteen supercharges on their domains. In particular $S_N=W_+^*W_-$ is a unitary scattering operator on the full channel sum. There is no singular continuous sector by [the spectral-type theorem](BFSS-Spectral-Type.md#theorem-1-spectral-decomposition).

The result keeps $N$ fixed. It does not determine the scattering amplitudes, perform a large-$N$ limit or identify this model with a relativistic theory of gravity.

## 2. Forward comparison for every internal eigenstate

On the slow Hilbert space with **all** internal spectra let $P_T$ denote the local projection from physical space to slow variables as in [the propagation theorem](BFSS-Macroscopic-Propagation.md#1-localization-conventions). Use scaled time $T>0$ in the sense of that theorem, taking physical time $\sigma T$. On a compact patch of separated center velocities use adapted slow probes $f$ supported with small internal velocities and define
$$
B_f(T)=f(b/T)P_T,\quad b=(c,Y).
$$
By [the three-time comparison theorem](BFSS-Convex-Propagation.md#theorem-1-two-sided-comparison-on-separated-patches), along $T=2^j$ the operators
$$
e^{i\sigma T H_\pi} B_f(T)e^{-i\sigma T H_N}
\tag{3}
$$
and their adjoints have strong limits. Call the first limit $B_{f,\sigma}$. The operator $H_\pi$ in (3) retains all internal continua. Adapted probes are locally independent of redistributions within each set of coincident eigenvalue labels. In particular one can take a smooth center cutoff times an invariant internal probe equal to one near zero and supported in an arbitrarily small neighborhood there by [the convex construction](BFSS-Convex-Propagation.md#2-convex-functions-that-ignore-unresolved-motions). Take the ordinary permutation average if necessary. The slow extension can be chosen equal to one on a smaller full internal ball in that case.

Work first with a finite sum $g$ of smooth compact center momentum packets times internal eigenvectors, with no coincident velocities on the support. Use exchange projection. Such packets are dense in $\mathcal K_\pi^{\rm p}$, also for its energy form norm: compact momentum truncation, finite spectral sums and deletion of a measure-zero collision set give this by approximation. One may work on finitely many patches and sum. Write $g_T=e^{-i\sigma T H_\pi}g$. The internal norm is tight on fixed balls uniformly in time, by the finite sum of fixed eigenvectors. Center velocities satisfy for every bounded continuous compactly supported function $a$
$$
\|a(c/T)g_T-e^{-i\sigma T H_\pi}a(\sigma p_c)g\|\to0 .
\tag{4}
$$
Here $p_c$ is the momentum vector in the trace metric, and $a(\sigma p_c)$ acts in Fourier space. For smooth $a$ use Fourier inversion and the free Heisenberg position $c+\sigma T p_c$, with the translation in momentum tending to zero for each Fourier variable. Approximation gives the stated version. Thus $c/T$ concentrates in any neighborhood of the signed velocity support, and $Y/T\to0$ in the sense of probability. The proof uses no weighted norm of the eigenfunctions.

Choose $f$ equal to one near the signed velocity support and zero internal velocity. Then
$$
\|B_f(T)^*g_T-J_\pi g_T\|\to0.
\tag{5}
$$
Indeed both cutoffs are one on the concentration region up to vanishing tails. The fast section used for $P_T^*$ differs from the scalar-center line in fiber norm by $C|Y|/T$ there by [the fast section bound](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes). Truncate the internal wave to an arbitrarily large fixed ball before taking $T\to\infty$ and then remove the truncation. Fast tails vanish by the oscillator moments. Both use the same perpendicular coordinates, density and equivariant phase. This proves (5). More generally for a probe supported in any such patch the same reasoning gives
$$
B_{f,\sigma}^*g=W^\pi_\sigma\,\overline f(\sigma p_c,0)\,g
\tag{6}
$$
at first with the dyadic limit defining $W^\pi_\sigma$. To see this for packets not entirely in the patch, use (4) and the internal tightness to replace the probe multiplier by its signed momentum value at internal zero velocity in the evolving state. The surviving center support is in the patch, where (5) applies with an enlarged cutoff. Smooth approximation of the multiplier and boundedness give (6) on the full point-channel space.

**Removing the discrete times.** For large $T$ use one larger fixed projection $P_T$ on a compact separated tube containing the whole set of rays for $T\le s\le 2T$, with margins. Namely in coordinates $c/T$ take the signed compact velocity support scaled by every factor between 1 and 2. Its minimum separation stays positive. Use a small fixed internal radius in the scaled variables. Such uniform tubes are available by [perpendicular injectivity](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice). The proof of (5) now gives uniformly in those $s$
$$
\|P_T^*g_s-J_\pi g_s\|+\|(1-P_T P_T^*)g_s\|\to0 .
\tag{7}
$$
For the second assertion use normalization of the section and the same cutoffs. The states $P_T^*g_s$ are in a fixed physical energy band up to $O(T^{-1})$ in norm, by the [forward graph estimate and spectral cutoff rule](BFSS-Convex-Propagation.md#7-strong-limits). Their mass outside a smaller tube about the rays tends to zero uniformly. Hence they can be approximated uniformly by $a_T u_s$ with $a_T$ a smooth inner position cutoff and $u_s$ in a fixed energy band of uniformly bounded norm: take the larger smooth spectral cutoff on $P_T^*g_s$ first and then the position cutoff.

Apply [the local evolution comparison](BFSS-Macroscopic-Propagation.md#theorem-1-local-evolution-comparison) to these inputs. For $|s'-s|\le\theta T$ with both times in this interval, it gives
$$
\big\|e^{-i\sigma(s'-s)H_N}J_\pi g_s-J_\pi g_{s'}\big\|\to0
\tag{8}
$$
uniformly. In fact the projected evolution agrees with $e^{-i\sigma(s'-s)H_\pi}g_s=g_{s'}$ up to a vanishing error by (7) and the first estimate of that theorem. The second estimate recovers the evolved physical vector by applying $P_T^*$, then use (7) again. A bounded number of steps covers the whole dyadic interval. Thus the dyadic limits give (1) for all times. This proof permits a finite patch subdivision, choosing the step size after the compact supports and the band. Density and boundedness extend the wave operators to the full channel spaces.

## 3. Isometry and charge action

The preceding concentration proof gives $\|J_\pi g_T\|\to\|g\|$. For distinct proper partitions the compact separated velocity supports with their multiplicities are disjoint in the commuting gauge quotient, and the physical images in $X/T$ concentrate there. This proves orthogonality at either end, then by density the direct sum is an isometry. Time shifts in (1) give the energy intertwining. Its range is absolutely continuous by the center Laplacian and the internal pure point decomposition. The uncorrected scalar identification respects rotations and grading.

Each internal point subspace reduces its charges by the charge square. On the packets in Section 2, the slow charge image is another packet of the same class. Fix a unit spinor $v$ and use its $P_T^*$ at the time $T$ of the packet. The [forward estimate](BFSS-Convex-Propagation.md#7-strong-limits) gives
$$
\|(Q_v P_T^*-P_T^*Q_{\pi,v})g_T\|\le C_g/T .
$$
Apply (7) also to the charge packet. Conjugating by the physical evolution and using closedness of $Q_v$ proves $Q_v W^\pi_\sigma g=W^\pi_\sigma Q_{\pi,v}g$. Graph density and real linearity give all charges. This proves all the assertions except surjectivity.

## 4. Descent through the number of distinct velocities

Fix a time sign and induct on $N$, the singleton having only point spectrum. Assume (2) at every smaller size. We will use the following consequence in a proper slow system.

**Internal tightness test.** If $w$ in the slow space satisfies, along $T=2^j$,
$$
\|\mathbf1_{\{|Y|>\delta T\}} e^{-i\sigma T H_\pi}w\|\to0
                    \quad\text{for each }\delta>0,
\tag{9}
$$
then $w\in\mathcal K_\pi^{\rm p}$. To prove this, work first before exchange on the labeled factors. In any single smaller internal system the pure point part is tight on fixed balls uniformly in time by finite point approximation. In its continuous part,
$$
\lim_{\delta\downarrow0}\ \limsup_{T\to\infty}
\|\mathbf1_{\{|Y_a|\le\delta T\}}e^{-i\sigma T H_{n_a}}v\|=0 .
$$
Indeed by induction this follows from (1) at the smaller size and (4) on proper subcluster packets with separated velocities: the scaled internal matrix length dominates the scaled length of the separating subcenters in the perpendicular coordinates. Use finite sums and density. Both assertions continue to hold with spectator variables by tensor approximation and unitary spectator evolution. Apply (9) to one factor, subtracting its tight point part. The continuous part cannot have both properties unless it is zero. Do this for every factor and restore the exchange rule. This proves the test.

Suppose $u$ is a physical vector in a bounded energy band, orthogonal to the range of the direct sum in (1). Put $u_T=e^{-i\sigma T H_N}u$. We show for each $k=N,N-1,\ldots,2$ that
$$
\lim_{j\to\infty}
 \big\|\mathbf1_{\{|X|\le C T,\ \delta_{k-1}(X)\ge\epsilon T\}}u_T\big\|=0,
 \qquad T=2^j ,
\tag{10}
$$
for every $C<\infty,\epsilon>0$. Here $\delta_l$ is the distance to commuting tuples with at most $l$ distinct centers as in [the infrared resolution](BFSS-Infrared-Resolution.md#2-distances-and-a-weighted-estimate-on-a-tube). The start with $\delta_N$ in place of $\delta_{k-1}$ is automatic by [fourth-power confinement](BFSS-Uniform-Projection.md#theorem-2-fourth-power-bound).

Assume the assertion with $\delta_k$. At a separated $k$-block point use a probe $f$ of Section 2 with sufficiently small tube and larger cutoff that
$$
\delta_k(X)^2=|Y|^2+|z|^2
$$
on the support of the comparison cutoff, by [the nearest-stratum formula](BFSS-Infrared-Resolution.md#2-distances-and-a-weighted-estimate-on-a-tube). The support is bounded in $X/T$. Take $w=B_{f,\sigma}u$. By strong convergence in (3),
$$
\| e^{-i\sigma T H_\pi}w-B_f(T)u_T\|\to0
                              \qquad(T=2^j).
\tag{11}
$$
On $|Y|>\delta T$ the second vector has vanishing norm by the assumed estimate with $\delta_k$, since the slow indicator can be taken through the fiber projection. Thus $w$ passes (9). On the other hand for every $g\in\mathcal K_\pi^{\rm p}$ the adjoint formula (6) and the assumed orthogonality give $\langle w,g\rangle=0$. This forces $w=0$ and hence $\|B_f(T)u_T\|\to0$.

Choose $f$ equal to one near the slow center point and internal zero, with the comparison cutoff equal to one on a full smaller tube. Then the mass of the original physical packet in a neighborhood of that point in $X/T$ tends to zero. Indeed on the cutoff packet the [complementary projection bound](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) gives an $O(T^{-1/2})\|u\|$ norm error by the physical energy bound. Its projected mass on the smaller region is controlled by $\|B_f(T)u_T\|$. Every commuting tuple with exactly $k$ centers in the compact scaled region $|X/T|\le C$, $\delta_{k-1}(X/T)\ge\epsilon$ has such a neighborhood. Their set there is compact because it is the intersection with the closed cone of at most $k$ centers. Finitely many neighborhoods cover it. On the compact remainder $\delta_k(X/T)$ has positive minimum. The inductive hypothesis excludes this remainder, proving (10). All comparisons here are on the **same dyadic times** even when the auxiliary ratios of the three-time proof depend on the neighborhoods.

At $k=2$, $\delta_1=|X|$. The only possible mass left inside any bounded region of scaled positions is at zero velocity.

## 5. A positive amount of ballistic motion

We give a direct escape argument to handle this last case. Fix an open bounded energy interval $I$ of positive energies where $B_N\ge b>0$ on the spectral range, in the notation of [the dilation form theorem](BFSS-Spectral-Type.md#theorem-2-lower-bound-on-the-dilation-form). Such neighborhoods exist at every $E>0$ outside the closed countable exceptional set $\mathcal S_N$. Let $I'$ be a compact subinterval of $I$. For every nonzero $u$ supported spectrally in $I'$ there are $C<\infty$ and $\epsilon>0$ such that
$$
\liminf_{T\to\infty}
\|\mathbf1_{\{\epsilon T\le |X|\le C T\}} e^{-i\sigma T H_N}u\|>0 .
\tag{12}
$$

First use $v=g(Q)\varphi$ with $\varphi$ a compact smooth physical test, a fixed unit charge $Q$, and $g\in C_c^\infty(\mathbb R)$ supported where the squared energy is in $I$ and equal to one on the inverse image of $I'$ by squaring. Put $v(t)=e^{-itH_N}v$. Let $A=-i(X\cdot\partial_X+m/2)$, $m=9(N^2-1)$. With $r=|X|$,
$$
\frac{d}{dt}\langle v(t),A v(t)\rangle=B_N[v(t)]\ge b\|v\|^2,\qquad
|\langle v(t),A v(t)\rangle|\le
              \sqrt2\,\|Qv\|\,\|r v(t)\|.
\tag{13}
$$
For clarity the first identity is $i[H_N,A]$ in the sense of the form (1) of [the regularity theorem](BFSS-Dilation-Regularity.md#theorem-1-a-norm-hölder-derivative). On core tests it follows by differentiating dilation of the charge, and the second inequality follows from $i[H_N,r^2]=2A$, $H_N=Q^2$ and the norm of $[Q,r^2]$ on a wave being $\sqrt2$ times its $r$ norm. These calculations apply to the displayed evolutions. Indeed on every bounded time interval [the spectral cutoff speed estimate](BFSS-Macroscopic-Propagation.md#2-speed-and-spectral-cutoffs) gives rapidly decreasing tails for all $Q^l v(t)$, locally uniformly in time. First derivatives of these waves have the same polynomial moments, by applying the kinetic bound with the linear negative fermion error to dyadic cutoffs. Ellipticity gives local smoothness. Thus compact radial cutoffs converge also in the $A$ and $H_N$ graphs, by the derivative bounds and the ordinary Hamiltonian product rule. Differentiation in the $A$ graph follows by applying the same estimates to the time derivative and its difference quotients, whose smooth spectral multipliers converge with all derivatives on a common compact support. This proves (13) without assuming dilation-domain membership of general spectral vectors.

It follows in both time directions that
$$
\liminf_{T\to\infty} T^{-1}\|r v(\sigma T)\|
   \ge \frac{b}{\sqrt{2\sup I}}\|v\|.
$$
Outside $r>C T$ the weighted norm divided by $T$ tends to zero for $C$ larger than a fixed constant depending only on the support of $g$. This follows by the spectral cutoff speed estimate on successive dyadic outer shells from the compact initial support. Below $r<\epsilon T$ it is at most $\epsilon\|v\|$. Choosing $\epsilon$ less than half the lower-bound coefficient gives (12) with a fixed positive multiple of $\|v\|$ on the right. All constants are common to the chosen $g$ and interval. Approximate $u$ by $g(Q)\varphi$ and use unitarity to obtain (12) for $u$.

## 6. Exhaustion

The isometric range of (1) is closed and reduces $H_N$ by the full time intertwining. If it missed any part of the continuous subspace, the orthogonal remainder there would contain a nonzero vector in one of the compact subintervals $I'$ above: the countable exceptional set carries no continuous spectral measure, and the other energies are covered by countably many such intervals. On this vector (10) for $k=2$ contradicts (12). This proves (2) at the current size and completes the induction. $\square$

In particular the [low-momentum comparison](BFSS-Infrared-Scattering.md#theorem-1-low-relative-velocities) bounds actual transition probabilities in a complete channel space. The [embedded two-body levels](BFSS-Embedded-Singlets.md#corollary-2-positive-singlet-eigenstates) supply genuine additional three-body channels. Discarding the positive internal point states from (2) would already lose a nonzero continuous subspace at $N=3$.
