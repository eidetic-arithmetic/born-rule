# No accumulation of positive BFSS eigenvalues at zero

The [operator-norm infrared limit](BFSS-Infrared-Resolution.md) alone would allow very narrow concentrations of spectral measure, including eigenvalues. The massless supercharge gives another test. An eigenvector must balance its kinetic and commutator contributions in a fixed ratio under dilation. We prove that sufficiently low positive energies cannot satisfy that ratio.

## 1. Result

Use the undeformed relative physical Hamiltonian $H_N$ and a fixed real unit spinor $v$. Denote its self-adjoint charge by
$$
Q=Q_v=T+M,\qquad Q^2=H_N,
$$
where $T$ is the constant first-order part and $M$ the Clifford multiplication by the matrix commutators, homogeneous of degree two. Use [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Proposition 2.1, Lemma 2.3 and Theorem 1.1. All rotation types are included at once.

### Theorem 1. Gap in the point spectrum

For each fixed $2\le N<\infty$ there exists $E_N>0$ with
$$
\boxed{\qquad \sigma_{\rm p}(H_N)\cap[0,E_N)=\{0\}.\qquad}
\tag{1}
$$
The zero eigenvalue is simple. The full spectrum still contains every positive energy, by [the cluster theorem](BFSS-Cluster-Thresholds.md#theorem-1-rotation-resolved-essential-spectrum).

More precisely, if $\lambda_j\downarrow0$, $\|u_j\|=1$ and $\|(Q-\lambda_j)u_j\|=o(\lambda_j)$, then
$$
\langle u_j,M u_j\rangle=o(\lambda_j)
\tag{2}
$$
in a well-defined graph pairing. In particular there are $a>0$, $\lambda_0>0$ such that on each spectral interval $[(1-a)\lambda,(1+a)\lambda]$ of $Q$, $0<\lambda<\lambda_0$,
$$
Q-3M\ \ge\ \tfrac12\lambda
\tag{3}
$$
as a compressed quadratic form. Grading gives the sign-reversed version at negative energies of the charge.

The proof cannot simply apply dilation to an unbounded-domain eigenvector and separate the two pieces of $Q$ in norm. Their individual norms can be large in a narrow valley even at small total energy.

## 2. A dual Hardy estimate

Write $w=1+|X|$ and $P_N$ for the exact kernel projection. We first show
$$
\|w^{-1}(1-P_N)u\|\le C\|Qu\|.
\tag{4}
$$
The [exterior inequality](BFSS-Infrared-Spectrum.md#theorem-2-exact-exterior-hardy-constant) and a fixed inner cutoff bound $\|w^{-1}u\|$ by a constant times $\|Qu\|$ plus the norm on a fixed ball. We need to exclude extra zero solutions in the larger weighted space.

Suppose $Qu=0$ distributionally on physical space with $u/w\in L^2$. Use compact averaging to test on the ambient space and local ellipticity for regularity. For all compact exterior tests $F$ the same Hardy estimate on $r F$, $r=|X|$, yields
$$
\|r QF\|\ge c\|F\|,\qquad c>1/\sqrt2 ,
\tag{5}
$$
since we may use any exterior constant below $49/8$ in the squared inequality and commuting $r$ costs $1/\sqrt2$. Apply (5) to $u$ times a fixed inner cutoff and $\min(1,L/r)$. For fixed $L$ one can remove an outer cutoff by $u/w\in L^2$. The logarithmic derivative of the multiplier costs at most $1/\sqrt2$ in (5), so the exterior truncated norm is bounded independently of $L$ by an interior norm. Letting $L\to\infty$ shows $u\in L^2$ and hence $u\in\ker Q$ by the maximal domain assertion.

If (4) failed, take $u_j\perp\ker Q$ with $\|u_j/w\|=1$, $\|Qu_j\|\to0$. They are precompact on fixed balls by local ellipticity. The cutoff estimate on differences gives global precompactness after division by $w$. The resulting limit solves the weighted zero equation just treated. Orthogonality passes to the limit since the [zero state has a first moment in norm](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate). This contradicts normalization, proving (4).

## 3. A bilinear estimate across different dilations

Define the unitary dilation $V_t u(X)=e^{mt/2}u(e^t X)$ on the ambient configuration space of dimension $m=9(N^2-1)$. We prove that, for $|t|\le1$,
$$
\boxed{\quad
|\langle u, M V_t v'\rangle|
 \le C\left(\|Q u\|\|v'\|+\|u\|\|Q v'\|\right).
\quad}
\tag{6}
$$
Here $v'$ denotes a physical wavefunction, distinct from the spinor specifying the charge. The pairing is first defined on compact smooth tests and then by continuity on the charge domain in both arguments. There is no need for $V_t$ to preserve that domain.

Proceed by induction on size, the singleton being trivial. Suppose (6) holds at all smaller sizes, including with spectators by Cauchy–Schwarz. First we prove the same estimate with the additional right-hand terms
$$
C\big(\|u/w\|\|v'\|+\|u\|\|v'/w\|\big).
\tag{7}
$$

Use the [invariant angular cover](BFSS-Cluster-Thresholds.md#4-the-exterior-lower-bound) and dyadic radial partition in squares with a bounded interior patch. For a multiplier $\zeta$ on the first argument use $V_{-t}\zeta V_t$ on the second. Their sum in the pairing is exactly the original pairing. The cutoffs in a shell of radius $R$ have gradients $O(R^{-1})$ on either argument, and comparable scales stay comparable for $|t|\le1$. An estimate on paired pieces with an additional $C R^{-1}\|u\|\|v'\|$ therefore proves the estimate with (7) by squared summation and the product rule. The bounded interior is immediate from the bounded multiplier. In a region away from the commuting set, the quartic lower bound gives $\|Q u\|\ge c R^2\|u\|$ for large $R$, sufficient since $M=O(R^2)$.

Work now on a tube patch with $d\asymp R$ and **all** cross distances comparable to $R$. Use the [perpendicular slice](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice) and write in flat density
$$
u=T_0\eta+u_\perp,\qquad v'=T_0\zeta_s+v'_\perp .
$$
The notation suppresses the unitary pullbacks. The first term on each side uses the exact neutral fast section at the given block arguments and the second is its fiber complement. Since the slice is conical, dilation in the flat pullback is the product of ordinary unitary dilations in $b$ and $z$. The flag is unchanged and the homogeneity of the density cancels the extra dimensions in the ambient prefactor. Use the full perpendicular fibers for this computation: extend the inputs by zero and integrate in the coordinates, extending the polynomial $M(b+z)$ there. The two original functions are supported in the tube.

The [projection estimate](BFSS-Uniform-Projection.md#theorem-1-uniform-projection) and the raw Hamiltonian bound give
$$
\begin{split}
\|u_\perp\|&\le C R^{-1/2}\left(\|Q u\|+R^{-1}\|u\|\right),\\
\|Q_s\eta\|&\le C\left(\|Q u\|+R^{-1}\|u\|\right),\\
\|M u\|+\|M T_0\eta\|&\le C\left(\|Q u\|+\sqrt R\,\|u\|\right),
\end{split}
\tag{8}
$$
and likewise on the other side. For the last line the full multiplier is bounded pointwise by $C V_N^{1/2}$, and the negative fermion term costs at most $C R$ in the squared bound. For the projected input the slow square controls the internal brackets with that same loss. The cross-block linear term has norm cost $O(\sqrt R)$ on the section by the comparable frequencies, and the quadratic normal term costs $O(R^{-1})$.

Subtract the pairing of the two projected components. The difference consists of the pairing with $u_\perp$ against the original second argument and the projected first argument against $v'_\perp$. Use $M V_t=e^{-2t}V_t M$. On each, the unweighted bound of the complementary projection by one handles the charge part of the last line of (8). The first line of (8) handles its $\sqrt R$ part. This yields exactly the desired local estimate on the difference.

In the projected pairing, the part of $M$ linear in $z$ integrates to zero by the [even bosonic parity of both sections](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes), also after dilation. The quadratic $[z,z]$ term costs $O(R^{-1})$ by the section moments. What remains is the sum of internal bracket multipliers $M_s$, with the grading signs, in the pairing
$$
\langle \eta,\ h_t(b) M_s V_t^{\,b}\zeta_s\rangle,\qquad
 h_t(b)=\langle \chi(b), V_t^{\,z}\chi(e^t b)\rangle_{\rm fast}.
\tag{9}
$$
The slow spinors are untouched by this scalar overlap. It is invariant under block gauge, bounded by one and has $|\partial_b h_t|\le C/R$ by [the horizontal derivative estimate](BFSS-Unequal-Separations.md#4-the-fast-line-uniformly-over-all-shapes). The perpendicular connection is identical along a ray. If needed extend the scalar by a slightly larger scaled base cutoff with the same bounds. Apply (6) for each smaller block with the other dilations on spectator variables, putting $\overline h_t$ on the first input. Each internal charge norm is bounded by the full slow charge norm by the sum of squares. The extra derivative costs $C/R$, and the second line of (8) finishes the local bound. This proves (6) with (7) at the current size.

To remove (7), apply (4) when both inputs are orthogonal to the kernel. The two-kernel pairing vanishes since $M$ is odd in fermions and the zero state is even. For a cross pairing with a normalized kernel vector $\phi$, use
$$
\sup_{|t|\le1}\|w M V_t\phi\|\le C\|w^3\phi\|<\infty
$$
by the [moment bound through every order below $9/2$](BFSS-Cluster-Moments.md#1-zero-modes-and-the-annular-estimate), then (4) on the other argument. The reversed cross pairing follows also by dilation covariance. These pairings agree with the graph extensions by cutting off the kernel vector and using its moments. This proves (6) by induction. Uniformity of the bound and approximation by compact tests show that for any fixed two graph inputs the pairing is continuous in $t$.

## 4. The virial identity

On compact tests homogeneous scaling gives
$$
\langle Q u,V_t v'\rangle
  = e^t\langle u,V_t Qv'\rangle
        +(1-e^{3t})\langle u,M V_t v'\rangle .
\tag{10}
$$
By (6) this extends to the two graph arguments. If $Q u=\lambda u$ and $\|u\|=1$, take $v'=u$, divide by $t$ and let $t\to0$. Only continuity of the pairings is required because both scalar differences vanish at zero. We obtain
$$
\langle u,M u\rangle=\lambda/3.
\tag{11}
$$

## 5. Narrow energy intervals force complete center separation

We prove (2). Write $\lambda=\lambda_j$, $\rho=\lambda^{-1}$, $u=u_j$, suppressing the sequence index. Use the notation $J,D_*,\mathscr K$ from [the infrared resolution](BFSS-Infrared-Resolution.md#1-statement-and-interpretation). That comparison also gives
$$
\|g(\rho Q)-Jg(\rho D_*)J^*\|\longrightarrow0
\qquad (g\in C_0(\mathbb R)).
\tag{12}
$$
Indeed the two signs in the first estimate of its Theorem 1 generate a self-adjoint algebra dense in $C_0(\mathbb R)$. In products the extra $J^*J-1$ between adjacent free resolvents contributes $o(1)$ by [almost orthogonality](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces) at cutoff $\rho^{-2/5}$ and the free high-frequency bound.

For any fixed $\epsilon\in(0,1/2)$ take $0\le g_\epsilon\le1$ supported in $(1-\epsilon,1+\epsilon)$ and one near 1. The approximate eigenvalue property gives $\|g_\epsilon(\rho Q)u-u\|\to0$. By (12) and a diagonal choice $\epsilon=\epsilon_j\downarrow0$ sufficiently slowly we have
$$
\|u-J f\|=o(1),\qquad
f=g_{\epsilon_j}(\rho D_*)J^*u,\qquad
\|f\|\le C,\qquad \|(D_*-\lambda)f\|\le C\epsilon_j\lambda.
\tag{13}
$$
There is no scalar summand here. On any proper partition the center Fourier support satisfies
$$
1-\epsilon_j\le \rho |p|/\sqrt2\le1+\epsilon_j .
$$

For each fixed $A$ the norm of this packet on $d(c)\le A\rho$ tends to zero. In fact take one pair and choose orthonormal center coordinates $(x,y)$ with $x$ a multiple of its difference in $\mathbb R^9$. Scale positions by $\rho$ to unit energy. For each fixed scaled spectator momentum the allowed nine-dimensional momentum volume in the $x$ variables is at most $C\epsilon_j$: it lies in a bounded annulus whose squared radii differ by $O(\epsilon_j)$, allowing a ball at the degenerate end. Partial Fourier inversion and Cauchy–Schwarz at that spectator momentum bound the mass in the scaled ball $|x|\le C A$ by $C A^9\epsilon_j$ times the corresponding squared norm. Integrate in the spectator momentum and take the finite union of pair events. In particular we may choose $A_j\to\infty$ such that the same conclusion holds with $2A_j$.

Set $R=A_j\rho$. Multiply the center functions by a smooth cutoff to $d\ge R$, one beyond $2R$, with gradient at most $C/R$. Call the result $\widetilde f$. Then
$$
\|f-\widetilde f\|=o(1),\qquad
\|(D_*-\lambda)\widetilde f\|=o(\lambda),\qquad
\|\nabla_c\widetilde f\|=O(\lambda).
\tag{14}
$$
The gradient assertion uses the free charge square.

## 6. Approximation in the scaled charge norm

For each proper partition lift $\widetilde f_\pi\Phi_\pi$ by multiplication by the exact fast section $\chi(b)$ from Section 3, with **no inverse correction**. In flat density cut the output by smooth even normal cutoffs to $|Y|+|z|\le \delta R$, one on a smaller such tube, with $\delta$ small and fixed. Use the unitary return to physical coordinates and add over partitions to give $u^{\rm sep}$. The components have disjoint physical supports: by [the nearest-stratum criterion](BFSS-Infrared-Resolution.md#2-distances-and-a-weighted-estimate-on-a-tube) each has $\delta_k\le\delta R$ and $\delta_{k-1}\ge c_N R$ with unique multiplicities. Choose $\delta<c_N$ within the tubular radius.

We claim
$$
\|u-u^{\rm sep}\|=o(1),\qquad
\|Q(u-u^{\rm sep})\|=o(\lambda).
\tag{15}
$$
For the first use (13)–(14). The discarded internal and normal tails tend to zero by the kernel moments and the fast section estimates. Replacing $\chi_0$ by $\chi$ costs at most $C\||Y|\Phi_\pi\|/R$ times the bounded packet norm. For the second it suffices by the hypothesis on $u$ to bound $(Q-\lambda)u^{\rm sep}$. Before the normal cutoffs the difference between the physical charge on the lift and the lift of the slow charge is bounded on its retained base by
$$
C R^{-1}\|\widetilde f_\pi\Phi_\pi\|
  + C R^{-3/2}\|p_b(\widetilde f_\pi\Phi_\pi)\|.
$$
This is [the forward coefficient estimate](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients) applied to $\chi$: the fast charge vanishes, the section derivative costs $C/d$, the internal multiplier passes through, and the slow derivative coefficient has size $C d^{-3/2}$ in oscillator norms. The internal derivative is finite by [the cluster moment theorem](BFSS-Cluster-Moments.md#4-derivatives-for-later-use). The cutoffs have physical gradients bounded by $C/R$ by the [coordinate velocities](BFSS-Unequal-Separations.md#2-a-uniform-perpendicular-slice). The slow output minus $\lambda$ times the input costs $o(\lambda)$ by (14), since every internal state has zero charge. Finally $R^{-1}=o(\lambda)$. This proves (15) without requiring any rate in (13).

Evaluate the pairing of $u^{\rm sep}$ with $M u^{\rm sep}$. Within a tube the internal bracket term has zero expectation by the separate even parity of each internal zero state and the odd internal Clifford generator. The scalar fast norm and the cutoffs may depend on $Y$ but do not act on internal spins. The term linear in $z$ vanishes by bosonic reflection. The remaining quadratic normal term costs $C/R$ by the second oscillator moments. These calculations can be made with compact base cutoffs and passed to the limit in the graph pairing by (6), which avoids any separate integrability requirement for the linear term at unbounded diameter. Cross terms vanish by the separated supports. Thus
$$
|\langle u^{\rm sep},M u^{\rm sep}\rangle|\le C/R=o(\lambda).
$$
By (6) at $t=0$ and (15) the difference from $\langle u,M u\rangle$ is $o(\lambda)$ as well. This proves (2).

If (3) failed for arbitrarily small relative intervals arbitrarily near zero, taking both parameters tending to zero would contradict (2). Equation (11) excludes positive charge eigenvalues approaching zero. On an eigenspace of $H_N$ at energy $E>0$, the charge has square $E$ and thus an eigenvalue of absolute value $\sqrt E$. Grading interchanges the signs. This proves (1). $\square$

### Corollary. Local finiteness at size two

At size two in each fixed rotation type there are only finitely many eigenvalues counting multiplicities in every bounded energy interval, including at zero. This follows from (1), simplicity of zero and [the two-body limiting absorption argument](BFSS-Two-Body-Scattering.md#theorem-1-wave-operators-and-spectral-type). The positive point spectrum is known to be unbounded. The gap (1) is uniform in rotation type at fixed size.
