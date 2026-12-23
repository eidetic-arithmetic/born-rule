# Incoming and outgoing spectral transforms at the BFSS threshold

We compare the two energy-shell transforms of the full physical Hamiltonian with the **same** free transform over every proper partition. The result has a power error in operator norm, including all angular modes, with one spatial weight on the probe in units of wavelength. A second result determines what a prescribed large-distance tail contributes to the outgoing and incoming fields. In particular we recover the phases of the two terms in the first continuous spectral density.

## 1. Energy fibers and comparison

Use the [complete relative scattering maps](BFSS-Completeness.md#theorem-1-all-scattering-channels) of a fixed undeformed size $N\ge2$. In a sufficiently small positive energy interval all open particles have internal energy zero, by [the positive point gap](BFSS-Point-Gap.md#theorem-1-gap-in-the-point-spectrum) in every smaller system. Write $W_\pm^0$ for the corresponding incoming ($-$) and outgoing ($+$) maps from the center spaces. Use ordinary labeled Lebesgue norms, with exchange imposed, the common spin convention, and the [scalar-center lift $J$](BFSS-Infrared-Resolution.md#1-statement-and-interpretation) including the separate scalar bound state. The free energy restriction is zero on that scalar. For proper partitions put
$$
 \mathcal A=\bigoplus_\pi L^2(S^{d_\pi-1},d\Omega;\mathcal S_\pi)^{G_\pi},
 \quad d_\pi=\dim Z_\pi=9(\#\pi-1),\quad
 (\Gamma_k g)_\pi(n)=k^{d_\pi/2-1}\widehat g_\pi(kn)
$$
with unitary negative-exponent Fourier transform. This uses energy measure $dE$ for $E=k^2/2$. Write $\mathsf U_\rho g(c)=\rho^{-d_\pi/2}g(c/\rho)$ on each channel, identity on the scalar. Let
$$
 T_\pm(k)=\Gamma_k(W_\pm^0)^*,\qquad
 M_k=(1+k|X|)^{-1}.
$$
Initially the transforms are defined only as direct-integral maps up to null sets of energies.

### Theorem 1. Norm comparison on all open channels

There are weakly continuous representatives $T_\pm(k):L_1\to\mathcal A$ on a sufficiently small positive interval, in the [physical weighted notation](BFSS-Weighted-Charge.md#1-spaces-and-statements). For some $\gamma>0$,
$$
\boxed{\displaystyle
  \|(k T_\pm(k)-\Gamma_1\mathsf U_{1/k}^* J^*)M_k\|
                        \le C k^\gamma .}
\tag{1}
$$
The domain norm here is the **unweighted** physical Hilbert norm. Thus all sizes and directions of the outgoing partition occur on the same scale. Constants can depend on total size. In addition, writing $A$ for physical dilation, we have
$$
\begin{split}
 \|k T_\pm(k)f\|&\le C \min\{\|\langle A\rangle f\|,\ k\|w f\|\},\\
 \|k T_\pm(k)f\|&\le C_a k^a\|w^a f\|,\qquad 1\le a<9/2.
\end{split}
\tag{2}
$$
Here $w=(1+|X|^2)^{1/2}$. At the upper endpoint one can use $k^{9/2}\|w^s f\|$ for each $s>9/2$. The first line gives compatible extensions on either of its indicated domains.

## 2. Comparing the squares and controlling the high angular modes

Let $B=H/k^2$, $B_*=H_*/k^2$ in the notation of [the infrared resolvent theorem](BFSS-Infrared-Resolution.md#theorem-1-operator-norm-comparison), and set $e=1/2$. For $0\le y\le1$ write $\mathcal R(y)=(B-e-iy)^{-1}$, with the boundary understood between weights. We claim, with possibly different positive powers $\gamma_j$ throughout,
$$
 \|M_k[\mathcal R(0)-J(B_*-e-i0)^{-1}J^*]M_k\|
                        \le C k^{\gamma_1}.
\tag{3}
$$
Indeed for the physical reduced resolvent the [charge inverse argument (4)](BFSS-Local-Spectral-Density.md#2-reduced-inverses-and-a-spatial-limiting-absorption-bound) gives
$$
 M_k\mathcal R(y)P^\perp M_k
  =(k Q^{-1}M_k)^*[P^\perp+(e+iy)\mathcal R(y)P^\perp](k Q^{-1}M_k)
$$
with the reduced inverse and $\|k Q^{-1}M_k\|_{L^2\to D(A)}\le C$. Its change from height zero is $O(y^\theta)$, $\theta>0$, by [uniform boundary continuity](BFSS-Threshold-Boundary.md#5-weighted-boundary-values). The state pole term is Lipschitz. On the free summands use the same argument for $D_\pi$, since
$\|k |c|J_\pi^* M_k\|\le C$ by the tube coordinates and the center projection norm. Indeed $|c|\le |X|$ in each pullback. The free inverse satisfies the homogeneous Hardy and dilation bounds as in the cited charge inverse argument. For $y>0$ the unweighted comparison at the negative real parameter $-1$ passes by the resolvent identity to a power bound $C k^{\gamma_2}y^{-2}$ here, as in [the comparison on the real spectrum](BFSS-Threshold-Boundary.md#6-comparison-on-the-continuous-spectrum). Taking $y$ to be a sufficiently small positive power of $k$ proves (3).

Put $C_\pm=k T_\pm(k)M_k$, $D_0=\Gamma_1\mathsf U_{1/k}^*J^*M_k$. The imaginary part in (3), divided by $\pi$, gives
$$
 \|C_\pm^*C_\pm-D_0^*D_0\|\le C k^{\gamma_1}.
\tag{4}
$$
For the physical side use spectral integration and completeness; for the free side use $k\Gamma_k=\Gamma_1\mathsf U_{1/k}^*$. The scalar summand has zero density at $e$. Initially these statements about the squares hold almost everywhere: take a countable dense set of compact tests, polarize the density identities and extend by the bounds at each energy off a common null set. The first bound of (2) follows identically from the two bounds of the reduced physical resolvent. The squared norms of $T_\pm(k)f$ have continuous representatives on $L_1$ and $D(A)$ by the same weighted boundary identities.

There is a useful uniform bound on the angular tail of $D_0$. Let $P_L$ project to degrees at most $L$ in each angular space. Then
$$
 \|(1-P_L)D_0\|\le C(1+L)^{-1/2}.
\tag{5}
$$
Indeed $\mathsf U_{1/k}^*J^*M_k$ has one bounded center position moment in addition to its norm by $|c|\le |X|$. Fourier transformation puts its angular trace on the unit sphere in $H^{1/2}$. For example localize in a fixed annulus about the sphere and use radial and angular coordinates. On each degree-$j$ coefficient $v$, one-dimensional Cauchy–Schwarz gives $(1+j)|v(1)|^2\le C(\|v'\|^2+(1+j)^2\|v\|^2)$. Summing proves (5).

## 3. Angular tests and the charge source

Fix a proper partition of center dimension $d_0$ and a smooth invariant angular test $b$ supported where every relative velocity difference on the unit sphere is at least $\delta>0$. Take $\delta\le1$, measuring the differences in the fixed Jacobi metric, and use a harmless smaller multiple if needed. Let $I$ be the differential lift of [the unequal-separation theorem](BFSS-Unequal-Separations.md#theorem-1-third-order-decay-in-the-minimum-separation) for one fixed charge, on this channel. Suppress the partition label on $J$. Let
$$
 Z=Q I-I D,\quad G=Z\Gamma_k^* b,\qquad
 D\Gamma_k^*b=k\Gamma_k^* d_b b
$$
where $d_b$ denotes multiplication by the free unit-momentum charge symbol, independent of the choice of test. In the estimates of this section $C_b$ is bounded by $C\delta^{-m}\|b\|_{C^m}$ for some fixed finite $m$ depending on the size. The same estimates apply to $d_b b$. We prove
$$
 \|\langle A\rangle G\|\le C_b k^{1/2},
 \qquad
 \| k M_k(I-J)\Gamma_k^* b\|\le C_b k .
\tag{6}
$$

We spell out the derivative estimate used here. Write $d$ for minimum separation up to the fixed equivalence of [the slice theorem](BFSS-Unequal-Separations.md#1-main-estimate), $R=|c|$. In the unitary pullback, on each coefficient of a right-acting center derivative, in internal and normal norm, we have
$$
 \|Z_j(c)\|\le C\langle d\rangle^{-3}\quad(0\le j\le5),
 \qquad
 \|(Q Z)_j(c)\|\le C\langle R\rangle^{1/2}
                    \langle d\rangle^{-3}\quad(0\le j\le6).
\tag{7}
$$
The first is the coefficient proof of [the four fast corrections (11)–(13)](BFSS-Unequal-Separations.md#7-eliminating-the-fast-output) with the [internal word estimates](BFSS-Unequal-Separations.md#8-internal-regularity-and-cutoffs). For the second use one more charge on the resulting coefficients, before the flat pullback is undone. A fast charge costs at most $C\sqrt{\langle R\rangle}$ in the next oscillator norms because each individual frequency is at most $C\langle R\rangle$. All fixed extra oscillator orders are available in that construction. The slow charge either adds one internal letter, differentiates a coefficient, or adds one center derivative. Words through length six have bounded norm by the same internal estimate. The exceptional projected multiplier in (10) of [the commuting-locus estimate](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus) has size $C |Y|^2 d^{-3}$ on the internal tuple. Its internal derivative has size $C |Y|d^{-3}$ by the vanishing of its value and first derivatives at zero and its second derivative bound. Its center derivatives preserve the bound with $|Y|^2$ by the differentiated cancellation. Multiplication of the internal state by $|Y|^2$ and one additional letter is allowed since $2+1/2<9/2$. All other coefficient derivatives use [the uniform bounds (7)–(9)](BFSS-Unequal-Separations.md#5-bounds-for-the-remaining-coefficients). Frame changes at fixed normal position cost at most $C/d$ in extra oscillator norms. Differentiating the cutoff commutators uses those same coefficient bounds, or a further ordinary slow derivative of the fixed smooth cutoff. On the internal cutoff shell the two additional moments for the initial section, and the half moment for the next correction, remain available with one extra letter. The normal cutoff has arbitrary finite power gains in $d$. At bounded $d$ only the largest fast frequency can cost $\sqrt{\langle R\rangle}$. This proves (7), including the derivative on each residual term after the cancellations. All lifts and sources are supported at physical radius comparable to $\langle R\rangle$ away from bounded radii.

For $R\asymp L$, $kL\le1$, the free wave through any fixed derivative order $j$ is bounded pointwise by $C_b k^{d_0/2-1+j}$. For $kL\ge1$ this bound gains $(kL)^{-(d_0-1)/2}$ by stationary phase in the angular integral, and gains **any fixed power** of $(kL)^{-1}$ where $d\le c\delta L$, since neither stationary point belongs to the support. The bounds cost only finitely many seminorms and powers of $\delta^{-1}$: use smooth local coordinates at the two antipodal stationary points and integration by parts away from them with the angular phase gradient bounded below by $c'\delta$ near the velocity coincidences. For $L\ge1$ the $L^2$ cost of multiplication by $\langle d\rangle^{-a}$ on a shell for a bounded wave is at most $C L^{d_0/2-a}$ for $0<a<9/2$ by codimension nine, with no coincidence directions at all for a binary. Thus by (7)
$$
 \|G\|_{|X|\asymp L}
   +L^{-1/2}\|QG\|_{|X|\asymp L}
   \le C_b k^2
   \begin{cases}
    (kL)^{d_0/2-3},& kL\le1,\\
    (kL)^{-5/2},& kL\ge1 .
   \end{cases}
\tag{8}
$$
Use $L=1$ to include the inner ball. Apply the [dilation estimate](BFSS-Composite-Lifts.md#4-a-dilation-estimate-in-every-finite-valley) to shell cutoffs of $G$, costing at most $C L^{3/2}$ times the bound in (8). The dyadic sum is $O_b(k^{1/2})$. For $I-J$ use the same argument with $\langle d\rangle^{-1}$ in place of the third power and no extra charge. The bounds for $k M_k(I-J)$ on the wave then cost $C_b k (kL)^{d_0/2-1}$ below scale one and $C_b k(kL)^{-3/2}$ above. This proves (6).

## 4. Fixing the two phases

For the angular tests above and smooth compact physical $f$, the stationary identity with the inner product linear on the right is
$$
 \langle b,T_\pm(k)f\rangle
  =\langle I\Gamma_k^* b,f\rangle
     -\left\langle QG+kZ\Gamma_k^*d_b b,\,
                       (H-E\mp i0)^{-1} f\right\rangle .
\tag{9}
$$
In the term with $QG$ move the charge onto the resolvent **before** taking the boundary.

For a justification, take free packets smooth in $k$ on a compact positive interval with angular part $b$. The limits of $e^{itH}I e^{-ith}$ are $W_\pm^0$ there, by the bound on $I-J$ and escape of the free packets on separated velocities. Their time derivatives on the packets use $HI-Ih=QZ+ZD$. The domains follow by (7) on Schwartz inputs and graph approximation. Take the Abel means of the limits. Integrating the derivative from zero and damping by $e^{-\epsilon|t|}$ gives the two resolvents in (9) before taking the boundary: on the positive half-line the integral of $i e^{it(H-E)}e^{-\epsilon t}$ is $-(H-E+i\epsilon)^{-1}$ on the wave, then take its adjoint in the pairing. The opposite half-line gives the other sign. The interchange with the free energy integral for the source is valid by (8), which also bounds $QG$ locally in norm for fixed positive momenta. After moving the first charge, the scaled charge and Hamiltonian boundary bounds apply to $G$ and $Z\Gamma_k^*d_b b$ in $D(A)$. The maps into this graph norm are continuous on compact subintervals by (8), dyadic truncation and smooth dependence on finite annuli. The direct term is continuous in $k$ also for $f\in L_1$ by the free annular estimates with one inverse position weight. Hence the formula holds as a density identity. It extends to all $f\in L_1$ by the bounds below.

In the reduced $QG$ term use
$$
 k Q(H-E\mp i0)^{-1}P^\perp f
        = k\big(P^\perp+E R(E)\big)Q^{-1} f .
$$
The pairing against $G$ is at most $C\|\langle A\rangle G\|\, k\|w f\|$ by [the inverse dilation estimate](BFSS-Local-Spectral-Density.md#2-reduced-inverses-and-a-spatial-limiting-absorption-bound), and the pole is killed by $Q$. For the other term of (9) use (4) of that same estimate, with a graph norm on the source and $k\|w f\|$ on the physical input. The separate pole, including the two factors $k$, costs at most $2\|Z\Gamma_k^*d_b b\|\|f\|$. These arguments give, by (6),
$$
 \|(C_\pm^*-D_0^*)b\|\le C\delta^{-m}\|b\|_{C^m} k^{1/2}.
\tag{10}
$$
Here the uncorrected direct wave is exactly $k J\Gamma_k^*b=J\mathsf U_{1/k}\Gamma_1^* b$ in pairing with weighted tests. The test identities and local uniform boundedness on $L_1$ give a unique weakly continuous representative there by density of the angular tests and compact physical inputs. We use the square identity only almost everywhere. A weakly continuous extension alone need not retain the whole norm at a single exceptional energy. Operator norm **upper bounds** in (1)–(2) pass to this representative by lower semicontinuity. On $D(A)$ the extension is likewise obtained by compact graph approximation, compatible on the intersection by simultaneous truncation and approximation.

## 5. From tests to operator norm

On each angular summand take a unit vector of degrees at most $L$. Smooth norms through any fixed order are bounded by $C(1+L)^p$ for some fixed $p$, by spherical Sobolev estimates. Cut off the angular input smoothly to pair velocity gaps at least $\delta$, equal to one for gaps through the complement of the $2\delta$ neighborhoods, using the same cutoff in each pair. Its discarded norm is at most $C(1+L)^p\delta^{9/2}$ by the measure of the neighborhoods. In a binary there are no coincident directions. The required derivatives of the cut input cost only a further fixed power of $\delta^{-1}$. By (4), (5) and (10) there are finite $p,m$ such that
$$
 \|P_L(C_\pm-D_0)\|
   \le C(1+L)^p(\delta^{9/2}+\delta^{-m} k^{1/2}).
$$
Take $\delta=k^u$ with $0<u<1/(2m+2)$ and then $L=\lfloor k^{-v}\rfloor$ with $v>0$ sufficiently small. The resulting bound is $O(k^{\gamma_3})$ for some $\gamma_3>0$. For the rest of the range,
$$
 \|(1-P_L)C_\pm\|^2\le
 \|C_\pm^* C_\pm-D_0^*D_0\|
 +\|(1-P_L)D_0\|^2
 +(\|C_\pm\|+\|D_0\|)\|P_L(C_\pm-D_0)\|.
$$
Use (4)–(5) to conclude (1) first almost everywhere and then everywhere as above. The right comparison operator paired with each fixed input is strongly continuous for $k>0$ by the ordinary free restriction bound and strong continuity of the weighted dilations.

For the other powers in (2) let $a=4+\alpha$, $0<\alpha<1/2$, and use $u_j=Q^{-j}f$ with reduced inverses. Then
$\|u_4\|_{L_\alpha}+\|u_3\|_{L_{1+\alpha}}\le C\|f\|_{L_a}$
by [the weighted inverse](BFSS-Weighted-Charge.md#theorem-1-exact-exterior-bound-fredholm-criterion-and-index). On a shell of radius $R\ge1$ the dilation estimate gives
$\|\langle A\rangle\chi_R u_4\|\le C R^{-\alpha}\|f\|_{L_a}$
by $Q u_4=u_3$. Use the first line of (2) in $T_\pm(k)f=E^2 T_\pm(k)u_4$, obtaining
$$
 \|k T_\pm(k) f\|\le C k^4\sum_{R\ge1\ {\rm dyadic}}
        \min(1,kR) R^{-\alpha}\|f\|_{L_a}
  \le C_\alpha k^{4+\alpha}\|f\|_{L_a}.
$$
The energy identity holds by intertwining almost everywhere, with the graph representative on the right, and the bound extends by weak continuity. Interpolation with $a=1$ gives all intermediate exponents. The endpoint assertion with $s>9/2$ follows from [the local spectral density](BFSS-Local-Spectral-Density.md#theorem-1-threshold-expansion-and-simultaneous-constant-solutions). This proves Theorem 1. $\square$

## 6. The radiation from a homogeneous tail

Here the unitary Fourier normalization gives the phases of the escaping field.

### Theorem 2. Transfer from position to outgoing and incoming angles

Let $0<\beta<9/2$. Suppose a physical $u$ has on all large dyadic shells $r=|X|\asymp R$ the form
$$
 u=\sum_\pi J_\pi\!\left(
          |c|^{-d_\pi/2-\beta}\psi_\pi(\widehat c)\right)
                      +O_{L^2(\mathrm{shell})}(R^{-\beta-\epsilon})
\tag{11}
$$
for some $\epsilon>0$. The $\psi_\pi$ are finite sums of angular harmonics. Assume $\|\langle A\rangle\chi_R u\|\le C R^{-\beta}$ on smooth shell cutoffs, including a bounded estimate in the first ball. It suffices that $Q u$ have shell norm $O(R^{-\beta-1})$ for one charge and be locally square integrable. Then
$$
 \boxed{\displaystyle
 \lim_{k\downarrow0} k^{1-\beta}T_\pm(k)u
   =\left(\sum_{\ell\ge0} c_{d_\pi,\ell,\beta}
                    \psi_{\pi,\ell}\right)_\pi,\qquad
 c_{d,\ell,\beta}=(-i)^\ell 2^{-\beta}
       \frac{\Gamma((\ell+d/2-\beta)/2)}
            {\Gamma((\ell+d/2+\beta)/2)} .}
\tag{12}
$$
Convergence is in angular norm. It is uniform on families with the same bounds, cutoffs, finite list of harmonics and bounded coefficients. In particular all the displayed multipliers are nonzero.

**Proof.** On shell $R$ the cost after scaling is at most
$$
 C(kR)^{-\beta}\min\{1,(kR)^a\}
$$
for $\max(1,\beta)<a<9/2$, by (2). These costs are summable at both ends, so we work with a fixed smooth cutoff on a compact scaled radial annulus. In (11) after multiplication by $k^{-\beta}$ the norm error there tends to zero; $k T_\pm(k)$ is bounded on that scaled annulus by the first spatial estimate in (2). Moving the scaled radial cutoff from $|X|$ to $|c|$ in the lift gives a norm error tending to zero by the first internal and fast moments and the tube bound $|X|\asymp |c|$. Thus the inputs to $k T_\pm(k)$ become $J\mathsf U_{1/k}g$ where $g$ consists of the smoothly truncated homogeneous functions.

For each such $g$,
$$
 k T_\pm(k) J\mathsf U_{1/k}g\longrightarrow\Gamma_1 g .
\tag{13}
$$
In (1) the norm of $M_k^{-1} J\mathsf U_{1/k}g$ is bounded by center support. The proper-partition components of $\mathsf U_{1/k}^*J^*J\mathsf U_{1/k}g$ tend weakly to those of $g$ by [the near orthogonality of scaled packets](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces), first on smooth tests by cutting at momentum $k^{1/2}$ and then by density. These components are all supported in a fixed scaled ball by the tube geometry. On such a ball $\Gamma_1$ is Hilbert–Schmidt. This proves (13), uniformly on the bounded finite-dimensional families used here.

Finally the restriction of the uncut Fourier transform of $|c|^{-d/2-\beta}\psi_\ell(\widehat c)$ is the right side of (12) on this harmonic. For a direct computation write $\psi_\ell(\widehat c)=|c|^{-\ell}P_\ell(c)$ with $P_\ell$ harmonic. Insert the Laplace integral of $|c|^{-d/2-\beta-\ell}$ in Gaussians $e^{-t|c|^2}$ with density $t^{(d/2+\beta+\ell)/2-1}/\Gamma((d/2+\beta+\ell)/2)$. The unitary transform of the Gaussian times $P_\ell$ is
$$
 (-i)^\ell(2t)^{-d/2-\ell} P_\ell(p)e^{-|p|^2/(4t)}
$$
by harmonicity. Integrating gives (12) at $|p|=1$. The calculation holds in distributions by local integrability at zero and Schwartz testing. On a neighborhood of $|p|=1$ the indicated spatial truncations converge smoothly in Fourier variables, by absolute convergence at the small end and arbitrarily many integrations by parts on large dyadic annuli. This proves the formula. $\square$

### Corollary 3. The phases of the first spectral density

Use the [simultaneous solutions and tail coefficients](BFSS-Local-Spectral-Density.md#theorem-1-threshold-expansion-and-simultaneous-constant-solutions), $\rho_f=\langle\Phi,f\rangle$, $\eta_f=\Xi^* f$. For both signs and every $s>9/2$ in operator norm $L_s\to\mathcal A$,
$$
 \boxed{\displaystyle
 \lim_{k\downarrow0} k^{-7/2} T_\pm(k)f
  =(2\pi)^{-9/2}
     \left(\eta_{f,\pi}+\frac{\Omega}{9}\rho_f a_\pi Y(n)
                                   \right)_{\pi\ {\rm binary}} .}
\tag{14}
$$
The remaining components are zero in this limit. In particular the sign between the two terms is **positive** in the common Fourier and zero-state conventions. The input may be arbitrarily polarized, with no restriction to a physical rotation type.

Apply (12) with $\beta=1/2$ to $u_4=H^{-2}f$ from [the fourth row (6)](BFSS-Local-Spectral-Density.md#3-four-inverse-charges-and-two-angular-modes). Its transform is [the free integral (10)](BFSS-Local-Spectral-Density.md#6-the-free-integral) at unit momentum. Intertwining gives $T_\pm(k)f=E^2 T_\pm(k)u_4$ almost everywhere. This is an equality of weakly continuous functions at all small positive $k$, by the common $D(A)$ extension for $u_4$. It gives (14), as $E^2=k^4/4$. Squaring (14) with the ordinary labeled convention reproduces both constants of the local spectral density.

[Checks](checks/check_bfss_threshold_transform.py) test the angular Fourier factors, both terms of (14), the small and large shell exponents and recovery of a full map from its square and low angular rows. The spatial weight in (1) is essential to the argument. The theorem does not give an unweighted norm estimate for the collision operator on all many-particle states.
