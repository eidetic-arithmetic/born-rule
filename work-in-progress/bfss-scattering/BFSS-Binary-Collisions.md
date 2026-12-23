# Resolving two-particle BFSS collisions into binary tails at every finite size

We compute the low-energy contributions to the massless two-particle scattering blocks from **all** possible triples of separated centers, and from the zero state of the total system. Both effects are needed to relate different matrix sizes. The calculation extends the [first composite channel](BFSS-Three-Color-Source.md#1-the-stationary-formula-in-charge-variables) down to ordinary orbital degree two. At that degree the propagating sources have a borderline logarithm in norm. We separate the zero eigenvalue before estimating their propagation.

## 1. Labels, phases and normalization

Let $N\ge3$ be fixed. For any positive pair $m,b$ choose $c=\sqrt{mb/(m+b)}(x_m-x_b)$. Choose a unit zero state $\Phi_j$ for each internal size $j$ as in [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf) and $\Phi_1=1$. Use the single-color complex exterior polarization throughout, so real orthogonal changes of color variables act by exterior powers. For scalar block centers choose the fast lines by products over the individual color pairs with the compatible phase of OpenAI §4.2. This choice is consistent under grouping, since the individual fast factors are even, and a reversal with exchanged eigenvalues carries no extra scalar. At deformed internal tuples the continuation is by positive overlap with the scalar-center section.

Write $Y$ for the unit angular singlet with the [tensor normalization (6)](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal) and put $\tau_0(y)=|y|^{-9}Y(\widehat y)$. Define
$$
b_{mb}=b_{bm}=\sqrt{1+\mathbf 1_{\{m=b\}}}\ a_{(m,b)}
\tag{1}
$$
using the coefficients of the [binary expansion of $\Phi_{m+b}$](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm). This is the coefficient in **quotient measure**. It is symmetric because $\Pi Y(-n)=Y(n)$ and the internal zero states are even.

For fixed total $N$ write $\bar m=N-m$ for a complementary **label**. Complex conjugates of coefficients will be written with an overline over the entire coefficient. The ordered angular convention is
$$
\mathcal A_N=\left\{(f_m)_{m=1}^{N-1}:
     f_{\bar m}(-e)=\Pi f_m(e)\right\},\qquad
\|f\|^2=\tfrac12\sum_m\int_{S^8}|f_m(e)|^2\,d\Omega(e).
\tag{2}
$$
For unequal labels the wave at the smaller label is the usual full-sphere wave. At the equal pair the entry in (2) is $\sqrt2$ times the full-sphere exchange wave. A kernel $K_{nm}(e',e)$ acts with summation and integration measure $\tfrac12\sum_m d\Omega(e)$. Extend operators by zero on the orthogonal complement of (2). Thus an operator pairing uses a factor $1/4$ in the double label sum. The same convention in three-center position space uses $1/6$ times the sum over **all ordered** positive triples of sum $N$, with Jacobi Lebesgue measure and graded permutation covariance. These are precisely the quotient norms of [the particle representation](BFSS-Particle-Space.md#2-proof-of-the-factorization).

Let $S_N^{(2)}(k)$ be the massless two-particle compression of the finite collision operator at relative energy $k^2/2$. It preserves the rotation action and all charges. Let $P_l$ project onto ordinary orbital degrees **at least** $l$, before the spin rotation. We use a common unit-spinor label $v_0$ with angular charge $d(e)=\theta(\gamma(e)v_0)$ and $d^2=1/2$. Set $\Omega=|S^8|$, $B_*=\Omega/(18(2\pi)^{9/2})$.

## 2. Statement of the reduction

There are local operators $M_j$ from the two-block lift, $6\le j\le10$, supported in the same unordered label list. They are the direct biform contributions $-2\pi i\{d,F^{(j)}\}$ of [the direct-term calculation](BFSS-Three-Color-Source.md#6-separating-the-direct-terms), now using [the arbitrary pair lift](BFSS-Composite-Lifts.md#theorem-1-two-block-lift) on each list. Thus the position coefficients have weight $j$, with at most four derivatives total before the extra angular charge, at most three for $j=6$. On equal pairs one projects the kernel to exchange. On a representative for an unequal list there is no reflection in this local kernel. Extend homogeneous coefficients by finite parts as in [the angular Fourier calculation](BFSS-Three-Color-Amplitude.md#3-how-much-freedom-the-local-terms-have); these choices do not affect the stated compressions.

### Theorem 1. Three sources of the threshold coefficient

For all sufficiently small $k>0$ use the continuous representative of the pair block. Then
$$
\begin{split}
S_N^{(2)}(k)-1 &= k^5 M_6+o_{\rm op}(k^5),\\
P_2(S_N^{(2)}(k)-1)P_2
 &=P_2\left(\sum_{j=6}^{10} k^{j-1}M_j
                + k^9(\mathcal X+\mathcal Z)\right)P_2+o_{\rm op}(k^9).
\end{split}
\tag{3}
$$
The zero-state contribution has kernel
$$
\mathcal Z_{nm}(e',e)=-4\pi i B_*^2\,
                b_{n\bar n}\overline{b_{m\bar m}}\,Y(e')Y(e)^*.
\tag{4}
$$
In particular it drops out on $P_3$. For the constituent contribution first form the **unfolded** kernel $X_{nm}$, zero unless $l=N-m-n>0$. For these three positive masses set
$$
u=-\sqrt{\frac{mn}{\bar m\bar n}},\qquad
v=\sqrt{1-u^2},\qquad x=e'\cdot e,\qquad
Q_x=\frac{1+u^2-2u x}{v^2},\qquad H_x=\frac{2u-(1+u^2)x}{v^2}.
\tag{5}
$$
The kernel is $2\pi i\overline{b_{ml}} b_{nl}$ times the [single exchange matrix (9)](BFSS-Constituent-Exchange.md#4-kinematics-and-the-spin-contraction) with these $u,v$, incoming $e$, outgoing $e'$ and unit tail coefficient. Its normalized ordinary and parity-weighted traces are
$$
\boxed{\displaystyle
\operatorname{tr}_\pm X_{nm}=
  \frac{2\pi i\,\overline{b_{ml}} b_{nl}\,\Omega^2}
       {162(2\pi)^9 v^9}
  \left(\frac{1\pm u}{2}\right)^8
              \frac{9H_x^2/Q_x-Q_x}{8\Omega},}
\tag{6}
$$
where $\operatorname{tr}_+ A=256^{-1}\operatorname{Tr}A$ and $\operatorname{tr}_- A=256^{-1}\operatorname{Tr}(\Pi A)$. The kernel in (3) is the sum
$$
\begin{split}
\mathcal X_{nm}(e',e)={}&X_{nm}(e',e)
   +\Pi X_{\bar n m}(-e',e)+X_{n\bar m}(e',-e)\Pi\\
   &+\Pi X_{\bar n\bar m}(-e',-e)\Pi .
\end{split}
\tag{7}
$$
Equations (4) and (6) have different conjugations: the first uses the projections of the **total** zero state on the outgoing and incoming pairs. The second splits the **incoming** bound constituent into a spectator of the outgoing list and a transferred mass, and takes the adjoint split for the outgoing bound constituent.

## 3. Stationary identity and the region of three distinct velocities

Use the physical lifts $I$ of [the composite theorem](BFSS-Composite-Lifts.md#theorem-1-two-block-lift) with disjoint tubes for distinct unordered binary lists, adding the resulting identifications on the channel sum. Choose the internal cutoff $\zeta(|Y_{\rm int}|/R)$ of sufficiently small fixed support as specified below. Put
$$
Z=Q I-I D,\quad G_k=Z\Gamma_k^*,\quad F_k=(I\Gamma_k^*)^* G_k,\quad
\mathsf B=Q/k,\qquad R_{\mathsf B}=(\mathsf B^2-1/2-i0)^{-1}
$$
where $\Gamma_k^*$ is the free energy extension with coefficient $(2\pi)^{-9/2}k^{7/2}$ on each channel, and $D$ is the sum-space free charge. The proof of [the stationary formula and estimates (1)–(3)](BFSS-Three-Color-Source.md#1-the-stationary-formula-in-charge-variables) applies unchanged: the contributing center dimension is nine on every list, all the lift bounds are the same, the radial and quotient measures are unitary, and the [weighted boundary theorem](BFSS-Threshold-Boundary.md#theorem-1-boundary-comparison) holds at this size. Thus
$$
S_N^{(2)}-1=-2\pi i\left(k\{d,F_k\}-\mathcal L_{\mathsf B}(G_k)\right),
\quad
\mathcal L_{\mathsf B}(G)
=\tfrac12 G^*R_{\mathsf B} G+dG^*R_{\mathsf B}Gd
 +dG^*\mathsf B R_{\mathsf B}G+G^*\mathsf B R_{\mathsf B}Gd .
\tag{8}
$$
This gives a continuous representative. On all inputs $\|\langle A\rangle G_k\|\le C k^{7/2}$, so (8) and the direct expansion through weight six already give the first line of (3).

For the second line use $P_2$ on both sides. Each input to $G_k$ has vanishing angular order at least two, or at least one after $d$. Set $\widetilde G_k=k^{-9/2}G_k$. The annular estimates used in [the scaled source calculation](BFSS-Three-Color-Source.md#2-which-parts-of-the-source-reach-other-channels) now read as follows on a physical shell $r=|X|\asymp L$, $L\gtrsim1$. They include smooth shell localization and the norm of one dilation:
$$
\begin{array}{c|cc}
 & kL\le1 & kL\ge1\\ \hline
\widetilde G_k P_2 & C kL & C/(kL)\\
\widetilde G_k d P_2 & C & C/(kL).
\end{array}
\tag{9}
$$
In a fixed scaled annulus the only source needed for propagation is the internal cutoff derivative (1) of the composite theorem. Indeed the projected error gains $O(k^{1/2})$. On the fast complement, (5) in the scaled source calculation follows at every size by duality and the same uniform projection estimate. For any fixed nonreal spectral parameter its scaled resolvent output tends to zero. Uniform weighted continuity up to the axis allows the same omission in boundary pairings of sources supported in fixed scaled annuli.

The direct term $k\{d,F_k\}$ consists on $P_2$ of the local contributions stated above and the pairing with this cutoff derivative. The [shell bound (12)](BFSS-Three-Color-Source.md#6-separating-the-direct-terms) for the latter and for every weight $j$ uses the sum of vanishing orders at least $2+1=3$. Thus the estimate at small radii is $C k^{11} L^{12-j}$, sufficient through the error weight $10+1/2$. The large-radius bound there is unchanged. This proves the direct expansion through $j=10$ and shows that the leading cutoff pairing has negligible tails outside enlarging scaled annuli.

## 4. Removing the total kernel first

Denote the exact size-$N$ kernel projection by $P^0$ and put $P^\perp=1-P^0$. We need a small-radius gain on the latter part of the resolvent. For $C_{\mathsf B}=R_{\mathsf B}$ or $\mathsf B R_{\mathsf B}$ and shell-supported $g$ at $r\asymp L$, $kL\le1$, one has
$$
|\langle f,C_{\mathsf B} P^\perp g\rangle|
       \le C(kL)^{1/16}\|\langle A\rangle f\|\|\langle A\rangle g\|.
\tag{10}
$$
Use $L\ge1$, allowing a fixed ball at the first scale. Indeed the [dual Hardy estimate](BFSS-Point-Gap.md#2-a-dual-hardy-estimate) gives
$$
\|(\mathsf B\pm i)^{-1}P^\perp g\|\le C k\|\langle X\rangle g\|
$$
by testing against the opposite resolvent and using $\|Q(\mathsf B\mp i)^{-1}\|\le C k$. Moving from $\pm i$ to height $y$ above or below either root of $1/2$ costs $C/y$ by the inverse identity. The two boundary functions $C_{\mathsf B}$ are linear combinations of the corresponding charge resolvents. Their weighted error at height $y$ is $O(y^{1/15})$ by [uniform boundary continuity](BFSS-Threshold-Boundary.md#5-weighted-boundary-values), also after subtracting the explicit kernel part. Choose $y=(kL)^{15/16}$. This proves (10), also on the other side of the pairing. The same estimate holds for a free three-cluster charge in the eighteen-dimensional Jacobi plane at scale one, with no kernel and $L$ allowed down to zero. There use the ordinary Euclidean Hardy bound with weight $1/r$ on the free charge domain (by completing the radial square).

Use a smooth dyadic partition on $kL\le1$ in (9), and group the summable large-radius part. In the $P^\perp$ pairing the two small shell indices $s_1=kL_1,\ s_2=kL_2$ have the gain $\min(s_1,s_2)^{1/16}$. This is summable in the two nonpositive dyadic exponents since there are only $O(j+1)$ pairs with minimum $2^{-j}$. Thus we can discard the small-radius and large-radius tails uniformly in the complementary pairing, even with $d$ on both inputs. The same proof allows singular free sources defined by convergence on expanding annuli. This step avoids treating the second row of (9) as a uniformly bounded global graph norm.

It remains to calculate the projection $P^0$. On $P_2$,
$$
\begin{split}
\langle\Phi_N,\widetilde G_k f\rangle&\longrightarrow0,\\
\langle\Phi_N,\widetilde G_k d f\rangle
   &\longrightarrow B_*\,\tfrac12\sum_m
                   \overline{b_{m\bar m}}\langle Y,f_m\rangle .
\end{split}
\tag{11}
$$
All limits of functionals are in norm. Moving the charge onto $\Phi_N$ gives
$$
\langle\Phi_N,\widetilde G_k f\rangle
       =-k^{-7/2}\langle\Phi_N,I\Gamma_k^* d f\rangle,
\qquad
\langle\Phi_N,\widetilde G_k d f\rangle
       =-\tfrac12 k^{-7/2}\langle\Phi_N,I\Gamma_k^* f\rangle .
$$
The charge transfer is justified by a large radial cutoff, the $O(L^{-9/2})$ shell norm of $\Phi_N$ and the $O_k(L^{1/2})$ annular norm of the lifted wave at infinity. To evaluate the pairing divided by $k^{7/2}$, use the [binary tail theorem](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm). On a fixed scaled annulus the lift converges in fiber norm to the scalar lift on the internal zero product: the new coefficients decay by the lift bounds, and $L-L^0$ costs $O(1/R)$ in the internal first moment. Here $L$ in the section difference denotes the moving section. The tail remainder has a positive power gain. On $kL\le1$ and vanishing order at least one, the shell contributions after division are bounded by $C kL$, since the scaled derivatives through order two in the lift obey the same estimate with the center powers included. At $kL\ge1$ the bound is $C(kL)^{-4}$. We may thus take the scaled limit under the pairing. It is the sphere restriction of the transform of $\tau_0$, which is
$$
-\Omega\,Y(\widehat p)/(9(2\pi)^{9/2})
$$
in the unitary convention by [the traceless Hessian computation](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). The test vanishes at zero in position space, so the principal value has this ordinary pairing. For the first limit one may simply use the first row of (9): its tails in scaled radius are uniformly small, and $\Phi_N$ has vanishing mass on fixed annuli escaping to infinity. Equivalently $d Y$ has degree one, since the free charge on $\tau_0$ is supported at zero and has homogeneous degree $-10$, so its transform is linear. These arguments prove (11), with the factors in the second limit following from (1)–(2).

The restriction of $R_{\mathsf B}$ to $P^0$ is $-2P^0$ and $\mathsf B R_{\mathsf B}$ vanishes there. Inserting (11) in (8) proves precisely (4).

## 5. The source carried by a triple

For an ordered triple of masses $(m_1,m_2,m_3)$ and cyclic $(i,j,l)$, use the Jacobi coordinates
$$
c_i=\sqrt{\frac{m_i(N-m_i)}N}\left(x_i-
       \frac{m_j x_j+m_l x_l}{m_j+m_l}\right),\qquad
y_i=\sqrt{\frac{m_j m_l}{m_j+m_l}}(x_j-x_l).
$$
The metric is the sum of the two Euclidean squares after removing total trace. The same real orthogonal change acts on the center generators by the exterior representation. In this common eighteen-dimensional space write $B_0=D_{c_i}+D_{y_i}$, using the grading as in [the three-constituent calculation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair). Set
$$
U_i f=(\Gamma_1^* f_{m_i})(c_i)\widehat\otimes\tau_0(y_i),
\quad
\chi_i=\zeta(|y_i|/|c_i|),\quad
g_i f=[B_0,\chi_i] U_i f,\qquad
\mathcal G f=\sum_{i=1}^3 b_{m_jm_l} g_i f
\tag{12}
$$
with the last coefficient using the complementary pair for each $i$. Use the same small cutoff function on the different binary lists. Because only finitely many triples occur, choose its support so that the $\chi_i$ have disjoint supports except at the origin, and all three pair distances on each derivative support are comparable to the Jacobi radius. This uses the strictly distinct collision subspaces in the Jacobi plane. The sum in (12) has the correct permutation law because the internal singlet is even with its ordinary exchange phase.

We claim that the complementary propagation term of (8) on $P_2$, divided by $k^9$, tends in norm to $\mathcal L_{B_0}(\mathcal G)$ with the three-particle quotient measure, using (10) to interpret the small-radius limit. The direct edge pairing, with the same leading scaling, is the sum in that measure of the diagonal terms
$$
\sum_{i=1}^3 |b_{m_jm_l}|^2(\chi_i U_i)^* g_i ,
\tag{13}
$$
before the anticommutator and stationary prefactor. These assertions concern the propagation after removing $P^0$, already treated in (11).

We prove the two claims on smooth fixed scaled annuli first.

**One internal system becomes large.** On the derivative support in (1), one of the two internal radii is comparable to the external scale $1/k$. If both exceed a fixed small fraction of that scale, the product of the norm tails is $O(k^9)$ instead of $O(k^{9/2})$. Partition according to the larger radius, inserting the [binary expansion](BFSS-Binary-Tails.md#theorem-1-expansion-in-the-physical-norm) in that factor. Its error in norm improves the required power by any fixed amount below one. Thus there are exactly three separated centers at this accuracy. Each of the three internal **remaining** states can first be restricted to bounded internal profiles, with uniformly small error after scaling, by their $L^2$ tails and the uniform shell bound for the large pair. The same argument applies to the leading direct edge pairing, with a power gain for a replacement error on either side. In particular the estimates give convergence even before taking a limit in the cutoff opening.

**Change of slice.** Now the block considered as large is on its binary tube. On each compact separated set in the scaled centers its three remaining internal profiles can be approximated by smooth compactly supported functions. Evaluate the initial outer section at the commuting tuple of the split centers, making an error tending to zero by the smooth bounds on $Y_{\rm int}/R$ and the scaled oscillator moments. In the cutoff derivative, the physical internal radial direction reduces to the unit $y_i$ direction: the other internal profiles are bounded and the normal displacements are $O(\sqrt k)$ in each fixed moment. Thus the two slow symbols in (1) give precisely the commutator in (12). At commuting centers the fast section is the product of the ground sections in the oblique slices. To pass to the simultaneous triple tube, the first variation on each real pair is the projection from the old transverse plane onto the plane perpendicular to its actual separation. It is uniformly invertible on the support. The first variation on the block-diagonal coordinates is unchanged. This follows by adding an infinitesimal commutator with the scalar tuple to solve the new perpendicular equation, as in [the two descriptions of a separated tube](BFSS-Three-Color-Source.md#4-matching-the-two-descriptions-of-the-same-separated-tube). With bounded remaining profiles and bounded scaled normal variables the change of flag is $O(k^{3/2})$, its action on a bounded internal profile is $o(1)$, and the corrections to the linear transverse change in scaled normal coordinates are $o(1)$. Indeed rescale the whole tuple by $k$, so the bounded internal variables are $O(k)$ perturbations of the base and the transverse displacement is $O(k^{3/2})$. At zero displacement the two descriptions agree for arbitrary such block-diagonal perturbations. Taylor expansion of the two smooth slice maps on compact separated sets gives these assertions, including convergence of the transverse Jacobian. In particular on returning to physical internal variables the change is at most $O(\sqrt k)$ there.

The unitary absolute square roots of the densities transport the Gaussians with the positive transverse Jacobian. The spin line is precisely the product for the individual pairs at their actual directions, by the phase convention of Section 1 and positive overlap on nearby directions. For the latter property the spin ground overlap of nearby directions is real by a rotation interchanging them, and positive by continuity. Thus simultaneous grouping introduces no split-dependent phase. This gives norm convergence on bounded profiles and fast sets by change of variables, followed by truncation as in the cited three-color proof. The envelopes on the unit angular ball have uniform smooth bounds on compact scaled sets. The factor after dividing the source by $k^{9/2}$ is $k^{7/2+9+1-9/2}=k^9$, exactly unitary dilation in eighteen dimensions.

**Counting labels.** On a single patch with a specified spectator and a specified ordered pair, the input is the value $f_{m_i}$ in quotient convention (2). The large internal zero state supplies exactly the quotient tail coefficient $b_{m_jm_l}$. There is no choice of which microscopic color labels to put in a block: the flag quotient has already performed this identification. On the triple space the sum over the three choices of spectator accounts for the three patches. If two internal sizes coincide the $\sqrt2$ in (1) implements the inner quotient. If the outside pair is equal the $\sqrt2$ in (2) accounts for its two equivalent choices. Equivalently, in the norm squared of the sum in (12) the disjoint sectors give
$$
\frac1{6}\sum_{m_1+m_2+m_3=N}\sum_{i=1}^3
  |b_{m_jm_l}|^2\|g_i f\|^2
 =\sum_{m=1}^{N-1}\frac12\sum_{n+l=N-m}|b_{nl}|^2
                \|g_{\rm spectator} f_m\|^2 .
$$
The right side counts the large internal factor for each choice of spectator with its internal quotient norm. The same counting applies to (13). This proves the asserted scaled identification and the direct pairing on fixed annuli. It also reproduces the three-equal-singleton factor of [the size-three calculation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair) after conversion to full labeled norm.

**Resolvent pairing.** Write $\mathcal U_k$ for unitary dilation of all comparison center positions by the wavelength $1/k$, and use $\iota$ for insertion of the triple sum into the full free infrared space. At fixed nonreal spectral parameter use [the unweighted infrared comparison](BFSS-Threshold-Boundary.md#6-comparison-on-the-continuous-spectrum). In pairing the triple lifts, the inner $J^*J$ factors may be dropped adjacent to a free scaled resolvent. Here is the argument also for refinements into more than three centers. Let $P_h^*$ in this paragraph denote the **free momentum projection** through $h=k^{1/2}$ on all comparison channels, including the scalar summand. Off it the free scaled resolvent has norm $O_z(k^{1/2})$, and
$$
\|P_h^*(J^*J-1)P_h^*\|\le C h^{1/2}
$$
by [almost orthogonality (14)](BFSS-Infrared-Resolution.md#5-almost-orthogonality-of-the-comparison-spaces). The compactly truncated free source maps have relatively compact image of the unit ball by their square-integrable kernels. Their dilated images therefore lie in $P_h^*$ up to a norm error tending to zero, since $h/k\to\infty$. Insert these projections on the outside inputs and on the resolvent. The displayed estimate then suffices, without requiring that $J^*J$ tend to identity on every high momentum output. For the physical $P^0$ subtraction on fixed scaled annuli, the input overlap tends to zero by the bound-state tail norm. The real boundary follows by the uniform dilation bounds as in [the three-color passage to the free resolvent](BFSS-Three-Color-Source.md#5-the-free-resolvent-in-the-pairing). For the free lifts these graph bounds follow from the dilation of the Gaussian and the internal first dilation derivatives. The estimate (10) and its free counterpart finally remove the annular cutoffs. This proves the propagation and direct claims.

## 6. Constituent exchange including the borderline degree

We now combine (12) and (13). The cancellation of [the self contribution](BFSS-Constituent-Exchange.md#2-removing-the-cutoff-and-the-diagonal-terms) and the [contact identity (7)](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal) hold on $P_2$ with arbitrary positive masses. We detail the changes at the endpoint.

Let $W_i=(\chi_i-1)U_i$ and $\rho=(|c_i|^2+|y_i|^2)^{1/2}$. Cut $W_i$ to $\rho>\delta$ by a smooth function equal to one past $2\delta$ and form $g_i^\delta=B_0 W_i^\delta-W_i^\delta d$. For fixed $\delta$ the resolvent cancellation (5) of the self-contribution proof holds on all needed inputs: near infinity use the same shell bounds, and the small joint radius has been removed. The extra cutoff term from this definition is supported on $\rho\asymp\delta$, with dilation graph norm $O(\delta^{h-1})$ for a wave vanishing to order $h\ge1$. Indeed $\|W_i f\|_{\rho\asymp\delta}=O(\delta^h)$ by homogeneity, using $|y_i|\gtrsim\rho$ on its support. One derivative of the cutoff costs $C/\delta$, also after taking a dilation. By the free version of (10) this extra term vanishes in the propagation pairings even at $h=1$. In the resulting pairing $\{d,(W_i^\delta)^*g_j^\delta\}$ the limit is the uncut one by the shell bounds: at the small end the product costs $O(\rho^{h_1+h_2-1})$ with $h_1+h_2\ge3$. Thus the algebraic cancellation passes to the desired compression.

For $i=j$ this leaves the center commutator with the homogeneous multiplier of degree $-9$ as in the self-contribution proof. After the anticommutator it vanishes by equal free energies; at the lower endpoint the boundary error now costs $O(\rho^2)$ for degrees at least two. For $i\ne j$ the support and derivative identities in (7) of the contact proof apply. Near zero both uncharged waves vanish to order at least two, so the second-order boundary error there is $O(\rho^{18+2(2-9)-2})=O(\rho^2)$. At infinity both axis cosines are nonzero, as seen in (5), so the stationary estimates and the distributional tensor product argument in that proof apply unchanged. The outcome in the triple pairing, before summing labels, is
$$
2\pi i\sum_{i\ne j}
    \overline{b_{m_jm_l}} b_{m_im_l}
       (h_{y_i} U_i)^* U_j ,
\tag{14}
$$
where $l$ is the remaining index. Equation (13) cancels the diagonal terms with these same weights.

For the term with $i$ the outgoing spectator of mass $n$ and $j$ the incoming spectator of mass $m$, the Jacobi axis cosine is $u$ in (5). In fact the unit axis pointing to label $m$ in the weighted trace plane is the normalized projection of its coordinate vector onto the complement of $(\sqrt{m_1},\sqrt{m_2},\sqrt{m_3})$. Taking the dot product gives $u$. Choose signs on the inner axes to use a two-dimensional rotation with sine $v$; reversing an inner direction does not alter the physical tail. The momenta fixed by the two sphere directions have squared length and mutual product $Q_x,H_x$ exactly as in [the Jacobi constraints (8)](BFSS-Constituent-Exchange.md#4-kinematics-and-the-spin-contraction). The absolute Jacobian is $v^{-9}$. The two spin partial traces of the color rotation on the even internal states are $((1\pm u)/2)^8$. The same Hessian transform as there, now with unit tail coefficient, proves (6).

In the sum of (14) with its measure $1/6$, the six choices of distinct ordered axes give six copies of the same ordered-label sum with spectator masses $n,m$ and remaining mass $l=N-m-n$. This uses relabeling of the entire sum, valid also with coincident masses. The resulting pairing is the ordinary double sum against $X_{nm}$ on constrained inputs. Orthogonally projecting both external variables by (2) and using the factor $1/4$ in the ordered kernel pairing gives exactly (7). This proves Theorem 1. $\square$

[Checks](checks/check_bfss_binary_collisions.py) test the label norms with coincident masses, the two-sided projection, weighted Jacobi kinematics and the small-shell exponents. All estimates are at fixed finite $N$.
