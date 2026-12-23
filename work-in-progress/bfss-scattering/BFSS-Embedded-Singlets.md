# A Weyl law for bound supermultiplets inside the SU(2) BFSS continuum

The [open-channel criterion](BFSS-Open-Channels.md#theorem-1-a-necessary-and-sufficient-escape-test) gives the physical rotation singlet a continuum of multiplicity one. The [charge factorization](BFSS-Supersymmetric-Scattering.md#theorem-2-confined-supermultiplets) leaves room for confined supermultiplets contributing states to that very same singlet. We prove that two families of them actually occur with a computable leading count. In particular, even **after fixing the physical rotation type to be the singlet**, the unique threshold state is accompanied by infinitely many positive eigenstates embedded in continuous spectrum.

## 1. The counting law

Use the undeformed gauge-invariant relative SU(2) Hamiltonian of [OpenAI, *Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf), (1.1), with trace-orthonormal color basis. Use also [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Theorem 1.1, Proposition 2.1 and Lemma 2.3. All counts below exclude the one zero state.

Write $G=\operatorname{Spin}(9)$, $\mathcal S=\mathbf{44}\oplus\mathbf{84}\oplus\mathbf{128}$ for the slow module, and
$$
\mathcal H_{>0}=\mathcal S\otimes\mathcal M,\qquad H=I\otimes h
$$
as in the charge factorization. For a dominant weight $\mu$ other than $(2j,0,0,0)$ let $N_\mu(E)$ be the number of **copies** of $V_\mu$ in $\mathbf1_{(0,E]}(h)\mathcal M$. This count is finite by [simultaneous supermultiplet confinement](BFSS-Supersymmetric-Scattering.md#6-a-confined-physical-type-in-each-other-supermultiplet). Define $K\subset G$ to be the inverse image of
$$
\{\operatorname{diag}(d,A):d=\operatorname{diag}(\pm1,\pm1,\pm1),\ \det d=1,\ A\in SO(6)\}
\subset SO(9).
$$
Let
$$
D_\mu=\dim\operatorname{Hom}_K(V_\mu,\mathcal S\otimes\mathcal S),\qquad
C_*=\frac{\Gamma(1/4)^3}{96(2\pi)^{3/2}\Gamma(13/4)}.
$$

### Theorem 1. Confined multiplet count

For every indicated $\mu$,
$$
N_\mu(E)= C_* D_\mu E^{9/4}+o(E^{9/4}) .
\tag{1}
$$
Here and throughout, the error is for each fixed label. The power and constant are from a three-dimensional shape Hamiltonian. The multiplicity is determined by the **two remaining Clifford factors** after removing the physical normalized charges.

### Corollary 2. Positive singlet eigenstates

The types $\mathbf{84}$ with weight $(1,1,1,0)$ and $\mathbf{128}$ with weight $(3/2,1/2,1/2,1/2)$ have
$$
D_{\mathbf{84}}=555,\qquad D_{\mathbf{128}}=964 .
$$
Each copy of either in $\mathcal M$ supplies one physical singlet since it occurs once in $\mathcal S$ and is self-dual. Thus the number of positive singlet eigenstates through energy $E$ coming from these two types, counting multiplicities, is
$$
\boxed{\quad 1519\, C_* E^{9/4}+o(E^{9/4}).\quad}
\tag{2}
$$
This is a lower count for the full singlet point spectrum. It leaves open additional singlets coming from the even-row type $\mathbf{44}$. The [two-body wave operator theorem](BFSS-Two-Body-Scattering.md#theorem-1-wave-operators-and-spectral-type) supplies the singlet absolutely continuous spectrum $[0,\infty)$, so these are embedded even within their physical rotation sector.

We prove (1) by counting in a closed physical type $\lambda$. A local construction supplies lower counts in **each** of its possible charge components. Their sum attains an independent upper bound for the whole type, so none of the individual coefficients can increase.

## 2. Regular shapes and an upper bound

Let $x_1>x_2>x_3>0$ now denote the three singular values of the real $3\times9$ matrix $X$. Put
$$
\mathcal D=\{x_1>x_2>x_3>0\},\qquad
V(x)=\sum_{i<j}x_i^2 x_j^2,\qquad
e(x,p)=\tfrac12 |p|^2+V(x).
$$
Off a null set the matrix is obtained from the rectangular diagonal with entries $x_i$ by a color rotation and a spatial rotation. The stabilizer in $SO(3)\times G$ is precisely $(d,k)$ for $k\in K$, with $d$ its three signs. The orthogonal change of variables gives the shape density, up to a fixed angular normalization,
$$
J(x)=\prod_{i=1}^3 x_i^6\prod_{i<j}(x_i^2-x_j^2).
\tag{3}
$$
Indeed infinitesimal rotations into the six unused axes give six factors of $x_i$ per row. The two rotations of rows and columns in each active plane have area determinant $|x_i^2-x_j^2|$. The three diagonal variations are orthonormal and perpendicular to the orbit. This proves (3) and gives a lower bound on the kinetic form by the shape gradient alone.

After imposing gauge invariance the angular space on a regular orbit is the induced representation from $K$ on the fermion fiber $\mathcal F$ with joint stabilizer action $\tau(k)=V_d U_k$ in the notation of the [matrix operator](BFSS-Open-Channels.md#1-inputs-and-exact-criterion). Indeed in the frame rotated back on both the colors and the spinors, a gauge-invariant function depends only on the spatial group argument $g$ and has right transformation $F(gk)=\tau(k)^{-1}F(g)$. Write $\mathcal A_\lambda$ for the physical angular isotypic space there. It is smooth and finite dimensional, of dimension
$$
a_\lambda=(\dim V_\lambda)\dim\operatorname{Hom}_K(V_\lambda,\mathcal F_\tau).
\tag{4}
$$
This follows by the matrix coefficient decomposition of the compact group. The angular identification is independent of shape. In the ensuing form bounds shape functions are $\mathcal A_\lambda$-valued, with weight $J(x)\,dx$.

Fix $\lambda$ absent from the scattering channel $\mathcal C$. We first prove
$$
\limsup_{E\to\infty}E^{-9/4}
 \operatorname{Tr}_{\mathcal H_\lambda}\mathbf1_{[0,E]}(H)
\le (2\pi)^{-3} a_\lambda
\int_{\mathcal D\times\mathbb R^3}\mathbf1_{e(x,p)\le1}\,dx\,dp .
\tag{5}
$$
The issue is control both at degeneracies of the singular values and at the long thin end. We give the bounds explicitly.

**Coercive tail.** By the [closed-sector estimate (9)](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement), the form plus $C\|\Psi\|^2$ controls $\int x_1|\Psi|^2$. The negative fermion term is at worst $-C x_1$ by linearity. Combining a small fraction of the unmodified form with that estimate gives
$$
\mathfrak q[\Psi]+C'\|\Psi\|^2
\ge c'\int_{\mathcal D}
\big(|\nabla_x\Psi|^2+(V+x_1)|\Psi|^2\big)J\,dx .
\tag{6}
$$
Cut in squares at $x_1=L E^{1/4}$ and $2L E^{1/4}$ with $L>1$ fixed. The inner function is supported below the larger radius, the outer above the smaller. Kinetic localization costs $O((L E^{1/4})^{-2})$ per squared norm. The map to the two localized functions is isometric. By the variational principle the counting bound is the sum of the counts of the two lower comparison forms on these enlarged domains, allowing free boundary values, at $E+O((L E^{1/4})^{-2})$. In the outer part use (6). In the inner part keep the exact factor $1/2$ in the shape kinetic energy, discard the nonnegative angular kinetic part and use $V-C x_1$.

Here is a useful elementary weighted cell estimate. On any convex cell $D\subset\mathcal D$ of diameter $d_0$,
$$
\int_D |f-\bar f|^2 J\le C d_0^2\int_D |\nabla f|^2 J,\qquad
\bar f=\frac{\int_D f J}{\int_D J}.
\tag{7}
$$
Write the variance as the double difference integral divided by twice the cell mass. Integrate the gradient along the line segment using Cauchy–Schwarz. For its first half $z=(1-t)x+ty$ we have $J(z)\ge(1-t)^{24}J(x)$ because (3) is a product of 24 nonnegative linear factors on the chamber. Change $x$ to $z$ with Jacobian cost at most eight. The second half uses $y$ instead. This proves (7) initially for smooth functions and hence for the restrictions by form approximation. No lower bound on $J$ at a collision face is needed.

Partition the outer part into cubes of side $\delta E^{-1/2}$ intersected with the chamber and the radial half-space, where $\delta$ is a sufficiently small fixed constant. By (6)–(7), each cell contributes at most $a_\lambda$ to the upper count, and none unless $x_1+V\le C E$ somewhere on it. Equivalently, put one weighted-mean condition per component on each potentially contributing cell; on the common nullspace the form exceeds the counting energy. If the first cell coordinate has index $i\gtrsim L E^{3/4}$, there are at most
$$
C(1+E^{3/2}/i)^2
$$
possible pairs of the other indices because $x_1^2(x_2^2+x_3^2)\le C E$ somewhere there. Also $i\le C E^{3/2}$. Summing gives at most $C_\lambda E^{9/4}/L$ for fixed $L$ and large $E$.

**Interior.** Rescale the singular values by $E^{1/4}$, using $x$ now for the scaled shape. The semiclassical parameter is $\varepsilon=E^{-3/4}$. The inner lower form divided by $E$ is the weighted kinetic form with factor $\varepsilon^2/2$ plus $V(x)-O_L(\varepsilon)$ on $x_1\le2L$. In a fixed thin strip of width $\eta$ at any face of this bounded polytope, (7) on cells of side $\delta\varepsilon$ costs at most $C_{\lambda,L}(\eta+\varepsilon)\varepsilon^{-3}$ levels. One may take polyhedral strips by successive cuts parallel to the faces, giving convex pieces. On the remaining compact interior use small cubes with Neumann boundaries. On each full cube replace $V$ by its infimum and the kinetic coefficient by $\varepsilon^2/2$ times the ratio of the minimum and maximum of $J$. The ordinary cosine count on the cube, multiplied by $\varepsilon^3$, tends to the cube volume times $(2\pi)^{-3}$ times the volume of the allowed momentum ball for that lower comparison. Partial boundary cubes can be covered by the same thin-strip estimate. Taking the mesh to zero after the high-energy limit and then $\eta\downarrow0$ gives the integral in (5) restricted to $x_1\le2L$. Finally send $L\to\infty$ using the outer count. This proves (5).

**Volume.** The integral in (5) divided by $(2\pi)^3$ is $C_*$. Indeed
$$
\int_{\mathcal D}e^{-V(x)}\,dx=\frac{\Gamma(1/4)^3}{96}
$$
by symmetry and $z_i=x_j x_k$ on the positive octant, with Jacobian $2\sqrt{z_1z_2z_3}$ for $x\mapsto z$. The Gaussian momentum integral is $(2\pi)^{3/2}$. The sublevel volumes scale as $E^{9/4}$ by homogeneity, giving the factor $\Gamma(13/4)$ in passing from the exponential integral to the unit sublevel volume.

## 3. The charge representation at a regular shape and momentum

On a compact set of scaled regular shapes write $Z$ for the full scaled matrix and $\varepsilon=E^{-3/4}$ as above. Dilation $X=E^{1/4}Z$ changes the operators to
$$
H/E=-\tfrac{\varepsilon^2}2\Delta_Z+V(Z)+\varepsilon B(Z),
\qquad
Q(v)/\sqrt E=-i\varepsilon\sum_{a,i}\theta^a(\gamma^i v)\partial_{Z_i^a}
 +\mathcal B_v(Z),
\tag{8}
$$
where $\mathcal B_v$ is exactly the quadratic commutator multiplier of the physical supercharge. At a diagonal shape $x$ and radial covector $p$ substitute the covector with diagonal entries $p_i$ in the first-order expression in (8). Denote the resulting matrix divided by $\sqrt{2e(x,p)}$ by $\Theta_{x,p}(v)$. It is well defined since $V(x)>0$ on regular shapes.

This is a Clifford representation on $\mathcal F$. One way to see the identity is to apply $Q(v)^2=|v|^2 H$ on invariant tests to a smooth angular test times a rapidly oscillating radial phase $e^{ip\cdot x/\varepsilon}$ and take the terms of order one in the scaled square. The gauge orbit alone has trivial effective stabilizer at a regular point, so its invariant tests realize every fiber value there by local extension and gauge transport. The diagonal shape covector is orthogonal to the orbit. Thus the squared matrix equals $|v|^2/2$ on the full fiber, and polarization gives the relations. Scalar rotations of the three shapes play no role. The joint stabilizer action $\tau(k)$ sends the Clifford labels to their spin transforms, by charge covariance. Consequently
$$
\mathcal F_\tau \simeq \mathcal S|_K\otimes \mathcal R_{x,p},\qquad
\mathcal R_{x,p}=\operatorname{Hom}_{\rm Cl}(\mathcal S,\mathcal F)
$$
where the intertwiners use $\Theta_{x,p}$ and have the induced $K$ action.

**Identifying the second factor.** The representation class of $\mathcal R_{x,p}$ is constant on the connected regular shape and momentum domain. Indeed its character can be obtained by taking the trace of $\tau(k)$ times the inverse slow spin action in the matrix algebra generated by $\Theta_{x,p}$, divided by 256. This depends continuously on $(x,p)$ since every slow matrix is a finite polynomial in the Clifford generators. The character multiplicities are continuous integers. We may pass also to the limit $p=(P,0,0)$ as $P\to+\infty$ at any fixed regular shape. There the normalized generator is $\theta^1(\gamma^1 v)$.

In the exterior polarization the three color modules give the graded tensor product of three copies of $\mathcal S$, with color one placed first. The spatial spin action is the tensor product by connectedness and Clifford covariance. The gauge sign $d$ acts by the product of the parities of the flipped colors since the color action preserves the empty vector (the threshold paper, §2.1). Thus the action on factor $i$ is $\Pi^{(1-d_i)/2}U_k$. By the [lift identity (2)](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic) this equals $L(e_i)U_k L(e_i)^*$, because $k e_i=d_i e_i$. The same $L(e_1)$ implements the normalized generator in the first factor. Removing it leaves
$$
\mathcal R_{x,p}\simeq(\mathcal S\otimes\mathcal S)|_K.
\tag{9}
$$

At a general point of the orbit transport $\Theta_{x,p}$ covariantly. On the angular space the slow matrix algebra therefore acts pointwise with covariant labels. Factoring it out gives the induced representation from $\mathcal R_{x,p}$. To see this explicitly, an intertwiner from the constant slow module to angular functions is a field of fiber intertwiners. At group argument $g$, rotate the spin label back by the slow action $U_g$, as well as the output by the fiber action, to express it as a function with values in $\mathcal R_{x,p}$. The right transformation is the inverse induced $K$ action, with the left action now ordinary translation. Conversely every such function defines an intertwiner by reversing these rotations. By compact group decomposition the multiplicity of $V_\mu$ in this residual angular action is $D_\mu$. Thus on $\mathcal A_\lambda$ the rank of the angular projection onto residual type $\mu$ at every regular $(x,p)$ is exactly
$$
a_{\lambda\mu}=(\dim V_\lambda)m_{\lambda\mu}D_\mu,\qquad
m_{\lambda\mu}=\operatorname{mult}(V_\lambda,\mathcal S\otimes V_\mu).
\tag{10}
$$
These ranks sum to $a_\lambda$. Only finitely many $\mu$ enter for fixed $\lambda$ by tensor reciprocity. This calculation concerns a finite-dimensional subspace of angular functions and the symbol of the charges. We next relate the projections to actual quantum states.

## 4. A matching count with the exact normalized charges

Write $\mathcal P_\mu$ for the projection on the positive space in (4) of the [charge factorization](BFSS-Supersymmetric-Scattering.md#2-charges-on-the-physical-space) onto $\mathcal S$ tensored with residual type $\mu$, extended by zero on the kernel. It commutes with $H$ and physical type. We prove
$$
\liminf_{E\to\infty} E^{-9/4}
\operatorname{Tr}_{\mathcal H_\lambda}
 \big(\mathbf1_{(0,E]}(H)\mathcal P_\mu\big)
\ge C_* a_{\lambda\mu}
\tag{11}
$$
for each absent physical type $\lambda$. The proof uses smooth localized packets and includes the nonlocal normalization $(2H)^{-1/2}$.

**Packets and angular projectors.** Work first in a fixed compact box region strictly inside $\mathcal D$ and retain $p$ with $\eta\le e(x,p)\le1-\eta$ for fixed $0<\eta<1/2$. Use disjoint full shape cubes of side $l=\sqrt\varepsilon$ and centers $x_0$, and the momenta $p=2\pi\varepsilon m/l$ for $m\in\mathbb Z^3$ in the specified band at $x_0$. Flatten the density on the region by multiplying functions by $J^{1/2}$ in the scaled variables with the constant normalization included. In these coordinates use
$$
\Psi=l^{-3/2}\chi((x-x_0)/l)
 e^{i p\cdot(x-x_0)/\varepsilon}\,b ,
\tag{12}
$$
where $\chi$ is a real smooth cutoff strictly inside the unit cube centered at zero, $0\le\chi\le1$. For each cube and momentum choose $b$ from an orthonormal basis of the joint angular subspace in (10) at $(x_0,p)$. These are in the physical form and operator cores in the original variables. They form a Bessel family with bound one: on each cube before the cutoff the different momenta are orthogonal even with different angular bases, and the common multiplication by $\chi$ is contractive. The squared norm of each packet is $\int\chi^2$.

In the following estimates an angular coefficient may also be replaced by a uniformly smooth bounded angular vector such as a finite product of frozen Clifford matrices applied to $b$, or a rotation thereof. Smooth bounds are uniform: the initial unit vectors belong to a fixed finite-dimensional smooth angular space, and all matrix functions and group actions used here depend smoothly on compact sets. In the original gauge-covariant interpretation, the frozen matrices are transported over the orbit as in Section 3.

Let $e_0=e(x_0,p)$. Direct differentiation in (8) shows, uniformly on this family,
$$
\|(H/E-e_0)\Psi\|=o(1),\qquad
\left\|\frac{Q(v)}{\sqrt{2E e_0}}\Psi-
\Psi[\Theta_{x_0,p}(v)b]\right\|=o(1)
\tag{13}
$$
for each fixed unit spinor $v$, writing $\Psi[b']$ for replacement of the angular coefficient. Indeed differentiating the amplitude costs $O(\varepsilon/l+\varepsilon^2/l^2)$ in the scaled second-order expression and $O(\varepsilon/l)$ in the first. Smooth angular, frame and density derivatives cost $O(\varepsilon)$ or smaller, and freezing the symbols costs $O(l)$. All coefficients are smooth on the chosen compact regular region. The kinetic principal symbol is $|p|^2/2$ by orthonormality of the shape directions.

The bounded true normalized charge $\Theta(v)=Q(v)(2H)^{-1/2}$, extended by zero on the kernel, can replace $Q(v)/\sqrt{2E e_0}$ in (13). The norm of the difference on the packet is bounded by
$$
2^{-1/2}\|(\sqrt{H/(E e_0)}-1)\Psi\|
\le 2^{-1/2}\|(H/(E e_0)-1)\Psi\|,
$$
which tends to zero. The component on the kernel is itself $o(1)$ by (13). Finite products of bounded normalized charges act by the corresponding frozen products up to $o(1)$, by telescoping with (13) on the modified angular inputs.

The residual rotation on the positive space is the physical rotation times the inverse slow action implemented by the normalized charges. Its isotypic projection is the Haar integral against $(\dim V_\mu)\overline{\chi_\mu(g)}$ with $\chi_\mu$ the character. The slow matrices are finite linear combinations of the 16-generator Clifford monomials with uniformly bounded coefficients as $g$ ranges over the compact group. Rotations leave the shape factor of (12) unchanged. The preceding product estimates therefore compare the actual projection to the exact frozen angular projection in (10), uniformly on (12). As $b$ was chosen in the latter's range,
$$
\|(\mathcal P_\mu-1)\Psi\|=o(1).
$$
Also the spectral projection outside $(0,E]$ has norm $o(1)$ on each packet by (13) and the fixed energy margin. This proves joint concentration for the **exact** commuting projections.

**Trace and saturation.** For an orthogonal projection its trace is at least the sum of its expectations on any Bessel family of bound one, by the defining frame inequality on an orthonormal basis of its range. Apply this to the joint count. The number of packets is a Riemann sum with cell volume $(2\pi\varepsilon)^3$ per angular vector in shape and momentum. Each contributes $\int\chi^2-o(1)$ uniformly. Multiply by $\varepsilon^3=E^{-9/4}$. Exhaust the regular chamber by finite unions of compact boxes, take $\eta\downarrow0$ and choose cutoffs with $\int\chi^2$ tending to one. The phase-space volume is finite by Section 2. This proves (11).

Summing (11) over the finite possible $\mu$ attains (5) because $\sum_\mu a_{\lambda\mu}=a_\lambda$. Hence each (11) is a limit with equality. For every $\mu$ in Theorem 1 there is an absent physical type $\lambda$ with $m_{\lambda\mu}>0$ by the [closed-type witness construction](BFSS-Supersymmetric-Scattering.md#6-a-confined-physical-type-in-each-other-supermultiplet). The left trace before scaling in (11) equals $(\dim V_\lambda)m_{\lambda\mu}N_\mu(E)$ by the actual factorization. Cancel this fixed multiplicity using (10). This proves (1). $\square$

## 5. Computing the singlet coefficients

The connected stabilizer is $\operatorname{Spin}(6)$ on the unused axes. Its four cosets in $K$ correspond to the sign matrices $d$, with the three nonidentity classes conjugate by permutations of the active axes with suitable sign adjustments. Use one torus angle $\theta$ on a plane in the active three-space and the other three angles on the unused six-space. The two needed coset averages are at $\theta=0,\pi$. The ambiguity of the spin lift is absorbed by the center in the connected stabilizer.

Let $F_\theta$ be the character of $\mathcal S$ and $A_{\mu,\theta}$ the character of $V_\mu^*$ after substituting the first angle. For a Weyl-invariant character $f$ on the last three angles write
$$
\mathfrak I(f)=\sum_{\sigma\in W(D_3)}\det(\sigma)\,
 [e^{\sigma\delta-\delta}] f,\qquad \delta=(2,1,0).
$$
This is the multiplicity of the trivial $\operatorname{Spin}(6)$ representation by Weyl alternation, with $W(D_3)$ the permutations and even sign changes. It also applies to the class functions obtained by fixing the first angle since the chosen first-plane rotation commutes with the last-six subgroup. Then
$$
D_\mu=\tfrac14\left[
\mathfrak I(F_0^2 A_{\mu,0})+3\,\mathfrak I(F_\pi^2 A_{\mu,\pi})\right].
$$
Use the eight-factor slow character from [the channel calculation](BFSS-Open-Channels.md#6-finite-representation-rule). For the 84 use the exterior cube of the nine vector weights, and for the 128 the half-integral terms of the slow character, equivalently $\mathbf9\otimes\mathbf{16}-\mathbf{16}$. All characters here are self-dual. The integer calculation gives

| Type | Identity coset | One two-sign flip | $D_\mu$ |
|---|---:|---:|---:|
| $\mathbf{44}$ | 2002 | 62 | 547 |
| $\mathbf{84}$ | 2040 | 60 | 555 |
| $\mathbf{128}$ | 3856 | 0 | 964 |

As a check the three rows sum to 2066 after averaging, the dimension of $K$-invariants in $\mathcal S^{\otimes 3}$. Only the last two rows enter (2). The singlet contributions in (2) are orthogonal even when their energies coincide, since the projections on the multiplicity labels are orthogonal. This proves Corollary 2. $\square$

[Reproducible integer calculation](checks/check_bfss_embedded.py) evaluates these characters, the two closed physical witnesses, and the phase volume. The Weyl law counts eigenvectors with multiplicities. It gives no spacing or simplicity assertion about distinct positive levels.
