# Which relative SU(2) BFSS rotation sectors can escape?

This note works with the undeformed supersymmetric matrix Hamiltonian. The connection with the signed wave work is a question about narrow ends: which apparent classical escape directions actually carry quantum states? Here the transverse fermions and the gauge constraint determine the answer.

## 1. Inputs and exact criterion

We use two results of OpenAI with their common trace-orthonormal convention.

* [*Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf), (1.1) and Lemmas 2.1–2.2, specifies the closed physical form, its matrix potential and reduction by $\operatorname{Spin}(9)$. Its Proposition 3.4 confines sectors above a fixed threshold for the second highest-weight coordinate. Its Theorem 1.1 proves unbounded positive point spectrum.
* [*The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), (1.1)–(1.2), Theorem 1.1 and Proposition 2.5 give the one-dimensional even singlet kernel. We use the neutral oscillator line and its permutation phase in Lemma 4.3 and the discussion **A compatible phase** in §4.2 for two singleton blocks.

Write $X\in\mathbb R^{3\times9}$ with rows $x^a$, $a=1,2,3$, and $\mathcal F$ for the irreducible complex Clifford module of the 48 real fermions $\{\theta^a_\alpha,\theta^b_\beta\}=\delta_{ab}\delta_{\alpha\beta}$. On the gauge-invariant Hilbert space $\mathcal H=[L^2(dX;\mathcal F)]^{SU(2)}$ the nonnegative Hamiltonian $H$ is the closure by the supercharge form in those references. On its compact smooth invariant core the differential expression is
$$
H=-\tfrac12\Delta_X+V(X)+B(X),\quad
V=\sum_{a<b}|x^a\wedge x^b|^2,\qquad
B=\tfrac i2\sqrt2\,\epsilon_{abc}x_i^a\gamma^i_{\alpha\beta}
\theta^b_\alpha\theta^c_\beta.
\tag{1}
$$
Here the $\gamma^i$ are real symmetric Clifford matrices for $\mathbb R^9$ and $\|B(X)\|\le C|X|$. The gauge action on the rows is through $SO(3)$ with its specified lift on $\mathcal F$. The commuting rotation action is $G=\operatorname{Spin}(9)$. Use $H_\lambda$ for the restriction to its entire isotypic space $\mathcal H_\lambda$, in dominant weight coordinates $\lambda_1\ge\lambda_2\ge\lambda_3\ge\lambda_4\ge0$ all integral or all half-integral.

Let $\mathcal S$ be the 256-dimensional Clifford module for a **single** 16-fermion color, with the $G$ action induced by the real spin representation on the generator labels. Let $\Pi$ be the exterior parity for the polarization $\gamma^1\gamma^2\gamma^3$ of the threshold paper, and $\mathcal S^\pm$ the two eigenspaces. Use spherical harmonics $\mathcal Y_\ell$ on $S^8$ and define the angular space
$$
\mathcal C=\{f\in L^2(S^8;\mathcal S):f(-n)=\Pi f(n)\},\qquad
\mathcal C_\lambda=P_\lambda\mathcal C
$$
for the joint action on argument and spin. Here $P_\lambda$ denotes isotypic projection in the indicated representation.

### Theorem 1. A necessary and sufficient escape test

For every $\lambda$,
$$
\begin{array}{ll}
\mathcal C_\lambda=0&\Longrightarrow H_\lambda\text{ has compact resolvent},\\
\mathcal C_\lambda\ne0&\Longrightarrow \sigma_{\rm ess}(H_\lambda)=[0,\infty).
\end{array}
\tag{2}
$$
The first implication holds simultaneously on the direct sum of **all** types absent from $\mathcal C$, with a linear confining form bound outside a ball. This direct sum has trivial kernel. For the second implication one can use radial waves times smooth angular spinors and an explicitly normalized transverse Gaussian. In particular **every type with $\lambda_2>2$ is confined**. The value 2 itself occurs in the continuum.

A finite rule for the whole test is
$$
\dim\mathcal C_\lambda=(\dim V_\lambda)\!
\sum_{0\le\ell\le\lambda_1+2}
\operatorname{mult}\big(V_\lambda,\mathcal Y_\ell\otimes\mathcal S^{(-1)^\ell}\big).
\tag{3}
$$
The dimension counts all magnetic substates. The [wave-operator theorem](BFSS-Two-Body-Scattering.md#theorem-1-wave-operators-and-spectral-type) identifies the full continuous spectrum. Formula (2) concerns the essential spectrum. It does not exclude embedded eigenvalues in an open sector.

## 2. A tube with no radial cross derivatives

Let $r$ be the largest singular value of $X$. In a tube about the nonzero rank-one matrices write
$$
X=r u n^T+Y,\quad u\in S^2,\quad n\in S^8,\quad
Yn=0,\quad Y^Tu=0,\qquad |Y|<\epsilon r ,
\tag{4}
$$
where $|\cdot|$ is Frobenius norm and $0<\epsilon<1/4$. The top singular value is simple and (4) is unique up to $(u,n)\mapsto(-u,-n)$. The normal fiber is $\operatorname{Hom}(n^\perp,u^\perp)$ of dimension 16. Use its induced metric connection. In parallel frames a horizontal displacement $(h,k)=(du,dn)$ contributes $(rh-Yk)n^T+u(rk-Y^T h)^T$. Together with the radial and vertical displacements these three blocks are mutually orthogonal. Thus the metric and measure are exactly
$$
dr^2+|D Y|^2+|\mathcal T(h,k)|^2,\qquad
\mathcal T=\begin{pmatrix}r I_2&-Y\\-Y^T&r I_8\end{pmatrix},
\qquad
dX=r^{10}J\,dr\,du\,dn\,dY,\quad
J=\det(I_2-YY^T/r^2).
\tag{5}
$$
Here $du,dn$ in the measure are sphere area, divided by two on the double cover. Constant area factors will be absorbed in unitary identifications. The quartic term is
$$
V=r^2|Y|^2+V_4(Y),\qquad 0\le V_4(Y)\le C|Y|^4,
$$
where $V_4$ is the squared area of the two normal rows, by the singular values. Off a narrower tube $V\ge c_\epsilon r^4$ since the sum of squares of the smaller singular values is then at least a fixed fraction of $r^2$. Everywhere $r\le|X|\le\sqrt3\,r$.

Multiply by $r^5 J^{1/2}$ to use the product density in the tube. For compactly supported tests in it, the operator becomes
$$
-\tfrac12\partial_r^2+H_\perp(r,u,n)+B(Y)+V_4(Y)+W_{\rm den}
 +\tfrac12\nabla_h^* \mathcal T^{-2}\nabla_h ,
\tag{6}
$$
where $\nabla_h$ is horizontal differentiation by the normal connection in the trivial ambient spin frame,
$$
H_\perp=-\tfrac12\Delta_Y+r^2|Y|^2+r B(un^T),\quad
W_{\rm den}=\tfrac14(\partial_r^2+\Delta_Y)\log(r^{10}J)
+\tfrac18|(\partial_r,\nabla_Y)\log(r^{10}J)|^2 .
$$
In particular $|W_{\rm den}|\le C/r^2$. To verify (6), use the quadratic form of the metric (5), integrate the conjugated radial and vertical squares by parts and note $\nabla_h J=0$. The angular derivative is the derivative holding $Y$ parallel. The horizontal term is nonnegative and its tensor coefficients and fixed horizontal derivatives in smooth local frames are $O(r^{-2})$. These statements use $|Y|/r<\epsilon$ and compactness of the two spheres.

## 3. The true transverse ground space

At $u=e_3$ the fermionic constant is
$$
B(un^T)=i\sqrt2\,\theta^1_\alpha\gamma(n)_{\alpha\beta}\theta^2_\beta .
$$
The color pair carries sixteen complex fermion oscillators. The eigenvalues of $\gamma(n)$ are $+1,-1$ each eight times, giving fast spin minimum $-8\sqrt2$ and gap $\sqrt2$. The bosonic ground energy is $8\sqrt2 r$. The normalized Gaussian
$$
g_r(Y)=\left(\frac{\sqrt2 r}{\pi}\right)^4\exp(-\sqrt2 r |Y|^2/2)
$$
times the unique fast spin ground line and arbitrary slow $\mathcal S$ therefore spans the full kernel. The spin gap and oscillator gap give on the full normal fiber
$$
H_\perp\ge\sqrt2 r(1-P_{\rm gr})
\tag{7}
$$
in quadratic form, where $P_{\rm gr}$ is this projection. We may extend by zero in $Y$ when a test is supported inside the tube. No lower bound throwing away the fermionic cancellation would give (7).

We spell out the remaining gauge identification. At $u=e_3$ the stabilizer rotates the first two colors. The fast line has zero charge, and $\mathcal S$ uses only the third color. The other component preserving the *unoriented* color line can be represented by exchanging the two eigenvalues of a diagonal traceless matrix. It sends $n$ to $-n$, acts on the fast ground section with no extra phase by [OpenAI, §4.2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), and negates all slow Clifford generators. In the exterior polarization the color action preserves the empty vector and hence acts on the slow factor by $\Pi$. The Gaussian is invariant. This proves precisely the condition $f(-n)=\Pi f(n)$. Rotation of the oriented color axis extends the resulting section over $u$ by gauge covariance. The construction is $G$-equivariant by the same fast-line result. In particular the ground projection of a gauge-invariant tube function at fixed $r$ takes values in $\mathcal C$. Conversely multiplying any such angular amplitude by the Gaussian and ground section gives the corresponding invariant fiber wave. Smooth angular amplitudes give smooth sections. These facts use only the two-singleton oscillator in the threshold paper.

## 4. Confinement and a closed complement

On the tube,
$$
\left|\langle f,B(Y) f\rangle\right|
\le C r^{-1}\|f\|\,\big(\langle f,H_\perp f\rangle+C r\|f\|^2\big)^{1/2}
\le \tfrac14\langle f,H_\perp f\rangle+C r^{-1/2}\|f\|^2
\tag{8}
$$
for $r\ge1$, using the oscillator potential and the bounded spin matrix. For types absent from $\mathcal C$, (7) applies with zero ground projection. The radial and horizontal terms in (6) are nonnegative. Off an inner tube use $V\ge c_\epsilon r^4$ and $\|B\|\le C r$. A smooth partition of unity in squares between the two regions, depending on $|Y|/r$ near the tube, has gradient $O(1/r)$ by homogeneity. The associated kinetic localization cost is $O(1/r^2)$. The cutoffs are rotation and gauge invariant. An additional fixed radial cutoff handles the ball. Thus
$$
\mathfrak q[\Psi]+C\|\Psi\|^2\ge c\int (1+r)|\Psi|^2\,dX
\tag{9}
$$
on the sum of absent types, with constants independent of the type. Here $\mathfrak q$ is the form of $H$. One may first work on finite sums of projected core functions and pass by form density using compact group reduction. Local $H^1$ bounds follow by localization to a larger ball, boundedness there of the potentials, and nonnegativity of the complementary localized form. Rellich on balls and (9) give compact form embedding. The unique zero mode is a singlet and the singlet channel is present by Section 6 below.

We record a stronger estimate for use in scattering. Choose a fixed smooth radial cutoff $\chi(|Y|/r)$ equal to one for $|Y|\le\epsilon r/4$ and zero already at $\epsilon r/2$. Replace $g_r$ by $g_r^\chi=\chi g_r/\|\chi g_r\|$, extended by zero. All errors of this replacement for polynomial oscillator moments and any fixed number of radial derivatives are $O(e^{-c r^3})$ for $r$ large, by Gaussian tails. Let $\mathcal J_r:\mathcal C\to L^2(du\,dn\,dY;\mathcal F)$ be the isometry using this cut Gaussian and Section 3's spin section, with constant area normalization. On $r>R$ large use it in product density and write $\mathcal J$ for the resulting radial isometry, extended by zero elsewhere in physical space after undoing the density change.

For every form vector $\Psi\perp\operatorname{ran}\mathcal J$, (9) holds, including inside rotation types present in $\mathcal C$. Indeed the inner tube localization can equal one on the support of the cut Gaussian. Its ground projection then has norm $O(e^{-c r^3})$ times the local norm of the input at each $r>R$, by orthogonality to $\mathcal J_r$. More generally the same proof gives, for arbitrary physical form vectors,
$$
\mathfrak q[\Psi]+C_R\|\Psi\|^2
\ \ge\ c\int (1+r)|(1-\mathcal J\mathcal J^*)\Psi|^2\,dX .
\tag{10}
$$
In fact the squared norm subtracted from the inner localization by (7) differs from $\|\mathcal J_r^*\Psi\|^2$ by at most $C e^{-c r^3}$ times the shell norm squared. The partition in squares recovers the total mass and the projection commutes with $r$. These estimates first hold on the core and pass by lower semicontinuity. In the tube the same localization also controls the squared product-density radial derivative on any smaller tube beyond a fixed radius, by (6)–(8) and the bounded localization error.

## 5. The radial block and essential spectrum

Fix a type $\lambda$ and restrict the angular isometry to the finite-dimensional space $\mathcal C_\lambda$. On $C_c^\infty((R,\infty);\mathcal C_\lambda)$,
$$
H\mathcal J f=\mathcal J(h_D+V_P)f+T f,\qquad
h_D=-\tfrac12\partial_r^2,\qquad \mathcal J^*T=0 ,
\tag{11}
$$
where $h_D$ will use the Dirichlet endpoint at $R$ and
$$
\|V_P(r)\|\le C_\lambda r^{-2},\qquad
T f=D_1(r)f'(r)+D_0(r)f(r),\qquad
\|D_1(r)\|\le C_\lambda r^{-1},\quad
\|D_0(r)\|\le C_\lambda r^{-1/2}.
\tag{12}
$$
The latter two norms are from $\mathcal C_\lambda$ into the shell Hilbert space in product density.

In fact $\|\partial_r^j\mathcal J_r\|\le C_j r^{-j}$ for $j=1,2$ by the explicit Gaussian and $\mathcal J_r^*\partial_r\mathcal J_r=0$ by real normalization with fixed spin section. The fast operator kills the uncut ground state and the cutoff error is exponentially small. The $B(Y)$ term has norm $O(r^{-1/2})$ on the ground input but **zero compression**, by oddness in $Y$. The quartic normal term has norm $O(r^{-2})$ by its eighth Gaussian moment. The density and angular terms cost $O_\lambda(r^{-2})$, since the Gaussian is horizontally constant and the smooth angular space is finite dimensional. These bounds prove (11)–(12). They also bound the form of $\mathcal J f$ by $C_\lambda\|f\|_{H^1}^2$ for tests away from the endpoint. Compactly supported smooth invariant tube functions here belong to the operator domain by integration by parts against the form core.

If $\mathcal C_\lambda\ne0$, choose a smooth unit vector $a$ in it and let
$$
f_L(r)=L^{-1/2}\eta(r/L)e^{ikr}a,\qquad
\eta\in C_c^\infty(1,2),\quad\|\eta\|_2=1 .
$$
Then $\mathcal J f_L$ are unit, weakly null and satisfy $\|(H-k^2/2)\mathcal J f_L\|=O_{\lambda,k}(L^{-1/2})$ by (11)–(12). This gives all $k^2/2\ge0$ in the essential spectrum. Nonnegativity excludes any other values. Together with (9) this proves (2).

## 6. Finite representation rule

The slow fermion representation splits as
$$
\mathcal S^+=\operatorname{Sym}^2_0(\mathbf9)\oplus\Lambda^3(\mathbf9),
\qquad
\mathcal S^-=\ker\big(\mathbf9\otimes\mathbf{16}\xrightarrow{\gamma}\mathbf{16}\big),
\tag{13}
$$
of dimensions $44+84$ and $128$. Here $\mathbf{16}$ denotes the complexified spin representation. For a short weight calculation, the sixteen generator labels have weights $\pm w$ for $w=(1,\pm1,\pm1,\pm1)/2$. The character of the Clifford module is the product of the eight $e^{w/2}+e^{-w/2}$. Its integral weights have maximal dominant weights $(2,0,0,0)$ and $(1,1,1,0)$, each once. Its half-integral weights have maximum $(3/2,1/2,1/2,1/2)$ once. Indeed with all signs positive one gets $(2,0,0,0)$, flipping one gives a weight in the orbit of the half-integral maximum, and flipping two differing only in the last sign gives a weight in the orbit of $(1,1,1,0)$. No other maxima occur: all integral coordinates are bounded by 2 with a 2 forcing the other three to be zero by sign alignment. Four integral coordinates of absolute value one are impossible since the sum in any signed direction is at most 3 by the eight-factor product. The same sum bound handles half-integral weights. The displayed maxima have the indicated multiplicities by direct sign count. Their Weyl dimensions exhaust 256, with the three indicated tensor realizations. The central $-1$ of $G$ acts by exterior parity, as in the threshold paper's polarization argument, distinguishing the two summands in (13).

Decompose functions on $S^8$ into spherical harmonics. Degree $\ell$ has highest weight $(\ell,0,0,0)$ and sign $(-1)^\ell$ under $n\mapsto-n$. This gives (3): if $V_\lambda$ occurs, reciprocity gives $\mathcal Y_\ell$ in $V_\lambda\otimes(\mathcal S^{(-1)^\ell})^*$, so $\ell\le\lambda_1+2$. Thus each isotypic angular space is finite dimensional and smooth. The singlet occurs exactly once through $\mathcal Y_2$ and the $44$.

Alternatively restrict a channel at a fixed $n$ to $\operatorname{Spin}(8)$. An occurring type must share a stabilizer constituent with $\mathcal S$, by evaluation at the pole and transitivity. Every stabilizer weight of $\mathcal S$ has first coordinate at most 2, while every constituent of $V_\lambda$ has highest first coordinate at least $\lambda_2$ by [OpenAI, orthogonal restriction, Lemma 3.1](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf). This proves the threshold claim. The type $(2,2,0,0)$ occurs in $\mathcal Y_2\otimes\operatorname{Sym}^2_0(\mathbf9)$: for mutually orthogonal isotropic highest-plane vectors $w_1,w_2$ the square of the determinant of their two evaluations on the two vector arguments is harmonic in each argument and highest of that weight. This proves sharpness and completes Theorem 1. $\square$

[Exact character checks and channel calculator](checks/check_bfss_channels.py) use integer weights and the type $B_4$ Weyl alternation formula. The criterion uses the actual oscillator ground spin space, not the full fermion space of the matrix Hamiltonian.
