# Sixteen charges and the exact angular form of two-body scattering

The [radial wave operators](BFSS-Two-Body-Scattering.md#theorem-1-wave-operators-and-spectral-type) give a unitary collision operator. We change to the free relative position in nine dimensions, identify all sixteen asymptotic supercharges and reduce the on-shell scattering matrix to scalar phases. We also isolate a subspace with compact resolvent **by supermultiplet**, which cuts across the open and closed rotation sectors of the [angular test](BFSS-Open-Channels.md#theorem-1-a-necessary-and-sufficient-escape-test).

## 1. Free particles and the result

Keep the Hamiltonian, orientation, parity $\Pi$ and slow Clifford module $\mathcal S$ of [the channel calculation](BFSS-Open-Channels.md#1-inputs-and-exact-criterion). Use the free relative space
$$
\mathcal H_0=\{\psi\in L^2(\mathbb R^9;\mathcal S):\psi(-x)=\Pi\psi(x)\},\qquad
H_0=-\tfrac12\Delta .
$$
For $r>R$ put $(I\psi)(r,n)=r^4\psi(r n)$ and $J_0=\mathcal J I$, with the same cut fast ground isometry $\mathcal J$ as before. Thus $J_0$ ignores the bounded region in the comparison space. Use Fourier convention $(2\pi)^{-9/2}e^{-ip\cdot x}$ and radial momenta $p=k n$, $k>0$. Write $\theta(v)$ for the slow Clifford generator, $\{\theta(v),\theta(w)\}=\langle v,w\rangle I$ for real $v,w\in\mathbb R^{16}$.

### Theorem 1. One phase per even orbital harmonic

The strong limits
$$
W_\pm=\lim_{t\to\pm\infty}e^{itH}J_0 e^{-itH_0}
$$
are isometries onto the full absolutely continuous subspace. For every real spinor $v$, the physical supercharge $Q(v)=\sum v_\alpha Q_\alpha$ obeys
$$
Q(v) W_\pm=W_\pm Q_0(v),\qquad
\widehat{Q_0(v)\psi}(p)=\theta(\gamma(p)v)\widehat\psi(p)
\tag{1}
$$
on the free form domain. There is a smooth unitary $L(n)$ on $\mathcal S$ satisfying
$$
L(n)\theta(v)L(n)^*=\theta(\gamma(n)v),\qquad
L(-n)=\Pi L(n),\quad
L(g n)=U_g L(n)U_g^*
\tag{2}
$$
for the slow spin action $U_g$ of $G=\operatorname{Spin}(9)$. In the unitary coordinates
$$
(\mathscr U\psi)(k,n)=L(n)^* k^4\widehat\psi(k n),
$$
the scattering operator has the exact form
$$
\boxed{\quad
\mathscr U W_+^* W_-\mathscr U^{-1}
=\int_{k>0}^{\oplus}
\left(\sum_{j\ge0}\sigma_{2j}(k)\,P_{\mathcal Y_{2j}}\right)
  \otimes I_{\mathcal S}\,dk,\qquad |\sigma_{2j}(k)|=1\ \text{a.e.}
\quad}
\tag{3}
$$
Here $\mathcal Y_\ell$ are scalar spherical harmonics on $S^8$. The dependence on spin in the original momentum variables is restored by the two $L$ factors. Formula (3) does not specify the values of the phases.

### Theorem 2. Confined supermultiplets

There is an equivariant unitary factorization on the positive spectral subspace
$$
\mathcal H_{>0}\simeq \mathcal S\otimes\mathcal M,\qquad
H=I\otimes h,\qquad Q(v)(2H)^{-1/2}=\theta(v)\otimes I .
\tag{4}
$$
The last equality means bounded extension away from zero. The absolutely continuous part of $\mathcal M$ is $L^2(\mathbb R_+,dk)\otimes L^2_{\rm even}(S^8)$ with $h=k^2/2$. Further, $h$ has compact resolvent on the direct sum of all $G$ types of $\mathcal M$ **other than** $(2j,0,0,0)$ for $j=0,1,\ldots$. We call these labels of the multiplicity space supermultiplet types. They are distinct from the physical rotation labels on the full tensor product.

## 2. Charges on the physical space

We use [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf), Proposition 2.1 and Lemma 2.3 with coupling one, deformation zero and $N=2$. For unit $v$ the charge is essentially self-adjoint on the invariant core and its squared norm on the core is the physical form. Thus its closure has domain $D(H^{1/2})$ and $Q(v)^2=H$ by the closed form identity. In particular it commutes strongly with $H$. For arbitrary $v$ use real linearity and scaling. On $\mathcal H_{>0}$ the bounded operators
$$
\Theta(v)=Q(v)(2H)^{-1/2}
$$
are first defined by spectral intervals separated from zero and then extended by the norm identity. Polarizing on these intervals gives the Clifford relations above. They transform under $G$ by the real spin representation on the labels. We use also [OpenAI, *Positive eigenvalues of the relative SU(2) BFSS Hamiltonian*](https://github.com/openai/math/blob/main/preprints/Positive-eigenvalues-of-the-relative-SU-2-BFSS-Hamiltonian-October-5-2026/positive-eigenvalues-relative-su2-bfss.pdf), Lemma 2.2 for the rotation action.

The complex Clifford algebra on 16 generators is $\operatorname{End}(\mathcal S)$. Its matrix units give (4) with multiplicity space $\mathcal M$. Equivalently $\mathcal M$ is the Hilbert space of intertwiners from the irreducible module, with the inner product given by the scalar in $T^*T'$. The product of the physical rotation with the inverse slow spin action commutes with the Clifford algebra in (4). This gives the representation of $G$ on $\mathcal M$, and the spectral projections of $H$ act on that factor alone. There is no assertion of this factorization on the kernel.

## 3. Passing from the half-line to free relative position

Let $a(k,n)=k^4\widehat\psi(k n)$. Use the unitary sine transform on $r-R>0$ from the radial Hilbert space of the wave operator theorem. Define $B_\pm:\mathcal H_0\to\mathcal K$ by
$$
(\mathcal F_{\sin}B_+\psi)(k,n)=i e^{ikR} a(k,n),\qquad
(\mathcal F_{\sin}B_-\psi)(k,n)=-i e^{-ikR} a(k,-n).
\tag{5}
$$
These are unitary, commute with the rotations and intertwine the free energies. We claim
$$
\|I e^{-itH_0}\psi-e^{-it h_D} B_\pm\psi\|\to0
\quad(t\to\pm\infty).
\tag{6}
$$

Take a finite angular sum smooth and compactly supported in $k>0$. Inverting the Fourier transform, integrate on $S^8$ first. The two stationary directions give
$$
\frac{1}{\sqrt{2\pi}}\int_0^\infty e^{-it k^2/2}
\left(e^{ikr}a(k,n)+e^{-ikr}a(k,-n)\right)\,dk
$$
for the leading terms after multiplication by $r^4$. Indeed the angular factor from each pole is $(2\pi/(kr))^4$ with phase $e^{\mp i8\pi/4}=1$. On this fixed compact momentum support the remainder is $O(1/r)$ uniformly in $t,n$ as $r\to\infty$ by the sphere stationary phase expansion. It is small in radial $L^2$ on sufficiently distant tails. On every bounded radial interval the original expression and each leading term tend to zero by nonstationary integration in $k$ for large $|t|$. The incoming exponential on the positive radial half-line has vanishing norm as $t\to+\infty$, and the outgoing one does as $t\to-\infty$, by repeated integration by parts with phase derivative of size at least $c(|t|+r)$. In the sine expansion of the comparison wave the surviving coefficients agree exactly by (5). This proves (6) on the dense set and then everywhere by boundedness. Thus $W_\pm=\mathcal W_\pm B_\pm$ and completeness follows from [the radial scattering theorem](BFSS-Two-Body-Scattering.md#theorem-1-wave-operators-and-spectral-type). In particular the free position convention fixes the artificial phase at the radial endpoint.

## 4. Identifying the charges at infinity

Set $M(v,n)=\theta(\gamma(n)v)$, acting on the exchange-allowed angular space. It preserves that space since it is odd in $n$ and anticommutes with $\Pi$. For finite angular input and smooth radial tests supported in $r>R$, the compression of $Q(v)$ satisfies
$$
\|\mathcal J^* Q(v)\mathcal J f - M(v,n)(-i\partial_r) f\|
\le C\|r^{-1}f\|.
\tag{7}
$$
Here and below constants may depend on the fixed angular input space and $v$.

To see this use the [product-density tube coordinates](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives). The coefficient of $-i\partial_r$ in the charge is the Clifford generator with labels $u\otimes\gamma(n)v$ because $\nabla_X r=u n^T$. This generator acts on the slow factor, with the fast line even. Differentiating the cut Gaussian or radial density costs $O(1/r)$ in norm. Every vertical derivative has Clifford label perpendicular to $u$ in color, so its fast expectation is zero by fast parity, also for the vertical density derivative. The horizontal derivatives have coefficients $O(1/r)$ by the metric block $\mathcal T^{-1}$ and the angular input is smooth in a fixed finite-dimensional space. In the commutator multiplier of the charge the term quadratic in $r$ vanishes by the rank-one direction. The $rY$ term has zero compression by oddness, and the $Y^2$ term costs $O(1/r)$ by the Gaussian second moment. This proves (7). The form bound for $\mathcal J$ and the charge norm identity extend (7) to $H^1_0$ radial inputs in the fixed angular space.

It is unnecessary to estimate each uncompressed fast derivative separately. For unit $v$, [the radial block identity](BFSS-Open-Channels.md#5-the-radial-block-and-essential-spectrum) gives
$$
\|Q(v)\mathcal J f\|^2=\tfrac12\|f'\|^2+O(\|r^{-1}f\|^2),\qquad
\|M(v,n)(-i\partial_r)f\|^2=\tfrac12\|f'\|^2 .
$$
Expand their squared difference with the second vector lifted by $\mathcal J$, using (7) on the cross term. For $f_t=e^{-it h_D}f$ with smooth compact sine support away from zero and finite angular input, $\|f_t'\|$ is constant and $\|r^{-1}f_t\|\to0$ by local decay. Hence
$$
\|Q(v)\mathcal J f_t-\mathcal J M(v,n)(-i\partial_r)f_t\|\to0 .
$$
The same traveling-exponential calculation as for (6), now differentiating the sine waves, shows that $-i\partial_r f_t$ differs in norm from $\pm e^{-it h_D}\sqrt{2h_D}\, f$ by $o(1)$ in the respective time directions. The derivative is used as a differential expression on the Dirichlet form domain. By closedness of $Q(v)$, strong commutation with $H$, and (1) of the radial scattering theorem,
$$
Q(v)\mathcal W_\pm f=\mathcal W_\pm(\pm M(v,n)\sqrt{2h_D})f.
$$
Inserting (5) cancels the incoming minus sign since $M(v,-n)=-M(v,n)$. This proves (1) on a free form core and then on the whole domain by closure. In particular $W_\pm$ intertwine the bounded normalized charges on the positive spectral spaces.

## 5. Untwisting the Clifford action and exchange

The orthogonal matrix $\gamma(n)$ has eight eigenvalues of each sign, so maps $S^8$ into $SO(16)$. Lift it to $\operatorname{Spin}(16)$ on the simply connected sphere and take its spin action $L(n)$ on $\mathcal S$. This implements the first identity of (2). It is covariant by Clifford covariance and uniqueness of the lift along the connected group $G$. Both $L(-n)$ and $\Pi L(n)$ implement $-\gamma(n)$. Here $\Pi$ is itself a spin lift of $-I_{16}$, being the central $-1$ of $G$ acting on the slow module. Thus $L(-n)=\epsilon\Pi L(n)$ with constant $\epsilon=\pm1$. The lift commutes with parity.

The sign is forced by the singlet. Multiplication by $L(n)^*$ sends $\mathcal C$ equivariantly to functions of parity $\epsilon$ in $n$ tensored with $\mathcal S$. The [angular rule](BFSS-Open-Channels.md#6-finite-representation-rule) exhibits a singlet in $\mathcal C$. Only $\mathcal Y_2$ among scalar harmonics occurs in the slow module, through its symmetric traceless 44. Thus odd harmonics tensored with that module have no singlet. This proves $\epsilon=+1$ and (2).

In the new coordinates, energy is multiplication by $k^2/2$ and the normalized charges are the constant matrices $\theta(v)$. Since (1) holds on the whole positive continuous space, the unitary $W_+^*W_-$ commutes with all these matrices and the rotations. The full matrix algebra on $\mathcal S$ has scalar commutant. After factoring it off, the remaining operator at fixed $k$ commutes with rotations on $L^2_{\rm even}(S^8)$. Its decomposition into the mutually inequivalent $\mathcal Y_{2j}$ has multiplicity one. This proves (3) by Schur's lemma and gives the absolutely continuous part of (4).

## 6. A confined physical type in each other supermultiplet

Write $\mu$ for a highest weight of the multiplicity space $\mathcal M$. If it is not a single even row, we exhibit a physical type in $\mathcal S\otimes V_\mu$ absent from $\mathcal C$. The [simultaneous confinement bound](BFSS-Open-Channels.md#4-confinement-and-a-closed-complement) for all absent types then applies.

* Suppose $\mu_2>0$. Use the highest component $\lambda=\mu+(1,1,1,0)$ from tensoring with $\Lambda^3(\mathbf9)\subset\mathcal S$. An open physical type must share a $\operatorname{Spin}(8)$ constituent $\nu$ with $\mathcal S$ by evaluation at the pole. Orthogonal interlacing requires $\nu_1\ge\lambda_2$ and $\nu_2\ge\lambda_3$. For integral $\mu$ these require $\nu_1\ge2,\ \nu_2\ge1$. In the slow 44 one has $\nu_2=0$, and in the 84 one has $\nu_1\le1$. For half-integral $\mu$, $\lambda_3\ge3/2$, whereas in the slow 128 one has $\nu_2\le1/2$. These are the ordinary $B_4$ to $D_4$ interlacing inequalities with slow highest weights from [the slow-module decomposition](BFSS-Open-Channels.md#6-finite-representation-rule). Thus this physical type is absent.
* Otherwise $\mu=(l,0,0,0)$ with $l$ odd. Use the highest component $\lambda=(l+2,0,0,0)$ from tensoring with the 44. An odd scalar harmonic cannot occur in $\mathcal C$. Indeed an integral channel would require even orbital degree and an invariant contraction with the 44 or the 84. For the 44, evaluate the three symmetric tensors on powers of three vectors with trace removal. A proper rotation simultaneously negates those vectors by taking minus identity on their span and adjusting the determinant on the complement. The odd total degree forces zero. For the 84, two vectors cannot determine a nonzero invariant three-form: their common stabilizer contains $SO(7)$ rotating a seven-dimensional complement, leaving no three-form fixed. Powers of vectors span symmetric tensors, proving absence in both cases.

For any fixed energy bound the spectral projection onto all absent physical types below that bound has finite rank by (9) of the channel paper. Each copy of a non-even-row type $V_\mu$ in the corresponding spectral projection of $h$ supplies at least one copy of the absent physical representation just identified. These contributions are orthogonal across multiplicity copies and labels. Hence only finitely many copies can occur, each finite dimensional. This proves compact resolvent on the asserted sum and completes Theorem 2. $\square$

A consequence is that the physical label alone can disguise a confined supermultiplet. For example $\mathcal S\otimes\Lambda^3(\mathbf9)$ contains both a singlet and the closed physical type $(2,2,2,0)$. Any occurrence of this supermultiplet in $\mathcal M$ gives a normalizable state at a positive energy in the singlet sector. The [embedded-singlet theorem](BFSS-Embedded-Singlets.md#corollary-2-positive-singlet-eigenstates) proves occurrence and counts these states.

[Checks](checks/check_bfss_supersymmetry.py) compare the original exchange rule with the untwisted decomposition, verify the closed-type witnesses on sample families, and test the signs of the two traveling components.
