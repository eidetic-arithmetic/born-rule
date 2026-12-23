# Sixteen exterior charge identities in two-body matrix theory

In a large-separation tube, the first possible two-body interaction after a unitary change of slow variables has weight eleven. Its fourth-order differential coefficient decays as the inverse seventh power of separation. We prove this from the exact physical operator. A key step uses a polynomial of degree eight forced by the **sixteen** supercharges. The counting includes spin-dependent terms and singularities of the exterior expansion at the missing origin.

## 1. What the theorem controls

Use the [gauge-invariant SU(2) operator](BFSS-Open-Channels.md#1-inputs-and-exact-criterion) $H$, the trace-orthonormal $c\in\mathbb R^9$, $r=|c|$, $p=-i\nabla_c$, $h=p^2/2$, and the exchange-allowed spinors $f(-c)=\Pi f(c)$ of [the free representation](BFSS-Supersymmetric-Scattering.md#1-free-particles-and-the-result). Write
$$
D_v=\theta(\gamma(p)v),\qquad D_v^2=|v|^2h
$$
for a real sixteen-component label $v$. A slow differential operator of **weight** $m$ has a coefficient of homogeneity $l-m$ in $c$ at every derivative order $l$. Products add weights, and formal adjoints preserve them. Coefficients are smooth on the punctured space. Use the unitary flat tube density and the cut, unrenormalized free lift $J$ of [the impact calculation](BFSS-Impact-Scattering.md#2-extracting-the-principal-terms-of-the-full-hamiltonian).

### Theorem 1. The first possible exterior force

There are an equivariant differential lift $I$ into the physical space, of slow order at most four, and a formally self-adjoint, rotation and exchange invariant slow differential operator $V$ of order at most four and weight eleven on $r>0$ with the following properties. Extend $V$ smoothly by a cutoff near zero, denoting the extension by $V_c$. Then
$$
(HI-Ih)f=J V_c f+R f,\qquad
\|R f\|\le C\sum_{l=0}^{6}\|\langle r\rangle^{-\beta_l}\nabla^l f\|,
\quad
(\beta_0,\ldots,\beta_6)=(25/2,23/2,21/2,19/2,17/2,9,11).
\tag{1}
$$
Here $\langle r\rangle=(1+r^2)^{1/2}$. For Schwartz inputs $If\in D(H)$ and
$$
\|(I-J) f\|
 \le C\left(\|\langle r\rangle^{-3/2}f\|
            +\sum_{l=1}^{4}\|\langle r\rangle^{-2l}\nabla^l f\|\right).
\tag{2}
$$
On the punctured space there are differential operators $B_v$ of weight ten satisfying
$$
[D_v,V]+[B_v,h]=0 .
\tag{3}
$$

The lift uses finitely many operations on oscillator polynomials and two divisions of slow operators by free commutators. The claim is a differential estimate on test states. No convergence of an infinite diagonalization is required.

## 2. The expansion in the tube

At a fixed oriented color direction, work with the normal matrix $Y:n^\perp\to\mathbb R^2$, $n=c/r$, in the [exact tube metric](BFSS-Open-Channels.md#2-a-tube-with-no-radial-cross-derivatives). Use $t=\sqrt r\,Y$ with the unitary fiber density. In these scaled variables assign weight zero to $t,\partial_t$ and use the same weights as before on the center. A horizontal Cartesian derivative at fixed parallel $Y$ becomes a center derivative and a sum of normal rotations and the unitary dilation generator with coefficients of weight one. The residual color circle acts on the oscillator and the spin module. Work on its neutral part. Restore the other color directions by equivariance. Calculations are local in direction and the operations below commute with changes of frame.

Expand $H=\sum_{j\ge0}H_j$ and the sixteen real charges $Q_v=\sum_{j\ge0}Q_{v,j}$ in homogeneous terms. Indices and parity under reflection of the **bosonic** normal variable alone are
$$
\begin{array}{c|cc}
 &\text{weight}&\text{reflection}\\ \hline
H_j& -1+3j/2&(-1)^j\\
Q_{v,j}&-1/2+3j/2&(-1)^{j+1}.
\end{array}
\tag{4}
$$
In particular $H_0=r\mathcal N(n)$ has the [fast ground section](BFSS-Open-Channels.md#3-the-true-transverse-ground-space) $\chi(n)$, viewed as a map from the slow spin module, and a gap at least $\sqrt2\,r$ on its complement. Put $P=\chi\chi^*$. We use the equivariant parallel phase in [OpenAI, *The unique threshold bound state of the SU(N) BFSS model*, §4.2](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). The same paper, Proposition 2.1 and Lemma 2.3, gives the physical charge identities. In particular $Q_{v,0}\chi=0$.

Here are details needed about (4).

* $H_1$ is the linear spin term in $Y$, of slow order zero. $H_2$ has scalar second-order symbol $|p|^2/2$ on the entire fiber. It includes the horizontal connection, the normal quartic, leading density and color terms. $H_3$ is at most first order in the center, and $H_j$ for $j\ge4$ at most second order. In fact the sphere metric inverse square has the series in $Y/r$ of [the impact calculation, (5)](BFSS-Impact-Scattering.md#2-extracting-the-principal-terms-of-the-full-hamiltonian). Each such factor adds $3/2$ to the weight. Its first odd correction mixes one color derivative and one direction derivative. The normal derivatives of the logarithmic density in the scalar potential use two $Y$ derivatives starting at quadratic degree in $Y/r$. The radial part starts at weight two. These give the indicated orders and parities.
* Use [the symmetric slice formula (2)–(4)](BFSS-Unequal-Separations.md#3-a-symmetric-expression-for-the-charge) for the two singleton blocks. The fast momentum and $rY$ terms have weight $-1/2$ and are odd. The free horizontal charge, quadratic normal bracket and leading orbit spin term have weight one and are even. The remaining terms expand in $Y/r$ by inversion of the metric block. Each additional degree has weight $3/2$ and reverses parity. Equivalently, the flag velocity is $r^{-1}$ times a series in $Y/r$, its effect on the center has an additional $Y$, and the bracket of two off-block colors has no off-block part. Each charge has at most one slow derivative. Formal symmetrization preserves these counts. We have
  $$
  \chi^* Q_{v,1}\chi=D_v
  \tag{5}
  $$
  by [diagonal compression](BFSS-Unequal-Separations.md#6-compression-on-the-internally-commuting-locus) with zero internal variables. This uses in particular the skew two-point contraction of the orbit term.
* These are Taylor expansions with remainders on $|Y|<\epsilon r$, for sufficiently small fixed $\epsilon$. After any fixed truncation the first omitted weight bounds each remainder with polynomial losses in $t$ and normal derivatives, with the coefficient at slow order $l$ gaining a factor $r^l$ in this bound. Indeed the inverse matrices and logarithmic density are smooth with bounded derivatives on the closed smaller tube in $Y/r$. For the individual derivative orders one can start the estimate at the first possible index for that order. Fixed further differentiations obey the same estimates by the product rule. All series identities here can be tested to any finite order on finite Hermite sums. Exact physical differential identities hold coefficientwise, since on an oriented patch disjoint from its antipode a local test can always be extended by exchange to the opposite patch. One can first test in a bounded open set in $t$ before identifying the polynomial coefficients on the fiber.

## 3. A single slow space for all the charges

We give the recursion to keep track of the highest derivative, which is essential for scattering. First construct $T=\sum T_j$ and $K=\sum K_j$ solving
$$
HT=TK,\quad T_0=\chi,\quad \chi^*T_j=0\ (j>0),\quad K_0=0 .
$$
The weights of $T_j,K_j$ are $3j/2,-1+3j/2$ respectively. At index $j\ge1$ put
$$
C_j=\sum_{i=1}^j H_i T_{j-i}
    -\sum_{i=1}^{j-1} T_{j-i} K_i,\qquad
K_j=\chi^* C_j,\qquad T_j=- (H_0|_{P^\perp})^{-1}(1-P)C_j .
\tag{6}
$$
The fast inverse is a fiber multiplier. It preserves finite boson levels up to any given bound, by the scaled oscillator formula. Thus the coefficients of $T_j$ are finite oscillator polynomials on the Gaussian, smooth in direction. Normal reflection gives $T_j$ parity $(-1)^j$ and $K_j=0$ for odd $j$.

Let $A_v=\chi^*Q_v T$. The difference $U=Q_v T-T A_v$ has $\chi^*U=0$ and satisfies $HU-UK=T(A_v K-K A_v)$ by $[H,Q_v]=0$. If $U$ has a first nonzero index, projection by $\chi^*$ in this identity shows that the commutator on the right vanishes through that index, since $\chi^*H_0=0$ and $K_0=0$. The complementary equation then gives $H_0$ times the leading term of $U$ equal to zero, a contradiction. Thus
$$
Q_v T=T A_v,\qquad [K,A_v]=0,\qquad A_v^2=|v|^2 K .
\tag{7}
$$
Here the weights of $(A_v)_j$ are $-1/2+3j/2$, and only odd indices occur. By (5) and $\chi^*Q_{v,0}=0$ the first term is $D_v$. In particular **$K_2=h$**, including the zeroth-order term.

The slow orders satisfy
$$
\operatorname{ord} T_j\le\lfloor j/2\rfloor,\qquad
\operatorname{ord} K_j\le\lfloor j/2\rfloor\quad (j\ne2).
\tag{8}
$$
For $j=2$ the second-order terms of $C_2$ are exactly those of $\chi h$, killed by the complementary projection. For $j>2$ the combination $H_2 T_{j-2}-T_{j-2}h$ adds at most one derivative by the scalar symbol in Section 2. All other terms obey the order count directly by induction.

Normalize $T$ by right multiplication by $G^{-1/2}$ for $G=T^*T$, and conjugate $K,A_v$ by $G^{1/2}$ on the left and $G^{-1/2}$ on the right. These binomial series start with identity and have only even indices. Formal adjoints use the flat densities, including derivatives of coefficients. The new lift is formally isometric and the slow operators are formally self-adjoint, by (7) and its Hamiltonian counterpart. The new $T,K$ still satisfy (8). Indeed the order of a Gram factor at index $i$ is at most $\lfloor i/2\rfloor$ and the commutator with $h$ adds at most one derivative **at index $i+2$**. We keep the letters $T,K,A_v$ for the normalized quantities. So far the expansion reads, with subscripts in brackets now indicating **weight**,
$$
\begin{split}
K&=h+K_{[5]}+K_{[8]}+K_{[11]}+\cdots,\\
A_v&=D_v+A_{v,[4]}+A_{v,[7]}+A_{v,[10]}+\cdots .
\end{split}
\tag{9}
$$

## 4. A polynomial test on the energy shell

### Lemma 2. Removal of the two lower weights

Let $M$ be a formally self-adjoint differential operator of weight $m=5$ or $8$ and slow order $d\le2$ or $3$ respectively. Suppose for every $v$ there is a differential operator $N_v$ of weight $m-1$ such that
$$
[D_v,M]+[N_v,h]=0\qquad(c\ne0).
\tag{10}
$$
Then $M=[h,Z]$ there, with $Z^*=-Z$, of weight $m-2$ and order at most $d-1$. Order zero for $M$ forces $M=0$. The construction preserves rotation covariance, grading and exchange.

**Proof.** Extend the ordinary coefficients of $M,N_v$ as locally integrable homogeneous distributions through $c=0$. This works since $m<9$. The defect of (10) is a differential operator supported there of weight $m+1$. Each of its right-ordered coefficients at order $l$ has degree $l-m-1$. Point distributions are sums of derivatives of the delta distribution, so the only possible defect is a constant matrix times $\delta_0$ at $m=8$, $l=0$.

Use momentum variables $p'=a+q/2,\ p=a-q/2$. In this proof $M(p',p)$ denotes the Fourier kernel, a polynomial of degree at most $d$ in $a$ with coefficients smooth for $q\ne0$. One can see the smoothness by dyadically partitioning the homogeneous coefficients at infinity and integrating by parts off $q=0$. In the kernel of $[h,Z]$ the multiplier is $a\cdot q$. Consequently on $a\cdot q=0$, $q\ne0$,
$$
D_v(p') M(p',p)-M(p',p)D_v(p)=C_v
\tag{11}
$$
with $C_v$ constant. Multiply on the left by $D_v(p')$ and add the equation multiplied on the right by $D_v(p)$. The equal energies give $D_v(p')C_v+C_vD_v(p)=0$. Keep $p$ fixed and take two different $p'$ on the sphere. Their difference in the left matrix is invertible for $v\ne0$, so $C_v=0$.

The irreducible Clifford action now forces
$$
M(p',p)=\sigma(p',p)L(\widehat p')L(\widehat p)^*,
\tag{12}
$$
where hats indicate unit vectors and $L$ is [the spin lift implementing $\gamma(n)$](BFSS-Supersymmetric-Scattering.md#5-untwisting-the-clifford-action-and-exchange). Fix $q\ne0$, write $z=|q|/2$ and $a=s e$ with a fixed unit $e\perp q$. On the sixteen-dimensional space of generator labels the orthogonal matrix of (12) is
$$
\gamma(\widehat p')\gamma(\widehat p)=
\frac{(s^2-z^2)1+2sz\,\gamma(\widehat q)\gamma(e)}{s^2+z^2}.
$$
The skew matrix $\gamma(\widehat q)\gamma(e)$ is an orthogonal complex structure. In eight oriented orthogonal two-planes its spin lift is, up to sign,
$$
\frac{\prod_{\alpha=1}^8(s+z I_\alpha)}{(s^2+z^2)^4},
\tag{13}
$$
where the $I_\alpha$ are the corresponding commuting Clifford bivectors, each squaring to $-1$. This follows by the half-angle formula, with orientations chosen for the displayed rotations. The complex Clifford algebra acts faithfully on the full 256-dimensional module. Its identity and volume coefficients are independent linear functionals. Thus the two corresponding coefficients $m_0,m_8$ of $M$ satisfy
$$
z^8 m_0(s)=s^8 m_8(s).
$$
Both are polynomials of degree less than eight. They vanish, and (13) has nonzero volume coefficient for every finite $s$. This proves $M=0$ on the whole indicated energy shell.

For $q\ne0$ divide the kernel by $a\cdot q$ as a polynomial in $a$. Indeed take the component along $\widehat q$ as one coordinate, or integrate the derivative from $a_\perp$ to $a$. The quotient is smooth in $q$, polynomial of order at most $d-1$ in $a$, and jointly homogeneous of degree $m-2-9$. Its coefficient at order $l$ has degree $m-2-9-l>-9$ in $q$, hence extends by local integration through zero. The same integrability holds for the original $M$ in these variables: a homogeneous distribution of degree greater than $-9$ smooth off zero is uniquely its locally integrable extension. Thus multiplication by $a\cdot q$ gives the required equality also as distributions. The inverse transform gives an operator $Z$ of weight $m-2$, smooth off the origin, using symmetric ordering for powers of $a$. One may replace it by $(Z-Z^*)/2$ on the punctured space. All operations are intrinsic and respect the symmetries. $\square$

## 5. From the cancellation to an operator estimate

Apply Lemma 2 first to $K_{[5]}$, using (7) at weight six. Change the lift to $T e^{-Z}$ and conjugate both effective operators by $e^Z$ on the left. Then $[Z,h]=-K_{[5]}$ cancels the term exactly at that weight. Apply the lemma to the transformed $K_{[8]}$ using the commutator at weight nine. The product with the weight-five term has disappeared. The second transformation eliminates weight eight. Both preserve (8), since the first exponent has weight three and order at most one, the second weight six and order at most two, and the first commutator with the scalar $h$ adds at most one derivative. The transformed series remain formally isometric and self-adjoint as appropriate. We obtain
$$
HT=TK,\qquad K=h+V+\text{terms of weight at least fourteen},\qquad V=K_{[11]} .
$$
The charge commutator at weight twelve is (3). This argument needs no separate assumption on the lower corrections to the charges.

Take $T$ through **index eight**, with the common radial and normal cutoffs of $J$ applied after differentiation. This is $I$. The first nontrivial index is one, and a derivative of order $l\ge1$ needs index at least $2l$, giving (2) by (8). On the region without cutoff derivatives, all terms through index eight of $HI-Ih$ agree with $\chi V$ by construction. The remaining terms of order $l\le4$ have weight at least $-1+3(9)/2=25/2$, giving the first five exponents of (1). Order five needs index at least ten and order six needs index at least twelve: for $H_2$ use the cancellation of the two highest derivatives against $Ih$, for $H_3$ use its first order, and for $H_j$, $j\ge4$, use its second order. These are the last two exponents of (1). They hold with the Taylor remainders by Section 2, for instance by expanding through index twelve. All output coefficient norms are bounded using finitely many moments of the scaled Gaussian. Derivatives of the normal cutoff are supported at $|t|\gtrsim r^{3/2}$, where these moments with any fixed power loss still have arbitrarily fast decay. The radial cutoff and the extension at the origin give bounded coefficients in a fixed compact range of $r$ with at most six derivatives. The cut outputs lie in the physical domain by the smooth expression and graph approximation with compact cutoffs. This proves (1) and Theorem 1. $\square$

[Finite checks](checks/check_bfss_exterior.py) test the slow orders and weights, the Clifford product and polynomial division. The use of the punctured space matters. At the next weight, eleven, the commutator can have derivatives of delta of total order three. The constant-matrix argument in (11) no longer removes that possibility.
