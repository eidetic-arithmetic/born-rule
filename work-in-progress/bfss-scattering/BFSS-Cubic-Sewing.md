# From a binary BFSS tail to covariant three- and four-particle tensors

The binary threshold tails determine a natural tensor on the complex massless three-particle locus. Its light-front formula has apparent singularities at vanishing longitudinal momentum. We construct it intrinsically, match the absolute coefficient, and prove that contracting two of these tensors gives every simple residue of the four-particle tensor. In particular we can use null intermediate momenta with **zero plus component** without assigning them a physical particle Hilbert space at finite matrix size.

## 1. The formulas

Use the [physical massless polarizations and charges](BFSS-Particle-Space.md#3-the-32-charges) of the undeformed model. The internal lines of the massless particles are the unique ground states of [OpenAI, Theorem 1.1 and Proposition 2.5](https://github.com/openai/math/blob/main/preprints/The-unique-threshold-bound-state-of-the-SU-N-BFSS-model-September-24-2026/paper.pdf). For the algebraic construction allow arbitrary complex light-front components. Write
$$
 p=(\alpha,p^-,k),\qquad p^2=-2\alpha p^-+k^2,\qquad
 \kappa^2=16\pi^5,\quad\kappa>0 .
$$
A circular graviton $h(z)$ has polarization $z\otimes z$ for $z^2=z\cdot p=0$ modulo $p$. Use complex bilinear contractions. An outgoing leg belongs to the dual, so the same real physical polarization convention on input and output uses opposite circular vectors in the all-incoming convention.

For two inputs of plus components $\alpha,\beta$, put
$$
 m=\alpha+\beta,\qquad \mu=\alpha\beta/m,\qquad
 r=\sqrt\mu(k_1/\alpha-k_2/\beta).
$$
Use the center and relative Jacobi spin factors, with the same square roots as in the position and momentum change. Use a chart in which the individual plus components and $m$ are nonzero. Write $s=-(p_1+p_2)^2$, $t=-(p_1-p_3)^2$, $u=-(p_1-p_4)^2$ in the two-to-two convention with outgoing $p_3,p_4$.

### Theorem 1. Cubic normalization and sewing

There are Lorentz equivariant, graded permutation symmetric tensors $\mathcal V_3$ and $\mathcal M_4$ on nonzero conserved complex massless momenta, annihilated by the total 32 charges. They are given in these charts by
$$
 \boxed{\displaystyle
 \mathcal V_3(1,2\to3)
    = 2\kappa\,\frac{m^3}{\alpha\beta}
       \,1_{\rm cm}\otimes(r\otimes r)^t,\qquad r^2=0,}
 \tag{1}
$$
where the covector acts in the relative spin $44$, zero in the other spin types, and
$$
 \boxed{\displaystyle
 \mathcal M_4(1,2\to3,4)
   =\kappa^2\frac{s^3}{tu}\,
      1_{\rm cm}\otimes L(r'/\sqrt{r^2})L(r/\sqrt{r^2})^{-1}.}
 \tag{2}
$$
Here $r'$ uses the outgoing splitting and $(r')^2=r^2=s/m$. The spin rotation has its [polynomial continuation on each unit quadric](BFSS-Transfer-Residue.md#2-information-at-the-real-forward-pole). The formulas apply generically and extend as follows.

* The cubic is regular, including at zero plus with nonzero momentum. Its coefficient agrees with the normalized quadratic source of the binary state, by (5) below.
* The quartic tensor has only simple channel poles. At generic $t=0$ set $q=p_1-p_3$. Then
$$
 \left.(-t)\mathcal M_4\right|_{t=0}=
     \mathcal V_3(1\to3,q)\ \cdot\ \mathcal V_3(q,2\to4) .
 \tag{3}
$$
The dot sews the full polarization spaces by their canonical duality, including the graded reordering. The same holds in every channel. Regularity of $stu\,\mathcal M_4$ holds also at intersections of the pole divisors.

Formula (1) refers to a tensor extracted from a wavefunction tail. Real three-particle null momentum conservation with positive energies forces collinearity, so it would not determine (1) by evaluation of an ordinary decay rate. The construction makes no claim of a continuous longitudinal boost symmetry on the discrete momentum Hilbert space.

## 2. Normalization from the physical ground state

For $\alpha,\beta$ positive integers use the [all-size splitting strengths](BFSS-All-Size-Amplitude.md#theorem-1-all-binary-splitting-coefficients-and-all-massless-pair-amplitudes) in quotient measure,
$$
 b_{\alpha\beta}=\sqrt{3780}\,m^{1/4}(\alpha\beta)^{3/4}.
$$
For the corresponding leading homogeneous binary tail $\tau$ in the normalized Jacobi coordinate $y$, take the [traceless Hessian extension](BFSS-Constituent-Exchange.md#3-moving-the-free-equation-to-a-pair-diagonal). With $h_y=-\Delta_y/2$, $r$ dual to $y$, and $\Omega=32\pi^4/105$, its unitary Fourier transform obeys
$$
 \widehat{h_y\tau}(r)
     =-\frac{b_{\alpha\beta}\sqrt\Omega}
                  {12\sqrt2(2\pi)^{9/2}}(r\otimes r)_0 .
 \tag{4}
$$
The subscript means traceless part. This distributional identity concerns the homogeneous term, extended by the stated prescription. No differentiation of an uncontrolled asymptotic error is involved.

For covariantly normalized external particles, replace the longitudinal delta by a Kronecker delta with unit step as in [the four-particle normalization](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator). Strip $-2\pi i$ and the energy delta from the connected kernel with the convention $i(2\pi)^{11}\delta^{11}(\sum p)\mathcal M$. Three external state factors give the multiplier $-1/((2\pi)^5\sqrt{8\alpha\beta m})$. At fixed total transverse momentum the two-body measure has Jacobian $\mu^{9/2}$ in $r$, hence a square root for the one two-body leg. Thus
$$
 \boxed{\displaystyle
 \frac{b_{\alpha\beta}\sqrt\Omega}{12\sqrt2(2\pi)^{9/2}}
    =\frac{\mu^{9/4}}{(2\pi)^5\sqrt{8\alpha\beta m}}
                         \,2\kappa\frac{m^3}{\alpha\beta}.}
 \tag{5}
$$
Contracting (4) with the free relative polarization and continuing to $r^2=0$ gives exactly the tensor in (1) with this signed multiplier. In particular an equal split uses the quotient coefficient $b$, without a further $\sqrt2$. A sign of the odd-point tensor can also be changed by a common particle field sign. We keep (1) throughout.

## 3. Massless spaces and the number of invariants

Here are details of the covariant continuation. Let $S$ be the 32-dimensional complex spinor of the eleven-dimensional quadratic space. For one momentum $p$ the symmetric form on charge labels is
$$
         b_p=\begin{pmatrix}
               2\alpha I&\sqrt2\gamma(k)\\
               \sqrt2\gamma(k)&2p^- I
              \end{pmatrix}.
 \tag{6}
$$
This is the covariant Clifford form. Indeed multiplying (6) on the left by $\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)/\sqrt2$ gives a Clifford matrix $\Gamma(p)$ whose square is $p^2 I$. The skew form is preserved by the spin generators, as follows by transposition. For nonzero null $p$ the quotient of $S$ by the radical of (6) has dimension sixteen. Its Clifford module $\mathcal H_p$ has dimension 256, with even spin $44+84$ and odd spin $128$.

More explicitly, take at a reference null vector the [one-particle spin space](BFSS-Particle-Space.md#1-adding-the-trace-modes). The stabilizer of the vector in the spin group acts through $\operatorname{Spin}(9)$ on the quotient of $S$. The null translations act trivially there because their infinitesimal action is proportional to $\Gamma(p)\Gamma(z)$ for $z\perp p$, with image in the radical. Use the spin lift on the module and transport over the orbit. In particular the even spaces are the traceless symmetric tensors and three-forms of $p^\perp/\langle p\rangle$. This is an algebraic construction by associated bundles. For local formulas one may use any axis with nonzero plus component, a transverse boost and a square root of the plus component. These give exactly the massless generators $\sqrt{2\alpha}\theta(v)$ and $\theta(\gamma(k)v)/\sqrt\alpha$. A change of frame acts on the same module by the stabilizer representation. The module at $-p$ is canonically dual after fixing the tensor pairing on the $44$. The graded dual action of an odd charge $Q$ on a homogeneous functional $\lambda$ is $-(-1)^{|\lambda|}\lambda Q$, and has the opposite anticommutator. The identification on the other spin types is fixed by the charges, by Clifford irreducibility.

For conserved all-incoming momenta the image of the diagonal charge space in $\bigoplus_i S/\ker\Gamma(p_i)$ is isotropic. For three noncollinear null momenta its rank is 24. Two independent mutually orthogonal null gamma matrices have joint kernel of dimension eight, by completing them to two creation and contraction pairs. The third momentum adds no condition. For four momenta with some nonzero pair contraction the rank is 32 since the corresponding Clifford anticommutator is invertible. In both cases this is a maximal isotropic space. Its common kernel in the tensor product of spin modules, or dually the space of invariant forms, is one-dimensional, by the exterior algebra model of a Clifford module.

In a chart the Jacobi change gives the total kinematic charge on the center alone. The dynamical one is the center term plus the relative $D_v(r)$. For $r^2=0$ one has
$$
                      D_v(r)(r\otimes r)=0
$$
in the relative module. Indeed [the free tail equation](BFSS-Three-Color-Source.md#3-three-free-constituents-and-the-source-on-a-labeled-pair) implies $D_v(\partial_y)\tau$ is supported at zero and of homogeneous degree $-10$. Its transform is linear. Multiplying by $r^2$ and using (4) gives the claimed polynomial identity on the null cone. The dual identity follows by taking the real-momentum adjoint before polynomial continuation. This proves charge invariance of (1). For (2) the spin rotation implements the required intertwining of the two relative Clifford actions. We have obtained the invariant lines and must still check their normalizations under chart and channel changes.

## 4. Independence of the axis and crossing

At a generic overlap choose null vectors $Z,\bar Z$ paired to one in a two-plane perpendicular to all the momenta and to both light-front axes. The bar denotes the opposite circular vector. Such planes exist on the generic overlaps by dimension, since there are at most three independent external momenta and two axes. For three momenta use also a null polarization $U$ of leg two perpendicular to this plane, with $p_1\cdot U\ne0$. The linear functional of $p_1$ is nonzero on the seven-dimensional complement in the little space of leg two at a noncollinear triple, and the null cone spans that space.

Use the [eight-mode plane polarization](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element) with $h(Z)$ as vacuum. The opposite extreme is the top exterior power and $h(U)$ has plane weight zero, hence four creations. For the process $h(Z),h(U)\to h(Z)$, projecting on the center vacuum in the Jacobi change keeps four relative creations, with coefficient $(\alpha/m)^2$. In a transverse boost frame, or by replacing $U$ by its gauge representative of vanishing plus component with transverse part $U_T$, one has
$$
               (r\cdot U_T)^2=\frac{\mu}{\alpha^2}(p_1\cdot U)^2 .
$$
Thus (1) has the chart-independent value
$$
                          2\kappa (p_1\cdot U)^2.
 \tag{7}
$$
The two formulas on any overlap agree by the invariant-line assertion. The relative exchange in (1) is even, so the tensor is invariant under interchange of the inputs with the graded sign convention. The noncollinear triples form a single complex spin-group orbit, by extension of isometries of their ordered isotropic two-frames. Hence permutations act on the normalized equivariant tensor by constant scalars. All transpositions are conjugate, proving full graded symmetry.

For four particles use $h(Z),h(Z)\to h(Z),h(Z)$. In the plane polarization the relative transport is the exterior action of $\gamma(n')\gamma(n)$ on the eight creation modes, $n=r/\sqrt{r^2}$, $n'=r'/\sqrt{r^2}$. It fixes the vacuum. This follows from the [traceless two-plane rotation calculation](BFSS-Einstein-Tree.md#3-the-spin-matrix-fixed-by-one-einstein-element) and polynomial continuation. Its value on this matrix element is therefore one, and (2) agrees on overlaps. Input and output interchange within a split preserve the same element and give the same tensor. For crossing, take instead $h(Z),h(\bar Z)\to h(Z),h(\bar Z)$. If the outgoing plus components are $\alpha',\beta'$, the occupied eight-mode block from the second leg to the fourth is
$$
       A I+B\gamma(n')\gamma(n),\qquad
       A=\sqrt{\beta\beta'}/m,\quad B=\sqrt{\alpha\alpha'}/m .
$$
The desired element of the transport is its determinant. The two eigenvalues of the relative rotation have product one and sum $2n'\cdot n$, each with multiplicity four on the creation space. This follows from the Clifford identity and the zero complex trace of the skew generator, first for generic momenta. Consequently the determinant is
$$
                 (A^2+B^2+2AB\,n'\cdot n)^4=(-u/s)^4 ,
$$
by null momentum conservation. The resulting matrix element of (2) is $\kappa^2 u^3/(st)$, precisely the common-vacuum normalization after crossing legs two and four. This transposition and the two within-split exchanges generate the permutations.

These chart checks can be performed with local square roots. In each case the normalized tensor is intrinsically algebraic on the open orbit of the charge equations. For instance solve the constant rank linear equations for the invariant line in algebraic frames, and normalize by the nonzero test element. Any auxiliary choices of plane, square roots or transverse frame can be made over an algebraic extension and give the same tensor by the overlap calculation. Thus the entries descend to rational sections. Formula (1) in a chart is regular even for collinear momenta, by its polynomial dependence on $r$ with nonzero plus denominators. For (2), at any nonzero momenta with some nonzero Mandelstam variable choose that split for $s$, and an axis on which every external plus and their pair sum are nonzero. This proves regularity apart from the displayed simple poles, with no extra zero-plus singularity. Extension through the remaining higher-codimension set is given below.

## 5. Factorization on a null transfer

Consider two external graviton legs of a cubic, with vectors $Z,\bar Z$ orthogonal to all its momenta, normalized as above. In the little space of the third momentum $q$, put $w=[p_1]$, which is null. The cubic current on the third leg is
$$
                      2\kappa\, w\otimes w\ \in 44 .
 \tag{8}
$$
Here is a verification including the other even states. The little space splits into the selected plane and a seven-space. The current has plane weight zero. It depends on $p_1$ only through $w$, since a null translation fixing the plane and $q$ can shift $p_1$ by an arbitrary multiple of $q$ when $w\ne0$. A boost scales $q$ leaving this seven-space fixed and can keep the representative of $w$ purely transverse. Thus there is no dependence on the scale of $q$. Scaling the three momenta together scales the even cubic by degree two by (1), so the current is homogeneous of degree two in $w$.

A regular equivariant function on the punctured null cone of this seven-space of degree two is a traceless quadratic in $w$. Indeed the cone is a normal quadric with the origin of codimension six, so each component extends polynomially and homogeneity selects degree two. The weight-zero part of $44$ under the plane rotation is a traceless symmetric tensor in seven dimensions and a scalar. That of $84$ is a three-form and a vector. Only the first tensor type admits the indicated equivariant map, and (7) gives its coefficient. Odd states cannot contribute by parity. This proves (8).

On the four-point common-vacuum element the sewn current therefore gives $4\kappa^2(p_1\cdot p_2)^2=\kappa^2s^2$. This is the residue of (2) with multiplier $-t$ since $u=-s$ there. Both tensors obey the total charge equations, the internal actions cancelling by duality. The invariant line remains one-dimensional at generic $t=0$, so the whole residue agrees. Crossing supplies the others. This proves (3).

For the extension of $stu\,\mathcal M_4$, take all momenta incoming and eliminate the fourth. The variety is the intersection of the three null equations and $(p_1+p_2+p_3)^2=0$ in 33 variables. It is normal and irreducible. Here are dimension details. On the locus with independent vectors the map to the Gram matrix is a submersion by independence, with transitive special orthogonal fibers by extension of isometries. The space of Gram matrices satisfying the four linear constraints is an affine plane, generically nondegenerate. Independent triples form a smooth irreducible open of dimension 29 since the fibers are connected, and dependence has dimension at most $2(11+3-2)=24$ even before imposing the quadrics. By the dimension bound for four equations there is no additional component. This is a generically reduced complete intersection smooth in codimension one, hence normal. On the independent locus $s=t=u=0$ has codimension two by the same Gram map. Regular sections of the spin bundle thus extend through this locus where all momenta are nonzero, by normality in local frames. In particular (3) is a statement about actual rational tensors, including channels in which a preferred light-front chart fails. $\square$

[Finite checks](checks/check_bfss_cubic_sewing.py) verify (5), the cubic projection, the crossing determinant, complex null-transfer factorization on the normalized element and the charge ranks. The [Einstein comparison](BFSS-Einstein-Tree.md#theorem-1-matching-with-absolute-normalization) fixes the four-point coupling convention.
