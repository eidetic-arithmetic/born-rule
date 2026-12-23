# The graviton components at all polarizations

The [covariant cubic and quartic tensors](BFSS-Cubic-Sewing.md#theorem-1-cubic-normalization-and-sewing) were normalized by circular polarizations in a common plane. Here we identify their pure graviton parts for *arbitrary* polarizations. This matters when the intermediate states in two simultaneous exchange channels are different gravitons.

## 1. Statement

Use the mostly plus metric in eleven dimensions, $S_{\rm EH}=(2\kappa^2)^{-1}\int\sqrt{-g}\,R$, $g=\eta+2\kappa h_{\rm can}$, $\kappa^2=16\pi^5$. Use the amplitude convention of [the four-particle normalization](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator) and complex bilinear continuation. At each nonzero external null momentum $p$ the graviton module is the traceless symmetric square of $p^\perp/\langle p\rangle$. Its coherent vectors $h(z)=z\otimes z$, $z\cdot p=z^2=0$, span it, since a quadratic vanishing on the null quadric is a multiple of the trace.

### Theorem 1. Equality with the Einstein vertices

With the indicated signs, the pure graviton parts of $\mathcal V_3$ and $\mathcal M_4$ equal the Einstein three- and four-point connected tree amplitudes, respectively. A cubic with two graviton legs has zero coupling to every other particle type in the massless multiplet. In particular, for all three momenta incoming one has
$$
 \boxed{\displaystyle
 \mathcal V_3(h(z_1),h(z_2),h(z_3))
  =2\kappa\left(\sum_{\rm cyclic}
               (z_2\cdot z_3)(z_1\cdot p_2)\right)^2 .}
 \tag{1}
$$
For the four-point conclusion no action or gauge for the nongravitational fields is needed. The inputs from the matrix system are its polarizations, the normalized tail and the four-point tensor. The theorem concerns their analytic continuation and factorization.

## 2. Polynomial extension of regular polarization tensors

We give some details on removing denominators before counting derivatives. On three or four massless momenta of sum zero take auxiliary vectors constrained just by orthogonality to their own momenta. For a graviton first use the traceless square of the projected vector, so the auxiliary vector need not yet be null. For a three-form use the exterior product of three such vectors. These are regular maps to the physical fibers at nonzero momenta. We need the following two cases.

* For three legs take at most three auxiliary vectors per leg.
* For four legs take one per leg.

In each case a regular scalar expression on this incidence variety with all momenta nonzero extends to a polynomial if it has no poles there. The same holds if the possible exceptional set there has codimension at least two.

**Proof.** Before adding the vectors, eliminate the last momentum. For three legs the independent pair of vectors with zero Gram matrix is a smooth orbit of dimension $22-3=19$. Dependence on the null locus has dimension at most eleven. For four legs the [Gram map argument](BFSS-Cubic-Sewing.md#5-factorization-on-a-null-transfer) gives dimension 29 and the dependent locus has dimension at most 24. In either case we have an irreducible complete intersection, smooth on the independent part. With all momenta nonzero the auxiliary vectors form an ordinary vector bundle. A zero momentum increases the fiber dimension by the number of auxiliary vectors on its leg. For three legs one zero leaves dimension ten for momenta, two zeros force all zero. For four legs one zero leaves at most nineteen, two zeros leave at most ten, three force all zero. Even after the indicated fiber jumps the exceptional sets have codimension at least two. The equations therefore have the expected codimension everywhere in the sense of complete intersections, with no extra component. Generic smoothness and the complete intersection property give reducedness. Smoothness in codimension one and the same complete intersection property give normality. This proves the extension by the regular-function criterion on a normal affine variety. $\square$

All terms will be homogeneous in total momentum and multihomogeneous in the separate polarization variables. The polynomial representatives may be chosen in these degrees and invariant under complex rotations. Indeed the defining equations respect these gradings. In each finite degree average over a compact real form, then complexify. The orthogonal invariant theorem then writes them in scalar contractions since the number of vectors in the applications is less than eleven. Equivalently every orientation tensor term vanishes with fewer than eleven distinct vectors. The factors from the trace projection introduce no ambiguity when we subsequently take the auxiliary vectors null.

## 3. Cubic gravity and the absence of other exchanges

The [formula for the cubic](BFSS-Cubic-Sewing.md#1-the-formulas) has degree two in a uniform scaling of all momenta at fixed even little-space tensors. Indeed the prefactor scales by one power and the relative quadratic by one more. For three gravitons the polynomial extension therefore has momentum degree two and degrees $(2,2,2)$ in the polarizations. For two gravitons and one three-form the counts would be two momenta and seven polarization factors. Their sum is odd and less than eleven. There is no invariant of these degrees. For the odd spin states use fermion parity.

Set $y_i=z_i\cdot p_{i+1}$ cyclically and $x_i=z_{i+1}\cdot z_{i+2}$. On three null momenta, all $p_i\cdot p_j$ vanish. After restricting to null $z_i$ the possible contractions are exactly the quadratics in the three variables $x_i y_i$. Indeed if $y_i$ has exponent $m_i$, there are two $y$'s and two $x$'s altogether, and the $i$th polarization degree forces the exponent of $x_i$ to be $m_i$. The shift $z_i\mapsto z_i+\rho p_i$ changes the other two $x_jy_j$ by opposite multiples of $\rho\, y_{i+1} y_{i+2}$. The Gram entries used here vary freely subject to the indicated linear relations. A generic such Gram matrix of the two momenta and three vectors is realized in the ambient space. Gauge invariance thus leaves only the square of the sum. On the [circular test (7)](BFSS-Cubic-Sewing.md#4-independence-of-the-axis-and-crossing) its coefficient is $2\kappa$.

The same count applies to the Einstein cubic, by its two-derivative action and linearized gauge invariance on shell. For its coefficient restrict to a spectator plane with two opposite circular modes and a third mode orthogonal to the plane. The [metric reduction (5)](BFSS-Einstein-Tree.md#2-a-circularly-polarized-einstein-tree) gives the canonical complex scalar term $-\sqrt{-g}\,g^{\mu\nu}\partial_\mu\bar\varphi\partial_\nu\varphi$ at this order. Contracting the linear metric variation with $h(U)$ gives $-2\kappa(U\cdot p_1)(U\cdot p_3)=2\kappa(U\cdot p_1)^2$ with the circular legs numbered one and three. This proves (1) with the asserted normalization for both tensors.

## 4. An elementary four-point contact test

Suppose a regular four-graviton tensor has uniform momentum degree two and is gauge invariant. Apply Section 2 and restrict to null polarizations. Use all-incoming momenta and two independent pair contractions $s_0=p_1\cdot p_2$, $t_0=p_1\cdot p_3$. Put
$$
       X_{ij}=z_i\cdot z_j\quad(i<j),\qquad
       Y_{ij}=z_i\cdot p_j,\qquad
       Y_{ii}=0,\quad \sum_j Y_{ij}=0 .
$$
On the generic four-point locus these independent entries may be treated as variables. The Gram matrix involves only three momenta and four polarizations. Apart from symmetry, its only constraints here are the stated linear ones, nullity and the dependent momentum. For generic entries it is realized by independent vectors in eleven dimensions.

The polynomial has the form
$$
                  s_0 P(X)+t_0 Q(X)+R(X,Y),
 \tag{2}
$$
where $R$ has degree two in $Y$. We show that all three parts vanish.

First set one momentum $p_i=0$ in the extension, taking the other three momenta a noncollinear null triple. Then (2) vanishes. To verify this, let $z_i$ be any nonzero null vector. Approach the point with $p_i=\epsilon z_i$, keeping $z_i$ fixed. The other three momenta can be varied to preserve conservation and nullity by the implicit function theorem. Indeed the sum of the tangent hyperplanes of two independent null vectors is the whole space. The other polarization vectors can be continued locally by transverse frames or by the same implicit function theorem at generic data. For $\epsilon\ne0$ the $i$th polarization is pure gauge. Take the limit. This gives the assertion for generic data, hence throughout the indicated polynomial locus.

At this specialization $s_0=t_0=0$ and $Y_{ji}=0$ for every $j$. All remaining $X$ and independent row entries of $Y$ are free on a dense set, by realizing the Gram matrix of two independent null momenta and four polarizations. In particular the two null momentum rows can pair independently with the polarizations. Thus the quadratic $R$ vanishes on each of the four linear subspaces given by setting one column of $Y$ to zero. Split it into degrees in the separate rows. A part quadratic in row $j$ vanishes by taking column $j$ zero, since row $j$ is then unrestricted. A part bilinear in rows $j,k$ must be a multiple of $Y_{jk}Y_{kj}$ by first taking columns $j,k$ zero in separate tests. Taking any third column zero permits both these entries to be nonzero. The multiple vanishes. This proves $R=0$.

Finally shift $z_i$ by a multiple of $p_i$ at generic momenta. Infinitesimal invariance gives
$$
       \sum_{j\ne i}Y_{ji}
           \partial_{X_{ij}}(s_0P+t_0 Q)=0
$$
with symmetric indexing of $X$. The entries in this sum belong to independent rows. Since $s_0,t_0$ are independent, every $X$ derivative of $P,Q$ vanishes. The polarization degrees exclude constants. This proves the contact test.

## 5. Applying the test

The Einstein tree at four points has the contact vertex and three cubic exchanges, with simple massless poles and uniform momentum degree two. At each pole its residue contracts the two on-shell cubics on the physical graviton space. For clarity, variation under a diffeomorphism of the action gives the on-shell Ward identities by expanding in external plane waves. At cubic order the nonlinear gauge variation of the quadratic action vanishes on the external free equations. At fourth order the nonlinear variation of the cubic cancels the variation of the exchanges by the inverse free equation on the internal edge. Equivalently use the tree coefficient of the action evaluated after solving the internal equations to quadratic order. At a pole the conserved cubic sources allow the de Donder numerator to be replaced by the symmetric traceless projector in $q^\perp/\langle q\rangle$. In a null basis every component involving a dual null index in a contraction is killed by conservation, and the trace coefficient is $1/(11-2)=1/9$. With the convention here the multiplier of the pole is $q^2$.

By [the sewing identity](BFSS-Cubic-Sewing.md#5-factorization-on-a-null-transfer) and Section 3 these residues agree with those of $\mathcal M_4$ on every graviton input. Both tensors scale with degree two. Their difference has no poles in codimension one, so qualifies for Section 2 and the contact test. The difference is zero. $\square$

[Finite checks](checks/check_bfss_einstein_polarizations.py) test the gauge shifts of the cubic and the injectivity of the four soft restrictions on the complete space of quadratics in the independent $Y$ variables.
