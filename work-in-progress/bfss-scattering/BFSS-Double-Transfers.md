# Sewing two simultaneous momentum transfers in eleven dimensions

We give an algebraic prescription for a three-body kernel from on-shell tensors with at most four external legs. The two longitudinal transfers are both zero. Their transverse parts can still be independent complex null vectors. Each double residue contains a sequential two-particle pole. Removing it with the normalized BFSS vertex leaves **one polynomial** on the union of the three double-transfer varieties. Its total degree is eight, but its mean momentum degree is at most six.

## 1. Kinematics and the prescription

Work with three labeled massless particles, each of plus component one before and after the collision. The total transverse momentum is zero. Write $p_i,p'_i$ for the individual transverse momenta. Set
$$
 a_i=(p'_i+p_i)/2,\quad t_i=p'_i-p_i,\quad
 \sum_i a_i=\sum_i t_i=0,\qquad
 H=\sum_i a_i\cdot t_i,\qquad Q_i=t_i^2 .
$$
Use bilinear extension. Thus $H=0$ is the free energy shell. Capital script momenta are eleven-dimensional,
$$
 \mathsf p_i=(1,p_i^2/2,p_i),\qquad
 \mathsf p'_i=\mathsf p_i+U_i,\qquad
 U_i=(0,a_i\cdot t_i,t_i).
$$
On shell $\sum U_i=0$. At $Q_i=0$ the vector $U_i$ is null. For distinct $i,j,k$ put
$$
 \begin{split}
 D_i&=(p_i-p_k)\cdot t_i+Q_i
       =(a_i-a_k)\cdot t_i-t_i\cdot t_j/2,\\
           (\mathsf p_k-U_i)^2&=2D_i,\qquad
           D_i+D_j=H-t_i\cdot t_j .
 \end{split}
 \tag{1}
$$
Thus $D_i$ is the increase of free transverse energy when $t_i$ is transferred from $k$ to $i$ first. The index $k$ is implicit in $D_i,D_j$. On
$$
            \mathcal D_{ij}=\{H=Q_i=Q_j=0\}
$$
one has $D_i+D_j=-Q_k/2$.

Use the [covariant cubic and four-point tensors](BFSS-Cubic-Sewing.md#theorem-1-cubic-normalization-and-sewing). Define a map on the three incoming spins with three outgoing spins by
$$
 \mathcal R_{ij}=
 \mathcal V_3(\mathsf p_i,U_i\to\mathsf p'_i)\,
 \mathcal V_3(\mathsf p_j,U_j\to\mathsf p'_j)\,
 \mathcal M_4(\mathsf p_k\to\mathsf p'_k,U_i,U_j).
 \tag{2}
$$
Sew both internal legs by graded duality. This is initially defined at generic points of $\mathcal D_{ij}$. Each momentum argument in the last factor is signed by the displayed in/out convention. The formula uses no off-shell continuation of internal polarizations. By charge conservation the result acts by the identity on total center spin times an operator on the relative spin. Indeed the common kinematic charges act irreducibly on the center and the tensor is even. We suppress that identity.

Let $P_i$ be the polynomial numerator of the [two-color transfer vertex](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators) on the relative pair $(i,k)$. In its own orthonormal Jacobi variable,
$$
           V_{ik}(p',p)=\frac{P_i}{2Q_i},
  \qquad p_{\rm rel}=(p_i-p_k)/\sqrt2,\quad
           p'_{\rm rel}=p_{\rm rel}+\sqrt2 t_i .
$$
The dormant spin and momentum factors carry the identity. A prime on $P_j'$ means that $t_i$ has already been transferred, so the incoming relative momentum of $(j,k)$ in this factor is $(p_j-p_k+t_i)/\sqrt2$. Use the same convention in the opposite order. Put
$$
 \tau_4=\frac{2^{-9/2}}{4(2\pi)^{10}},\qquad
 \tau_6=\frac{3^{-9/2}}{8(2\pi)^{20}},\qquad
 G=(4/3)^{9/2}.
$$
The polynomial to be reconstructed has the following restrictions:
$$
 \boxed{\displaystyle
 A_{ij}=Q_k\left[-\tau_6\mathcal R_{ij}
       +\frac{G}{4}\left(\frac{P'_jP_i}{D_i}
                         +\frac{P'_iP_j}{D_j}\right)\right]
                    \quad\text{on }\mathcal D_{ij}.}
 \tag{3}
$$

### Theorem 1. Polynomiality and simultaneous extension

The three expressions (3) are regular polynomials on their respective varieties. They are restrictions of a single matrix polynomial $A(a,t)$ of total degree eight, which can be chosen of degree **at most six in $a$**. Its class is unique modulo
$$
                      (H,Q_1 Q_2,Q_2 Q_3,Q_3 Q_1).
 \tag{4}
$$
On $H=Q_1=Q_2=Q_3=0$ its value is
$$
       -\tau_6\ \mathcal V_3(U_1,U_2,U_3\ {\rm outgoing})
                      \prod_i\mathcal V_3(\mathsf p_i,U_i\to\mathsf p'_i)
 \tag{5}
$$
with all transfers sewn, first at generic nonzero momenta. On purely gravitational external states (2) is precisely the simultaneous residue with multipliers $Q_i Q_j$ of the connected six-graviton Einstein tree.

The degree in $a$ is a useful improvement over total homogeneity. Division of $A$ by $Q_1 Q_2 Q_3$ gives joint degree two and at most six spatial derivatives in the configuration of three distinct positions.

## 2. Coefficients and the sequential pole

In the [ordered covariant normalization](BFSS-Einstein-Tree.md#4-from-the-ordered-amplitude-to-a-collision-operator), strip $-2\pi i$ and the energy delta. For $n=2,3$ unit-plus particles on each side the multiplier of the connected covariant tensor is
$$
             -\frac{n^{-9/2}}{2^n(2\pi)^{10(n-1)}} .
$$
Indeed there are $2n$ external factors $(2(2\pi)^{10})^{-1/2}$ and the total transverse momentum is $\sqrt n$ times its orthonormal coordinate. This calculation uses labeled momenta at a specified assignment of the transfers. Permutations are imposed on states by the same conventions on both sides. Consequently the two multipliers are $-\tau_4,-\tau_6$. In the two-particle kernel the singular coefficient at the specified transfer, prior to summing the reflected assignment, is
$$
            -\tau_4\,\left.Q_i\mathcal M_4\right|_{Q_i=0}
                                 =P_i/2 .
 \tag{6}
$$
For this equality the two-body energy must also agree. It follows directly from the [complex transfer identity](BFSS-Transfer-Residue.md#theorem-1-removal-of-extra-transfer-denominators), since $s=2p_{\rm rel}^2$ and $-8\tau_4\kappa^2=-1/(256\pi^5(\sqrt2)^3)$. The common rotation on the orthonormal pair spin is exactly that of the two factors in (6).

Sequential iteration in the relative three-particle Hilbert space has the extra determinant $G$. Indeed the two transfer directions $(e_i-e_k)/\sqrt2$ and $(e_j-e_k)/\sqrt2$ have inner product $1/2$. Mapping their two orthonormal one-edge momenta into the Jacobi plane costs the inverse volume $(1-1/4)^{-9/2}$ in the composed kernel. For the order $i$ first, the resolvent factor in $V(E-h)^{-1}V$ is $-1/D_i$ away from its pole. Thus the added term in (3), after division by $Q_1 Q_2 Q_3$, subtracts the two sequential contributions with these transfers.

On the divisor $D_i=0$ inside $\mathcal D_{ij}$ the central four-point tensor in (2) has a simple exchange pole at $2D_i=0$. Apply [cubic factorization](BFSS-Cubic-Sewing.md#5-factorization-on-a-null-transfer) to it. Contract each of the resulting vertices with its outer partner. These are now the two four-point residues of (6) in succession. In detail the intermediate particle of momentum $\mathsf p_k-U_i$ has plus component one and is on shell, and the other two intermediate momenta are $\mathsf p'_i,\mathsf p_j$. Therefore
$$
   \left. D_i\mathcal R_{ij}\right|_{D_i=0}
                =\frac{P'_j P_i}{8\tau_4^2} .
$$
Since $\tau_6/(2\tau_4^2)=G$, the pole in (3) cancels with exactly the stated sign. Reversing the order does the same on $D_j=0$. No principal value prescription enters a calculation of these rational residues.

## 3. Rings of the transfer loci

Use the polynomial ring in $a_1,a_2,t_1,t_2$ with $a_3,t_3$ given by the sums. On the transfer side alone, the equations $Q_i=Q_j=0$ describe the product of two nine-dimensional null quadrics. With $Q_k=0$ also, the two independent coordinate vectors must be mutually orthogonal. Here independence as *vectors at a point* is an open condition. The independent locus of the last variety is smooth and a single complex orthogonal orbit, of dimension $18-3=15$. The dependent locus has dimension at most nine, since one chooses a null direction and two coefficients. This gives an irreducible reduced complete intersection by the dimension count, generic smoothness and absence of embedded components. The same conclusions with the corresponding dimensions hold with one or two equations. For the product of cones the singular locus is where one of the two vectors vanishes.

Over nonzero total transfer, adjoining $H=0$ is a vector bundle of rank seventeen, since $H$ is a nonzero linear functional of $a$ there. The origin of transfer permits eighteen parameters and is still of codimension greater than one. Thus each of the varieties defined by $H$ and any subset of the three $Q_i$ is an irreducible normal complete intersection. We used smoothness in codimension one and the complete intersection depth criterion as in [the polarization extension](BFSS-Einstein-Polarizations.md#2-polynomial-extension-of-regular-polarization-tensors). In particular the equations generate prime ideals and each new equation is a nonzero divisor in the preceding ring.

On $\mathcal D_{ij}$ with $t_i,t_j$ independent, $D_i$ is a nonconstant affine coordinate on the hyperplane of means. Indeed $a_i-a_k,a_j-a_k$ are independent coordinates prior to imposing $H$. The linear parts of $D_i,D_j$ are the two separate contractions with $t_i,t_j$. Their sum is $H$. Thus $D_i=0$ and $D_j=0$ are simple, distinct divisors over generic transfers and meet only over $Q_k=0$. The omitted dependent transfers are of codimension at least two. The common locus $Q_k=0$ itself is a simple divisor on the double locus.

By [regularity and sewing](BFSS-Cubic-Sewing.md#theorem-1-cubic-normalization-and-sewing) the only possible poles of (2) in codimension one occur at $2D_i,2D_j,Q_k$ and are simple. In particular the four-point momenta with zero plus in (2) are legitimate nonzero null vectors. Actual zero transfer vectors are confined to higher codimension. The first two poles cancel by Section 2. The third is removed by multiplication by $Q_k$. Hence (3) is regular in codimension one and polynomial in the coordinate ring by normality. At the third divisor only the sewn four-point residue contributes generically. The resulting expression is exactly (5). The central triple of outgoing momenta sums to zero. The value is independent of the initial two chosen channels since the cubic is graded symmetric and all the prescribed contractions are the same. There is no closed internal cycle in this sewing.

## 4. Gluing the numerators and controlling their degree

In the ring modulo $H$ the three double loci have defining ideals $(Q_i,Q_j)$. Values agreeing on the triple locus extend to their union. For clarity, start with any extension from $(Q_1,Q_2)$. In the quotient by $(Q_1,Q_3)$ the discrepancy is a multiple of $Q_2$ by agreement on the triple locus. Correct by such a multiple. In the quotient by $(Q_2,Q_3)$ the remaining discrepancy is a multiple of $Q_1$, which can be added without changing either previous restriction. The intersection of the three ideals is
$$
            (Q_1Q_2,Q_1Q_3,Q_2Q_3).
$$
Indeed the first two intersect in $(Q_1,Q_2Q_3)$ by cancellation in the ring modulo $Q_1$, and intersection with the third gives the assertion by cancellation of $Q_1$ there. These arguments apply entrywise.

All terms of (3) have total degree eight in transverse variables. A transverse momentum scaling by $\lambda$ at fixed plus components is uniform eleven-dimensional scaling followed by a longitudinal boost. Each three- or four-point tensor in normalized spin frames scales with degree two under uniform scaling, by (1)–(2) of [the sewing theorem](BFSS-Cubic-Sewing.md#1-the-formulas). Internal contractions preserve this rule. In the Clifford realizations the simultaneous charge scaling by $\sqrt\lambda$ leaves the normalized spin spaces and duality unchanged. A longitudinal boost restoring the plus components on the external legs acts trivially on the transverse polarizations in the original light-front frame. This argument can use auxiliary axes of nonzero plus on the internal legs, since the charges and the sewing are covariant. Alternatively the transverse scaling identity for external tensors follows first for nonvanishing individual plus components in a fixed frame and then by covariance of contraction. Thus (2) has degree six. The other terms in (3) have the same count inside the brackets, and all defining ideals are homogeneous. Take the degree-eight part of an extension.

There is a further cancellation. Keep $a$ fixed on the triple locus and send $t\mapsto\epsilon t$, holding the linear condition $H=0$. At generic nonzero points on that locus, (5) is $O(\epsilon^2)$ as $\epsilon\downarrow0$. To see this, use a common auxiliary axis with nonzero plus components on each $U_i$ and each limiting hard momentum. As the transfer decreases, the three central momenta scale together, so their cubic scales as $\epsilon^2$. Each side cubic has one plus of order $\epsilon$ and two finite nonzero hard plus components. Use the two incoming legs in (2) for that cubic. Its relative vector $r$ is $O(\sqrt\epsilon)$, the Jacobi spin transformation is bounded and the prefactor in (1) of the sewing theorem is $O(\epsilon^{-1})$. The product is bounded. Duality on the two soft spin spaces is unchanged under their common scaling, and the external changes of frame are smooth locally with bounded inverses. This proves the claimed estimate on a dense open set.

The parts of the polynomial extension of degrees zero and one in $t$ therefore vanish on the triple locus. The ideal $(H,Q_1,Q_2,Q_3)$ is prime and homogeneous separately in $a$ and $t$. It contains no term of transfer degree zero and at degree one contains only multiples of $H$. Drop these parts without changing any prescribed value. The resulting polynomial has mean degree at most six. This proves (4) and the degree assertions.

## 5. Relation to the Einstein tree

At a generic simultaneous pole $Q_i=Q_j=0$ of the six-point graviton tree, only tree graphs containing both specified internal edges survive multiplication by $Q_i Q_j$. Equivalently factorize successively using conservation of the cubic stress tensors and the physical graviton numerator of [the Einstein factorization proof](BFSS-Einstein-Polarizations.md#5-applying-the-test). The two outer vertices each have two external gravitons and one exchanged leg. The [all-polarization cubic theorem](BFSS-Einstein-Polarizations.md#theorem-1-equality-with-the-einstein-vertices) makes every exchanged state a graviton, and identifies both cubic vertices. The remaining object is the complete four-graviton tree, including its contact term, identified by that same theorem. Thus multiplication by the two inverse propagators and restriction gives precisely (2). Extra poles are avoided on a dense open subset. The assertion is an equality of rational residues. $\square$

[Finite checks](checks/check_bfss_double_transfers.py) test the energy identities, independent simultaneous transfers, intermediate on-shell momenta, both Jacobians, the glue procedure and the soft degree count. The use of (3) as a physical exterior Hamiltonian coefficient requires a separate differential equation and a uniqueness argument.
