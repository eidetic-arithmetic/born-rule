# Almost maximal Schmidt number with universal entanglement breaking under PPT composition

Jason Gray, assisted by OpenAI Astra. Research manuscript, 14 December 2026.

## 1. The question and the result

Write $M_d$ for the complex $d$ by $d$ matrices. A positive operator is PPT when its partial transpose $J^\Gamma$ is positive semidefinite. The Schmidt number is the least rank cap in a positive decomposition into pure states, with ranks taken after identifying vectors with matrices. For a nonzero bipartite positive operator $J$, let $b(J)$ be the minimum Schmidt rank of a nonzero vector in its range. Write $S(d)$ and $B(d)$ for the respective maxima of $\operatorname{SN}(J)$ and $b(J)$ over square PPT operators in local dimension $d$. We investigate whether $S(d)-B(d)$ is bounded or at least $o(\sqrt d)$. Neither global assertion is proved here.

The [support theorem](ppt-singular-continuation.md) at [commit 8aae08c](https://github.com/Jason1649/Math/commit/8aae08c96cb5042c944650bc88b5f88e647b769f) gives, on putting
$$
 t=\lfloor\sqrt{2d-2}\rfloor,\qquad k=d-t,
$$
the bounds $k\le B(d)\le k+1$. The maximum with $J^\Gamma>0$ is exactly $k$. That proof gives a lower bound on the Schmidt number of the examples. Here we construct **actual positive ensembles at exactly that threshold**, stable in the entire positive cone. We also replace the second copy in the index-two result by an arbitrary PPT map. All vector spaces are finite-dimensional over the complex numbers. The size of the other map is unrestricted.

**Theorem 1.** For every $d\ge12$ there is a bistochastic PPT channel $\Phi:M_d\to M_d$ with Choi operator $J$ such that
$$
 J^\Gamma>0,\qquad b(J)=\operatorname{SN}(J)=k.
$$
One may take $\operatorname{rank}J=2d-1$ unless $2d-2$ is a perfect square, in which case the first proof uses $2d$. Theorem 4 below obtains $2d-1$ in every case and gives a sharp separation between Kraus rank and the length of an ensemble under a rank cap. Throughout a neighborhood of $J$ relative to **all** positive operators, the Schmidt number is exactly $k$. Throughout the same neighborhood the associated maps $\Lambda$ satisfy
$$
 \Psi\circ\Lambda\quad\text{and}\quad\Lambda\circ\Theta
 \quad\text{are entanglement breaking}
$$
for every PPT map $\Psi:M_d\to M_n$ and every PPT map $\Theta:M_n\to M_d$, simultaneously for all $n$. The two outside sizes may be chosen independently. The conclusion even holds when each outside map and its output transpose are merely 2-positive. The composites are CP and entanglement breaking in this stronger formulation as well.

In particular full-rank examples exist with the same exact Schmidt number and composition property, although their minimum support rank is then one. In the singular example every nonzero Kraus operator in every representation has rank at least $k$, and there is a representation attaining the bound on every nonzero branch. The channel loses all entanglement after one further arbitrary PPT step. Arbitrary compatible CP filters may intervene since they can be absorbed into the outside PPT map.

We identify vectors with matrices and use $J(\Phi)=\sum E_{ij}\otimes\Phi(E_{ij})$. A PPT map has PPT Choi operator. A map is 2-positive if its amplification by the identity on $M_2$ preserves positivity, and 2-copositive if its output transpose is 2-positive. A map is entanglement breaking if its Choi operator is separable, allowing arbitrary positive scaling. The proof uses a uniform argument on a polynomial curve, a local result on positive decompositions, and a weighted Fourier construction connecting the two.

**Further consequences.** Section 5 gives a channel needing exactly $m^2$ terms under the optimal rank cap, although its unrestricted minimum is $m$. Section 6 combines the same method with finite PPT chains. For any fixed finite list of attainable entanglement-breaking indices we obtain bistochastic channels of those indices with identical ranks, attaining the strict-partial-transpose support optimum in a set of dimensions of natural density one. Section 7 explains the obstruction this places on proofs of a universal gap.

## 2. A neighborhood valid against every outside dimension

Write $v(z)=(1,z,\ldots,z^{d-1})^T$ and $P(z)=v(z)v(z)^*$. Let $\nu$ be a finite positive measure of compact support containing an open disk in its support. Define
$$
 J_0=\int P(z)\otimes P(z)\,d\nu(z).
$$

**Theorem 2.** There is a neighborhood of $J_0$ in the Hermitian space such that for every $Y$ in it, $(\operatorname{id}\otimes\Psi)(Y)$ is separable for every output size and every 2-positive, 2-copositive $\Psi$. The analogous assertion holds on the first factor.

**Proof.** Normalize $\Psi(I)=I$ on its output support. Indeed order bounds on Hermitian inputs show that all outputs are supported there, and inverse square-root filtering on the support preserves both positivity conditions. An output filter recovers the original map. The zero map is immediate.

The dual cone to separable operators consists of Hermitian $W$ nonnegative on product vectors. Normalize a nonzero such witness to $\operatorname{Tr}W=1$. This is possible since nonnegative product expectations of average zero vanish everywhere, and product projectors span. For $W=\sum E_{ij}\otimes W_{ij}$ define
$$
 C(z)=\Psi(P(z)),\qquad
 T(z)=\sum_{ij}\bar z^i z^j W_{ij},\qquad 0\le i,j<d.
$$
Both values are positive. The witness pairing at the seed is
$$
 \int \operatorname{Tr}(C(z)T(z))\,d\nu(z).
$$
We claim that this quantity has a strictly positive lower bound depending only on $d,\nu$.

The key is to keep the two coefficient bounds in different norms. The coefficients of $C$ are uniformly bounded in operator norm by unital positivity and polarization. Those of $T$ are uniformly bounded in trace norm. Indeed for a unit input $u$, the positive compression $W[u]$ has trace at most one, by completing $u$ to an orthonormal basis. Polarization bounds every $\|W_{ij}\|_1$ by two. The same bounds up to constants apply to derivatives on any fixed bounded disk. No factor depending on the output size enters.

Suppose the integrals approach zero along a sequence of maps and witnesses, allowing the output size to vary. Suppress the sequence index. The scalar polynomials $\operatorname{Tr}(CT)$ are nonnegative of bounded degree. Integration of their absolute value against $\nu$ defines a norm on the fixed finite-dimensional polynomial space in $\Re z,\Im z$, so they tend uniformly to zero on any fixed closed disk $D$ with interior. The Schatten Cauchy--Schwarz inequality gives
$$
 \|CT\|_1\le\|C\|_\infty^{1/2}
 (\operatorname{Tr}(CT))^{1/2}(\operatorname{Tr}T)^{1/2}\longrightarrow0.
$$
For matrix-valued polynomials of bounded degree, uniform convergence to zero in trace norm on $D$ implies the same for each derivative and coefficient. To see this, evaluate at a fixed finite unisolvent set in $D$ and invert the scalar interpolation matrix. This argument works unchanged as the target dimension varies.

For either real coordinate derivative $\partial$ we have
$$
 (\partial C)^*(\partial C)\le K C
 \qquad (z\in D)
 \tag{1}
$$
with $K$ independent of output dimension. Put $u=\partial v$, $B=\Psi(uv^*)$, $A=\Psi(uu^*)$. The two positive block matrices with diagonal $A,C$ and upper-right blocks $B,B^*$ follow by applying 2-positivity and 2-copositivity to the two-vector Gram block, using full transpose to switch the transposed factor. Thus $B^*B,BB^*\le\|A\|_\infty C$. Since $\partial C=B+B^*$ and $\|A\|_\infty\le\|u\|^2$, (1) follows.

For any matrix $R$ of bounded trace norm, polar decomposition $R=U|R|$ and (1) give
$$
 \begin{aligned}
 \|(\partial C)R\|_1^2
 &\le K\operatorname{Tr}(|R|U^*CU)\,\|R\|_1\\
 &\le K\|CR\|_1\,\|R\|_1 .
 \end{aligned}
 \tag{2}
$$
For the last step use $\operatorname{Tr}(|R|U^*CU)=\operatorname{Tr}(U^*CR)$. In particular $R$ need not be positive.

If $C R\to0$ uniformly in trace norm for $R$ any derivative of $T$, then $(\partial C)R\to0$ by (2). Polynomial interpolation gives $\partial(CR)\to0$. Subtracting shows $C\partial R\to0$. Induction from $R=T$ proves $C(z)\partial^\alpha T(z)\to0$ for every multi-index. The finite Taylor formula now gives
$$
 C(z)T(w)\longrightarrow0
$$
uniformly on $D\times D$ in trace norm. Extract the $z^i\bar z^i$ coefficients in $z$ and sum over $i$. The monomials in $z,\bar z$ are independent and the sum of the corresponding coefficients of $C$ is $\Psi(I)=I$. Therefore $T(w)\to0$. Extracting its diagonal coefficients gives $\sum_i\operatorname{Tr}W_{ii}\to0$, contradicting normalization. The claimed uniform lower bound follows.

The pairing against an arbitrary Hermitian perturbation $E$ is bounded in absolute value by $2d^4\|E\|_\infty$ using the coefficient estimates above and $\|\Psi(E_{ij})\|_\infty\le1$ by unital 2-positivity. A sufficiently small ball thus pairs nonnegatively against every block-positive witness in every size. Duality gives separability. Symmetry gives the other factor. $\square$

For precomposition on channels, the input Choi factor is acted on by the map $X\mapsto [\Theta^*(X^T)]^T$, where the star is the Hilbert--Schmidt adjoint. This follows on matrix units. Adjoint and simultaneous input/output transposition preserve the two positivity conditions, since input and output versions of copositivity agree by full transposition on the amplification. Thus Theorem 2 handles both orders. The assertion is invariant under invertible local filters by composing the outside map with the filter on its side and applying the remaining local filter directly.

The argument gives a dimension-independent radius for the **outside** size. There is no claim that it is bounded below as $d$ grows.

**Parallel uses.** For every prescribed finite $H$, the examples in this paper and their neighborhoods may be chosen to have the composition conclusion for $\Lambda^{\otimes h}$ for every $1\le h\le H$. This includes a single joint outside map acting across the $h$ systems, with arbitrary outside dimension. One can even use different channels in the same neighborhood at the different positions.

To see this, regroup $J_0^{\otimes h}$ by the two parties. It has the same integral formula with product measure and vector $v(z_1)\otimes\cdots\otimes v(z_h)$. The proof of Theorem 2 works for that vector on a polydisk. Its entries are distinct monomials, their products with conjugate entries are linearly independent, and (1) holds for each of the $2h$ coordinate derivatives. All interpolation and finite Taylor arguments then apply in $2h$ real variables. Pull the resulting open sets back under tensor product and intersect the finitely many requirements at the seed. Local filters on the individual systems combine to local filters on the two parties. This argument makes no assertion for unbounded $h$ at a fixed choice of channel.

## 3. When positive decompositions survive arbitrary increases of support

We give the local argument in detail because a spanning statement by itself cannot produce an upper bound on Schmidt number. This strengthens the type of neighborhood implication used in [moving supports, section 6](moving-supports.md) in a different regime.

**Theorem 3.** Put $k=d-t$, $p=t+1$ with $t\ge1$. Suppose $d-p\ge p$ and
$$
 t^2+2\le m\le p^2 .
$$
For a general list of $m$ complex $d$ by $d$ matrices $A_i$ of rank $d-p=k-1$, the operator $J=\sum_i |A_i\rangle\langle A_i|$ has a relative neighborhood in the entire positive cone on which Schmidt number is at most $k$. Here general means a nonempty Zariski open condition on the list. Positive rescalings of its terms are allowed. No PPT property is needed.

**Proof.** Write $L$ for the span of the list. Fix $i$ and split off an invertible block of $A_i$ so the other blocks at $A_i$ are zero. On the two kernels the remaining $m-1$ matrices give a general list of $p$ by $p$ matrices. Indeed projection of the rank $d-p$ stratum onto this block is dominant since $d-p\ge p$ and an arbitrary invertible block can be extended to that rank. The projections are independent since $m-1<p^2$. Their span $D$ is a general $(m-1)$-plane. These conditions hold simultaneously at all indices by irreducibility.

We need that $D$ is spanned by points of transverse intersection with the nonzero rank-one locus in $M_p$. Here is a direct proof. Set $n=m-1\ge(p-1)^2+1$. Choose $n$ general rank-one matrices. They are independent because rank-one matrices span the ambient space. At each chosen point, the images of the other $n-1$ matrices span the normal space of dimension $(p-1)^2$, again because rank-one matrices span and the choices are general. Thus the plane they span is transverse at each selected point. The map from independent rank-one lists to their span has surjective differential there. Indeed each basis vector may vary independently in its tangent space, which surjects onto the quotient by the plane. Dominance and constructibility give the desired nonempty open set of planes.

Write $L=\mathbb C A_i\oplus L'$ using the other columns. The normal projection $L'\to D$ is an isomorphism. Let $F(B)$ be the Schur complement at $A_i+B$ for $B\in L'$. For any one of the transverse rank-one points just obtained, denote its lift by $B_0$. The function
$$
 (u,B)\longmapsto u^{-1}F(uB)
$$
extends holomorphically to $u=0$, where it equals the normal projection. The implicit function theorem at $(0,B_0)$ therefore gives $B(u)$ with $B(0)=B_0$ and scaled Schur complement of rank one. Transversality persists. For small nonzero complex $u$, the matrix $A_i+uB(u)$ has rank exactly $k$ and $L$ meets that rank stratum transversely there. The tangent directions $B_0$ of these curves span $L'$.

Let $\mathcal C$ be the convex cone on $L$ generated by projectors at all such transverse rank-$k$ points, allowing all transverse points of $L$. Each original projector lies in its closure. If a Hermitian functional $Q$ is nonnegative on $\mathcal C$ and has zero pairing with $J$, its quadratic form vanishes at every $A_i$. On the curves through $A_i$ its linear term is $2\operatorname{Re}(u\langle A_i,Q B_0\rangle)$. Both signs and both complex phases force this coefficient to vanish. The spanning property and the diagonal equality give $QA_i=0$ for each $i$. Thus $Q=0$.

Separation proves that $J$ is interior in $\operatorname{Herm}(L)$ to the closed cone, hence to the convex cone itself. More explicitly, approximate the vertices of a small simplex surrounding $J$ by finite sums from $\mathcal C$. The perturbed simplex still surrounds $J$. Only finitely many transverse points are required, and they continue to nearby $m$-planes by the implicit function theorem. After near-identity unitary identifications, a fixed ball about $J$ remains inside the corresponding cones.

We must also handle positive perturbations of larger rank. Choose a finite list of transverse points spanning $L$, possible by the curves above, and include their negatives and multiples by $\pm i$. Their convex hull surrounds zero in the underlying real space. For every nearby $m$-plane $L_1$ and sufficiently small $V$ in the ambient matrix space, transversality allows small adjustments of those controls to $B\in L_1$ so that $V+B$ has rank $k$. Their hull still surrounds zero. Taking convex weights and rescaling from a fixed small sphere gives, for every $V$, a finite random $B\in L_1$ with
$$
 \mathbb E B=0,\qquad \|B\|\le C\|V\|,\qquad
 \operatorname{rank}(V+B)\le k.
$$
The constants are uniform for $L_1$ sufficiently close to $L$.

For $Y\ge0$ tending to $J$, the Schur complement relative to $L\oplus L^\perp$ gives $Y=G+\tau$ where $G$ is positive of rank $m$ on a graph $L_1$ converging to $L$ in the Grassmannian, $G\to J$, and $\tau\ge0$ tends to zero. Concretely if the top-left block is $P$ and the lower-left block is $R$, the graph map is $RP^{-1}$ and the lower-right block of $G$ is $RP^{-1}R^*$. Decompose $\tau=\sum_l|V_l\rangle\langle V_l|$. Then
$$
 Y=\left(G-\sum_l\mathbb E|B_l\rangle\langle B_l|\right)
 +\sum_l\mathbb E|V_l+B_l\rangle\langle V_l+B_l|.
$$
The subtracted trace is at most $C^2\operatorname{Tr}\tau$ in Hilbert--Schmidt norms. The parenthesis therefore belongs to the ball on $L_1$ just constructed. Every term admits the required positive decomposition. This proves the assertion. $\square$

A useful sufficient condition extracted from the proof is that a spanning positive ensemble be approachable along transverse rank-$k$ curves whose complex tangent directions, together with the point itself, span its support at each ensemble member. The theorem verifies this in sparse dimensions where a density estimate alone gives no useful corank.

## 4. Realizing both conclusions in the same channel

**Proof of Theorem 1.** For $d\ge12$ let $p=t+1$, $b=d-p=k-1$, $m_0=2d-1$ and $m=\max(m_0,t^2+2)$. We have $p\le d/2$ since $(d/2-1)^2\ge2d-2$ in this range. Thus $b\ge p$ and
$$
 b(b+1)/2\ge 2d-1,\qquad t^2+2\le m\le p^2 .
$$
For the first inequality one may check $d=12,13$ directly and use $b\ge d/2$ thereafter.

Choose positive numbers $r_1,\ldots,r_b$ with distinct unordered products $r_i r_j$ for $i\le j$, for instance $r_i=2^{2^i}$. Set $f_l=\sum_{a=1}^b r_a^l$ for $0\le l\le2d-2$ and $\omega=\exp(2\pi i/m_0)$. Define matrices
$$
 (A_j)_{uv}=m_0^{-1/2} f_{u+v}\omega^{j(u+v)},
 \quad 0\le u,v<d,\quad 0\le j<m_0.
$$
Each is of rank $b$ by the Vandermonde factorization into the columns $v(r_a\omega^j)$ and their transpose. These $m_0$ matrices are independent by Fourier inversion. Orthogonality gives
$$
 (J_0)_{uv,u'v'}=\mathbf 1_{u+v=u'+v'} f_{u+v}^2,
 \qquad J_0=\sum_j|A_j\rangle\langle A_j|.
$$
This is a moment seed from section 2. Indeed take uniform angles and the radial measure on $|z|^2$ with mass one at each ordered product $r_i r_j$, counting multiplicities. Its moments are $f_l^2$. To secure open support, add a sufficiently small positive multiple of uniform area measure on the unit disk and adjust the weights at $2d-1$ distinct radial nodes to preserve all moments of orders zero through $2d-2$. The real Vandermonde system is invertible, and the original weights stay positive for small changes. The integral is unchanged. In particular $J_0^\Gamma>0$ since the monomials in $z,\bar z$ from the partially conjugated product vector are linearly independent on a disk.

If $m=m_0+1$, split one projector into two equal terms. We now have $m$ rank-$b$ columns, possibly dependent at this initial seed. Perturb within the rank-$b$ stratum to a general list as in Theorem 3. The resulting $J_1$ is as close to $J_0$ as desired, has rank $m$ and still has strictly positive partial transpose. Theorem 3 provides an entire positive neighborhood of $J_1$ of Schmidt number at most $k$.

Next perturb the columns freely by an arbitrarily small amount within that neighborhood. A general $m$-plane misses all nonzero matrices of rank at most $k-1$ because this determinantal cone has codimension $(d-k+1)^2=p^2\ge m$. The resulting $J_2$ therefore has
$$
 k\le b(J_2)\le\operatorname{SN}(J_2)\le k.
$$
This second perturbation need not preserve the ranks of the displayed columns. The positive decomposition bound survives by Theorem 3. Since the cone of Schmidt number at most $k-1$ is closed by compactness of normalized generators, the equality for Schmidt number persists on a relative neighborhood. We can keep both perturbations inside the open set of Theorem 2 and inside strict partial-transpose positivity.

For completeness we justify bistochastic normalization. At the seed, apply the same diagonal local filter $\operatorname{diag}(e^{x_i/2})$ on each side. The marginal entries become $\sum_j f_{i+j}^2e^{x_i+x_j}$, with no off-diagonal entries. Minimize
$$
 \frac12\sum_{ij} f_{i+j}^2e^{x_i+x_j}-\sum_i x_i .
$$
The diagonal terms alone together with the linear part give a coercive lower bound. The minimizer makes both marginals identity. For the resulting seed $\widehat J_0$ consider traceless Hermitian variations $D=A\otimes I+I\otimes B$. The derivative of the two traceless marginals of $e^D\widehat J_0e^D$ paired with $(A,B)$ is $2\operatorname{Tr}(\widehat J_0D^2)$. Its vanishing makes each diagonally filtered $v(z)$ on the disk an eigenvector of both $A$ and $B$, by projecting the tensor equation onto the complement in each factor. Connectedness and spanning force scalar operators, hence zero. The derivative is invertible. The implicit function theorem followed by scalar normalization thus works for all sufficiently nearby inputs, including $J_2$ after the fixed initial filters. Invertible local filtering preserves all asserted rank, neighborhood and composition properties. This proves Theorem 1. $\square$

## 5. Optimal support size and a sharp price for optimal Kraus ranks

A second construction removes the extra column at the square boundary. It also gives examples for which minimizing the largest branch rank forces the largest possible number of terms allowed by convex geometry.

**Theorem 4.** Fix $d\ge12$ and let
$$
 a\in\{\lfloor\sqrt{2d-2}\rfloor,\lceil\sqrt{2d-2}\rceil\},
 \qquad q=d-a,\qquad m=\max(2d-1,a^2+1).
$$
There is a bistochastic channel with $J^\Gamma>0$, Choi rank $m$, $b(J)=\operatorname{SN}(J)=q$, the same relative Schmidt-number neighborhood and the same universal composition property as in Theorem 1, including any prescribed finite number of parallel uses. Thus the floor choice always works with the smallest possible Choi rank $2d-1$ under strict partial transpose.

For the ceiling choice, $m=a^2+1$. The channel can simultaneously have all of the following properties. Write $N$ for the number of nonzero terms in any finite Kraus representation and $s_i$ for their ranks.
$$
 \sum_{i=1}^N\big(2m-1-2(d-s_i)^2\big)\ \ge\ m^2.
 \tag{3}
$$
If $c$ terms have rank exactly $q$ and $N=m+e$, then
$$
 (\max(0,c-e))^2\le c. \tag{4}
$$
In particular, exactly $m^2$ terms are necessary and sufficient when all ranks are at most $q$. With the unrestricted minimum of $m$ terms, at most one term has rank $q$, and the mean rank is at least $d-a/\sqrt 2$. For every integer $0\le j\le a$, a cap of $q+j$ forces
$$
 N\ge\left\lceil\frac{m^2}{1+4aj-2j^2}\right\rceil .
$$
Allowing one unit above the optimal cap still requires $\Omega(d^{3/2})$ branches.

### 5.1. Projectors from a finite linear section

We prove the geometric fact behind the critical case. Let $X\subset\mathbb P(M_d)$ be the variety of matrices of rank at most $q=d-a$, of codimension $a^2$. In this subsection $m=a^2+1$. Suppose
$$
 \binom da\ge m^2+m-1.
$$
For a Euclidean open dense set of $m$-planes $L$, the intersection of $X$ with $\mathbb P L$ is finite and transverse in rank $q$, and the projectors onto its points span $\operatorname{Herm}(L)$ over the reals.

First, the degree $D$ of $X$ is at least $\binom da$. Take an $(a+1)$-space of diagonal matrices whose diagonal entries are linear forms with every $a+1$ independent. Each set of $a$ entries cuts out a distinct projective point of rank $q$. Enlarge the space by $a^2-a$ general matrices. At each listed point, restriction to the missing $a$ rows and columns already gives all diagonal directions. The extra matrices supply the rest simultaneously. Every listed point therefore persists in general complementary sections.

For clarity we give the monodromy argument. The determinantal variety is integral by matrix factorization. A general projective $m$-plane cuts it in a smooth integral curve by Bertini, since the rank below $q$ has codimension $(a+1)^2$ in the ambient space. This curve is nondegenerate. Indeed $X$ spans its ambient space, and at each general hyperplane cut of an integral projective variety a further linear form vanishing on the cut is a multiple of the cutting form on the variety, by the ideal sequence of the Cartier divisor and constancy of global functions. This also gives spanning for the last reduced hyperplane section. By the characteristic-zero sectional monodromy theorem (Kadets, [Proposition 1.1](https://arxiv.org/abs/1809.07293)), hyperplanes of the curve give the full symmetric group on its $D$ points. These hyperplanes are among the complementary sections of $X$. Thus over the connected open set of transverse complementary sections the monodromy is the full symmetric group as well. Here we use the standard identification over $\mathbb C$ of finite algebraic monodromy with continuation around loops.

Consequently for a general section every $m$ points are independent. Indeed the finite cover ordering $m$ distinct points is irreducible by transitivity on ordered lists. Dependence is a proper closed condition there because some basis exists, and its image under the finite map is proper. We can work in a local frame of $L$ and choose holomorphic nonzero representatives $x_i(L)$ for the points.

Suppose the projector span failed on an open set. Equivalently the tensors $x_i(L)\otimes\overline{x_i(L)}$ would have complex rank less than $m^2$, since Hermitian matrices form a real form. Complexify the vanishing of all maximal minors by replacing the conjugated list by an independently varying list $y_i(M)$ near the conjugate plane. This is valid by uniqueness of power series on $M=\bar L$ in local coordinates. The identities continue along every loop in the second variable alone. Changes of frame and nonzero representative scalings preserve the rank condition. Thus at a fixed general pair of planes **every permutation** of the second list would give deficient rank.

This is impossible. Choose unused pairs of indices successively to increase the span of the tensors $x_i\otimes y_j$. Until $m^2$ pairs have been selected, at least $m$ indices remain in each list. Each remaining list spans, so all their cross products together span the tensor product and at least one increases the current span. Complete the resulting partial matching to a permutation. This contradiction proves density, and openness follows from a nonzero minor.

The numerical hypothesis holds for the ceiling choice. Check $d=12,13$ directly. For $d\ge14$ we have $5\le a\le d/2$, $m\le3d$ and $\binom d5\ge9d^2+3d$ by checking 14 and comparing successive ratios. This also covers the floor choice whenever it is critical.

### 5.2. From a transverse frame to a positive interior point

For either choice of $a$, $a^2+1\le m\le(a+1)^2$. A general $m$-plane misses rank below $q$. If $m>a^2+1$, the rank-$q$ section is smooth, irreducible and spanning by the same general hyperplane argument, now of positive dimension. Its projectors span the Hermitian space as well. A Hermitian form vanishing on the section vanishes by local complexification on all pairs of points of a small analytic patch, and that patch spans by irreducibility and nondegeneracy. In the critical case section 5.1 supplies the projector statement.

To reach such planes near the seed, repeat the Fourier construction with $q$ distinct radii in place of $b$. We have $q\ge d/2$ and $q(q+1)/2\ge 2d-1$ for $d\ge14$, and the same inequalities hold by inspection at 12 and 13. Split terms if needed to reach $m$ columns. Perturb the list within rank $q$. A general such list is independent and its span is transverse at each member, since the other $m-1\ge a^2$ rank-$q$ matrices generically span the normal quotient. This follows from the fact that rank-$q$ matrices span $M_d$. As in section 3, the map to the Grassmannian is a submersion at these lists. We may therefore arrange the open dense plane conditions just proved, arbitrarily close to the seed.

On this plane add arbitrarily small positive weights at a finite collection of transverse points whose projectors span the Hermitian space. The new operator is interior to their cone together with the original projectors, because the added weights can vary in both directions. The ball on nearby planes and the correction for increasing the support in section 3 now apply verbatim. Hence Schmidt number is at most $q$ throughout a relative positive neighborhood, and at least $q$ after shrinking by closedness, since the center misses all smaller ranks in its range. Strict partial transpose and the composition conclusion persist as before. We retain an open ball of choices on the fixed plane before filtering.

### 5.3. Counting the cost of a rank cap

Use the ceiling choice. On a general plane the exact rank-$s$ stratum, if present, has complex affine dimension $m-(d-s)^2$ for $q\le s\le d$, by transversality. The cone of its nonzero projectors has real dimension $2m-2(d-s)^2-1$, since phase is immaterial. For any fixed list of ranks the sum map has image of real dimension at most the sum of these dimensions. If (3) fails, this image has measure zero in the $m^2$-dimensional Hermitian space. Excluding countably many null sets from the ball proves (3) simultaneously for every finite representation. Projectors of any representation lie on the plane because the sum is positive.

For (4), each of the $c$ optimal directions is chosen from a finite set, with one positive real weight per term. If $c>e$, the remaining positive operator has rank at most $m-(c-e)$, hence real dimension at most $m^2-(c-e)^2$ on the plane, by factoring through a matrix of that width modulo unitary changes of basis. The same null-set argument proves (4), including repeated directions. The dimension arguments use smooth strata or equivalently real semialgebraic dimension. The countable exclusion is only used for the center, with no assertion that the price bounds hold on a neighborhood of larger supports.

At rank cap $q$ each term contributes one in (3), and conic Carathéodory in dimension $m^2$ gives sufficiency. At $N=m$, (3) gives mean squared corank at most $(m-1)/2=a^2/2$, so Cauchy–Schwarz gives the stated mean rank. Substitution of $q+j$ gives the other bounds. Finally apply the bistochastic filters of section 4. They biject positive ensembles while preserving all branch ranks and lengths. This completes the proof. $\square$

For example $d=19$ gives $a=6$, $m=37$, $q=13$. An unrestricted minimal representation uses 37 branches, of which at most one can have rank 13. Insisting on rank 13 throughout requires exactly 1369 branches. Even allowing rank 14 requires at least 60. Any subsequent PPT map still breaks entanglement.

## 6. The same extremal ranks at opposite composition lengths

The price bound is compatible with long survival as well. We first prove a transfer result whose sole dynamical input is a finite example. Use the entanglement-breaking index $\min\{n\ge1:\Phi^n\text{ is entanglement breaking}\}$.

**Theorem 5.** Suppose a PPT channel $T$ on $M_D$ has $T^h$ non-entanglement-breaking and $T^{h+1}$ entanglement breaking, for some $h\ge1$. Put $B=(h+1)D$. For every sufficiently large $d$ one may choose
$$
 a=\left\lceil\sqrt{2d-2+B^2}\right\rceil,\qquad
 q=d-a,\qquad m=a^2+1 .
$$
There are two bistochastic PPT channels on $M_d$ with identical Choi rank $m$, strictly positive partial transpose, $b=\operatorname{SN}=q$, and the length bounds (3) and (4), including exact length $m^2$ under rank cap $q$. One has the universal composition property of Theorem 1, even for a prescribed finite number of parallel uses. The other has index exactly $h+1$. Both single-use Schmidt numbers and both indices persist in relative neighborhoods of the channels. For fixed $B$ the common $q$ is within two of the maximum minimum rank under strict partial transpose, and within one along infinitely many dimensions.

Thus the [arbitrary length theorem](ppt-arbitrary.md) of the repository, used here as a separate input, gives the conclusion for every fixed $h$. The comparison is in the same ambient dimension, including the same minimum rank on the **entire** Kraus span. A direct sum with a small surviving channel would leave low-rank Kraus directions. The perturbation below removes every such direction while fixing the two strict tests on powers. No quantitative bound on the dimensions of the long-chain input is assumed.

**Proof.** First make a bistochastic channel $U$ on $B$ dimensions with the same index. Use a core of size $D$ and $h$ further blocks of size $D$, numbered 1 through $h$. Measure this block label, killing off-diagonal blocks. Choose $0<\lambda<1$ with $\lambda T(I)\le I$. From the core send $\lambda T$ back to the core and send the remaining trace to block 1 in the maximally mixed state. From each block $1\le j<h$ send the full trace to the maximally mixed state in block $j+1$. From block $h$ send an input $X$ to the two outputs
$$
 \frac{\operatorname{Tr}X}{D}(I-\lambda T(I))\quad\text{in the core},\qquad
 \frac{\operatorname{Tr}X}{D}\lambda I\quad\text{in block 1}.
$$
Trace preservation and unitality follow by summing the displayed flows, using $\operatorname{Tr}T(I)=D$. Every branch other than the core loop is entanglement breaking. A path leaving the core needs at least $h+1$ steps to return. Thus the compression of $U^h$ from core to core is $\lambda^h T^h$, whereas every path of length $h+1$ is entanglement breaking. This proves the assertion about $U$.

Embed $U$ in $M_d$ on a coordinate projection $P$ of rank $B$, reading only the $P$ block and returning to it. Denote this extension by $U_P$. For $0<\epsilon<1$ use a Fourier moment seed of section 4 with $q$ radii and apply the same positive diagonal filter on both sides to make both marginals
$$
 M_\epsilon=I-(1-\epsilon)P.
$$
This is possible by replacing the linear part of that minimization by $-\sum_i(M_\epsilon)_{ii}x_i$. All coefficients are positive, so coercivity still holds. Write $F_\epsilon$ for the map of the filtered seed. Then
$$
 V_\epsilon=(1-\epsilon)U_P+F_\epsilon
$$
is bistochastic and PPT, with strictly positive Choi partial transpose.

For small $\epsilon$ the $h$th power is still entangled. Indeed the $F_\epsilon$ have bounded Choi traces and every subsequential limit as $\epsilon\to0$ has both marginals $I-P$, hence lives on the complementary block on both sides by positivity. The core compression of every limit of $V_\epsilon^h$ is therefore $\lambda^h T^h$. Closedness of the separable cone gives the claim.

In the other direction $V_\epsilon^{h+1}$ is **interior** to the entanglement-breaking cone for each positive $\epsilon$. Every word containing $F_\epsilon$ is entanglement breaking and the sole remaining word is a multiple of $U_P^{h+1}$. The word $F_\epsilon^{h+1}$ by itself is interior. To verify this, write $w(z)$ for the filtered $v(z)$. The seed measures against $\overline{w(z)}$ and prepares $w(z)$ with measure $\nu$. Its square has Choi integral on independent $z,u$ with endpoint projectors on $w(z),w(u)$ and weight $|w(u)^T w(z)|^2$. This weight is positive on a dense open subset of the product of the two disks. A block-positive witness pairing to zero must therefore have zero product expectation on the whole product of disks by continuity. The individual projectors span the Hermitian space by independence of mixed monomials, so the witness vanishes. This proves interiority of the square. Higher powers are interior too. Indeed an interior separable Choi operator dominates a small positive multiple of $I\otimes I$ in the separable order, and further output composition sends that multiple to a positive multiple of $I\otimes F_\epsilon^j(I)$ with positive definite second factor since $F_\epsilon(I)>0$. Such a product is interior by filtering. Both tests on the powers are now open.

Fix a sufficiently small positive $\epsilon$. The seed summand uses $2d-1$ columns of rank $q$. The other summand uses at most $B^2$ columns of ranks at most $B\le q$. Their sum thus uses at most $m$ columns, and terms can be split to reach $m$. Rank below $q$ can be approximated by rank $q$. Apply sections 5.1–5.3 to this list, staying in the two open power tests and strict partial-transpose positivity. All numerical conditions hold for sufficiently large $d$ with fixed $B$, since $a\sim\sqrt{2d}$, $m\sim 2d$ and $\binom da\ge\binom d5$. The same sections applied just to the moment seed, splitting to $m$ columns, produce the short channel.

There is one normalization issue. General local filters need not preserve powers. At $V_\epsilon$ itself we already have identity marginals. The derivative in section 4 is invertible there because the positive seed summand alone detects every nonzero traceless pair. Thus the perturbed operators admit filters tending to the identity as the perturbation tends to zero, with scalar normalization tending to one. We can keep both strict power conditions. The price and rank conclusions are invariant under these filters. The short channel has index exactly two since $q>1$ and its square is entanglement breaking, with the same statement nearby for PPT channels.

Finally $a-\lfloor\sqrt{2d-2}\rfloor\le2$ eventually, since the change inside the square root is constant. For $2d-2$ the square of a sufficiently large even integer the difference is one. $\square$

**Corollary 6 (simultaneous indices at the exact support maximum).** Fix any finite set of indices from the input theorem, together with index two. In a set of dimensions of natural density one, all can be realized at the same dimension, the same Choi rank and
$$
 b(J)=\operatorname{SN}(J)=d-\lfloor\sqrt{2d-2}\rfloor,
 \qquad J^\Gamma>0 .
$$
This is the exact maximum of $b$ under strict partial transpose. The channels may be bistochastic, with the universal composition property for the short example. The exact-rank cap costs $\Omega(d^{3/2})$ terms in these examples. Alternatively, in **every** sufficiently large dimension all those indices can be realized simultaneously at common parameters as in Theorem 5, with exact cost $m^2$.

**Proof.** Let $R$ be the largest $B^2$ in the finite list, taking $R\ge1$. For the last assertion use $R$ in the formula for $a$ in Theorem 5 for every example. The column budget is sufficient for each. For the density-one assertion put $t=\lfloor\sqrt{2d-2}\rfloor$ and use instead
$$
 q=d-t,\qquad m=2d-1+R,\qquad m\le(t+1)^2.
$$
The last inequality excludes at most $R$ integers per value of $t$, hence $O_R(\sqrt X)$ dimensions up to $X$. Now $m>t^2+1$, so the positive-dimensional section argument of section 5.2 works directly with $a=t$. Repeat the perturbation and normalization in Theorem 5. The dimension count (3) still holds, since it used only transversality of the rank strata. Each term under the cap contributes $2(m-t^2)-1\le4t+1$, so at least $m^2/(4t+1)$ terms are needed. The finite-direction argument for (4) is unnecessary in this regime. $\square$

In particular, using the repository's arbitrary length input and choosing dimensions successively from these density-one sets yields a sequence with diverging index, $b=\operatorname{SN}$ exactly optimal for strict partial transpose in the support sense, and a second sequence at the very same dimensions and ranks whose channels always break entanglement after any subsequent PPT map. The argument does not prescribe a growth rate for the diverging index.

## 7. What this settles about the proposed gap

Theorems 1 and 4 realize the square-root threshold by positive decompositions. They also rule out a pointwise substitute for the question about maxima. Adding a sufficiently small multiple of the completely depolarizing channel by convex mixing preserves the exact Schmidt number $k$ in Theorem 1 and makes the support full, so $\operatorname{SN}(J)-b(J)=k-1$ is possible even for bistochastic channels with strict partial transpose and universal entanglement breaking under PPT composition.

More sharply, any proof of $S(d)\le B(d)+o(\sqrt d)$ by decomposing every PPT input at that cap must allow **unbounded length relative to Choi rank**. Use the ceiling family of Theorem 4. The [support theorem](ppt-singular-continuation.md) gives $0\le B(d)-q\le2$. Hence any such integer cap is at most $q+j$ for some nonnegative $j=o(\sqrt d)$. The lower bound $N/m\ge m/(1+4aj-2j^2)$ tends to infinity. A bounded additive gap would require $N=\Omega(d^{3/2})$ on some inputs, and equality with $q$ costs $\Theta(d^2)$. Theorem 5 shows the same obstruction at any fixed attainable index. These length lower bounds concern Kraus lists for one channel, distinct from the number of successive channels until entanglement breaking.

The remaining issue is an upper bound for arbitrary PPT inputs. The transverse sections supply an open set of positive weights on a support. They give no reason for every PPT weight on that support to belong to the cone generated by those projectors. At the critical dimension that cone is even finitely generated. Neither the bounded-gap nor the sub-square-root assertion follows. The examples also do not shorten the worst-case composition bound in a fixed dimension.

[Exact finite checks](ppt-positive-ensembles-checks.py) test the integer conditions through dimension 10000, Hankel ranks, positivity of all partial-transpose blocks, and the disk-moment repair on concrete seeds. They do not certify the analytic, geometric or generic existence arguments. The arguments here are mathematical proofs, without a claim of formal verification or literature priority.
