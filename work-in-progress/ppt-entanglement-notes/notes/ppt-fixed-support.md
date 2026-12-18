# Schmidt number and entanglement lifetime on a fixed PPT support

Jason Gray, assisted by OpenAI Astra. Research manuscript, 14 December 2026.

## 1. Which inclusion fails?

For a complex matrix space $L$ write $\mathcal P(L)$ for the positive operators supported on $L$ with positive partial transpose, and $\mathcal C_s(L)$ for the cone of positive sums of projectors onto matrices in $L$ of rank at most $s$. We identify matrices with bipartite vectors. Set $b(J)$ equal to the least rank of a nonzero vector in the range of $J$. Its Schmidt number $\operatorname{SN}(J)$ is the least $s$ for membership in $\mathcal C_s(\operatorname{ran}J)$. Indeed every summand of a positive decomposition lies in the range. Use $S(d)$ and $B(d)$ for the maxima of the two quantities $\operatorname{SN}$ and $b$ over nonzero PPT operators in square local dimension $d$. A subscript $+$ restricts to $J^\Gamma>0$, where $\Gamma$ transposes one party.

The [support theorem](ppt-singular-continuation.md) gives
$$
 k=d-\lfloor\sqrt{2d-2}\rfloor=B_+(d),\qquad k\le B(d)\le k+1.
$$
The [positive ensembles paper](ppt-positive-ensembles.md) constructs open sets of weights attaining $\operatorname{SN}=b=k$. Here we disprove the proposed inclusion at $k$ for infinitely many dimensions. We get the lower bound
$$
 \boxed{S(d)=S_+(d)\ \ge\ d-\lfloor\sqrt{2d-3}\rfloor}
 \qquad(d\ge2).
$$
In particular $S_+(d)>B_+(d)$ whenever $d=2n^2+1$ with $n\ge1$. At $d=9,19,33,51$ the lower bounds are $6,14,26,42$. Equality of the two Schmidt-number maxima follows by mixing in arbitrarily little identity, since each fixed Schmidt-number cone is closed by compactness of normalized generators. There is no analogous continuity argument for $b$.

There are two stronger comparisons. In every critical square dimension $d=2n^2+1$ with $n\ge2$, arbitrarily close bistochastic channels with the same Kraus space and the same two marginals can have Schmidt numbers $k$ and $k+1$. They can both break entanglement in composition with every PPT map. In a different construction we keep the Kraus space, both marginals **and** the Schmidt number fixed and vary the entanglement-breaking index over any prescribed finite list supplied by the [long-chain theorem](ppt-arbitrary.md), on a set of dimensions of natural density one.

These are statements about complex finite-dimensional matrices. For unnormalized maps we use $J(\Phi)=\sum E_{ij}\otimes\Phi(E_{ij})$. A PPT map has PPT Choi operator. Entanglement breaking (EB) means separability of that operator. A bistochastic channel has both Choi marginals equal to identity. Its EB index is the first positive power that is EB. An assertion about universal composition covers arbitrary compatible PPT maps in either order and all finite outside sizes.

## 2. Avoiding a finite family of directions

**Theorem 1.** For local sizes $u,v\ge2$, put $m=u+v-1$ and take the largest nonnegative integer $s<\min(u,v)$ with
$$
 (u-s)(v-s)\ge m-1.
$$
There are PPT operators of rank $m$ with strictly positive partial transpose and Schmidt number at least $s+1$. In fact such operators, after trace normalization, can approach a pure product state. When $s\ge1$ and equality holds in the displayed inequality, their minimum support rank is $s$.

**Proof.** For $s=0$ (only $u=v=2$) the lower bound is automatic, and the construction below works without any avoidance condition, with minimum support rank one. Let $f_j(z)=(1,z,\ldots,z^{j-1})^T$ and $w(z)=f_u(z)\otimes f_v(z)$. The span $L_0$ of these vectors for $z$ in a disk has dimension $m$ by total degree. Average their projectors against area measure and normalize to trace one to get $J_0$. Then $J_0^\Gamma>0$ by independence of the monomials $\bar z^i z^j$ on the disk. This is the moment construction used in the support theorem.

In a general $m$-plane $L$ the projective locus of rank at most $s$ is empty if $(u-s)(v-s)>m-1$. This follows by projective dimension and generic linear section of the determinantal variety. Transporting $J_0$ to a sufficiently close such plane by a near-identity unitary keeps the strict inequality for the partial transpose. The same works with any fixed positive mixture of $J_0$ and a normalized projector on $w(z)$ giving nonzero weight to $J_0$.

Suppose now that $s\ge1$ and $(u-s)(v-s)=m-1$. A general plane meets the rank locus in exactly $D$ transverse projective points, where $D$ is the degree of the determinantal variety. All have rank $s$, since the next stratum has larger codimension. Choose **once** $D+1$ distinct normalized product projectors $P_i$ on our curve. Let $\delta>0$ be one third of their minimum pairwise Hilbert–Schmidt distance. For every such general plane at least one $P_i$ has distance at least $\delta$ from all $D$ normalized rank-$s$ projectors on the plane. A single point cannot be within $\delta$ of two of the chosen projectors.

For that $i$, every unit-trace $Y\in\mathcal C_s(L)$ satisfies
$$
 \operatorname{Tr}(P_iY)\le 1-\delta^2/2.
 \tag{1}
$$
Indeed for two trace-one pure projectors $P,Q$ the squared distance is $2-2\operatorname{Tr}(PQ)$. Apply this to each generator and use convexity. Equivalently the compression of $(1-\delta^2/2)I-P_i$ to $L$ separates any weight violating (1). This is a witness on the support.

Take $0<\eta<\delta^2/4$. Each of the finitely many weights
$$
 H_i=(1-\eta)P_i+\eta J_0
$$
has range $L_0$, has $H_i^\Gamma\ge\eta J_0^\Gamma>0$, and violates its own inequality (1) strictly. Transport **all** weights to $L$ by the same near-identity unitary. For every sufficiently close plane, all the strict inequalities persist simultaneously. Now select the index missed by its finite section. The corresponding transported weight is the required counterexample. This order of choices avoids any assumption about continuity of an individual intersection point at the degenerate plane. Taking $\eta$ to zero and a subsequence with a common index proves the approximation assertion. $\square$

In square dimension the formula follows by solving the integer inequality. In rectangles $u$ by $3u-6$ with $u\ge3$, take $s=u-2$ to get Schmidt number at least $u-1$. For comparison [Johnston and Lovitz](https://arxiv.org/abs/2609.11849) give the ceiling of $(u+v-\sqrt{(u-v)^2+4(u+v-1)})/2$. The improvement here over that formula occurs when a codimension equals $u+v-1$ or $u+v-2$. The former improvement is already in the support theorem. The latter is the finite-section argument above. No priority claim beyond this comparison is intended.

For square sizes all the examples in Theorem 1 can be made universally EB under PPT composition. Use the [positive ensembles paper, Theorem 2](ppt-positive-ensembles.md) at $J_0$. A fixed positive multiple of its open neighborhood plus any separable operator retains this property by linearity and convexity. Thus all the $H_i$ have this property on open neighborhoods, and one can impose these finitely many open requirements during transport. For $s+1>1$ the examples have index two after bistochastic normalization, justified below.

## 3. Crossing a face without changing either marginal

**Theorem 2.** Let $d=2n^2+1$, $n\ge2$, $t=2n$, $k=d-t$ and $m=2d-1=t^2+1$. There are two bistochastic PPT channels with Choi operators $J_-,J_+$ on exactly the same $m$-dimensional range $L$, with
$$
 J_\pm^\Gamma>0,\qquad b(J_\pm)=k,\qquad
 \operatorname{SN}(J_-)=k,\quad\operatorname{SN}(J_+)=k+1 .
$$
Both channels have the universal composition property. They can be arbitrarily close in norm. The lower channel can require exactly $m^2$ Kraus operators under cap $k$, while the higher channel requires at least $\lceil m^2/(4t-1)\rceil$ under cap $k+1$. All comparisons of ranges are literal, without a separate change of coordinates for each member.

### 3.1. A generic marginal property

Let $\mathcal M$ send a Hermitian operator to its pair of partial traces. Its target consists of two Hermitian matrices with equal trace and has real dimension $r=2d^2-1$. On a general $m$-plane this map from $\operatorname{Herm}(L)$ is onto. Indeed the plane spanned by the first row and first column of matrix units works. A dual element $A\otimes I+I\otimes B$ with zero compression there must have $A,B$ opposite scalars by testing the two coordinate slices. Surjectivity is an open dense condition by the minors in real coordinates.

We use the following property on a Euclidean open dense set of planes. The projectors onto the transverse rank-$k$ lines span $\operatorname{Herm}(L)$.

Here are the details. We use the sectional monodromy argument of [section 5.1 of the positive ensembles paper](ppt-positive-ensembles.md). The determinantal variety is integral and nondegenerate. A general section one dimension above the complementary section is an integral smooth nondegenerate curve by Bertini, since lower rank has codimension $(t+1)^2$. Nondegeneracy passes down by the exact sequence for a hyperplane divisor and constancy of regular functions on an integral projective variety. Its hyperplane sections have full symmetric monodromy by [Kadets, Proposition 1.1](https://arxiv.org/abs/1809.07293), hence so do the complementary sections in the whole Grassmannian. Every $m$ points in a general section are independent, since some basis exists and the finite cover ordering $m$ distinct points is irreducible by this monodromy.

Write $D$ for the number of section points. Here $D\ge m^2+m-1$. For $d\ge19$ use $D\ge\binom dt$ by the diagonal section argument of the cited section. Explicitly take $t+1$ diagonal parameters with every $t+1$ diagonal entries independent as linear forms, then add $t^2-t$ general directions. Each choice of $t$ vanishing entries gives a transverse point since the missing block already has every diagonal variation and the added directions fill the rest. Now $\binom dt\ge\binom d5\ge9d^2+3d$ in these dimensions. At $d=9$ the Thom–Porteous formula (Fulton, *Intersection Theory*, §14.4) for the universal matrix $\mathcal O(-1)^9\to\mathcal O^9$ gives $D=\det[\binom{9}{4+j-i}]_{i,j=1}^4=1646568$. Here one can use the dual transposed bundle map $\mathcal O^9\to\mathcal O(1)^9$ to read off these binomial Chern coefficients, and the locus has expected codimension 16.

Let $x_i$ represent the section points. For the projector span, failure on an open patch would make all maximal minors vanish for $x_i\otimes\bar x_i$. Local holomorphic frames and uniqueness on the totally real diagonal complexify the identities to $x_i(L)\otimes y_i(M)$ with $M$ varying independently near $\bar L$. Continuation in the second variable allows any permutation of its labels. Greedily select pairs of unused indices increasing the span. Until $m^2$ pairs have been chosen at least $m$ indices remain on each side. Their cross products span the full tensor product. Completing to a permutation contradicts the identities.

### 3.2. A common plane with two kinds of weights

We spell out why the good planes can be taken close to a moment seed having both the desired positive decomposition and strict partial transpose. Put $v(z)=f_d(z)$. Choose $k$ positive numbers $r_i$ whose unordered pair products are distinct, for example distinct primes. Set $f_l=\sum_i r_i^l$ and $\omega=\exp(2\pi i/m)$. The $m$ columns represented by
$$
 (A_j)_{uv}=m^{-1/2}f_{u+v}\omega^{j(u+v)},\qquad
 0\le j<m,\quad 0\le u,v<d
$$
are independent by Fourier inversion and have rank $k$ by Vandermonde factorization. Their projector sum is the moment seed with uniform angles and masses on $|z|^2$ at the ordered products $r_i r_j$, since the radial moments are $f_l^2$ through order $2d-2$. We can include a small positive disk measure without changing those moments. Indeed there are $k(k+1)/2\ge d$ distinct positive nodes. Vary their weights and positions independently for the measure representation alone. The moment derivative is onto, since an annihilating polynomial of degree at most $2d-2$ would have double zeros at all nodes. Apply the implicit function theorem to compensate the disk moments, preserving positivity. This handles $d=9$ as well. Normalize the seed to trace one.

Perturb this list within rank $k$. A general list is independent and its span is transverse at each member, since the other $m-1=t^2$ members project to a basis of the normal quotient there. Rank-$k$ matrices span the ambient space, which proves the generic assertion at each member, hence simultaneously by irreducibility. Variation of each member independently now surjects onto the quotient by the plane. The span map is therefore a submersion at these lists. We may impose all the open dense conditions of section 3.1 as well as transversality to every rank stratum.

Add small positive weights at finitely many spanning rank-$k$ projectors on this plane. The resulting operator $J_{\rm in}$ is interior in $\operatorname{Herm}(L)$ to the polyhedral cone $\mathcal C_k(L)$, by varying the added weights. We retain positive definiteness on $L$, strict partial-transpose positivity and the open universal composition condition of section 2. Since the plane can be arbitrarily close to the moment plane, Theorem 1 supplies on the **same** plane an operator $J_{\rm out}$ outside this cone with the same three open properties. Here the $D+1$ test points and the weight $\eta$ are fixed before choosing the perturbation of the list.

### 3.3. Crossing and normalization

The three open properties hold along the segment joining the two weights, by convexity, taking the interior of the universal composition cone. Perturb the endpoints slightly, still inside their respective open sets, so that the segment exits the polyhedral cone in the relative interior of a facet. Call the exit point $J_*$ and its inward facet functional $Q$. This facet contains at least $m^2-1$ independent projectors from the finite list.

There is a separate issue with the upper rank cap on the far side. In fact **every** point of $\mathcal C_k(L)$ positive definite on $L$ is interior to $\mathcal C_{k+1}(L)$ in $\operatorname{Herm}(L)$. To see this, take a supporting Hermitian form $W$ nonnegative on rank at most $k+1$ in $L$ with zero pairing at the given weight. It vanishes on each vector $A$ of a rank-$k$ ensemble for the weight, and these vectors span $L$. At $A$ split off an invertible $k$ by $k$ block. The Schur complement on a complement of $\mathbb C A$ in $L$, centered at $A$, has invertible differential onto $M_t$ by transversality and $m-1=t^2$. Invert it locally along each line $zE_{ij}$. The resulting curves through $A$ have rank at most $k+1$ and their derivatives span the complement. Testing both real and imaginary first variations gives $WA=0$, using also $\langle A,WA\rangle=0$. Thus $W=0$. Separation proves interiority, since normalized generators are compact.

To normalize a single weight we use invertible local filters. At $J_*$ all unit product expectations are bounded below by a positive constant $c$ from strict partial transpose. Minimize
$$
 \operatorname{Tr}\big[J_*(e^A\otimes e^B)\big]
$$
over traceless Hermitian $A,B$. This is bounded below by $c\operatorname{Tr}(e^A)\operatorname{Tr}(e^B)$, hence coercive. Vary the positive factors $P=e^A$ by $P^{1/2}e^{sH}P^{1/2}$ for all traceless Hermitian $H$, and similarly on the other side. Stationarity makes both filtered marginals scalar, hence identity after a common rescaling. The filters can be chosen continuously nearby. At identity marginals the differential of the two traceless marginals under congruence by $e^{A\otimes I+I\otimes B}$ has quadratic pairing $2\operatorname{Tr}(J D^2)$ for $D=A\otimes I+I\otimes B$ and filtered $J$. A zero would force $D$ to kill the range. In product eigenbases a nonzero eigenvalue of $D$ would give a product vector in the kernel of $J$, impossible. Thus the differential is invertible and the implicit function theorem applies.

### 3.4. A dimension estimate for the marginal constraint

Equal initial marginals do not suffice for equal marginals after filtering. A filter on one side changes the marginal on the other. We will choose the crossing **in balanced coordinates**. The following dimension argument ensures that the facet cannot always be parallel to the fixed-marginal slices after normalization.

For a plane $L$ let $[D]_L$ denote compression and put
$$
 \mathcal T_L=\{[A\otimes I+I\otimes B]_L:A,B\ \text{Hermitian}\}.
$$
Take the real two-dimensional space $\mathcal W$ spanned by the diagonal matrices with entries $i,i^2$ for $1\le i\le d$, subtracting their respective means. Each nonzero element has eigenvalue multiplicities at most two.

**Lemma 3.** Outside a set of real codimension at least two in the Grassmannian, $\dim\mathcal T_L=r=2d^2-1$, and for every nonscalar Hermitian $H$ the map
$$
 W\mapsto [H\otimes W]_L\bmod\mathcal T_L,\qquad W\in\mathcal W
 \tag{2}
$$
is injective, also after swapping the parties. The bad planes still have codimension at least two when pulled back to the manifold of rank-$m$ positive weights with identity marginals and strict partial transpose.

**Proof.** We bound the incidence of planes annihilating by compression a nonzero Hermitian matrix
$$
 D=A\otimes I+I\otimes B+H\otimes W .
$$
It suffices to take $W$ of unit norm and $H$ nonscalar or zero, absorbing scalars into $B$. Include the swapped family. If $H$ is nonscalar, in a suitable first basis some off-diagonal block is a scalar matrix plus a nonzero multiple of $W$, of rank at least $d-2$. For $H=0$ the rank is at least $d$ by the same argument or the scalar case. Write $s=\operatorname{rank}D$.

For fixed $D$, if the projection of $L$ onto its nondegenerate part has dimension $l$, total isotropy there requires $l\le s/2$ and imposes $l^2$ real conditions on the projected plane. Indeed the derivative of the Hermitian Gram matrix on independent frames in the nondegenerate space is onto at a zero, by pairing with a dual frame. The projection rank condition itself costs $2(m-l)(s-l)$ real dimensions, by choosing the intersection with the radical, the projected plane and a graph between them. Minimizing their sum over $0\le l\le\min(m,s/2)$ gives the lower bound
$$
 f(s)=ms-s^2/4\quad(s\le2m),\qquad f(s)=m^2\quad(s\ge2m).
$$
For $s\ge3d$ this exceeds the parameter count $3d^2+1$ by more than two in our dimensions.

Here is a smaller parameter count for $d-2\le s<3d$. Index blocks by the second basis, so all off-diagonal blocks are $B_{ij}I$ and diagonal blocks are $A+w_iH+B_{ii}I$, where $w_i=W_{ii}$. Let $p$ be the largest order of an invertible minor $B_{J,K}$ on disjoint row and column sets. Then $pd\le s$, so $p\le2$. Pivot on that block minor tensored with $I$, allowing an empty pivot. On the remaining indices outside $J\cup K$ the Schur complement is block diagonal. Indeed each remaining off-diagonal scalar is zero by maximality, using the bordered disjoint minor. Thus $B$ is specified by its rows and columns meeting $J\cup K$ and remaining diagonal, with at most
$$
 4pd-4p^2+d
$$
real parameters. On those remaining indices the sum of ranks of the blocks $A+w_iH+c_i I$ is at most $s-pd$, where the complex scalars $c_i$ are known from $B$.

Put $N=d-2p$, $S=s-pd$. Each index has at most one other with identical $w_i$. The sum of ranks for the index of smallest rank and the smallest eligible partner is at most $2S/(N-2)$, by bounding the minimum and the third smallest. Given these two blocks, $A,H$ are determined. A block of rank $l$ of the form Hermitian plus a known complex scalar costs at most $2dl$ real parameters. For a non-real scalar it is invertible, and for a real scalar use the dimension of the Hermitian rank stratum.

For transparency, on the three successive ranges $s<d$, $d\le s<2d$, $2d\le s<3d$ the selected rank sum is at most $2,4,7$ respectively. Indeed substitute $s\le jd-1$ and $0\le p<j$ for $j=1,2,3$ in $\lfloor2(s-pd)/(d-2p-2)\rfloor$, whose largest bounds for $d\ge9$ occur at 9. Including one parameter for $W$, the incidence costs at most $5d+1,13d+1,23d+1$ parameters respectively before choosing $L$. These are smaller by more than two than $f(d-2), f(d), f(2d)$ respectively for $d\ge9$. Thus the incidence of $(L,D)$ has dimension at most the Grassmannian dimension minus three. All the counts are real semialgebraic dimension bounds.

To check the pullback assertion, on the open rank-$m$ positive manifold the two marginal equations with target $(I,I)$ have codimension $r$ at balanced points with strict partial transpose, by the filter derivative and scalar normalization above. Over a plane with $\dim\mathcal T_L=r-h$ the balanced fiber has dimension at most $m^2-r+h$. When $h>0$, the incidence already counted includes the $h$-dimensional family of nonzero local sums with zero compression on that plane. Therefore the base stratum loses at least $h+3$ dimensions, paying for the enlarged fiber. For $h=0$ there is no loss to pay for. This proves the lemma. $\square$

### 3.5. A balanced crossing exists

Work in the manifold of positive rank-$m$ weights with strict partial transpose, varying $L$ as well. Locally balancing is a submersion to the balanced manifold. In fact in coordinates centered at a balanced weight, the implicit function theorem above gives a retraction onto that manifold, equal to the identity there, with surjective derivative nearby. A fixed initial filtering brings an arbitrary point to those coordinates. In particular the preimage of the bad set of Lemma 3 cannot contain a hypersurface.

The facet crossing of section 3.3 can be taken on a smooth hypersurface of such crossings. To see this, use a local ordering of the finite transverse points. On an open dense patch the ranks of every subset of projectors are locally constant, by analyticity and finiteness. All preceding open conditions may be retained. A facet is determined by $m^2-1$ independent projectors, its other incident generators remain on it by these constant ranks, and all strict signs persist. Its relative interior thus varies locally as an open subset of a hyperplane bundle. Choose a point there whose balanced plane satisfies Lemma 3. Make the fixed initial filtering that balances this point. The face, both rank cones and the open composition property transform with the plane.

Fix this new $L$ and let $Q$ denote the facet normal on it. Write $Y$ for a weight in the relative interior of the facet near the balanced point. Balancing by positive filters $P^{1/2},R^{1/2}$ of determinant one, followed by scalar normalization, is smooth nearby with $P=R=I$ at the base point. In the original coordinates the filtered marginal functionals have span
$$
 \mathcal T(P,R)=
 \{[A\otimes R+P\otimes B]_L:A,B\ \text{Hermitian}\},
$$
of constant dimension $r$ locally. We claim $Q\notin\mathcal T(P,R)$ at some such $Y$.

Suppose otherwise throughout an open facet patch about the balanced point. Then $Q=[H\otimes I+I\otimes K]_L$ there at the base point, with $H,K$ taken traceless since $Q$ pairs to zero with that weight. They are not both zero. As $Y$ varies in the facet the differential of $(P,R)$ at the base point has image of codimension at most one in the pair of traceless Hermitian spaces. Indeed on all of $\operatorname{Herm}(L)$ it is onto by marginal surjectivity and the invertible balancing derivative. Restriction to a hyperplane loses at most one dimension.

Choose smooth coefficients representing the fixed $Q$ in $\mathcal T(P,R)$, possible by constant rank. Differentiating gives
$$
 [H\otimes\dot R+\dot P\otimes K]_L=0
 \quad\bmod\mathcal T_L
$$
for all these velocities. Hence this linear map on **all** traceless velocities has rank at most one. If $H\ne0$, take $\dot P=0$ and $\dot R\in\mathcal W$ to contradict (2). If $K\ne0$ use the swapped test. The claim follows.

Balance at a point given by the claim and freeze that filtering. The facet normal now has nonzero restriction to the kernel of the two actual marginals. Choose $Z$ in that kernel pairing strictly positively with the inward normal. Small opposite variations of the balanced weight along $Z$ stay balanced and cross the facet. Section 3.3 supplies the upper cap $k+1$ on the far side, and the universal composition assertion holds by openness. Invertible filtering preserves that property since the filter on the partner side can be absorbed into the PPT map. The distance between the two weights can be arbitrarily small.

For the optional length bounds a bare ambient null-set argument on the balanced slice would be insufficient. Instead vary the **unbalanced** facet weight $Y$ once more near the chosen point, on the same plane, and let $Z(Y)$ be a smooth field in the kernel of its filtered marginals, pointing across the facet. Such a field exists by constant rank and the strict pairing. The map
$$
 (Y,b)\longmapsto Y+b Z(Y)
$$
is locally a diffeomorphism at $b=0$ by transversality to the facet. The same holds with $-b$. The exact rank-$s$ stratum on this general plane has complex affine dimension $m-(d-s)^2$ whenever present. Its projectors have real dimension $2m-2(d-s)^2-1$. At caps $k,k+1$ the maximum contributions per term are 1 and $4t-1$ respectively. Lists contributing fewer than $m^2$ parameters have sum images of measure zero by real semialgebraic dimension. Pull back these null sets by the two local diffeomorphisms and avoid both with arbitrarily small $b>0$. Applying the same balancing filters of $Y$ to the two endpoints gives identity marginals for both and preserves all ensemble lengths. Conic Carathéodory supplies the matching upper bound $m^2$ at cap $k$. This proves Theorem 2. $\square$

## 4. Different lifetimes on the very same support

**Theorem 4.** Fix finitely many PPT channels $T_i$ of indices $h_i+1\ge2$, of arbitrary finite sizes. In a set of square dimensions $d$ of natural density one there exists a **single** space $L\subset M_d$, of dimension $2d-1+R$ with $R$ constant for this list, and bistochastic PPT channels on that exact Kraus space realizing all these indices as well as index two. They have strictly positive partial transposes and
$$
 b(J)=\operatorname{SN}(J)=d-\lfloor\sqrt{2d-2}\rfloor=k.
$$
The extra channel of index two can have universal EB composition. All indices can be made stable under small perturbations of the channels. Taking the [arbitrary length construction](ppt-arbitrary.md) as an input allows any prescribed finite list of indices at least two. This transfer uses only the finite input channels, independently of how they were obtained.

**Proof.** First work on a common core of size $B$. By [the positive ensembles paper, Theorem 5](ppt-positive-ensembles.md), each $T_i$ has a bistochastic PPT extension $U_i$ of the same index on $(h_i+1)\dim_{\rm in}(T_i)$ dimensions, where the dimension counts Hilbert space coordinates. The construction measures the block label, runs a small multiple of $T_i$ on the first block and routes leftover trace through $h_i$ classical blocks. The only non-EB path is the uninterrupted loop, and no path leaving the first block returns in $h_i$ steps. Pad to the largest size $B$ by measuring the two summands and using a depolarizing channel on any extra summand. Include $U_0$ completely depolarizing on the entire core.

Put $P$ equal to its coordinate projection in the larger space. For $0<\epsilon<1$ take the same diagonally filtered Fourier moment seed $F_\epsilon$ of section 3.2 for all channels, now with $m_0=2d-1$ columns of rank $k$ and root of unity of order $m_0$. Choose both marginals $I-(1-\epsilon)P$. This uses the diagonal minimization in the previous paper, with positive prescribed entries. Explicitly, if the required entries are $b_j$, minimize
$$
 \tfrac12\sum_{j,l} f_{j+l}^2 e^{x_j+x_l}-\sum_j b_j x_j.
$$
The diagonal terms and the linear term give coercivity. Apply the same filter with entries $e^{x_j/2}$ on each side. Set
$$
 V_i=F_\epsilon+(1-\epsilon)(U_i)_P ,
$$
using the same notation for a map and its Choi matrix when adding them in their respective spaces. The extension reads and writes only the core.

The $V_i$ are bistochastic. For a common small $\epsilon$ the prescribed indices hold on open neighborhoods. Indeed every limit of the seed as $\epsilon$ decreases to zero lives on the complementary block by its two marginals. Thus the compression of any limit of $V_i^{h_i}$ is $U_i^{h_i}$ for $i>0$. The next power is interior EB because the word consisting solely of $F_\epsilon$ is interior EB from the second power on, and every other word is EB at that time. For the square of the seed the two endpoint product projectors vary independently on disks with strictly positive weight on a dense open subset, so a block-positive witness pairing to zero vanishes identically. Subsequent output applications preserve interiority since $F_\epsilon(I)>0$. These are the open tests in Theorem 5 of the preceding paper. The map $V_0$ is interior to the universal composition cone by the open seed result plus an EB term. Its first power will become entangled from the minimum support rank.

We must arrange identical supports and exact marginals without losing the rank cap. The order of the next two perturbations is essential.

For each $i$, take a finite Kraus list for $(1-\epsilon)(U_i)_P$ of length equal to its Choi rank. Concatenate these lists, retaining separate copies of repeated columns. Let $R$ be the total length, independent of $d$. Put $t=\lfloor\sqrt{2d-2}\rfloor$ and impose
$$
 t^2+1<m_0,\qquad m=m_0+R\le(t+1)^2 .
$$
The first condition excludes at most one $d$ per $t$ and the second at most $R$, giving density one. Take $d$ large enough that $B\le k$ and the moment construction applies.

First perturb just the seed list within rank $k$ to a general list. On its span $L_1$ arrange that $\mathcal M$ is onto and that the rank-$k$ projectors span $\operatorname{Herm}(L_1)$. Indeed the span submersion works since $m_0-1\ge t^2$. The rank section is now positive dimensional, smooth, irreducible and spanning by Bertini and avoidance of lower rank. A Hermitian form vanishing on it vanishes on all pairs from a small holomorphic patch by complexification. That patch spans by irreducibility and nondegeneracy. Thus the projectors span. Marginal surjectivity is the first-row and first-column test in section 3.1.

Add tiny positive weights at spanning rank-$k$ projectors, obtaining an interior weight on the seed plane. This condition persists in the rank-$m_0$ positive manifold, since transverse points continue to nearby planes and the positively weighted spanning generators still give an open neighborhood there. Adjust this seed alone to its **original prescribed pair** of marginals by near-identity local filters. Indeed for a fixed target pair the derivative before any trace restriction, paired with $(A,B)$ modulo opposite scalars, is $2\operatorname{Tr}(F_\epsilon (A\otimes I+I\otimes B)^2)$, positive definite as in section 3.3. The implicit function theorem applies and local filtering transports the whole cone interior.

After filtering, impose marginal surjectivity once more by an arbitrarily small perturbation **within the prescribed marginal manifold**. The final dimension argument of Lemma 3 applies to this fixed pair too, since the derivative just proved has the same rank $r$. All required strict conditions persist. Denote this corrected interior seed by $F'$ and its plane again by $L_1$. Freeze a bounded linear right inverse $D_1$ of $\mathcal M$ into $\operatorname{Herm}(L_1)$.

The plane $L_1$ admits general extensions by $R$ rank-$k$ columns avoiding lower rank. In fact projection of the rank-$k$ locus to the quotient by $L_1$ is dominant by transversality at a seed point. The projective image of the rank-below-$k$ locus in the quotient has dimension at most $d^2-1-(t+1)^2$ since the center misses it. Thus a general projective $(R-1)$-plane there misses it by $m_0+R\le(t+1)^2$.

Next perturb the concatenated core columns to a general list of rank $k$, possible since their initial ranks are at most $B$. With $L_1$ they span an $m$-plane $L$ avoiding rank below $k$. For channel $i$ take its perturbed core summands and add all other perturbed core summands with arbitrarily small **positive** weights. Call the resulting core sum $C_i'$. All channels will use every column. The errors
$$
 E_i=\mathcal M(C_i')-\mathcal M((1-\epsilon)(U_i)_P)
$$
can be made arbitrarily small **after** freezing the first perturbation. Replace the seed for that channel by $F'-D_1E_i$. This is still interior on $L_1$ to its rank-capped cone and positive definite there. The operators
$$
 Y_i=F'-D_1 E_i+C_i'
$$
now have identity marginals, the same range $L$ and exact Schmidt number $k$. They stay within the required open sets.

No further normalization is needed. The first perturbation can be arbitrarily small, then the second can be small relative to the actual interior radius and right inverse for the first. This completes the proof. $\square$

**All words of length at least two.** One can impose the stronger requirement that the Choi operator of every such word is positive definite with positive definite partial transpose. For each ordered pair before perturbation the expansion of $V_i\circ V_j$ contains $F_\epsilon^2$, interior EB, plus PPT terms. Thus both strict tests hold on all pairs after sufficiently small perturbation, since the list is finite. Every further output channel is unital and CP, so applying it on the second tensor factor preserves strict positivity, including after transposing the first factor. In particular all these products have Choi rank $d^2$.

There can therefore be no formula for the index based on the space of possible Kraus matrices, the two marginals and the Schmidt number together. These channels have even the same spans of products of Kraus matrices at each word length, by multilinearity. Separability of the powers still changes with their positive weights.

## 5. Consequences and remaining gap

Theorem 1 improves the square lower bound by one in the critical dimensions. It forces any proposed bound $S(d)\le d-c\sqrt d+C$ with $c=\sqrt2$ to have $C\ge1$, by taking $d=2n^2+1$. It also disproves the exact formula $S(d)=d-\lfloor\sqrt{2d-2}\rfloor$ in that sequence. It does **not** disprove $S(d)=B(d)$ there, since the unrestricted support maximum might itself be $k+1$. Neither a bounded gap nor a gap $o(\sqrt d)$ has been proved or refuted. The worst-case upper bound for composition lengths is unchanged.

In the finite section a positive weight can lie outside the convex hull of all available normalized low-rank projectors. At cap $k+1$ the section has positive dimension, and the Schur-complement argument proves interiority around every positive-definite weight already in the smaller cone on a transverse critical plane. The remaining problem is to control weights farther away, including on nongeneric planes. The strict-partial-transpose condition alone cannot justify replacing positive decomposition by the existence of a low-rank spanning list.

[Finite checks](ppt-fixed-support-checks.py) cover the integer thresholds, degree determinant, incidence estimates and density counts. The proofs use classical dimension theory, Bertini, sectional monodromy and the cited repository results. They are not formalized, and no claim of literature priority is made.
