# Square-root Schmidt-number bounds near moving PPT supports

Jason Gray, assisted by OpenAI Astra. Research manuscript, 15 December 2026.

## 1. Results and limits

Identify vectors in $\mathbb C^d\otimes\mathbb C^d$ with complex matrices. A positive operator has Schmidt number at most $k$ if it is a sum of projectors on matrices of rank at most $k$, allowing unnormalized vectors. Write $\mathcal C_k(L)$ for this cone on a matrix space $L$. Every summand belongs to the range of the sum. A positive operator is PPT if its partial transpose is positive. A space is transitive if its orthogonal complement contains no product vector. Strict positivity of the partial transpose implies transitivity of the range by testing product expectations.

This paper continues [the fixed-support paper](ppt-fixed-support.md), [positive ensembles](ppt-positive-ensembles.md) and [analytic matching](analytic-matching.md). For $d\ge4$ put
$$
 r_0=\lfloor\sqrt{2d-1}\rfloor,\qquad
 r_1=\lfloor\sqrt{2d-3}\rfloor,\qquad
 r_2=\lfloor\sqrt{2d-4}\rfloor .
$$

**The first-order problem has an exact answer.** At every transitive separable seed $J$, a perturbation $Y(u)=J+uH+o(u)$, $u\downarrow0$, with $H$ positive definite on the kernel has Schmidt number at most $d-r_0$ for all sufficiently small $u$. On every such support of dimension $2d-1$ this is sharp, with an open set of directions attaining equality. When $J^\Gamma>0$ these can be taken PPT with both positivity tests strict. The conclusion extends to a quantitative region allowing some eigenvalues to open more slowly. Theorem 4 gives the exact first-order test for arbitrary supports.

**Rotations and arbitrary increases of rank behave differently.** A generic first derivative of a rotation of the moment support gives the upper bound $d-r_1$ near its disk seed, with an entire relative neighborhood at each sufficiently small nonzero time. For a general list of $m\ge2d-1$ rank-one generators the original weight itself has a whole relative positive neighborhood with Schmidt number at most $d-\lfloor\sqrt{m-3}\rfloor$ when the cap is at least two and the list is independent. Large classes of higher-rank generators obey the same bound.

**A positive-dimensional section does not settle the cone inclusion.** In the critical dimensions $d=2n^2+1$, $n\ge2$, let $k=d-2n$. On common supports of every dimension from $2d-1$ through $d^2$, there are bistochastic PPT channels of Schmidt numbers $k$ and $k+1$, stable relative to the entire positive cone. The rank-$k$ sections can have any expected projective dimension from zero through $d^2-2d+1$. In particular one may have a smooth irreducible positive-dimensional section spanning the support, its projectors spanning the entire Hermitian space, and still have the two different answers. The dimension here counts **complex** projective parameters.

**A global obstruction.** For every indefinite $(d-r)$-block positive witness the projective product locus in its range has complex dimension at least $2d-1-r^2$, with the convention that the empty set has dimension $-1$. This is sharp over all such witnesses. There is also an exact uniform separability radius for two positive endpoints, at least one EB, under all normalized positive intervening maps. We do not derive a universal growing deficit on the entire PPT cone. In particular the word *generic* in the affine statement below concerns the target, while in the neighborhood theorem it concerns the original list. No genericity assumption is made on the transitive seed in the first-order theorem.

## 2. A finite-fiber bound for general kernel pairs

**Theorem 1.** Let $\mu:U\otimes V\to E$ be linear, with no nonzero simple tensor in its kernel. Write $a=\dim U$, $b=\dim V$, $n=a+b-1$. For general subspaces $X,Y$ of respective dimensions $x,y$ with $xy\le n$, the restriction to $X\otimes Y$ is injective. More precisely, for $1\le l\le\min(x,y)$ the locus having a rank-$l$ relation has codimension at least
$$
 n+1-l(x+y-l).
 \tag{1}
$$
A negative lower bound may be replaced by zero. All generality assertions about complex subspaces here use the Zariski topology unless specified otherwise.

**Proof.** The product map on the projective Segre variety is a morphism with ample pullback $\mathcal O(1,1)$, so has finite fibers. Equivalently its graph has no positive-dimensional projective fiber because the pullback of a hyperplane would be trivial on it. Thus a prescribed nonzero value of $\mu(u\otimes v)$ determines only finitely many simple tensors and at most a one-dimensional family of pairs of factors.

Write a rank-$l$ relation as $\sum_{i=1}^l u_i\otimes v_i$ with both lists independent. Freeze the first $l-1$ pairs. The last value must be the negative of their sum after applying $\mu$, and must be nonzero. Hence the space of factor lists has dimension at most $(l-1)(a+b)+1$. Passing to tensors removes $l^2$ parameters by change of factor basis, then projectivization removes one more. This gives dimension at most $l(a+b-l)-n-1$. Rank one is empty. For a fixed relation, containing its two supports costs $l(a-x)+l(b-y)$ conditions on the two subspaces. Subtraction proves (1), as $l(x+y-l)\le xy$. $\square$

**Refinement.** With $h=\dim\operatorname{im}\mu$, one may replace $n$ in (1) for $l\ge2$ by
$$
 \min\{h,\ n+\lceil(l-2)/2\rceil\}.
 \tag{2}
$$
To prove this take an irreducible component of independent factor lists of codimension $c=n+e$. By the finite-fiber argument its projection to the first $l-1$ pairs has codimension at most $e$. At least $l-1-e$ of these pairs vary jointly generally. Indeed if a projection is not dominant, drop a factor from a minimal dependent subcollection. Its general fiber over all remaining factors has dimension at most the dimension of that factor minus one, so the codimension drops at least one. Repeat. If $e\ge l-2$ there is nothing to prove.

At a general smooth point the derivative of the sum vanishes on the component tangent space, so has rank at most $c$. The tangent image of one general pair has dimension $n$ by generic smoothness and finiteness on simple tensors. Each further independent general pair increases the span by at least one until it fills the image of $\mu$, because the family of tangent images spans that image by radial differentiation. Thus $n+e\ge\min(h,n+l-2-e)$. This gives (2). The dimension subtraction is valid componentwise since the connected basis-change and scaling groups preserve components.

**Corollary 2.** Let $L$ be a transitive space of $a$ by $b$ matrices. For $0\le k<\min(a,b)$ with
$$
 (a-k)(b-k)\le a+b-1
$$
a general translate meets rank $k$ transversely. This numerical guarantee is best possible over all transitive spaces. The assertion also holds if (1) with the refinement (2) gives a strictly positive codimension at every possible relation rank for $x=a-k,y=b-k$.

Indeed use the bilinear restriction map to $L^*$ as $\mu$, with algebraic duals or conjugated identifications where needed. Choose a rank-$k$ matrix with general left and right kernels. The tangent quotient is the space of matrices on those kernels by Schur complementation, and the projection of $L$ onto it is onto by Theorem 1. Thus projection of the smooth rank stratum to the quotient by $L$ is submersive there. Dominance and constructibility give the assertion. At dimension $a+b-1$, realized by rectangular Hankel spaces by polynomial multiplication, larger determinantal codimension makes the projection nondominant by dimension. These are statements about general translates. Special ones can require a separate argument.

For a holomorphic germ $F$ through zero with transitive differential image this gives a corresponding perturbation test. In the square case a general constant first variation $uC$ yields corank $r$ near zero for $r^2\le2d-1$, using parameters of size $O(|u|)$. Indeed on parameters $uz$ divide by $u$ and use the transverse match of $C+dF_0(z)$. The match persists even for $o(|u|)$ continuous errors uniformly on the scaled compact controls, by restricting to a complementary normal slice and using degree. The same holds at a deeper stratum on its two kernels. This reaches the dimension threshold for generic first variations regardless of the gap between the singular codimension and normal derivative. The sensitivity to exceptional variations is essential to this argument.

## 3. The exact first-order cone

Write $P$ for orthogonal projection to $L=\operatorname{ran}J$, and $Q$ for projection to $W=L^\perp$. All norms below may use Hilbert–Schmidt coordinates. Define
$$
 \mathcal D_k(W)=\operatorname{cone}
 \{\,|Qv\rangle\langle Qv|:\operatorname{rank}v\le k\,\}.
$$
This cone need not be assumed closed. The tangent cone used here is the closure of the cone of feasible differences.

**Lemma 3 (exact cross terms).** Suppose matrices of rank at most $a$ span $L$, $k\ge a+1$. For any linear block $C:L\to W$ and any $\beta>0$ one can form a positive sum of rank-at-most-$k$ projectors with off-diagonal block exactly $C$, lower block $\beta I_W$, and upper block norm at most $K(\beta+\|C\|+\|C\|^2/\beta)$ for a fixed $K$.

**Proof.** Choose a basis $A_i$ of $L$ of the stated ranks. Let $e_j$ be the orthonormal product basis and write $C=\sum_{ij}c_{ji}|Qe_j\rangle\langle A_i|$, with coefficients linear in $C$. For **any** $\beta>0$ use the vectors
$$
 \sqrt{\beta/b}\ e_j+\sqrt{b/\beta}\ \overline{c_{ji}}A_i,
 \qquad b=\dim L,
 \tag{3}
$$
for every pair of indices, including zero coefficients. The pure $e_j$ contributions sum to $\beta I$ on the ambient space, so have no off-diagonal block. The resulting lower block is exactly $\beta I_W$, the off-diagonal block is exactly $C$, and the upper block has norm at most
$$
 K\big(\beta+\|C\|+\|C\|^2/\beta\big).
$$
Every vector has rank at most $a+1$. $\square$

**Theorem 4.** Assume $J$ is interior to $\mathcal C_k(L)$ in $\operatorname{Herm}(L)$, and $L$ is spanned by matrices of rank at most $k-1$. Then
$$
 \operatorname{Tan}_{J}\mathcal C_k(M_d)
 =\{H=H^*: QHQ\in\overline{\mathcal D_k(W)}\}.
 \tag{4}
$$
Moreover the following are equivalent whenever $W\ne0$.

(i) The tangent cone is the full positive-semidefinite tangent cone at $J$.

(ii) Projection of the complex rank-at-most-$k$ variety onto $W$ is dominant.

(iii) For **every** $H$ with $QHQ$ positive definite on $W$, every Hermitian path $J+uH+o(u)$ belongs to $\mathcal C_k(M_d)$ for all sufficiently small positive $u$.

**Proof.** Compression gives necessity in (4). If the lower block is an actual projected sum, lift it by a fixed rank-capped sum, multiply by $u$, and match the remaining cross block of size $O(u)$ by (3) with $\beta=u^{3/2}$. The only lower error is $o(u)$ and the upper corrections are $o(1)$. Supply the required upper block exactly from the interior on $L$. Approximation gives (4).

Dominance gives a Euclidean dense set of lifts by constructibility, hence all pure lower projectors belong to the closure. Conversely, a proper algebraic image closure misses some unit direction. Its normalized projectors have a strict overlap gap against that direction by compactness. Their convex hull then misses that projector and some positive definite weights as well. This proves (i) equivalent to (ii).

Under dominance let $T=QHQ>0$. Fix $\beta_0>0$ with $T-\beta_0 I_W>0$. A finite collection of projected rank-capped projectors generates a cone surrounding $T-\beta_0 I_W$ in its interior. Indeed approximate the vertices of a small surrounding simplex by finite positive sums. Use fixed lifts to realize the actual lower block minus $u\beta_0 I_W$, at cost $O(u)$ in all blocks by convex interpolation. Apply (3) with $\beta=u\beta_0$ to make the remaining cross terms exact at upper cost $O(u)$. The upper remainder tends to $J$ and is therefore available on $L$. This proves (iii), and (iii) implies (i) by closure. $\square$

If $J$ has Schmidt number at most $a$ and $k\ge2a$, the hypotheses hold automatically. Indeed the vectors of a rank-$a$ capped ensemble span $L$. A functional supporting the rank-$k$ cone at $J$ vanishes on each ensemble member and is nonnegative on their pairwise complex spans. Polarization kills all its entries. This proves interiority by separation.

**Corollary 5 (sharp deficit for nonsingular first-order noise).** For every transitive $L$ in square dimension $d\ge4$, (iii) holds at any seed of Schmidt number at most $\lfloor(d-r_0)/2\rfloor$ with cap $k=d-r_0$. On every such plane of dimension $2d-1$, the cap is sharp on a nonempty open set of directions. These statements use no PPT assumption on the perturbation. They apply to actual PPT paths when the seed has strict partial transpose.

Indeed apply Corollary 2. At cap $k-1$ the projected image is nondominant by dimension, so the missing-projector argument gives an open set of strictly positive lower blocks excluded at every positive scale. For example, the disk moment seed of [section 2 of the fixed-support paper](ppt-fixed-support.md) has dimension $2d-1$ and strict partial transpose. These paths may thus have positive definite partial transpose and full rank. If $W=0$ only the interior assertion is required.

## 4. A quantitative region for nearly singular noise

For $W\ne0$ assume the hypotheses of Theorem 4 and dominance. Write $D$ for the degree of the projective determinantal variety of rank at most $k$ in $M_d$ ($1\le k<d$). For a nearby weight $Y$ put
$$
 T=QYQ>0,\quad \delta=\operatorname{Tr}T,\quad
 \gamma=\lambda_{\min}(T)/\delta,\quad C=QYP .
$$
**Theorem 6.** A sufficient condition, together with $PYP\to J$, for eventual membership in the rank-capped cone is
$$
 \delta\,\gamma^{-(D+1)}\longrightarrow0,\qquad
 \|C\|^2/\lambda_{\min}(T)\longrightarrow0 .
 \tag{5}
$$
In fact sufficiently small fixed upper bounds on both quantities and on $\|PYP-J\|$ suffice, depending on the seed. The exponent is a coarse degree bound.

**Proof.** We first give a lifting estimate. Take a linear slice of the rank variety of affine dimension $\dim W$ on which the projection is generically finite and dominant. Such a slice exists by cutting through a nonzero submersion point with a linear space transverse to the fiber, retaining the radial direction whose projection is nonzero. Take the irreducible component through that point. Its degree is at most $D$ by successive hyperplane sections. For each ambient coordinate consider the closure of the image under projection to $W$ and that coordinate jointly. This is a homogeneous hypersurface of degree at most $D$ by the degree bound for linear projection (or by slicing the image with general complementary linear equations and counting inverse images). Its equation has positive degree in the final coordinate. The leading coefficient is a nonzero homogeneous polynomial in $w\in W$ of degree at most $D$.

There is also a nonzero homogeneous polynomial whose nonvanishing ensures existence of a lift on the chosen component, by constructibility and invariance under scaling. Choose a unit $v\in W$ avoiding all these zero sets. For every $\|w\|\le1$ and $0<\sigma\le1$ one may choose a phase $\zeta$ so that **both** $w\pm\sigma\zeta v$ admit lifts of norm at most $K\sigma^{-D}$. Indeed substitute $w+zv$ in each polynomial. Its highest coefficient is its value at $v$. Choose the two opposite points on the radius-$\sigma$ circle a distance at least $c\sigma$ from all the finitely many roots, possible by deleting short arcs with $c$ fixed by the total degree. The coordinate leading coefficients are then bounded below by constants times $\sigma^D$. The other coefficients are bounded on the fixed ball. The elementary univariate root bound proves the claim. Only the coordinate equations enter the exponent.

Let $N=\dim W$ and $\lambda=\lambda_{\min}(T)$. Reserve $\beta I_W$ with $\beta=\lambda/4$. Set $\sigma^2=\gamma/(4N)$. Decompose
$$
 (T-\beta I_W)/\delta-N\sigma^2|v\rangle\langle v|
 =\sum_{j=1}^N|w_j\rangle\langle w_j|
$$
by the spectral theorem. The left side is positive, and $\|w_j\|\le1$. Average the two lifted projectors at $w_j\pm\sigma\zeta_j v$ for each $j$ and multiply by $\delta$. The lower block is exactly $T-\beta I_W$, the upper trace is at most $K_1\delta\gamma^{-D}$, and the cross norm is at most $K_2\delta\gamma^{-D/2}$ by Cauchy–Schwarz. Apply (3) with the reserved $\beta$ and the residual cross block. The quadratic upper cost is bounded by a constant times
$$
 \frac{\|C\|^2}{\lambda}+\delta\gamma^{-(D+1)} .
$$
The remaining upper cost is small as well. Conclude by the interior hypothesis. $\square$

Thus any sequence violating that cap while approaching the seed must, up to subsequences, either have $\lambda_{\min}(T)\le K\delta^{1+1/(D+1)}$ or $\|C\|^2\ge c\lambda_{\min}(T)$, including singular lower blocks in the first case. This is a necessary restriction on a counterexample, with no claim of dimension-independent constants.

## 5. Rotations with no lower noise reserve

We use a local fact also proved by the correction argument in [the positive ensembles paper, section 3](ppt-positive-ensembles.md).

**Lemma 7.** If a weight on $L$ is interior in $\operatorname{Herm}(L)$ to the cone generated by projectors at transverse rank-$k$ points of $L$, it has a neighborhood in the **entire positive cone** with Schmidt number at most $k$. It suffices for the interior argument to work with the closure of this convex cone.

**Proof.** A finite simplex surrounding the weight can be chosen with vertices finite sums of the projectors by approximation. Continue the finitely many transverse points under nearby plane changes by the implicit function theorem. This leaves a uniform ball inside the corresponding cones after identifying the planes by near-identity unitaries. Choose also finitely many transverse vectors spanning $L$, together with their negatives and multiples by $\pm i$. Their convex hull surrounds zero in the real vector space. For any nearby plane $L'$ and any sufficiently small ambient $V$, adjust these vectors slightly to $B\in L'$ so that $V+B$ still has rank $k$, again by transversality. Take convex weights of mean zero and scale from a small sphere. For each $V$ this yields a finite random correction of mean zero and norm at most $K\|V\|$.

A positive perturbation equals a rank-$\dim L$ graph part $G$ tending to the initial weight, on a plane $L'$ tending to $L$, plus a positive remainder $\sum_j |V_j\rangle\langle V_j|$ of trace tending to zero by Schur complement in $L\oplus L^\perp$. Replace each remainder term by the mean projector on $V_j+B_j$ and subtract $\sum_j\mathbb E|B_j\rangle\langle B_j|$ from $G$. The cross terms vanish, and the subtraction costs at most $K^2\sum_j\|V_j\|^2$ in trace. Hence the adjusted $G$ lies in the ball. $\square$

**Theorem 8.** Let $L$ be transitive and $J$ interior on $L$ to $\mathcal C_a(L)$. Put $k=d-r\ge a$ and assume
$$
 r^2\le 2(d-a)-1 .
$$
For a Zariski open dense set of complex linear maps $F:L\to L^\perp$ the following holds. If $L(u)$ is the graph of $uF+o(u)$, then every weight on $L(u)$ tending to $J$ has Schmidt number at most $k$ for all sufficiently small $u>0$. Each such weight has its own full relative positive neighborhood with that cap. No uniform radius as $u\to0$ is asserted.

**Proof.** Choose finitely many rank-at-most-$a$ vectors whose projectors positively surround $J$. Fix one such nonzero matrix $A$ of rank $b$. In coordinates splitting its invertible block let $\pi$ denote the projection to the complementary $(d-b)$ by $(d-b)$ block. The image $\pi L$ is transitive by restriction to the kernels. The values $\pi FA$ modulo $\pi L$ range over the entire quotient as $F$ varies. Thus Corollary 2 gives, simultaneously for the finite list, a transverse rank-$(d-b-r)$ point of $\pi FA+\pi L$.

Use matrices on the moving graph above $A+uB$ for $B\in L$. Their Schur complement divided by $u$ converges in $C^1$ on bounded controls to $\pi FA+\pi B$. Transversality supplies nearby rank-$k$ vectors in $L(u)$ tending to $A$ and transverse there. Indeed restrict the controls to a normal slice at the limiting match and apply persistence of a regular zero. The projectors still surround the transported weight. Apply Lemma 7 at each nonzero parameter. $\square$

At every transitive separable seed one may take $a=2$ by pairwise polarization, giving $\lfloor\sqrt{2d-5}\rfloor$ when $d\ge4$. For a Hankel moment seed obtained from a positive measure containing an open disk in its support one may take $a=1$. A supporting functional vanishing in the integral must vanish on every curve vector projector on the disk. Those span all Hermitian forms on the moment plane by independence of the mixed monomials $z^i\bar z^j$ with $0\le i,j\le2d-2$. Thus the cap is $d-r_1$. For noncritical $2d-2$ this equals the general-plane minimum support rank $d-\lfloor\sqrt{2d-2}\rfloor$. Consequently the number is exact for a general straight rotation there. Indeed the locus of planes meeting a smaller rank is proper algebraic, so a general straight graph through the seed avoids it for all sufficiently small nonzero parameters.

This gives a specific restriction on extending the earlier finite-section lower bound. At a fixed disk moment weight a first derivative outside a proper algebraic set cannot give a larger Schmidt number by rotating the support alone. This leaves exceptional derivatives, moving weights approaching the boundary and different ranks of perturbation.

## 6. An unconditional neighborhood for general lists

**Theorem 9.** Let $2d-1\le m\le d^2$, $r\ge1$, $r^2\le m-3$, $k=d-r\ge 2a$, $a\ge1$. For a general list $A_1,\ldots,A_m$ of rank-$a$ matrices every sum
$$
 J=\sum_i c_i |A_i\rangle\langle A_i|,\qquad c_i>0,
$$
has a relative neighborhood in the full positive cone of Schmidt number at most $k$. This is an assertion for **all perturbations** at each such seed. In particular with $m=2d-1$ and $a=1$ it gives the cap $d-r_2$.

We need a fact about independent variation of scalar coefficients.

**Lemma 10.** Let $p\ge r$ and $N\ge\max(r^2+1,p+r)$. For general rank-one matrices $B_j$ in $M_p$, the family $\sum_j z_j B_j$ meets rank $p-r$ transversely at a point with all $z_j\ne0$. The same holds if each matrix is general of any prescribed positive rank at most $p$.

**Proof.** Start with $r$ by $N$ matrices $U,V$ whose paired column products span $M_r$ and sum to zero. Use the $r^2$ matrix units and the negative all-ones matrix, splitting the final term into positive fractions if more slots are needed. Then $UV^T=0$ and both row spaces have dimension $r$. Under the bilinear dot product the two spaces
$$
 (\operatorname{row} V)^\perp/\operatorname{row} U,\qquad
 (\operatorname{row} U)^\perp/\operatorname{row} V
$$
are perfectly paired of dimension $N-2r\ge p-r$. Choose $p-r$ dual rows on each side and lift them above $U,V$ respectively, forming $p$ by $N$ matrices $X,Y$. Then $XY^T=\operatorname{diag}(I_{p-r},0_r)$, and the coefficient derivatives on the missing block are the spanning products we started with. This is the desired match at all coefficients one.

The conclusion persists on a Euclidean neighborhood of these matrices by the implicit function theorem. Every higher prescribed positive rank stratum meets that neighborhood by approximation. Existence with transversality and nonzero coefficients is constructible by elimination, so on each irreducible product of the prescribed strata it contains a nonempty Zariski open set. $\square$

**Proof of Theorem 9.** The list is independent generically since rank-$a$ matrices span. Use each pair $i\ne j$ and each $\zeta\in\{1,-1,i,-i\}$, where the imaginary unit is meant in the last two entries. The point $A_i+\zeta A_j$ has rank $2a$ generically. Split off that block. On its two kernels the remaining $N=m-2$ columns are general matrices of rank $\min(a,p)$ for $p=d-2a$, by independent rank factorizations. Now $N\ge r^2+1$ and $N\ge p+r$ since $r\le d-2a$ and $m\ge2d-1$. Lemma 10 applies simultaneously for all pairs and phases.

As in Theorem 8, take the Schur complement at the pair plus $u$ times a scalar combination of the remaining columns and divide by $u$. At zero the limiting family is precisely the one in Lemma 10. Thus the pair is a limit of transverse rank-$k$ points in the **same** plane. The same holds for each single member, using $p=d-a$, $N=m-1$ and $r\le d-2a$. A functional nonnegative on transverse projectors and zero on $J$ now vanishes on every single member. The four phases of each pair kill all cross terms. Hence the functional is zero and Lemma 7 applies. $\square$

The true minimum rank for a general $m$-plane is $d-\lfloor\sqrt{m-1}\rfloor$ by projective dimension. When the two floors for $m-1$ and $m-3$ agree, the cap in Theorem 9 is optimal in every neighborhood among positive operators, by freely perturbing the columns. This last perturbation need not be PPT at a seed with singular partial transpose. The generic rank-one list must not be confused with a generic plane or with the special moment list. In particular a rank-one list of length $m<d^2$ cannot itself have strictly positive partial transpose.

## 7. Crossing on smooth sections of positive dimension

**Theorem 11.** Take $d=2n^2+1$ with $n\ge2$, $t=2n$, $k=d-t$, $m_0=2d-1$. For every $m_0\le m\le d^2$ there is a nonempty Euclidean open set of $m$-planes $L$ on each of which two positive weights with identity marginals and strictly positive partial transposes have Schmidt numbers $k$ and $k+1$. These numbers persist in neighborhoods relative to **all** positive operators, including changes of support. The channels can retain universal EB composition with PPT partners in either order as in [the fixed-support paper](ppt-fixed-support.md).

The planes can have the usual general linear section geometry. In particular when $1\le e=m-m_0\le2t$, the projective rank-at-most-$k$ section is smooth and irreducible of dimension $e$, all its points have rank $k$, and their projectors span $\operatorname{Herm}(L)$. The common minimum support rank remains $k$. At larger $m$ the minimum can drop, but the rank-$k$ stratum still has the expected dimension $e$. At $m=d^2$ the two channels are full rank.

**Proof.** Use the balanced crossing of [the fixed-support paper, Theorem 2 and section 3.5](ppt-fixed-support.md). We record which features of that construction are needed. At dimension $m_0$ the two weights lie on a common plane $L_0$ transverse to every rank stratum. The lower weight is interior to $\mathcal C_k(L_0)$, and the higher weight is interior to $\mathcal C_{k+1}(L_0)$ by the local Schur-complement curves through every rank-$k$ generator. The latter curves approximate every rank-$k$ point by rank-$(k+1)$ points there. Consequently both interiors can use the exact transverse strata at their respective caps by approximation. The joint marginal map on $\operatorname{Herm}(L_0)$ is onto the equal-trace target, since the balanced crossing can be chosen arbitrarily near the regular balanced point of that proof. The open composition condition holds there too. No generic length conclusion is needed.

Lemma 7 promotes both interiors to full positive neighborhoods, with equality of Schmidt numbers by closedness of the next smaller cones. Take any extension $L\supset L_0$ of dimension $m$. Add to both weights the same small positive multiple of the projector onto $L\ominus L_0$ and subtract from both the same small Hermitian correction supported on $L_0$, using a right inverse for its two marginals to cancel precisely the added marginals. Both results are positive definite on $L$, their marginals are unchanged and they remain in the two neighborhoods. Marginal surjectivity persists on $L$ and all nearby planes. Transfer the weights to those planes by near-identity unitaries and again correct the marginal errors by small Hermitian adjustments on the plane. Positivity on the plane is open. Hence the assertion holds on a Euclidean open set, which meets the general linear section conditions by Bertini and generic transversality.

For $m\le(t+1)^2$ a general plane misses rank below $k$. The section in the positive-dimensional range is therefore smooth, integral and nondegenerate as in the proof of Theorem 9. Its projectors span by complexification. $\square$

This passes from isolated allowable rays to arbitrarily many continuous parameters, even to full support. It preserves the earlier one-rank separation. It does not add another rank to the lower bound in a new dimension. In particular the obstruction on the larger plane is inherited from a face with a smaller range.

## 8. An exact composition margin with arbitrary positive intermediates

For a positive linear map $F$ on finite matrix algebras define
$$
 \alpha(F)=\min_{\|x\|=\|y\|=1} y^*F(xx^*)y .
$$
Equivalently $F(X)\ge\alpha(F)\operatorname{Tr}(X)I$ for positive $X$. This constant agrees with that of the trace adjoint. For a CP map it is positive precisely when its Choi range is transitive. Write $\|F\|_2$ for the Frobenius norm of its matrix acting on Hilbert–Schmidt coordinates, equal by rearrangement to the Hilbert–Schmidt norm of $J(F)=\sum E_{ij}\otimes F(E_{ij})$. On operators we use $\|\cdot\|_2$ for Hilbert–Schmidt norm. A map is EB if its Choi operator is separable, with arbitrary positive scaling.

**Theorem 12.** Let $F,G$ be positive maps of compatible endpoint sizes, with at least one EB. Allow **every positive linear map** $T$ from the output of $F$ to the input of $G$, normalized by $\operatorname{Tr}T(I)=1$. The largest uniform radius of a closed Hilbert–Schmidt ball centered at $J(GTF)$ and contained in the separable cone, in the full Hermitian space, is exactly
$$
 \boxed{\alpha(F)\alpha(G)}.
$$
In particular if arbitrary Hermiticity-preserving perturbations $\Delta F,\Delta G$ obey
$$
 \|\Delta G\|_2\|F\|_2+
 \|G\|_2\|\Delta F\|_2+
 \|\Delta G\|_2\|\Delta F\|_2
 <\alpha(F)\alpha(G),
 \tag{6}
$$
then $(G+\Delta G)T(F+\Delta F)$ is interior EB for **all** nonzero positive intermediates, without normalization. Either perturbed endpoint may be entangled when CP. The radius formula concerns perturbations of the composite Choi operator. Inequality (6) is a sufficient bound on endpoint perturbations.

**Proof.** For completeness we derive the bipartite separable ball of [Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0204159) in the normalization used here. A Hermitian block-positive operator $W$ satisfies $\|W\|_2\le\operatorname{Tr}W$. For a uniform unit vector $x$ in the first space its compression $W[x]$ is positive, hence $\operatorname{Tr}(W[x]^2)\le(\operatorname{Tr}W[x])^2$. Integrate and use the second moment $(I+\mathrm{swap})/(a(a+1))$ of unit projectors in dimension $a$. This gives
$$
 \|\operatorname{Tr}_1 W\|_2^2+\|W\|_2^2
 \le(\operatorname{Tr}W)^2+\|\operatorname{Tr}_2 W\|_2^2 .
$$
Exchanging the spaces and adding proves the claim. Thus by separability duality the closed radius-one ball about the unnormalized identity is separable. Also $\|T\|_2\le1$ since positivity is equivalent to block positivity of its Choi operator.

Suppose $F$ is EB and write $J(F)=\sum_i A_i\otimes B_i$ with both factors positive. In the order defined by the separable cone,
$$
 \begin{aligned}
 J(GTF)&=\sum_i A_i\otimes G(T(B_i))\\
 &\succeq_{\rm sep}\alpha(G)\sum_i A_i\operatorname{Tr}(T(B_i))\otimes I\\
 &=\alpha(G)\,[F^*(T^*(I))]^T\otimes I\\
 &\succeq_{\rm sep}\alpha(G)\alpha(F)\,I\otimes I .
 \end{aligned}
$$
Indeed $\operatorname{Tr}T^*(I)=1$. If only $G$ is EB apply the argument to the adjoint chain, whose Choi operator is obtained by swap and conjugation. This establishes the radius lower bound.

For equality choose unit $y,z$ minimizing the smallest eigenvalues of $F^*(yy^*)$ and $G(zz^*)$, respectively. Take $T(X)=(y^*Xy)zz^*$. This is already a normalized one-Kraus CP map. The composite Choi operator is the tensor product of $F^*(yy^*)$ transposed and $G(zz^*)$. Its least eigenvalue is exactly the claimed radius. Subtracting any larger multiple of the corresponding unit eigenprojector destroys positivity. Finally submultiplicativity of the Frobenius norm and $\|T\|_2\le1$ give (6). $\square$

Thus two transitive EB seeds have neighborhoods for which arbitrary positive intervening operations, including arbitrary finite strings of compatible positive maps, cannot preserve entanglement through both endpoints. More generally the other endpoint may be any fixed positivity-improving positive map. Conversely if either $\alpha$ vanishes the one-Kraus test precludes uniform interiority. This last assertion is about interiority, not failure of separability.

For quantum channels the result gives a length-two conclusion even with intervening filters for sufficiently close endpoints. At a transitive separable moment seed these neighborhoods contain PPT channels of Schmidt number at least $d-\lfloor\sqrt{2d-2}\rfloor$ by the rotating support construction and continuous bistochastic filtering at a balanced seed. The strict partial transpose makes the latter possible by the filter derivative in [the fixed-support paper](ppt-fixed-support.md). The result is local. It does not give a length-two assertion for arbitrary PPT maps.

## 9. A sharp global restriction on separating witnesses

The projection argument has a consequence with no seed, perturbation or general-position hypothesis. Write $Z(R)$ for the projective product vectors in a complex space $R\subset M_d$, with empty dimension $-1$. A Hermitian operator $W$ is $k$-block positive if its quadratic form is nonnegative on vectors of matrix rank at most $k$.

**Theorem 13.** For $1\le k<d$, $r=d-k$, every $k$-block positive $W$ which is not positive semidefinite satisfies
$$
 \boxed{\dim Z(\operatorname{ran}W)\ \ge\
        \max(-1,\,2d-1-r^2).}
 \tag{7}
$$
The bound is sharp for this whole witness class, including the transition to an empty product locus. No sharpness assertion is made for the smaller class detecting PPT entanglement.

**Proof.** Take $L=\ker W$ and $z=\dim Z(L^\perp)$. For the map $\mu$ to $L^*$ the simple-tensor zero locus has this same dimension, up to the conjugation identifying duals. We claim that a general pair of $r$-planes has injective restricted map whenever
$$
 r^2\le 2d-2-z .
 \tag{8}
$$
In the proof of (1), freezing all but one pair now leaves at most $z+2$ parameters in the remaining pair, even for a prescribed nonzero value. Indeed on the projective Segre the inverse image of the line spanned by that value is linear-section data. Intersecting it with one additional hyperplane gives the zero locus. Hence it has dimension at most $z+1$. Fixing the nonzero value fixes the scale of the simple tensor, leaving only the reciprocal factor scaling. For zero output the two original factors have two scalar parameters above the projective zero locus. This proves the claim by the very same dimension subtraction with $n$ replaced by $2d-2-z$.

Under (8) the projection of rank-at-most-$k$ matrices to $\operatorname{ran}W$ is dense by the submersion proof of Corollary 2. The quadratic form of $W$ depends only on that projection, so would be nonnegative everywhere. Negating (8) proves (7).

For sharpness let $R$ be a general plane of dimension $d^2-r^2+1$. Its product locus has precisely the dimension on the right of (7) by general linear section. The projected rank-at-most-$k$ variety is nondominant by dimension. Choose a unit $w\in R$ outside its closed cone of limiting directions. The supremum of the squared overlaps of $w$ with unit directions in that cone is strictly below one. Thus $P_R-c|w\rangle\langle w|$ is $k$-block positive for some $c>1$. Its range is $R$ and it has one negative eigenvalue. $\square$

In particular, a witness seeking to detect Schmidt number above $d-o(\sqrt d)$ must carry a product locus of dimension $2d-o(d)$ in its range. For $k=d-1$ the range must be the whole space.

**Corollary 14.** In Theorems 4 and 6 the required dominance holds for every seed satisfying $r^2\le 2d-2-\dim Z(\ker J)$. If $J$ is PPT, it suffices that
$$
 r^2+\dim\ker J^\Gamma\le2d-1 .
$$
Indeed partial conjugation identifies the two projective product-zero sets by equality of product expectations and positivity. It preserves their real dimensions as a smooth real diffeomorphism of the ambient product, hence their complex dimensions. The second zero set has dimension at most $\dim\ker J^\Gamma-1$.

For $k\ge2$, let $J$ be any separable weight pairing to zero against an indefinite $k$-block positive $W$. Every product vector in a decomposition of $J$ is killed by $W$, since the plane it spans with any other product vector has ranks at most two and the form is nonnegative there. Thus $\operatorname{ran}W\subseteq\ker J$. It follows that
$$
 \dim\ker J^\Gamma\ \ge\ \max(0,2d-r^2).
$$
This locates the possible separable contacts of those witnesses. A general PPT state detected by a witness need not itself be such a contact.

## 10. What remains

The universal first-order problem is governed by a **projection** of the determinantal variety, and Theorem 1 attains its dimension threshold for all transitive supports. A uniform neighborhood at a singular seed also sees directions on the exceptional locus of that projection and may need correction norms that diverge as the direction changes. Fixed-support positive decompositions raise a further issue even when low-rank vectors span. Theorem 11 realizes this failure on smooth positive-dimensional sections.

Neither $S(d)-B(d)=O(1)$ nor $S(d)-B(d)=o(\sqrt d)$ follows, with $S$ the maximum PPT Schmidt number and $B$ the maximum minimum support rank. The general upper bound on worst-case composition length is unchanged. The new unrestricted quantifiers apply to transitive spaces with general affine target, to all first-order paths with strict kernel block under the seed hypotheses, and to all positive intermediates under the endpoint hypotheses. [Finite checks](ppt-moving-cones-checks.py) test the algebra and parameter ranges. They do not certify the existence, openness or degree arguments. No formal verification or literature priority claim is made.
