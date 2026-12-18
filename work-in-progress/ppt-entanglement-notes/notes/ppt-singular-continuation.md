---
title: "Singular Rank Strata and PPT Composition"
subtitle: "An independent audit and quantitative extensions"
author: "Jason Gray"
date: "14 December 2026"
---

*Assisted by OpenAI Astra.*

## Abstract and status

We determine the largest minimum rank of a PPT support to within one integer and exactly for positive definite partial transpose. Bistochastic channels attaining the latter maximum can have entanglement-breaking index two. We audit the singular analytic matching argument and its normal-derivative dependency, improve two of their quantitative estimates, and construct a sharp obstruction to a proposed way of comparing them. For every $p\ge5$, a transitive space $L\subset M_{3p}(\mathbb C)$ has a smooth underlying exact-corank-$p$ component of codimension $p^2$ whose normal derivative has dimension only $2p-1$ at general points. The transverse determinantal scheme has multiplicity $2^{(p-1)^2}$, with all hidden equations quadratic. Thus transitivity and generic smoothness of the underlying component cannot identify the two quantities. The construction itself has robust affine corank $p$; it does not disprove a universal growing corank or Schmidt-number deficit.

The robust density estimate improves from $\lfloor m^3/(1024d^5)\rfloor-z$ to $\lfloor m^3/(128d^5)\rfloor-z$. A refinement retaining whole leading-row spaces strengthens the exceptional-kernel codimension inequality. These improvements preserve the existing exponents.

The composition target needs a separate correction. The external qubit-reference theorem of Turturean and Bao already gives entanglement breaking after $2d-2$ arbitrary, possibly unnormalized PPT maps. Combining that theorem with any square Schmidt-number bound $R$ yields the hybrid bound
$$
 N(d)\le\min_{k\ge0}\{2^k+2R^{\circ k}(d)-3\}.
$$
A hypothetical deficit $R(d)\le d-c\sqrt d$ would consequently give
$$
 N(d)\le 2d-c\sqrt d\log_2d
             +O_c\bigl(\sqrt d+(\log d)^2\bigr).
$$
This is a conditional improvement on an already linear bound. No universal growing PPT Schmidt-number deficit, square-root deficit, or sublinear composition bound is proved here.

## 1. Scope, notation, and provenance

The repository audit is pinned to `Jason1649/Math` commit `3c81a841eaa341412e90bc6e9f9328133dc4b328`. The work was performed on 14 December 2026 in the America/New_York time zone. The commit timestamp is 15 December in UTC. The principal inputs are `analytic-matching.md`, `moving-supports.md`, and the operational-physics README. The spectral and small-dimensional chain through `ppt-uniform.md`, `ppt-maximal.md`, `ppt-five-dimensional.md`, `ppt-cutoff.md`, `ppt-angle.md`, and `ppt-six.md` was also read and checked in the respects stated below. This is not an audit of every manuscript in the directory.

All matrix spaces are complex. A subspace $L\subset M_d$ is **transitive** if $Lx=\mathbb C^d$ for every nonzero input $x$. Equivalently, its bilinear evaluation map kills no nonzero simple tensor. A matrix family robustly attains corank $r$ if some compact set of controls forces corank at least $r$ under every sufficiently small uniform continuous perturbation depending on those controls. This is stronger than finding a single algebraic solution.

At a matrix $A\in L$ of exact corank $p$, let
$$
 \rho_A:L\longrightarrow
 \operatorname{Hom}(\ker A,\mathbb C^d/\operatorname{im}A)
$$
be the normal restriction. Write $h=\dim\rho_A(L)$ and $c$ for the codimension of an underlying rank component at a general point of that component. The derivative only gives $h\le c$. The difference $c-h$ need not vanish, even generically. The first main construction makes that difference as large as possible under transitivity.

A positive operator is PPT when its partial transpose is positive. Its Schmidt number is the least maximal Schmidt rank in a positive pure-state decomposition. For a CP map, this equals the least maximal rank of its Kraus matrices. A map is entanglement breaking, abbreviated EB, precisely when that number is at most one. No trace normalization is imposed on states or maps in the arguments below.

The new statements in this note are deductions proved here. No claim of exhaustive literature priority or Lean certification is made. Classical dimension theory, local degree, the Segre bound, and the qubit-reference iteration are identified as inputs rather than renamed as discoveries.

## 1.1. A square-root law for the minimum rank of PPT supports

Write $b(J)$ for the smallest Schmidt rank of any nonzero vector in the range of a nonzero positive operator $J$. It is the minimum rank of a nonzero matrix in the associated Kraus span. Every nonzero Kraus operator in every representation has at least that rank. Thus $b(J)\le\operatorname{SN}(J)$. Define $B(d)$ as the maximum of $b(J)$ over PPT operators in square dimension $d$.

**Theorem A.** For $d\ge2$,
$$
 d+1-\lceil\sqrt{2d-1}\rceil\le B(d)
 \le d+2-\lceil\sqrt{2d+3}\rceil .
$$
The bounds differ by at most one. With the additional requirement $J^\Gamma>0$, the maximum equals the lower endpoint. Even bistochastic PPT channels of entanglement-breaking index exactly two attain that endpoint for $d\ge4$. In particular
$$
 B(d)=d-\sqrt{2d}+O(1).
$$

**Upper bound.** Let $L$ be the matrix support, $m=\dim L$, $s=b(J)$ and $t=d-s$. For $s\ge2$ the projective determinantal variety of matrices of rank at most $s-1$ has codimension $(t+1)^2$. Disjointness from $\mathbb P(L)$ forces $m\le(t+1)^2$. This inequality also holds trivially at $s=1$.

If the kernel contains no product vector then $m\ge2d-1$ by projective dimension on the Segre variety. Strict positivity of the partial transpose implies this condition by conjugating the input of a product vector. We get $t\ge\lceil\sqrt{2d-1}\rceil-1$ in this case.

Otherwise use an independent Kraus list $K_1,\ldots,K_m$. A product zero is a pair of nonzero columns $x,y$ with $y^*Lx=0$. If either local support is deficient, first restrict to the actual input and output spaces of dimensions $a,b\le d$ so both local supports are full. This preserves $m,s$ and PPT. If the restricted space now has no product zero, write $u=a-s,v=b-s$. Then
$$
 (u+1)(v+1)\ge m\ge a+b-1,\qquad uv\ge2s-2.
$$
Here and below the rectangular determinantal estimate is proved by the same projective argument. For $s\ge2$ this implies $(t+1)^2\ge2s$. For $s=1$ the asserted global bound is immediate.

In the remaining case take a product zero on these full local supports. Let $H_x$ be the span of coefficient vectors $(\overline{z^*K_i x})_i$ as $z$ varies, and $H^y$ the span of $(\overline{y^*K_i w})_i$ as $w$ varies. These are nonzero. They are orthogonal by PPT. Indeed the partial transpose kills the partially conjugated product zero, so
$$
 \sum_i (y^*K_i w)\overline{(z^*K_i x)}=0
$$
for every $w,z$. Applying this identity to every $y'$ annihilating $Lx$ shows that every coefficient in $H_x$ gives a matrix with image in $Lx$. The dual statement places all rows for $H^y$ in $y^*L$. This is the product-zero calculation in the repository's PPT support manuscript. Independence of the Kraus list now implies
$$
 m\ge\dim H_x+\dim H^y
 =\dim Lx+\dim y^*L\ge2s.
$$
Together with $(t+1)^2\ge m$ this gives $(t+2)^2\ge2d+3$. The earlier product-free square case also implies this bound for $d\ge2$. This proves the upper estimate.

One can strengthen the integer test in the product-zero case. If $A=\dim Lx$, the image of $H_x$ is an $A$-dimensional subspace of $A$ by $a$ matrices with minimum rank $s$. Therefore $A\le(A-s+1)(a-s+1)$. For $s>1$ this forces $a>s$ and $A\ge s-1+\lceil(s-1)/(a-s)\rceil$. Apply the dual estimate too. Consequently every square example with $s>1$ and $t>0$ satisfies
$$
 (t+1)^2\ge\min\{2d-1,\ 2s-2+2\lceil(s-1)/t\rceil\}.
$$
For the product-free restricted case use $t^2\ge2s-2$ and $2\lceil(s-1)/t\rceil\le t+1$.

**Lower bound and rectangular version.** For local dimensions $a,b\ge2$ let $m=a+b-1$. The largest possible minimum rank among states with $J^\Gamma>0$ equals
$$
 s_* = \max\{s\le\min(a,b):(a-s+1)(b-s+1)\ge m\}.
$$
The upper estimate was just proved. To attain it, let $f_n(z)$ have entries $\sqrt{\binom{n-1}{i}}z^i$ for $0\le i<n$. Take the average of the normalized product projectors of $f_a(z)\otimes f_b(z)$ under any full-support probability measure on the complex plane. Its rank is exactly $m$ by grouping monomials according to total degree. Its partial transpose is positive definite since the monomials $\bar z^i z^j$ are linearly independent as functions on the plane. Denote this separable seed by $J_0$.

Factor $J_0=XX^*$ with $m$ independent columns. Perturb the columns by an arbitrarily small amount to a generic list $X'$. The support of $X'X'^*$ is a general $m$-plane, hence avoids nonzero matrices of rank below $s_*$ by the projective dimension inequality. The strict partial-transpose inequality persists by continuity. This rotates the whole support at fixed rank. It avoids the extra dimension consumed by adjoining a single direction to an unchanged seed. The normalized state can be chosen arbitrarily close to the original separable state. This proves attainment.

In square dimension the resulting Schmidt-number lower bound improves the numerical bound of Johnston and Lovitz [J--L] by one whenever $2d-1$ is a square, including $d=5,13,25$. For example the bound in dimension thirteen rises from eight to nine. In rectangles $n$ by $3n-5$ it gives at least $n-1$ for $n\ge3$, since $2(2n-3)=4n-6$. These comparisons are with that particular formula. They make no assertion of priority over all other constructions.

**Two compositions suffice throughout an open neighborhood.** Choose the measure $\mathrm d^2z/[\pi(1+|z|^2)^2]$ and set $a=b=d$. Both marginals of the seed are $I/d$. Angular integration removes off-diagonal entries and the substitution $u=|z|^2/(1+|z|^2)$ gives each diagonal entry $\binom{d-1}{i}\int_0^1u^i(1-u)^{d-1-i}\,du=1/d$.

Small perturbations can be returned to these marginals by invertible local filters close to the identity. For clarity, let $D=A\otimes I+I\otimes B$ for traceless Hermitian $A,B$. Send $(A,B)$ to the traceless parts of the two marginals of $e^D J e^D$. At $(0,0,J_0)$ the derivative in the filter variables, paired against $(A,B)$, is $2\operatorname{Tr}(J_0D^2)$. Vanishing would imply $D(f_d(z)\otimes f_d(z))=0$ for every $z$. Each $f_d(z)$ would then be an eigenvector of both $A$ and $B$. Continuity on the connected plane makes the eigenvalues constant, and these vectors span, so tracelessness gives $A=B=0$. The derivative is invertible. The implicit function theorem and trace normalization give the asserted local filters. They preserve all matrix ranks of vectors and strict partial-transpose positivity.

Let $\Phi_0$ have Choi matrix $dJ_0$. The Choi matrix of $\Phi_0^2$ is interior to the separable cone. Indeed it is an integral of the product projectors indexed by two independent parameters $z,w$, weighted up to normalization by $|\langle\overline{f_d(w)}, f_d(z)\rangle|^2$ for normalized vectors. This weight is positive on a dense open set. A block-positive supporting functional vanishing on the integral must therefore vanish on all the product projectors by continuity. The individual projectors span the Hermitian space by independence of $\bar z^i z^j$, hence their tensor products span the joint Hermitian space. The functional is zero. This proves interiority by separation.

Continuity of composition gives a single neighborhood of $\Phi_0$ in which **every pair** composes to an EB map. The filtered perturbed channels lie there and have $b(J)=s_*>1$ for $d\ge4$. Their individual indices are therefore exactly two. In fact for each fixed such $d$ they can be chosen arbitrarily close to $\Phi_0$. The minimum-rank inequality is open for fixed Choi rank by compactness of the projectivized bad locus. The index conclusion only needs nonseparability and the interior property for the square. This completes Theorem A.

This separates two operational tests. One can force almost full Schmidt rank on every branch of every Kraus realization of a channel while two uses already destroy all entanglement with every reference. No lower bound on the required length diverging with this minimum rank alone can hold. The upper estimate for $B(d)$ controls the best possible obstruction from avoiding low ranks altogether. A positive decomposition of an arbitrary PPT state still needs additional information.

## 2. What survives the independent audit

Theorem 1 of `analytic-matching.md` survives the audit. For a holomorphic germ $F:(\mathbb C^m,0)\to(M_{n,p},0)$ whose zero fiber has codimension $c$, putting $a=np-c$ gives robust nullity at least
$$
 \left\lfloor\frac{p}{a+1}\right\rfloor.
$$
The necessary codimension is that of the underlying analytic zero set. A general $c$-plane makes the zero fiber isolated, and the resulting map is finite onto its image. A control along a line not contained in that image preserves isolatedness. Once a whole target strip lies in the image, an irreducible component maps finitely onto it with positive complex degree. That degree persists under continuous perturbations. This verifies the point at which singular and nonreduced intersections are allowed.

The flag lemma and the exact-rank-stratum corollary use the same finite-map argument and pass the audit. Theorem 5 also passes, subject to the robust normal estimate that it cites. Its incidence argument must select a component through the base point after considering all relevant components; this is what the manuscript does. From $s<qj$, $j\le p$, and $c\ge qp$ one obtains $s<c$. A general affine $c$-plane then cuts the selected component in dimension $c-s$, with the higher-corank boundary of smaller dimension. The finite Schur-complement map preserves that dimension. Compactness of the kernel Grassmannians and closedness of the rank bound justify the tangent-cone limit.

The kernel differentiation, quotient reduction, and relative Euler-class proof in `moving-supports.md` were checked independently. No defect was found. The stronger Euler-class criterion already present in that manuscript was not fully used in its numerical constant. Section 4 below exploits it.

For the square PPT bound, the coefficient-space separation, the first two mixed-trace identities, the positive-inertia inequality, the cancellation between opposite spectral half-planes, and the dimension-five mod-two obstruction were checked. The analytic reductions in the cutoff, angular, and shifted-circle arguments were read, and their rational implementations were checked against the stated inequalities. No defect was identified in this pass. These findings support the existing $\operatorname{SN}\le d-1$ proof chain; they do not amount to a new machine formalization of it.

The existing scripts reproduce the advertised certificates. The cutoff calculation covers dimensions 9 through 47 in 963 terminal cells, with maximum bisection depth 12. The angular calculation uses 85 cells in dimension 7 and 39 in dimension 8, for 124 altogether. The dimension-six calculation uses six unbalanced cells and 90 balanced cells, for 96 altogether; its maximum balanced depth is 11. These are exact rational certificates for scalar inequalities. They do not by themselves prove the analytic or geometric reductions that feed those inequalities.

## 3. Sharp generic separation of codimension and derivative rank

**Theorem 3.1.** For every integer $p\ge5$ there is a transitive complex linear space $L\subset M_{3p}$ of dimension $5p^2$ and an irreducible component $C$ of its corank-at-least-$p$ locus such that, on a nonempty open subset of $C$,
$$
 \operatorname{codim}_L C=p^2,
 \qquad \dim\rho_A(L)=2p-1.
 \tag{3.1}
$$
The underlying component is smooth there. Its generic transverse multiplicity is
$$
 2^{(p-1)^2}.
 \tag{3.2}
$$
After eliminating independent linear equations, all remaining equations are quadratic. Every translate of this same $L$ robustly attains corank at least $p$.

**Proof.** Set $q=2p$ and let $\mathcal H_p$ be the full $p$ by $p$ Hankel space, of dimension $h=2p-1$. It is transitive. Indeed, for nonzero vectors $x,y$, the coefficients of the functional $H\mapsto y^{\mathsf T}Hx$ are the coefficients of the product of the two nonzero univariate polynomials with coefficient vectors $x,y$. Their product cannot vanish identically.

In the space
$$
 \mathcal P=M_{q,p}\oplus M_{p,q},\qquad \dim\mathcal P=2pq,
$$
consider the homogeneous algebraic set
$$
 S=\{(U,V):VU\in\mathcal H_p\}.
$$
Its codimension is exactly
$$
 n=p^2-h=(p-1)^2.
 \tag{3.3}
$$
To prove this, stratify by $k=\operatorname{rank}U$. The space of rank-$k$ matrices $U$ has dimension $k(q+p-k)$. For a fixed such $U$, the map $V\mapsto VU$ has kernel dimension $p(q-k)$; the preimage of $\mathcal H_p$ has dimension at most $p(q-k)+h$. Hence
$$
 \dim S_k\le pq+kq-k^2+h
       =2pq-p^2+h-(p-k)^2.
 \tag{3.4}
$$
At $k=p$ equality holds, since $V\mapsto VU$ is surjective onto $M_p$. This proves (3.3).

Choose a general $n$-dimensional linear subspace $E\subset\mathcal P$. Three nonempty Zariski open conditions can be imposed simultaneously:
$$
 E\cap S=\{0\},\qquad
 U(E)b=\mathbb C^q\ (b\ne0),\qquad
 V(E)a=\mathbb C^p\ (a\ne0).
 \tag{3.5}
$$
For the first, the projectivization of $S$ has codimension $n$, while $\mathbb P(E)$ has dimension $n-1$, so a general linear section misses it. For the second, each pair of nonzero test vectors determines a nonzero linear functional on $\mathcal P$ through its $U$ coordinate. The condition that it vanish identically on $E$ has codimension $n$ in the Grassmannian of possible $E$. The projective pairs have dimension $p+q-2$, so their union is proper when $n\ge p+q-1$. The same reasoning applies to the $V$ coordinate. The required inequality is $(p-1)^2\ge3p-1$, valid for $p\ge5$. Irreducibility of the Grassmannian lets the three open conditions be combined.

Write $(U(z),V(z))$ for the inclusion of $E$, with $z\in\mathbb C^n$, and define
$$
 L=\left\{
 \begin{pmatrix}B&U(z)\\V(z)&H\end{pmatrix}:
 B\in M_q,\ z\in E,\ H\in\mathcal H_p
 \right\}.
 \tag{3.6}
$$
Its dimension is $q^2+n+h=5p^2$. To check transitivity, consider an input $(a,b)$. If $a\ne0$, use $V(E)a=\mathbb C^p$ to prescribe the bottom output with $H=0$, then use $B$ to prescribe the top output despite the coupled $U(z)b$ term. If $a=0$ and $b\ne0$, use $U(E)b=\mathbb C^q$ for the top output and transitivity of $\mathcal H_p$ for the bottom output. Thus every nonzero input has arbitrary output.

Near $A=\operatorname{diag}(I_q,0)$, the Schur complement of $B$ is
$$
 F(B,z,H)=H-V(z)B^{-1}U(z).
 \tag{3.7}
$$
At $B=I_q$, its zero set is exactly $z=H=0$, by (3.5). This remains true for $B$ in a neighborhood of $I_q$. To see this, pass to the quotient by $\mathcal H_p$ and consider the homogeneous quadratic map
$$
 Q_B(z)=V(z)B^{-1}U(z)\bmod\mathcal H_p.
$$
At $B=I_q$ its norm has a strictly positive minimum on the unit sphere of $E$. Continuity preserves that lower bound nearby, and homogeneity excludes every nonzero zero. The good $B$ in fact form a nonempty Zariski open subset of $\operatorname{GL}_q$: the bad set is the proper projection of a closed incidence with projective $[z]$.

It follows that the underlying corank-at-least-$p$ locus is locally just
$$
 C=\{\operatorname{diag}(B,0):B\in M_q\}.
$$
This linear subspace is an irreducible component of the global locus, since any larger component containing it would contradict the local equality near $A$. Its codimension is $n+h=p^2$. At each good $B$, the differential of (3.7) at $(B,0,0)$ is simply $\dot H$. Its image has dimension $h=2p-1$. This proves (3.1).

For multiplicity, fix one good $B$ and split the target $M_p$ into $\mathcal H_p$ and a quotient. The $h$ coordinates along $\mathcal H_p$ solve for $H$ linearly. The remaining equations are $n$ homogeneous quadrics in $n$ variables with common zero only at the origin. Their ideal has height $n$ in the Cohen--Macaulay polynomial ring, so these quadrics form a regular sequence. The Hilbert series of the quotient is
$$
 \frac{(1-t^2)^n}{(1-t)^n}=(1+t)^n.
$$
Its length is $2^n$, proving (3.2).

Finally, the transverse slice has dimension $p^2$, and $F$ has an isolated zero there with positive complex local degree $2^n$. A small continuous perturbation still has a zero. The corresponding original matrix still has corank at least $p$. Scaling the compact set of controls transfers this local robust intersection to every translate of $L$. Equivalently, apply the analytic matching theorem with $a=0$. $\square$

The theorem is sharp in both quantities: $p^2$ equations bound the local codimension above, and a transitive subspace of $M_p$ has dimension at least $2p-1$ by the Segre dimension bound. It rules out generic reducedness and every dimension-independent comparison $c\le C h$ based only on transitivity. It also rules out blaming the entire discrepancy on arbitrarily high first nonzero orders: quadratic equations suffice.

It is essential to retain the last sentence of the theorem. This space has robust corank $d/3$, so it does not satisfy failed matching at any threshold at most $p$. It demonstrates how much more the singular degree argument can see than a normal derivative. Any bridge that resolves the unrestricted problem must use global failure of matching, not merely transitivity or smoothness of the reduced component. In the conventional terminology, transitive symbolic matrices are 1-generic; results for maximal minors must not be transferred without proof to these deeper minors. Guerrieri and Swanson explicitly distinguish these regimes [G--S].

### 3.2. The maximal gap occurs on sparse PPT supports

There is a version with $p\ge5$, $q=p^2-3p+2$, $d=p+q=(p-1)^2+1$ and $\dim L=3d-3$. It can simultaneously have $J^\Gamma>0$ for a positive operator $J$ of range $L$, and minimum nonzero matrix rank at least $p-\lceil\sqrt{2p-1}\rceil+1$. Thus the maximal gap persists for PPT supports with no directions of any fixed bounded rank as $p$ increases. Here $p=1+\sqrt{d-1}$.

Replace the free top block by a transitive $(2q-1)$-plane $T$ containing an invertible $B_0$, and the bottom block by a transitive $(2p-1)$-plane $H$. Keep $n=(p-1)^2=q+p-1$. For fixed $B_0,H$, the dimension computation for $V B_0^{-1}U\in H$ goes through since $kq-k^2$ is maximized at $p$ for $0\le k\le p$ and $q\ge2p$. The avoidance and transitivity conditions on $E$ are still generic. We may require $\operatorname{rank} U(z)\ge p-1$ for every nonzero $z$, since the excluded cone has codimension $2(q-p+2)\ge n$. Choose $T,H$ generically so their minimum ranks are at least $l-\lceil\sqrt{2l-1}\rceil+1$ in their respective sizes $l=q,p$. This bounds rank when $z=0$, and the rectangular block handles $z\ne0$. The same Schur proof gives $c=p^2$, $h=2p-1$ and the same multiplicity along the component with $B\in T$. The dimension is $2q-1+p^2=3d-3$.

To realize these choices by a PPT operator, initially take for $T,H$ the two square moment-curve supports of Theorem A with their positive operators. The top support contains an invertible matrix, for example the weighted anti-diagonal. For the two off-diagonal rectangles take the corresponding rectangular moment-curve operators, each of rank $n$. Choose independent column factorizations $(U_i)$ and $(V_i)$ of these two operators and couple the columns as $Z_i=(U_i,V_i)$ in the off-diagonal blocks. Add $\epsilon\sum_i |Z_i\rangle\langle Z_i|$ to the two diagonal-block operators embedded in the full tensor product.

After partial transposition the two rectangular diagonal contributions are positive definite on their respective rectangular sectors, scaled by $\epsilon$. The cross terms between the two off-diagonal blocks move entirely to the pair of square sectors, where the two original partial transposes are already positive definite. Small positive $\epsilon$ thus gives strict positivity on the entire space. With this $\epsilon$ fixed, perturb the columns of the square factors first, retaining a nearby invertible $B_0$ in the top support. Then perturb the coupled columns to impose all the generic conditions on $E$ above. Strict positivity persists. The original operator is positive by construction and has exactly the indicated range. Invertible local normalization can also make it a channel, since transitivity gives a faithful input marginal and invertible local transformations preserve the rank geometry.

## 4. An eightfold improvement of the density constant

We first extract the strongest sufficient criterion already contained in the relative Euler-class argument of `moving-supports.md`. For a general input $p$-plane, let $b_p$ denote the dimension of its one-sided obstruction support, let $\delta_p=b_{p+1}-b_p$, and let $e_p$ be the kernel dimension of the auxiliary map used there. Robust nullity $r$ follows whenever
$$
 p-e_p\ge r(1+\delta_p).
 \tag{4.1}
$$
The top Chern class is, in the roots $t_i$ of the dual tautological bundle,
$$
 2^{r\delta_p}\left(\prod_i t_i\right)^{e_p+\delta_p}
       \left(\prod_{i<j}(t_i+t_j)\right)^{2\delta_p}.
$$
The last product before its power is the staircase Schur class. The square of that staircase contains the rectangle of width $r-1$ with coefficient one. Schur positivity therefore supplies a nonzero rectangle of width $e_p+r\delta_p$ whenever (4.1) holds. The relative Euler class on the compact control ball then forces a zero under small continuous perturbations. This is the existing proof's Chern-class refinement, not a new topological input.

**Theorem 4.1.** Let $\mu:W\otimes V\to M$, with $\dim W=\dim V=n$, satisfy
$$
 \dim\mu(W\otimes T)\ge\lambda\dim T
       \quad\text{for every }T\subseteq V,
       \qquad 0<\lambda\le n.
 \tag{4.2}
$$
Every translate of the annihilator of $\ker\mu$ robustly attains nullity at least
$$
 \left\lfloor\frac{\lambda^3}{16n^2}\right\rfloor.
 \tag{4.3}
$$

**Proof.** The differentiation estimates already proved in the manuscript are
$$
 b_p\le\frac{pn}{\lambda},\qquad
 e_p\le\frac{p(p+1)n}{\lambda^2}.
 \tag{4.4}
$$
Put $\beta=\lambda/n$, $s=\lambda^2/n$, and $r=\lfloor\beta s/16\rfloor$. There is nothing to prove for $r=0$. Otherwise set
$$
 P=\lfloor s/4\rfloor,\qquad k=\lfloor2/\beta\rfloor.
$$
Here $k\ge2$, $s\ge16$, and $2P\le n/2$, so all plane dimensions used below are valid. The $P$ increments between $b_P$ and $b_{2P}$ sum to at most $2P/\beta$. Some $p$ with $P\le p<2P$ therefore has $\delta_p\le k$.

The function $x-x(x+1)/s$ increases on this interval because $2x+1\le4P-1<s$. Using integrality of $e_p$ gives
$$
 p-e_p\ge P-\left\lfloor\frac{P(P+1)}s\right\rfloor
       \ge P-\left\lfloor\frac{P+1}4\right\rfloor.
 \tag{4.5}
$$
Since $s\ge16r/\beta$,
$$
 P\ge\lfloor4r/\beta\rfloor\ge2kr.
$$
The integer function $j-\lfloor(j+1)/4\rfloor$ is nondecreasing. Also
$$
 \left\lfloor\frac{2kr+1}4\right\rfloor\le r(k-1)
       \quad(k\ge2,r\ge1).
$$
Thus (4.5) implies
$$
 p-e_p\ge2kr-\left\lfloor\frac{2kr+1}4\right\rfloor
       \ge r(k+1)\ge r(1+\delta_p).
$$
Criterion (4.1) proves the claim. $\square$

**Corollary 4.2.** If $C+L\subset M_d$, $m=\dim L$, and $z$ is its largest common zero-square dimension, it robustly attains corank at least
$$
 \left\lfloor\frac{m^3}{128d^5}\right\rfloor-z.
 \tag{4.6}
$$
If a transitive $L$ has a translate avoiding corank $r$, its normal image at every corank-$p$ point satisfies
$$
 h<(128r)^{1/3}p^{5/3}.
 \tag{4.7}
$$

The density reduction uses $\lambda=m/(2d)$, a square quotient of dimension at most $d$, and loss at most $z$. Substitution in (4.3) proves (4.6). Applying it to the transitive normal image, followed by the existing Schur-complement lifting, proves (4.7). Consequently the hypothesis in the analytic excess theorem improves to
$$
 \lfloor p^{1/3}\rfloor\ge1024r
 \quad\Longrightarrow\quad
 c\le p^2-\frac18p^{4/3}.
 \tag{4.8}
$$
The previous sufficient threshold was $8192r$. The exponent $4/3$ is unchanged.

When actual support ranks are available, one should use the stronger exact profile certificate
$$
 \max_{1\le p<n}
 \left\lfloor\frac{p-e_p}{1+b_{p+1}-b_p}\right\rfloor
 \tag{4.9}
$$
rather than discard that information for a uniform constant. The local positive-neighborhood conclusion of the original manuscript likewise permits replacing its denominator 1024 by 128, with every original seed hypothesis retained. None of these changes supplies a global PPT-cone bound.

## 5. A stronger exceptional-kernel estimate

Let $\mu:W\otimes V\to M$ kill no nonzero simple tensor, with $\dim W=\dim V=p$. Let $\mathcal E_{j,h}$ be the locus of pairs of $j$-planes $(X,Y)$ for which $\dim\mu(X\otimes Y)\le h$, where $1\le j\le p$ and $0\le h\le j^2$ is an integer. Define
$$
 \Gamma(p,j,h)=
 \begin{cases}
 j^2-h+\left\lceil(j^2-h)/j\right\rceil(p-h-1),&h\le p-1,\\
 \max\{0,j(p+j-1)-(j+1)h\},&h\ge p-1.
 \end{cases}
 \tag{5.1}
$$
The formulas agree where both apply.

**Theorem 5.1.** The codimension of $\mathcal E_{j,h}$ in the product of Grassmannians is at least $\Gamma(p,j,h)$.

**Proof.** Fix $Y$ and a general smooth point $X$ of an irreducible fiber component. Put $J=\mu(X\otimes Y)$, $h'=\dim J$, and $S=\ker(\mu|_{X\otimes Y})$. Choose a basis of $X$ and filter $S$ by its first nonzero row. Let $Y_i\subseteq Y$ be the corresponding leading-row spaces and let $s_i=\dim Y_i$. Then
$$
 0\le s_i\le j,\qquad \sum_i s_i=j^2-h'.
$$
Differentiating the relation bundle along a tangent vector $T:X\to W/X$ produces block triangular equations. For each nonzero leading-row space, its diagonal block is
$$
 W/X\longrightarrow\operatorname{Hom}(Y_i,M/J),
 \qquad w\longmapsto[y\mapsto\mu(w,y)\bmod J].
$$
Let $K_i$ be its kernel before passing to $W/X$. It contains $X$. The Segre dimension bound, using absence of simple tensors in $\ker\mu$, gives
$$
 \dim\mu(K_i\otimes Y_i)\ge\dim K_i+s_i-1.
$$
Its image is in $J$, so $\dim K_i\le h'-s_i+1$. The diagonal block has rank at least $\max(0,p-h'-1+s_i)$. Triangularity therefore yields
$$
 \operatorname{codim}\ge
 \sum_{i:s_i>0}\max(0,p-h'-1+s_i).
 \tag{5.2}
$$
When $h'\le p-1$, at least $\lceil(j^2-h')/j\rceil$ leading rows are nonzero, which gives the first expression in (5.1). When $h'\ge p-1$, include all $j$ rows and use that the sum of positive parts is at least the positive part of the sum. This gives the second expression. Both pieces are nonincreasing in $h'$ and agree at the transition, so $h'\le h$ permits replacement by $h$. The bound holds in every fiber over $Y$, proving the theorem. $\square$

For $h<p$, the simpler consequence
$$
 \operatorname{codim}\mathcal E_{j,h}
 \ge\left(j-\frac hj\right)(p+j-h-1)
 \tag{5.3}
$$
improves the old $(j-h/j)(p-h)$ lower bound by at least $(j-h/j)(j-1)$. The new estimate can remain nonzero slightly beyond $h=p$. In the singular-stratum inequality one may replace its old Grassmannian term by $\Gamma(p,j,h)$, using an integer upper bound on the actual normal rank. This strengthens the exact inequality. The present proof still balances terms of orders $qp$ and $p^2/q^2$, so it does not alone change the $p^{4/3}$ exponent.

## 6. The corrected composition theorem and a hybrid improvement

The qubit-reference theorem of Turturean and Bao [T--B] says that applying any PPT map to any PPT operator with a two-dimensional reference produces a separable operator; the system dimensions can be unequal. Their block proof was read and checked. Its core uses the two Schur-complement bounds on a qubit PPT matrix, an SVD of the normalized off-diagonal block, and positive equal-diagonal blocks. The argument explicitly handles singular blocks. Lee [L], section VII and references 19--20, also records the dimension-independent qubit-reference property.

It follows by the usual local-projection lifting inequality that every pair of compatible PPT maps satisfies
$$
 \operatorname{SN}\bigl((\operatorname{id}\otimes\Phi_2\Phi_1)(X)\bigr)
 \le\max\{\operatorname{SN}(X)-1,1\}
 \tag{6.1}
$$
for every positive input. For a pure input of Schmidt rank $s$, work on its $s$-dimensional reference support. A two-dimensional compression of the output is separable; lifting that decomposition costs at most $s-2$ in Schmidt rank. Sum over a positive decomposition of a mixed input. This proves (6.1).

Thus an arbitrary chain from $M_{d_0}$ to $M_{d_L}$ is EB once its length is at least $2(\min\{d_0,d_L\}-1)$, when the minimum is at least two. The input endpoint follows directly from (6.1). For the output endpoint reverse the chain and take Hilbert--Schmidt adjoints, which preserve PPT and Kraus ranks. Intermediate dimensions need not be bounded in this endpoint assertion. A one-dimensional endpoint makes a CP map EB immediately.

In particular the known unconditional bound for systems of size at most $d$ is
$$
 N(d)\le2d-2.
 \tag{6.2}
$$
If $R(d)$ is a valid square PPT Schmidt-number bound, one map followed by $R(d)-1$ pairs gives $N(d)\le2R(d)-1$. With the repository's $R(d)=d-1$, this is $2d-3$ for $d\ge3$, with the sharper small cases $N(2)=1$ and $N(3)\le2$. The bound (6.2) is independent of the repository's square theorem.

There is a better conditional use of a growing square deficit than applying that estimate only once.

**Lemma 6.1 (sandwich).** Let $A,B$ be CP maps of Schmidt number at most $s$, and let $\Theta$ be a compatible PPT map. If every square PPT operator of size $s$ has Schmidt number at most $R(s)$, then
$$
 \operatorname{SN}(B\Theta A)\le R(s).
 \tag{6.3}
$$

**Proof.** Decompose the outside maps into Kraus matrices of rank at most $s$. Factor each through $\mathbb C^s$. For each pair of outside Kraus terms, the middle map becomes a PPT map $M_s\to M_s$, because CP maps applied before and after a PPT map preserve the PPT property. The bound $R(s)$ applies to that square compression. The remaining outside filters cannot increase Kraus rank. Summing the resulting CP terms proves the claim. $\square$

**Theorem 6.2 (hybrid bound).** Let $1\le R(n)\le n$ be an integer upper bound for every square PPT Schmidt number, with $R(1)=1$. Define
$$
 s_0=d,\qquad s_{k+1}=R(s_k).
$$
For arbitrary compatible PPT maps with dimensions at most $d$,
$$
 N(d)\le\min_{k\ge0}\{2^k+2s_k-3\}.
 \tag{6.4}
$$

**Proof.** Every block of $2^k-1$ maps has Schmidt number at most $s_k$. Inductively split a block of length $2^{k+1}-1$ into two outer blocks of length $2^k-1$ and one central PPT map, then apply Lemma 6.1. The initial block of length zero is an identity map, with rank at most $d$. After such a prefix, append $s_k-1$ pairs and apply (6.1). The total sufficient length is $(2^k-1)+2(s_k-1)$, as claimed. $\square$

Writing $\Delta(n)=n-R(n)$, the saving relative to (6.2) is at least
$$
 \max_{k\ge0}
 \left\{2\sum_{j<k}\Delta(s_j)-(2^k-1)\right\}.
 \tag{6.5}
$$
The difference between successive candidate lengths is exactly $2^k-2\Delta(s_k)$. If $\Delta$ is nondecreasing, these differences are nondecreasing along the iteration, so the first nonnegative difference locates an optimizer, up to a tie.

**Conditional square-root consequence.** Suppose that for fixed $c>0$ and sufficiently large $n$,
$$
 R(n)\le n-c\sqrt n.
 \tag{6.6}
$$
Choose $n_0\ge\max(2,\lceil c^2\rceil)$ beyond which this holds. For every $k$ with $\sqrt d-ck/2\ge\sqrt{n_0}$,
$$
 s_k\le(\sqrt d-ck/2)^2.
$$
As long as the iterates exceed $n_0$, this follows from
$\sqrt{s-c\sqrt s}\le\sqrt s-c/2$. If an iterate falls below $n_0$ earlier, the asserted bound is only easier. Inserting it into (6.4) yields
$$
 N(d)\le2d-2ck\sqrt d+\frac{c^2k^2}{2}+2^k-3.
 \tag{6.7}
$$
For large $d$ take $k=\lfloor\log_2(c\sqrt d)\rfloor$. Then
$$
 N(d)\le2d-c\sqrt d\log_2d
           +O_c\bigl(\sqrt d+(\log d)^2\bigr).
 \tag{6.8}
$$
This is a saving of order $\sqrt d\log d$ relative to the known linear bound. It is not an $O(\sqrt d)$ length theorem. A square-root deficit itself has not been proved in this note.

## 7. Two additional gaps that must stay explicit

The singular-stratum problem is not the only bridge needed for a universal Schmidt-number theorem. A support spanned by low-rank matrices need not admit a positive decomposition into their projectors. This failure persists for PPT states and even for full support.

Here is an exact example. On $\mathbb C^4\otimes\mathbb C^4$, let $F$ be the swap, put
$$
 v=|01\rangle+|23\rangle,\qquad
 J=\frac98 I_{16}+F+|v\rangle\langle v|,
$$
and define
$$
 P_-=(I-F)/2,\qquad
 w=(|01\rangle-|10\rangle+|23\rangle-|32\rangle)/2,
 \qquad W=\frac12P_- -|w\rangle\langle w|.
$$
Both $J$ and $J^\Gamma$ are at least $I_{16}/8$. Indeed $I+F$ is positive, while $F^\Gamma=|\Omega\rangle\langle\Omega|$ and the minimum eigenvalue of $(|v\rangle\langle v|)^\Gamma$ is $-1$. Hence $J$ is strictly PPT with full range.

For every product vector $a\otimes b$, its antisymmetric projection has Schmidt rank at most two. The four Schmidt coefficients of the unit vector $w$ are all $1/2$, so
$$
 |\langle w,P_-(a\otimes b)\rangle|^2
 \le\frac12\|P_-(a\otimes b)\|^2.
$$
Thus $W$ is nonnegative on every product vector. Direct calculation gives
$$
 \operatorname{Tr}(WJ)=-\frac14<0.
 \tag{7.1}
$$
The state is entangled. It has Schmidt number exactly two: $I+F=2P_+$ is separable as an average of the projectors onto $x\otimes x$, the vector $v$ has Schmidt rank two, and the added identity is separable. Its full support is nevertheless spanned by rank-one matrices. This example adapts the symmetric-projector construction in Lee's section V by adding explicit positive white noise; the exact check script supplied with this continuation verifies the matrix identities and positivity with rational arithmetic. The universal block-positivity argument is the proof above, not a finite numerical test.

A second gap concerns rectangles. One cannot apply a square bound at the smaller dimension of every rectangular PPT state. Johnston and Lovitz [J--L] construct PPT states on $\mathbb C^n\otimes\mathbb C^{3n-4}$ with Schmidt number at least $n-1$. Therefore no deficit tending to infinity with the smaller dimension can hold uniformly over those rectangles. In their square construction the lower bound is $d-\lfloor\sqrt{2d-1}\rfloor$. If a universal square-root deficit is true, its exponent would be optimal, and its leading constant could not exceed $\sqrt2$ asymptotically. These lower bounds are externally attributed, not proved by this continuation.

The sandwich lemma respects this distinction by compressing both sides to the same size before invoking $R(s)$. An inference that each pair drops the current Schmidt number by the square deficit at that number would require an additional rectangular theorem and is not justified by the square theorem alone.

## 8. The remaining research problem

The surviving target is a theorem using **global avoidance** to constrain all relevant singular strata at once. A useful statement would force either a sufficiently large transitive normal image or a sufficiently high reduced codimension at some depth, in a form that survives continuous perturbation and scalar constraints. Theorem 3.1 prevents obtaining that statement by imposing generic reducedness or comparing $c$ and $h$ in isolation.

Even a universal robust affine-corank theorem must still be connected to positive decompositions throughout the PPT cone. The existing moving-support argument supplies full positive neighborhoods near specified seeds under stated interior and rank hypotheses. Those are local theorems. Extending their covering or deformation argument to arbitrary PPT states is a separate obligation, illustrated by section 7.

The established gains here are the sharp generic singularity construction, the stronger exceptional-kernel estimate, the factor-eight density improvement and smaller excess threshold, and the corrected hybrid composition theorem. The desired universal growing deficit is still open after this work. The square-root statement and its consequence (6.8) remain conditional. The old exponential composition estimate remains mathematically sufficient but is superseded as a general upper bound by (6.2).

## References and reproducibility

**Repository snapshot.** Jason Gray, operational-physics manuscripts, [pinned directory](https://github.com/Jason1649/Math/tree/3c81a841eaa341412e90bc6e9f9328133dc4b328/research/operational-physics). The primary geometric inputs are the analytic-matching and moving-supports manuscripts in that directory. Their proofs, not their README summaries alone, were examined.

**[T--B].** David Turturean and Ning Bao, *Entanglement Breaking after $2(d-1)$ PPT Maps*, October 2026 manuscript. [Pinned primary source](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/ppt-composition-bound/paper/source/ppt_composition_prl_draft.tex). The algebraic proof was inspected directly; no claim is made to have built its Lean development in this environment.

**[L].** Soojoon Lee, *Every two-ququart PPT state has Schmidt number at most three*, [arXiv:2612.11228v2](https://arxiv.org/html/2612.11228v2). Section VII records the arbitrary-dimension qubit-reference property and its pair iteration. Section V gives the symmetric-projector example underlying the explicit adaptation in section 7.

**[J--L].** Nathaniel Johnston and Benjamin Lovitz, *PPT states of almost maximal Schmidt number*, [arXiv:2609.11849](https://arxiv.org/abs/2609.11849); [author's statement of the bounds](https://njohnston.ca/publications/ppt-states-of-almost-maximal-schmidt-number/). The square and rectangular lower bounds are used only as attributed benchmarks and obstructions.

**[G--S].** Anna Guerrieri and Irena Swanson, *On the ideal of minors of matrices of linear forms*, [primary author-hosted paper](https://www.math.purdue.edu/~iswanso/annahankel.pdf). Its introductory distinction between maximal and nonmaximal minors is consistent with, but is not a substitute for, the proof in section 3.

**Exact checks.** The three original scripts are unchanged and retain their original scope. The added `ppt-continuation-checks.py` verifies the explicit full-support PPT witness by rational LDL factorization and exact trace identities. The conditional composition routine in that file computes (6.4) from a supplied integer bound; it cannot establish that the supplied bound is true. No new Lean theorem, no exhaustive literature-priority search, and no independent audit of the long-composition constructions are claimed.
