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

The geometric arguments are reproduced in Appendices A and B from Jason Gray’s *Matching through singular analytic equations* and *Interpolation by differentiating the one-sided support*. The audit of the spectral and small-dimensional arguments in Section 2 concerns the accompanying PPT notes only.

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

Theorem 1 of Appendix A survives the audit. For a holomorphic germ $F:(\mathbb C^m,0)\to(M_{n,p},0)$ whose zero fiber has codimension $c$, putting $a=np-c$ gives robust nullity at least
$$
 \left\lfloor\frac{p}{a+1}\right\rfloor.
$$
The necessary codimension is that of the underlying analytic zero set. A general $c$-plane makes the zero fiber isolated, and the resulting map is finite onto its image. A control along a line not contained in that image preserves isolatedness. Once a whole target strip lies in the image, an irreducible component maps finitely onto it with positive complex degree. That degree persists under continuous perturbations. This verifies the point at which singular and nonreduced intersections are allowed.

The flag lemma and the exact-rank-stratum corollary use the same finite-map argument and pass the audit. Theorem 5 of Appendix A also passes, subject to the robust normal estimate in Appendix B, Corollary 7. Its incidence argument must select a component through the base point after considering all relevant components; this is what the manuscript does. From $s<qj$, $j\le p$, and $c\ge qp$ one obtains $s<c$. A general affine $c$-plane then cuts the selected component in dimension $c-s$, with the higher-corank boundary of smaller dimension. The finite Schur-complement map preserves that dimension. Compactness of the kernel Grassmannians and closedness of the rank bound justify the tangent-cone limit.

The kernel differentiation, quotient reduction, and relative Euler-class proof in Appendix B were checked independently. No defect was found. The stronger Euler-class criterion already present in that manuscript was not fully used in its numerical constant. Section 4 below exploits it.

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

We first extract the strongest sufficient criterion already contained in the relative Euler-class argument of Appendix B.5. For a general input $p$-plane, let $b_p$ denote the dimension of its one-sided obstruction support, let $\delta_p=b_{p+1}-b_p$, and let $e_p$ be the kernel dimension of the auxiliary map used there. Robust nullity $r$ follows whenever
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

The density reduction in Appendix B.4 uses $\lambda=m/(2d)$, a square quotient of dimension at most $d$, and loss at most $z$. Substitution in (4.3) proves (4.6). Applying it to the transitive normal image, followed by the Schur-complement lifting in Appendix B.5, proves (4.7). In the proof of Appendix A, Theorem 5, we can now replace $1024r$ in the bound for $h$ by $128r$. Indeed $j\ge q\ge1024r$ implies $(128r)^{1/3}j^{5/3}\le j^2/2$, as required for the last case split. Hence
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
rather than discard that information for a uniform constant. The local positive-neighborhood conclusion of Appendix B.6 likewise permits replacing its denominator 1024 by 128, with every original seed hypothesis retained. None of these changes supplies a global PPT-cone bound.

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

**Geometric inputs.** Appendix A proves the finite-map and excess estimates. Appendix B proves the control, quotient, and robustness estimates used in Section 4. Each appendix has its own statement and equation numbers and retains the earlier constants so that the improvement in Section 4 is explicit.

**[T--B].** David Turturean and Ning Bao, *Entanglement Breaking after $2(d-1)$ PPT Maps*, October 2026 manuscript. [Pinned primary source](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/ppt-composition-bound/paper/source/ppt_composition_prl_draft.tex). The algebraic proof was inspected directly; no claim is made to have built its Lean development in this environment.

**[L].** Soojoon Lee, *Every two-ququart PPT state has Schmidt number at most three*, [arXiv:2612.11228v2](https://arxiv.org/html/2612.11228v2). Section VII records the arbitrary-dimension qubit-reference property and its pair iteration. Section V gives the symmetric-projector example underlying the explicit adaptation in section 7.

**[J--L].** Nathaniel Johnston and Benjamin Lovitz, *PPT states of almost maximal Schmidt number*, [arXiv:2609.11849](https://arxiv.org/abs/2609.11849); [author's statement of the bounds](https://njohnston.ca/publications/ppt-states-of-almost-maximal-schmidt-number/). The square and rectangular lower bounds are used only as attributed benchmarks and obstructions.

**[G--S].** Anna Guerrieri and Irena Swanson, *On the ideal of minors of matrices of linear forms*, [primary author-hosted paper](https://www.math.purdue.edu/~iswanso/annahankel.pdf). Its introductory distinction between maximal and nonmaximal minors is consistent with, but is not a substitute for, the proof in section 3.

**Exact checks.** The three original scripts are unchanged and retain their original scope. The added `ppt-continuation-checks.py` verifies the explicit full-support PPT witness by rational LDL factorization and exact trace identities. The conditional composition routine in that file computes (6.4) from a supplied integer bound; it cannot establish that the supplied bound is true. No new Lean theorem, no exhaustive literature-priority search, and no independent audit of the long-composition constructions are claimed.

## Appendix A. Matching through singular analytic equations

### A.1. Filling one strip at a time

Write $M_{n,p}=\operatorname{Hom}(\mathbb C^p,\mathbb C^n)$. Say that a matrix function near the origin **robustly** achieves nullity $r$ if in every neighborhood of zero there is a compact subset on which every sufficiently small uniform continuous perturbation of the matrix function attains nullity at least $r$.

**Theorem 1.** Suppose $F:(\mathbb C^m,0)\to(M_{n,p},0)$ is a holomorphic germ. Put $c=\operatorname{codim}_0 F^{-1}(0)$, and $a=np-c$. Then $F$ robustly achieves nullity
$$
                         \left\lfloor\frac{p}{a+1}\right\rfloor.       \tag{1}
$$
In fact for any prescribed list of $a+1$ disjoint groups of $r$ input basis vectors, there is a single group on which the entire perturbed function can be made to vanish. The group is chosen before the perturbation.

Here codimension is that of the largest-dimensional component of the analytic zero set at the point. There are $np$ equations, so $a\ge0$. The extra equations counted by $a$ will be supplied as artificial controls, with the key proviso that an entire input group is kept free of these controls.

**Proof.** Restrict the source to a general linear $c$-plane so that the fiber over zero is isolated. Indeed this plane misses the projectivized tangent cone of $F^{-1}(0)$ by the dimension inequality. Write $D_j$ for the linear space of matrices supported on the $j$th group of columns.

Starting with $F_0=F$ on the slice, suppose we have constructed
$$
     F_e(x,t)=F(x)+\sum_{i=1}^e t_i B_i,\qquad
                   B_i\in D_i,
$$
with isolated zero. This is a finite holomorphic germ onto its analytic image $V_e$ of dimension $c+e$. We use here the local finite mapping theorem, or equivalently Weierstrass preparation and proper projection near an isolated fiber.

If $D_{e+1}$ is not contained in $V_e$ as a germ, choose $B_{e+1}\in D_{e+1}$ so that its line is not contained. This is possible, for a defining analytic function nonzero on that group has a first nonzero homogeneous term on it. The line meets $V_e$ only at zero in a neighborhood, by the identity theorem. Hence $F_{e+1}$ still has isolated zero. We do not need the line to avoid the tangent cone.

If $D_{e+1}$ is contained, consider the analytic germ $F_e^{-1}(D_{e+1})$. Some irreducible component $Z$ maps finitely onto $D_{e+1}$, since the finite images of its finitely many components cover this smooth irreducible germ. On $Z$, the projection of $F(x)$ onto the columns in group $e+1$ is exactly this finite surjection. It has an isolated zero of positive local degree. Thus every sufficiently small continuous perturbation of these columns has a zero on a compact part of $Z$ arbitrarily near zero. For clarity, take the inverse image in a proper finite representative of a small closed ball in $D_{e+1}$. The relative fundamental class of this pure complex analytic set over the ball maps to a positive multiple of the class of the ball, as is seen by counting the sheets over a general regular value. Small perturbations are homotopic on that relative class through maps avoiding zero over the boundary. The degree remains positive, forcing a zero. One can also take this degree on a resolution, choosing a regular boundary radius there. Pull the original perturbation back by $(x,t)\mapsto x$ and use the compact projection onto $x$ for the asserted control set.

At $e=a$ the image has full dimension and hence contains the entire last group. Thus one of the tests succeeds. $\square$

The proof gives directly a version with any $a+1$ independent nonzero coordinate spaces in the target, using a fixed direct sum of coordinates. It makes one entire space of coordinates vanish. There is no conclusion concerning which group succeeds.


### A.2. Exact rank strata

Let $L\subset M_d$ be a complex linear space. Write $Z_p=\{A\in L:\operatorname{corank} A\ge p\}$. The following statement concerns every irreducible component, including those on which the rank equations are everywhere nonreduced.

**Corollary 2.** Let $Z$ be a component of $Z_p$, of codimension $c$ in $L$. Suppose its general matrix has corank exactly $p$. Every translate of $L$ robustly achieves corank
$$
                    \left\lfloor\frac{p}{p^2-c+1}\right\rfloor .      \tag{2}
$$

**Proof.** At a general $A\in Z$, on no other component, take the Schur complement of an invertible block of size $d-p$. On $L$ near $A$ this is a holomorphic map to $M_p$, with zero set of local codimension $c$. Its nullity is that of the original matrix. Small uniform perturbations on compact subsets preserve invertibility of the block and perturb the Schur complement by a uniformly small continuous function. Theorem 1 gives the result locally on $L$. To pass to a translate, multiply the compact set by a sufficiently large positive constant so the fixed translation is within the scaled perturbation budget. $\square$

In particular, if a single translate avoids corank $r$, **every** component of every $Z_p$ whose general matrix has exact corank $p$ satisfies
$$
                      c\le p^2-\lfloor p/r\rfloor.                  \tag{3}
$$
For example, for $p\ge 2r$ even a one-dimensional excess is excluded. This strengthens the proper-intersection obstruction at every depth where the right side is below $p^2-1$. It is complementary to the normal image criterion of Appendix B.5, which tests the differential in place of the underlying component.

In the special case of the zero matrix this is a bound for a linear subspace by codimension alone. For a linear space of codimension $a$ there is the stronger elementary bound $d-a$. Indeed the quotient by the space admits a basis lifted by rank-one matrices, yielding matching up to rank at most $a$ by a fixed linear projection. This also survives small continuous perturbations, by topological degree on the linear space. The point of (1) is that no linear parametrization is needed.

### A.3. A test using an entire flag

For $F$ restricted to a finite slice as in Theorem 1, write $V$ for its analytic image at zero. For a linear subspace $D$ of targets set
$$
                   b(D)=\dim D-\dim_0(V\cap D).
$$
It is nondecreasing under inclusion by the dimension theorem. A useful interpretation is the maximum number of auxiliary controls on $D$.

**Lemma 3.** There is a linear space $E\subset D$ of dimension $b(D)$ such that $F(x)+e$ in variables $(x,e)\in\mathbb C^c\times E$ has isolated zero. For any such choice its image contains $D$ as a germ. No larger choice in $D$ has isolated zero.

**Proof.** A general $E$ misses the projectivized tangent cone of $V\cap D$. Larger dimensions force positive-dimensional intersection with the germ. At equality the preimage of $D$ is exactly $F^{-1}(D)\times E$, of dimension $\dim D$ by finiteness and the definition of $b$. Its finite image must contain $D$ as a germ. $\square$

Thus if $D\subset D'$ and $b(D)=b(D')$, controls confined to $D$ already give a finite image containing $D'$. In particular, order the columns in any way. A stretch of $r$ consecutive constant increments of value zero in $b$ for the successive column strips forces robust nullity $r$. Indeed apply the lemma to the strips at the ends, then take the preimage of the $r$ new columns in isolation, exactly as in the proof of Theorem 1.

More generally, suppose $D\subseteq D'$ and $b(D)=b(D')$. Let $R$ be any complement to $D$ in $D'$. On the preimage of $R$ choose a component finite and surjective over it as in Theorem 1. Then the projection to $R$ along $D$ of the original map acts there by positive degree. In particular, if the complement consists of all forms on a specified rectangle and $D$ does not affect that rectangle, continuous perturbations can be made zero on the rectangle. For a rectangle of $u$ rows and $v$ columns this guarantees nullity at least $u+v-n$, by imposing the remaining $n-u$ equations on the $v$-dimensional subspace.


### A.4. Through a deeper stratum

Transitivity now gives a larger excess. Let $L$ be a transitive space of complex $d$ by $d$ matrices, of dimension $m$, so that the image of each nonzero input under $L$ is the full output. For any $A\in L$ of corank $p$, let $W,V$ be its right and left kernels. Let
$$
            \mu:W\otimes V\to L^*,\qquad
                    \mu(x,y)(B)=y^{\mathsf T} Bx .
$$
It kills no nonzero simple tensor. Its image dimension is the rank of the normal derivative of the corank-$p$ equations at $A$.

**Lemma 4.** For any linear map $\mu$ on $W\otimes V$ killing no nonzero simple tensor, with $\dim W=\dim V=p$, let $\mathcal E_{j,h}$ be the locus of pairs $(X,Y)$ of $j$-planes in these spaces for which
$$
                        \dim\mu(X\otimes Y)\le h .
$$
If $h\le j^2$, its codimension in the product of Grassmannians is at least
$$
                          (j-h/j)(p-h)_+ .                           \tag{4}
$$

**Proof.** Take $h<p$ and fix $Y$. At a general point $X$ of any irreducible component of the fiber write $J=\mu(X\otimes Y)$, of dimension $h'\le h$, and $S=\ker(\mu|_{X\otimes Y})$. For a tangent vector $T:X\to W/X$ to this component, and a relation $\sum x_i\otimes y_i\in S$ in a fixed basis $x_1,\ldots,x_j$ of $X$, differentiating gives
$$
                  \sum_i\mu(Tx_i,y_i)=0 \pmod{J}.                  \tag{5}
$$
Indeed the relations extend on an open of constant rank on the component, and changes in their coefficients contribute only to $J$. The lifts of the $Tx_i$ do not matter.

Order the coordinates of $X\otimes Y$ by the first index, and take an echelon basis of $S$. There are at least $(j^2-h')/j$ distinct first indices of pivots. For each such $i$ use one relation with first nonzero row $y_i$. Its equation in (5) has rank at least $p-h'$ in $Tx_i$ alone, since $\mu(\cdot,y_i)$ has rank $p$ before passing to the quotient. The equations are triangular in these variables, giving a total codimension at least $(j-h'/j)(p-h')$. This holds in every fiber over $Y$, proving (4). $\square$

**Theorem 5.** Suppose a translate of $L$ avoids corank $r$. Let $A$ be a point of exact corank $p$ in $L$, and put $c=\operatorname{codim}_{A}Z_p$, $a=p^2-c$. For every $r\le q\le p$ with $c\ge qp$, there is a component of $Z_j$ through $A$, of general corank exactly $j$ and codimension $s$, such that
$$
   q\le j\le p,\qquad s<qj,\qquad
   a\ \ge\ j^2-s+(j-h/j)(p-h)_+,                                    \tag{6}
$$
where
$$
                 h=\min\{s,(1024r)^{1/3}j^{5/3}\}.
$$
In particular for $\lfloor p^{1/3}\rfloor\ge8192r$,
$$
                   c\le p^2-\tfrac18 p^{4/3}.                        \tag{7}
$$

**Proof.** As before use a Schur complement $F$ of size $p$ near $A$. For a $q$-plane $H$ in its input, consider $F(B)|_H=0$. This locus has local codimension **less** than $qp$ at $A$, for every $H$. Otherwise the isolated-zero slice and degree argument of Theorem 1, with no auxiliary controls, would give robust nullity $q$ at $A$, and then on every translate by scaling.

For a general $H$, the part of this locus of exact corank $j$ on a given component of $Z_j$ of codimension $s$ has dimension at most
$$
                    m-s+q(j-q)-q(p-q)=m-s-q(p-j).
$$
Indeed over matrices of that corank the allowed $H$ form a $\operatorname{Gr}(q,j)$. Apply the fiber dimension theorem to this algebraic incidence where the complementary block is invertible, allowing empty general fibers. The neighborhood of $A$ may be taken to avoid the finitely many components not containing $A$, and corank cannot exceed $p$ there. Thus some such component through $A$ has $s<qj$ and general corank $j\ge q$. Call it $Z$. We have $s<c$. Indeed $Z$ cannot have $j=p$, and it meets points of $Z_p$ at $A$. To justify the strict dimension inequality when there are several components, note that the part of the incidence contributing dimension larger than $m-qp$ has dimension at most $m-s$, and $c\ge qp$.

At general $B\in Z$ the restriction of $L$ to the two kernels of $B$ has dimension at most $s$, since the normal differential kills the tangent space of $Z$. It also has dimension at most $(1024r)^{1/3}j^{5/3}$ by Appendix B, Corollary 7. Thus the restriction has dimension at most $h$. This upper bound persists at every exact-corank-$j$ point on $Z$ by closedness of a rank bound on the kernel bundles there.

Slice $L$ by a general affine $c$-plane through $A$, cutting $Z_p$ locally to the isolated point $A$. On this slice $F$ is a finite germ. The intersection with $Z$ has local dimension $c-s$ and the locus of corank greater than $j$ there has strictly smaller dimension. These assertions follow by cutting the tangent cones at $A$ by general hyperplanes, or by proper local linear section. Thus the image germ of the intersection under $F$ has dimension $c-s$. So does its tangent cone at zero.

Every nonzero matrix $D$ in that tangent cone has in its two kernels a pair $(X,Y)\in\mathcal E_{j,h}$ for the original $\mu$ at $A$. Indeed obtain $D$ as a limit of scalar multiples of $F(B)$ with $B$ of exact corank $j$ on the sliced component and $B\to A$. The exact-corank locus is dense, so in taking these limits one can approximate each point to arbitrarily high accuracy before rescaling. Pass to a convergent subsequence of the kernel pairs. In bases splitting off the invertible block of $A$, with off-diagonal blocks of $A$ zero, the kernel lifts from the Schur complement to the whole matrix are graphs tending to the standard inclusions. Hence the restriction of $L$ to the limiting pair has dimension at most $h$, again by closedness.

For each pair of $j$-planes the matrices in $M_p$ annihilating them on the two sides have dimension $(p-j)^2$. By (4) the dimension of the cone is therefore at most
$$
            (p-j)^2+2j(p-j)-(j-h/j)(p-h)_+
                  =p^2-j^2-(j-h/j)(p-h)_+ .
$$
Comparison with $c-s$ proves (6).

Finally take $q=\lfloor p^{1/3}\rfloor$. The case $c<qp$ gives (7) immediately. Otherwise $h\le j^2/2$ by the assumed lower bound on $q$. If $j\ge p/(2q)$ then $j\ge2q$ and
$$
                  a\ge j^2-s\ge j^2/2\ge p^{4/3}/8 .
$$
If $j<p/(2q)$ then $h\le s<qj<p/2$, so the last term of (6) is at least $jp/4\ge p^{4/3}/8$. This proves (7). $\square$

## Appendix B. Interpolation by differentiating the one-sided support

Let $W,V$ be complex vector spaces, $\dim W=d$, and let $L\subset W^*\otimes V^*$ be transitive. Thus
$$
     \mu:W\otimes V\to L^*,\qquad
     \mu(x\otimes y)(A)=A(x,y)
$$
kills no nonzero simple tensor. We ask to match any prescribed form $C$ on $X\times V$ for some $r$-plane $X\subset W$, by an element of $L$. The plane is allowed to depend on $C$. Equivalently $C+L$ should contain a form with right nullity at least $r$, using $W$ for the input space.

The support of all obstructions moves with the test plane. We show that its differential supplies large families of **symmetric and alternating controls** in one smaller problem. No low-rank matrices need be present in $L$ itself. Throughout, general subspaces refer to nonempty Zariski open subsets of the corresponding Grassmannians.

### B.1. A sufficient growth criterion

For $H\subset W$ put
$$
  S_H=\ker(\mu|_{H\otimes V}),\qquad
  Y_H=\{y\in V:\mu(W\otimes y)\subset\mu(H\otimes V)\}.
$$
Use $a_p,b_p$ for the dimensions of $S_H,Y_H$ at a general $p$-plane. Use $c_p=a_p-a_{p-1}$ for $p\ge1$. These are elementary ranks of linear systems. The spaces $Y_H$ increase under inclusion and $b_0=0$.

**Theorem 1.** Suppose $1\le p<d$, $\delta=b_{p+1}-b_p$ and
$$
           (p+1)b_p\le d,\qquad
           p\ge r+ (2r-1)\delta .                                  \tag{1}
$$
Then every $C$ admits a match of dimension at least $r$. In fact the matching plane can always be taken inside any fixed general $p$-plane.

For example it suffices to have arbitrarily large fixed test dimensions $p$ with bounded $b_p$ in a sequence of problems, and $b_p=o(p^2)$ as a bound on this sequence of ranks. Indeed for arbitrarily large indices one must have $\delta/p$ arbitrarily small. More precisely, if an entire sequence with $d\to\infty$ fails the assertion for the same $r$ and all the $b_p$ are bounded separately at fixed $p$, pass to a subsequence making these integers eventually constant for each $p$. Their stabilized values then satisfy
$$
           b_{p+1}-b_p>\frac{p-r}{2r-1}\quad(p\ge r).
$$
This is an obstruction to failure using only a *one-sided* dimension sequence.

**Lemma 2.** At a general $H$ of dimension $p$ the second support $U_H$ of $S_H$ satisfies
$$
           U_H\subset Y_H,\qquad
           c_p\le\dim U_H\le b_p\le c_{p+1}.                       \tag{2}
$$
Here the second support means the span of contractions of all tensors in $S_H$ by elements of $H^*$.

**Proof.** Let $x_1,\ldots,x_p$ be a basis and write $P=\sum_i x_i\otimes y_i\in S_H$. Vary $x_i$ by an arbitrary $a\in W$, leaving the other basis vectors fixed. Over the open locus of constant ranks extend $P$ by a regular section of the kernel bundle. Differentiating $\mu(P)=0$ gives $\mu(a\otimes y_i)\in\mu(H\otimes V)$, as required. Contraction by a general functional on $H$ has image of dimension $c_p$ on $S_H$, since its kernel there is precisely $S_{H'}$ for the corresponding general hyperplane $H'\subset H$. Conversely for general $a$ every $y\in Y_H$ appears as the coefficient of $a$ in a relation on $Z=H+\mathbb C a$, giving $b_p\le c_{p+1}$. $\square$

### B.2. The two families of controls

Fix $H,a,Z$ as above, with all ranks at their generic values. Put $Y=Y_H$, $D=Y_Z/Y$. For $y\in Y$ write
$$
               \mu(a\otimes y)=\sum_i\mu(x_i\otimes u_i).
$$
By Lemma 2 on $Z$, every $u_i$ belongs to $Y_Z$. Their classes modulo $Y$ are independent of the choice by the same lemma on $H$. This defines a linear map
$$
               F:Y\to H\otimes D,\qquad
                         y\mapsto \sum_i x_i\otimes [u_i].
$$

**Lemma 3.** If $(p+1)b_p\le d$, then $F$ is injective for general $a$. In coordinates in a basis of $D$, write $F$ as maps $A_j:Y\to H$ for $1\le j\le\delta$. There exist maps $B_j:Y\to H$ such that
$$
                    A_j P+(B_j P)^{\mathsf T}=0
                           \qquad(P\in S_H).                        \tag{3}
$$
Here we read $P$ as a map $H^*\to Y$ and use tensor transpose. Consequently the image of $L$ on $H\times Y$ contains
$$
 \begin{array}{ll}
       (x,y)\mapsto M(x,(A_j+B_j)y)
           &\text{for all symmetric forms $M$ on $H$},\\
       (x,y)\mapsto M(x,(A_j-B_j)y)
           &\text{for all alternating forms $M$ on $H$}.
 \end{array}                                                         \tag{4}
$$

**Proof.** For a fixed nonzero $y\in Y$, the vectors $a$ satisfying $\mu(a\otimes y)\in\mu(H\otimes Y)$ form a linear space of dimension at most $p b_p$, by transitivity. Varying $[y]$ adds at most $b_p-1$ parameters. This avoids general $a$ under the stated inequality and proves injectivity, including the trivial case $Y=0$.

For $f\in H^*$ vary $H$ by the map $x\mapsto x+t f(x)a$ and denote the differential of $Y_H$ by $\Delta_f:Y\to D$. Its target is in $D$ by monotonicity, since all the new planes lie in $Z$. It depends linearly on $f$. Write its coordinates as $f(B_j y)$, which defines $B_j$. Again extend $P$ by a regular section along the variation, with second factors $y_i(t)$. These belong to the varying $Y_H$, so $[\dot y_i]=\Delta_f y_i$. Differentiating $\mu(P)=0$ gives
$$
           \sum_i\mu(x_i\otimes\dot y_i)=-\mu(a\otimes P f).
$$
By the defining uniqueness for $F$, in coordinate $j$ this says precisely
$$
                 \sum_i x_i f(B_j y_i)=-A_j P f .
$$
This proves (3). Its symmetric and alternating parts annihilate the pairings with the two types of forms in (4). The annihilator of the image of $L$ on $H\times Y$ is exactly $S_H$ by (2), proving the claim. $\square$

**Proof of Theorem 1.** Stack all the maps $A_j+B_j,A_j-B_j$ to embed $Y$ into $H^{2\delta}$. Injectivity follows by adding pairs and using Lemma 3. Consequently every form $C$ restricted to $H\times Y$ can be written as
$$
           \sum_j M_j(x,(A_j+B_j)y)+N_j(x,(A_j-B_j)y)
$$
with arbitrary bilinear forms $M_j,N_j$ on $H$. To match this restriction on $X\times Y$ for some $X\subset H$, it suffices by (4) to find $X$ totally isotropic for the alternating parts of the $M_j$ and the symmetric parts of the $N_j$. Indeed then $M_j|_{X\times H}$ has a symmetric extension to $H\times H$ and $N_j|_{X\times H}$ has an alternating one, by completion of the opposite rectangle in an adapted basis.

Build such an $X$ a vector at a time. Having obtained $q<r$ vectors, common orthogonality to them for the $2\delta$ forms leaves a space of dimension at least $p-2q\delta$ containing their span. On the quotient by that span impose the $\delta$ quadratic self-pairings. There is a nonzero solution by projective dimension because $p-2q\delta-q\ge\delta+1$ by (1). This gives the desired $r$-plane.

Finally, every relation on $X\times V$ is in $S_H\subset H\otimes Y$, hence belongs to $X\otimes Y$. Having matched $C$ on $X\times Y$, we thus annihilate all obstructions to matching $C$ on $X\times V$. This proves the theorem. $\square$


### B.3. Rank growth in place of transitivity

There is a stronger quantitative consequence. We first dispense with the need to annihilate *every* inaccessible row in Lemma 3 by moving it independently.

**Lemma 4.** In this lemma $\dim W=\dim V=n$ and $\mu:W\otimes V\to M$ is an arbitrary linear map. Let $L$ be the annihilator of its kernel. Suppose
$$
           \dim\mu(W\otimes T)\ \ge\ \lambda\dim T
                          \qquad\text{for every } T\subset V         \tag{5}
$$
for some $0<\lambda\le n$. Then every translate of $L$ contains a form of nullity at least
$$
                         \left\lfloor\frac{\lambda^3}{128 n^2}
                                                    \right\rfloor.  \tag{6}
$$
In particular, global transitivity of this space of matrices is not required.

**Proof.** All conclusions of Lemmas 2 and 3 except the injectivity assertion hold without transitivity or the dimension inequality in (1), since they used only the kernel and image bundles on the open sets of generic ranks. Write $b=b_p$. We have
$$
        \lambda b\le\dim\mu(W\otimes Y_H)
                       \le\dim\mu(H\otimes V)\le p n.               \tag{7}
$$
Also, for a general $a$ with $H$ fixed, $E=\ker F$ satisfies
$$
                         \lambda\dim E\le (p+1)b.                    \tag{8}
$$
Indeed $E$ is just the kernel on $Y_H$ of $y\mapsto\mu(a\otimes y)\bmod\mu(H\otimes Y_H)$. Vary $a$ freely, extending $y\in E$ in this kernel bundle. Differentiation gives
$$
            \mu(W\otimes E)\subseteq
                  \mu(H\otimes Y_H)+\mu(a\otimes Y_H),
$$
which proves (8) by (5).

We may consequently replace (1) by the sufficient inequality
$$
                        p-\dim E\ \ge\ r+(2r-1)\delta .             \tag{9}
$$
To see this, first restrict the **first** argument of the target form $C$ to the subspace $H_0$ of $H$ where $C(x,E)=0$, of dimension at least $p-\dim E$. Now $C|_{H_0\times Y_H}$ factors in its second argument through the stack of maps in (4), because their joint kernel is contained in $\ker F$. Extend the resulting forms linearly from $H_0\times H$ to $H\times H$. As before, build a common isotropic $r$-plane, now inside $H_0$. The extensions of the partially prescribed symmetric and alternating forms still use all of $H$ in the second argument, giving the required match on $X\times Y_H$, hence on $X\times V$.

Take $r$ given by (6), assumed positive. Put $P=\lfloor\lambda^2/(8n)\rfloor$, so $P\ge\lambda^2/(16n)$ since $\lambda^2/n\ge128$. Choose $P\le p<2P$ with $\delta\le 2n/\lambda$ by (7) at $2P$ and averaging the $P$ increments. Then
$$
   \dim E\le(p+1)pn/\lambda^2\le p/4,\qquad
   r+(2r-1)\delta\le 5rn/\lambda\le 5P/8.
$$
This gives (9). $\square$

### B.4. A density theorem without a hypothesis on the ranks of directions

For an affine matrix space $\mathcal V=C+L$ on two $d$-dimensional spaces $W,V$ let $z$ be the largest $a$ for which every form in $\mathcal V$ vanishes on a fixed product $W_0\times V_0$, where $\dim W_0=\dim V_0=a$. In particular $z=0$ if $L$ is transitive. Use $m=\dim L$.

**Theorem 5.** Every such affine space contains a matrix of corank at least
$$
                       \left\lfloor\frac{m^3}{1024 d^5}
                                                \right\rfloor-z .  \tag{10}
$$
In particular every positive-density transitive space ($m\ge\alpha d^2$ with $\alpha>0$ fixed) permits matching every linear map on a subspace of dimension at least a positive fraction of $d$. Already $m/d^{5/3}\to\infty$ suffices for unbounded matching dimension. These assertions allow even a fixed number of prescribed scalar equations on the correction.

**Proof.** Take $m>0$ and use the map $\mu$ at the start of the paper, now without transitivity. Put $\lambda=m/(2d)$. For subspaces $X\subset W$, $U\subset V$ define
$$
 \bar\mu:(W/X)\otimes(V/U)\longrightarrow
             L^*/(\mu(X\otimes V)+\mu(W\otimes U)).
$$
Write $m'$ for the dimension of its image. Maximize
$$
                         m'-\lambda(\dim(W/X)+\dim(V/U))            \tag{11}
$$
over the two subspaces. The maximum is nonnegative by taking $X=U=0$, where $m'=m$. If it is zero use this same pair. In either case both quotients have positive dimension. By maximality the new tensor has (5) on **both** sides. For example for any $T\subset W/X$, enlarging $X$ by $T$ loses exactly $\dim\bar\mu(T\otimes(V/U))$ in $m'$, hence at least $\lambda\dim T$. Also $m'$ is the dimension of the space of directions in $L$ vanishing on both $X\times V$ and $W\times U$. These directions, viewed as forms on the quotients, are exactly the annihilator of $\ker\bar\mu$ by duality.

Exchange sides if necessary so $x=\dim X\le u=\dim U$, and put $n=d-u$. Choose a general matrix $A$ of $\mathcal V$. Its restriction to $X\times U$ has rank at least $x-z$. Indeed at a point of maximal restricted rank $q$, differentiating the bordered minors of a nonsingular $q$-rowed block shows that every direction vanishes on the product of the two restricted kernels. The point itself does too, giving a common zero product of sizes $x-q$ and $u-q$ and hence $x-q\le z$.

The kernel of $A(\cdot,U)$ has dimension at least $n$ and meets $X$ in dimension at most $z$. If $n\le z$, (10) follows trivially since $\lambda\le n$ by expansion. Otherwise take a subspace $K$ of this kernel of dimension $n-z$ disjoint from $X$, and identify it with its image in $W/X$. Extend the latter image to an $n$-plane $K'$ in $W/X$. We can do so since $d-x\ge n$.

Restrict $\bar\mu$ to $K'\otimes(V/U)$. The key is to read the resulting square tensor with **$K'$ as the second space**. Its estimate (5) is inherited unchanged, since the variable subspace is restricted to lie in $K'$ while the entire opposite space is retained. The directions of Lemma 4 are the restrictions to this square of the preceding quotient directions, by duality. Extend the form $A|_{K\times V}$, which factors through $K\times(V/U)$, arbitrarily to a form on $K'\times(V/U)$.

By Lemma 4 this extension plus a quotient direction has nullity at least $\lfloor\lambda^3/(128 n^2)\rfloor$ on the $K'$ side, using equality of the two nullities on a square. Intersect that kernel with $K$, losing at most $z$ dimensions. Lift the direction to $L$, where it vanishes on $W\times U$. Thus the resulting subspace is in the actual kernel on $W$ of $A$ plus that direction. As $n\le d$, substitution proves (10).

For the assertion about extra scalar conditions, let the original space be transitive and impose any $q$ consistent scalar linear equations. The new dimension is at least $m-q$. A square restriction of size $a$ of the original direction space has dimension at least $a$ by evaluation on one nonzero vector, so no square of size larger than $q$ can vanish on the new directions. Thus (10) applies with loss at most $q$. $\square$


### B.5. Continuous perturbations and normal compressions

In fact all the rank conclusions here survive small perturbations depending on the chosen correction. Recall robustness at a nullity threshold. There must be a compact set of controls and a positive perturbation radius such that every uniformly smaller continuous perturbation of the matrix function on that set still takes a value meeting the threshold. Robustness at the origin for a linear family implies robustness for all its translates by scaling the controls up, and permits testing in arbitrarily small neighborhoods of the origin for the linear family itself, by scaling down.

**Theorem 6.** Theorem 1, Lemma 4 and Theorem 5 all hold with robust matching at the stated nullities.

**Proof for the isotropic construction.** Use (9) and put $e=\dim E$, taking $E=0$ for Theorem 1. For any form $C'$ on $W\times V$ choose, linearly in $C'$, a decomposition on $H\times Y$ as follows. Choose a complement to $E$ in $Y$. Extend $C'|_{H\times E}$ by zero on that complement, using only the second argument for the extension. The difference now vanishes on $H\times E$, so express it as
$$
                 \sum_j M_j(x,(A_j+B_j)y)+N_j(x,(A_j-B_j)y)
$$
by a fixed linear lifting through the stack of maps. For $G=\operatorname{Gr}(r,H)$ let $\mathcal U$ be its tautological bundle. At $X\in G$ define the following section, linear in $C'$,
$$
  \begin{split}
  s(C',X)&=\big(C'|_{X\times E},
         (\operatorname{alt} M_j|_{X\times X},
                           \operatorname{sym} N_j|_{X\times X})_j\big)
          \in\mathcal B_X,\\
  \mathcal B&=(\mathcal U^*\otimes E^*)\oplus
       \big(\bigwedge^2\mathcal U^*\oplus
                         \operatorname{Sym}^2\mathcal U^*\big)^{\oplus\delta}.
  \end{split}                                                        \tag{12}
$$
There is a continuous map $J(C',X)\in L$, linear in $C'$ for each $X$, agreeing with $C'$ on $X\times V$ whenever (12) is zero. Indeed take orthogonal projections onto $X$ and its complement inside $H$. For $M_j$ retain the block $X\times X^\perp$, fill its transpose by symmetry, keep the symmetric part on $X\times X$ and put zero on $X^\perp\times X^\perp$. For $N_j$ do the same with alternation. By (4) their combined form on $H\times Y$ can be lifted to $L$. On $H$ times a fixed complement of $Y$ in $V$ prescribe $C'$ directly. These prescriptions can be lifted together by a fixed linear map, since all relations on $H\times V$ lie in $H\otimes Y$. They agree with $C'$ on $X\times V$ when (12) vanishes.

The top Chern class of $\mathcal B$ is nonzero even under the weaker assumption
$$
                           p-e\ge r+r\delta .                   \tag{12a}
$$
 In the Chern roots $t_i$ of $\mathcal U^*$ it equals
$$
               2^{r\delta}
                 \left(\prod_i t_i\right)^{e+\delta}
                 \left(\prod_{i<j}(t_i+t_j)\right)^{2\delta}.
$$
The last product before taking the power is the Schur polynomial for the staircase $(r-1,r-2,\ldots,0)$ by the alternant formula. Products of Schur classes have nonnegative Schubert coefficients. The square of the staircase contains the rectangle $((r-1)^r)$ with coefficient one. Indeed the staircase is its own complementary partition in that rectangle, so this is Poincaré duality on $\operatorname{Gr}(r,2r-1)$. Taking this term in each square gives a positive contribution to the rectangle $((e+r\delta)^r)$, which fits in $G$ by (12a). Thus the robust versions of (1) and (9) allow replacing $2r-1$ by $r$. The bound (12a) is the exact dimension requirement for this Euler class, since the rank of the bundle is $r(e+r\delta)$.

Now write the perturbed family as $C+A+P(A)$ on a closed ball in $L$ about zero and put $C'=C+P(A)$. Over the product of that ball and $G$ use the section
$$
                     \big(A+J(C',X),\,s(C',X)\big)
$$
of the trivial $L$ summand plus the pullback of $\mathcal B$. Choose the ball so large that $\|J(C,X)\|$ is strictly below its radius for every $X$. For small uniform perturbations the section is nonzero on the boundary, and there is a homotopy through such sections to $(A,0)$, first removing $P$ and then scaling $C$ to zero. The relative Euler class is thus the product of the Thom class of the ball with the top Chern class just calculated, nonzero by the Thom isomorphism. A zero is forced, and at it the perturbed form vanishes on $X\times V$. This proves both isotropic assertions.

**Proof for the quotient reduction.** Retain the notation of Theorem 5, and suppose the desired bound is positive. Put $q=\operatorname{rank} A|_{W\times U}$ and $j=u-q$. The same maximal-rank argument on $W\times U$ gives $j\le z$. Choose $U_0\subset U$ of dimension $q$ on which the restriction has full rank. The kernel of $A(\cdot,U)$ has dimension $n+j$, so we may take $K$ of dimension $n+j-z$ disjoint from $X$ in this kernel. As before extend its image in $W/X$ to an $n$-plane $K'$. Identify $V/U$ by a chosen complement of $U$.

Apply the robust Lemma 4 to the same square restriction on $K'\times(V/U)$ using this $K$. Lift the compact set of controls there by a fixed linear right inverse to directions $B\in L$ annihilating $X$ and $U$. We are perturbing the family $A+B$, which is a translated subfamily of $C+L$. For a small continuous perturbation $P(B)$, the restriction to $W\times U_0$ is just that of $A+P(B)$. It still has full rank $q$. There are injective maps $J_B:K\to W$ uniformly close to inclusion and continuous in $B$, with image in the kernel of this restriction. For example project along a fixed complement of the original kernel.

On $K$ times the chosen complement of $U$ use the perturbed form pulled back through $J_B$. It is uniformly close to the original square expression on that part, by compactness. Extend the perturbation by zero on a fixed complement of $K$ in $K'$. The robust square result produces a kernel of dimension at least $\lfloor\lambda^3/(128n^2)\rfloor$, losing at most $z-j$ on intersection with $K$. On its image under $J_B$ the form also vanishes against $U_0$. Imposing the remaining $j$ rows from $U$ costs at most $j$ more dimensions, proving robustness with the total loss $z$. $\square$

**Corollary 7.** Let $A\in L$ have corank $p>0$ and let $M$ be the restriction of $L$ to its two kernels, of dimension $h$. If $M$ is transitive then every translate of $L$ robustly meets corank at least
$$
                            \left\lfloor h^3/(1024p^5)\right\rfloor .
$$
In particular if a transitive $L$ has a translate avoiding corank $r$, then at **every** one of its corank-$p$ matrices,
$$
                               h<(1024r)^{1/3}p^{5/3}.
$$

**Proof.** The normal family $M$ is robust at the stated threshold by Theorem 6. Lift its compact controls linearly to $B\in L$. In bases making $A=\operatorname{diag}(I,0)$ on the complementary blocks, consider $tA+B+C$ with $t$ large. The Schur complement divided by no additional scalar is the chosen normal control plus the restriction of $C$ and a uniform $O(1/t)$ on the compact controls. Small continuous perturbations before taking the complement preserve uniform closeness. Applying robustness to the translated normal family gives the result. If $L$ is transitive so is each normal restriction. $\square$



### B.6. A neighborhood for positive operators

Identify vectors of $\mathbb C^d\otimes\mathbb C^d$ with matrices. For a positive semidefinite operator $J$ let $z$ denote the largest $a$ for which its kernel contains a product of two subspaces of dimension $a$. This agrees with the common zero square of the range $L=\operatorname{ran}J$ in Theorem 5, using the Hermitian identifications on the two factors.

**Corollary 8.** Suppose $J$ has rank $m$ and Schmidt number at most $k$. If $m>4kd$ and
$$
     1\le r\le
              \left\lfloor\frac{(m-4kd)^3}{1024d^5}\right\rfloor-z ,
                                                                         \tag{13}
$$
then every positive semidefinite operator sufficiently near $J$ has Schmidt number at most $d-r$.

In particular, for fixed $\alpha>0$, $m\ge\alpha d^2$, $k\le\alpha d/8$ and $z=o(d)$, an entire relative neighborhood has a Schmidt-number deficit linear in $d$. The neighborhood size can depend on $J$.

**Proof.** We give the local rank and balanced correction arguments without charging $2k$ against the final corank.

First let $A\in L$ have matrix rank $t\le 2k$. On its two kernels the restriction of $L$ has dimension at least $m-2dt+t^2\ge m-4kd$, by the number of omitted coordinates, and common zero square at most $z$. Theorem 6 on this restriction gives robust nullity at least $r$ since $d-t\le d$. As in Corollary 7 this implies robust nullity at least $r$ in every neighborhood of $A$ in $L$. Explicitly, take compact controls $B$ lifted to $L$ for the restriction at zero. For small $\epsilon>0$ the Schur complement at $A+\epsilon B$ divided by $\epsilon$ is the restriction of $B$ plus a uniform $O(\epsilon)$, and absorbs any sufficiently small continuous perturbation at fixed $\epsilon$. Thus for any sequence of spaces $L_i$ of the same dimension tending to $L$, the matrix $A$ can be approximated by matrices in $L_i$ of corank at least $r$.

Second, each $L_i$ has bounded **balanced** corrections at threshold $r$, uniformly for large $i$. Indeed, $J$ has a decomposition into projectors onto matrices $A_1,\ldots,A_b$ of rank at most $k$, with positive scales absorbed in the matrices. These matrices span $L$. The finite list $\{\pm A_j,\pm\mathrm i A_j\}$ therefore surrounds zero in $L$, in the sense that its convex hull contains a neighborhood of zero. By the preceding local argument at these finitely many matrices, for every $\|V\|$ below a fixed positive constant and every large $i$, we may perturb the list slightly into $L_i$ so that each perturbed matrix $B$ has $V+B$ of corank at least $r$. Indeed use near-identity linear identifications from $L$ to $L_i$ and include $V$ in the small continuous perturbation. Choose the neighborhoods so that these perturbed lists still surround zero after identifying the spaces. Taking convex weights and rescaling $V$ gives, for arbitrary $V$, a finitely supported random correction $B\in L_i$ with
$$
                     \mathbb E B=0,\qquad
                     \|B\|\le C\|V\|,\qquad
                     \operatorname{rank}(V+B)\le d-r .
$$
This avoids any additional cost for deleting a hyperplane.

For completeness, the support argument now runs as follows. The cone on $L$ generated by projectors onto matrices of rank at most $2k$ contains a ball about $J$ relative to the Hermitian operators on $L$. With $R$ the matrix of columns $A_j$ and $S$ a right inverse on $L$, write $J+H=R(I+SHS^*)R^*$. The middle matrix for small $H$ is strictly diagonally dominant with positive diagonal, so it decomposes into positive matrices each supported on at most two coordinates, assigning each off-diagonal pair its modulus at both corresponding diagonal positions and then filling the remaining diagonal. A finite list of scaled projectors in that cone has convex hull containing a smaller ball, by decomposing finitely many points surrounding $J$. Approximate their generating matrices in $L_i$ by the first part of the proof. Hence after near-identity unitary identifications, a ball of fixed positive radius about $J$ lies in the cone on $L_i$ generated at corank at least $r$.

Given any positive semidefinite $J_i\to J$, take the Schur decomposition relative to $L\oplus L^\perp$. It gives $J_i=G_i+\tau_i$ with $G_i,\tau_i\succeq0$, $G_i\to J$, and $G_i$ of rank $m$ on the graph of the lower-left block times the inverse of the top-left block. Take $L_i$ equal to these graph spaces. For $\tau_i=\sum_l|V_l\rangle\langle V_l|$ choose the balanced corrections $B_l$ just obtained. Then
$$
    J_i=G_i-\sum_l\mathbb E|B_l\rangle\langle B_l|
                +\sum_l\mathbb E|V_l+B_l\rangle\langle V_l+B_l| .
$$
The first difference belongs to the ball on $L_i$ for large $i$, since the trace subtracted is at most $C^2\operatorname{Tr}\tau_i\to0$. Every other term has the required Schmidt number. Since the sequence was arbitrary this proves the corollary. $\square$
