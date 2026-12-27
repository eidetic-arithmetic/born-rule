# When mixed maps exchange unit and contracting directions

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Decision with invariant summands](partial-fitting.md#decision-on-the-unit-summands) · [Existence](2026-12-26-noncentral-existence.md#the-decision) · [Exact checks](check_partial_orbits.py)

Use the lattice, gate, notation and [list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) of the linked decision. Suppose $U$ is nonsingular and hyperbolic and at least one mixed letter is invertible over $\mathbb Q$. Impose **neither** of the two local invariance hypotheses. We give finite sufficient tests in each direction. A pair of gates below has the same conserved ray and opposite answers to uniqueness.

## Following the inverse through several local spaces

Write $A=\mathbb Z[U,\mathcal P]$, $A_p=\mathbb Z_p\otimes A$, $q$ for the least common multiple of the positive absolute determinants of the invertible mixed letters, and $S$ for the primes dividing $q\det U$. As before $e_p$ projects to the unit summand $E_p$ of $U$ along the contracting summand $N_p$.

**Copying test.** Choose a finite nonempty family $\mathcal G$ of nonsingular **forward words**, each containing at least one mixed letter. For every tuple $(v_p\in E_p)_{p\in S}$ require a set
$$
      (v_p)_p\in T\subseteq\prod_{p\in S} A_p v_p
$$
such that each $w\in T$ has $G^{-1}w\in T$ for at least one $G\in\mathcal G$ acting simultaneously at all primes. The word may depend on $w$. Then every singleton can be copied from its side branches. Thus the conserved ray on each nonzero invariant rational space is necessary and sufficient for uniqueness.

For a finite test, fix a bound on the number of products of affine $\mathbb Z_p$-submodules whose union is allowed for $T$. Each local affine submodule in such a product is
$$
                b_0+\sum_{i=1}^{n}\mathbb Z_p b_i,\qquad
                b_i\in A_p v_p,\qquad n=\dim V.
$$
Zero generators are allowed. All requirements are first-order with one separate field sort per prime. They are decidable by ordinary local field decisions. Indeed put Boolean combinations of local formulas into disjunctive normal form before eliminating each existential quantifier. In each disjunct all constraints from other sorts are independent of that variable. Use negation for universal quantifiers. The affine submodules may be chosen separately for each starting tuple. There is no assertion that a uniform bound or a finite family always works when uniqueness holds.

**Proof.** Two steps of the [unit-summand proof](partial-fitting.md#starting-with-many-mixed-steps) need checking. For every $v_p\in E_p$, choose any other components and take one inverse step. Since $v_p=G w_p$ for some $w_p\in A_p v_p$ and each $G$ is in the mixed ideal $I$, we get $v_p\in I_p v_p$. Project both sides to $E_p$ when killing the basis vectors. Exactly as in that proof, $U^m\in I$ for some $m$, giving the short signed expression for $U^{mh}$ with at least $h$ mixed steps per term.

For $x'=U^{mh}x$ and $s=C h$, start at $v_p=U^s e_p x'$. Take $h$ successive inverse steps and write $P=G_1\cdots G_h$. Then
$$
                 P^{-1}U^s e_p x' \in A_p v_p\subseteq A_p x'.
$$
For $C$ large, the remaining part $U^s(1-e_p)$ belongs to $|\det P|A_p$ everywhere in $S$ by contraction. Outside $S$ every $G$ is invertible over $A_p$. Thus $P^{-1}U^s x'\in Ax'$ as in [the long inverse](partial-fitting.md#a-long-inverse-on-the-unit-summands). The [kernel rounding and compression](partial-fitting.md#rounding-in-a-moving-kernel) only use this membership and exponential bounds on the norms of $P^{-1}$ and on its denominator.

In the binary tree giving the final $P$, use one mixed letter of each $G_i$ to add or subtract. Apply the portion acting earlier separately to each input and the portion acting later to the result. Unary mixed operations are available by using zero as the partner. Hence the [actual copy](partial-fitting.md#paying-for-the-copy) works unchanged. $\square$

A particularly short test takes a single forward word $G$ preserving every $E_p$ and acting there with unit determinant. Its inverse on $E_p$ is a $\mathbb Z_p$-polynomial in its restriction. Use $T=\prod_p \mathbb Z_p[G]v_p$. The individual mixed letters inside $G$ can move vectors out of $E_p$.

## Excluding earlier representatives by the conserved total

Suppose a global law exists and a nonzero positive semidefinite form $H$ on $V_{\mathbb R}$ solves the conserved equation. Let $R\subseteq\Lambda/b\Lambda$ for some integer $b\ge1$, with $0\in R$. Require that **both** inputs lie in $R$ if and only if **all** outputs lie in $R$ at every gate modulo $b$. For an additive subgroup stable under the letters, this is exactly the implication
$$
      Uy\in R,\qquad 2Dy\in R\quad\text{for all }D
                     \quad\Longrightarrow\quad y\in R.
$$
Indeed add and subtract the two mixed outputs to recover the condition on each input from the outputs. Necessity follows by taking the equal pair $(y,y)$. This accounts for the factor of two even at the prime two.

**Obstruction test.** Suppose some $r\in R$ has
$$
       U^j r\notin \bigcup_{D\text{ invertible}} \bigl(D(R+R)\cup D(R-R)\bigr)
                          \qquad (j\ge0),                           \tag{1}
$$
where the union takes both signs for each invertible $D$. Then two laws differ already on a pair. All tests for a fixed $b$ are finite by eventual periodicity of a finite orbit.

**Proof.** Lift $r$ to a lattice vector $x$ with $H(x)>0$, avoiding every $U^i D V$ for singular $D$ and $i\in\mathbb Z$. The [extra split primes](partial-fitting.md#finiteness-and-the-obstruction) can be chosen away from $b$. Their residue conditions and the prescribed lift give a full lattice coset, which cannot lie in the proper real kernel of $H$.

Every mixed operator preserves $\ker H$. An invertible one also preserves it in reverse by dimension, so its contribution is strictly positive off the kernel. The conserved equation gives $H(U^{-1}x)>H(x)$ and $H(U^j x)\to0$ as $j\to\infty$. For the limit use the strict contraction on the compact $H$-unit sphere in the quotient by its kernel. Fix any invertible $D_*$ and take $y=D_*U^k x$ for $k$ so large that
$$
               H(x)<c=H(x)+H(y)< H(U^{-1}x).
$$
All these labels reduce into $R$ by forward closure.

Use lists whose entries reduce into $R$ and whose total $H$ is $c$. These two properties are preserved in both directions at a gate. On such lists a mixed output cannot be in the orbit $U^{\mathbb Z} x$. The singular maps were excluded separately. Nonnegative powers are excluded by (1). **Negative powers cost more than the total of the whole list**, since $H(Uz)\le H(z)$ on the entire space. This last exclusion is needed because the orbit can have an earlier integral representative that is a mixed output.

The number of occurrences in this orbit is therefore unchanged, each surviving exactly at its pure position. When positive on the indicated lists, put uniform probability on just these occurrences. Elsewhere use the normalized quadratic law for positive total $H$, and retain the given rule for total zero. This obeys all list axioms. On $(x,y)$ the first law assigns one to $x$ by the orbit exclusions for the mixed label $y$. The quadratic law assigns less. $\square$

Taking $R$ to be the whole residue space and $b=q$ gives a quick necessary test. For every tuple $v_p\in e_p(\mathbb Z_p\otimes\Lambda)$ at $p\mid q$, some common invertible mixed $D$ and common $j\ge0$ must satisfy
$$
               D^{-1}U^j v_p\in\mathbb Z_p\otimes\Lambda
                                 \qquad(p\mid q).
$$
Indeed choose $r$ with these prescribed residues modulo the prime powers in $q$. Membership in an invertible mixed image is detected to this precision by the adjugate. No projected mixed action is needed.

## Two gates on six integer counters

Use the cubic [from the eight-output example](hyperbolic-examples-noncentral.md#the-gate-and-its-conserved-form). Thus $\alpha>1$ satisfies $\alpha^3=2\alpha^2+1$, $\beta=\alpha^{-1}$, $\beta^3+2\beta=1$, $K=\mathbb Q(\alpha)$ and $\mathcal O=\mathbb Z[\alpha]$. At a nonreal embedding $\tau$ we have $|\tau\alpha|^2=\beta<1/2$. Take $\Lambda=\mathcal O^2$, $H(x)=|\tau x_1|^2+|\tau x_2|^2$ and
$$
 U=\alpha^6\begin{pmatrix}1&0\\0&3\end{pmatrix},\qquad
 D_1=\alpha^4\begin{pmatrix}0&1\\3&0\end{pmatrix},\qquad
 D_2=\alpha^4\begin{pmatrix}0&3\\1&0\end{pmatrix}.
$$
Use the three further mixed letters
$$
 F_\pm=\alpha^5\begin{pmatrix}1&\pm1\\0&0\end{pmatrix},\qquad
 F_0=2\alpha^6\begin{pmatrix}0&0\\1&0\end{pmatrix}.
$$
The first gate uses these five mixed letters. The second replaces $D_1$ by its two separate columns, each still written as a matrix by putting zero in the other column. These two images are orthogonal for $H$.

Both gates have the same conserved ray. Indeed $U$ is expanding at the real embedding and contracting at both nonreal embeddings, since $3\beta^3<1$. The mixed Gram sum is diagonal, with entries
$$
                10\beta^4+2\beta^5+4\beta^6,\qquad
                10\beta^4+2\beta^5.
$$
They equal $(1-\beta^6)/2$ and $(1-9\beta^6)/2$ respectively. Use $\beta=9\beta^4+2\beta^5+4\beta^6$, by expanding $\beta^i=2\beta^{i+1}+\beta^{i+3}$ successively at $i=1,2,3$. This proves conservation.

The two diagonal entries of $U$ have distinct irreducible cubic polynomials, since each generates the cubic field by its different real and nonreal moduli and their unique real roots differ. Polynomial evaluation gives both diagonal copies of $K$ independently. The two off-diagonal entries of $D_2$ give the two other matrix units up to nonzero factors. Hence the rational algebra is $M_2(K)$ in both cases. The only nonzero invariant rational space is $K^2$. As in the [conserved ray proof](hyperbolic-examples-noncentral.md#the-conserved-ray-and-uniqueness), any conserved positive form vanishes on the expanding real summand. Subtract it from the smallest dominating multiple of $H$ on the complex summand. The difference is positive semidefinite with invariant nonzero kernel there. The real span of the action there is $M_2(\mathbb C)$, so the difference vanishes.

At the only bad prime $3$, the two summands are the first and second coordinates over $\mathbb Q_3\otimes K$. The absolute integral determinants of $U,D_1,D_2$ are all $27$. Both invertible mixed letters interchange the two summands. Nevertheless
$$
                   G=D_1D_2=\alpha^8\operatorname{diag}(1,9)
$$
preserves the unit summand and acts there with unit determinant. The copying test gives the unique Born law on the first gate. There is no identity of a mixed word with a pure power, even allowing $U^{-1}$. A nonsingular word with $h>0$ mixed letters and net pure exponent $a$ has absolute rational determinant $27^{a+h}$. Equality with $U^j$ would give $j=a+h$. Absolute values of the determinants over $K$ at the real embedding would then require $12a+8h=12j$, which is impossible.

For the second gate take the whole residue space modulo three and $r=(1,1)$. Only $D_2$ is invertible and its first coordinate vanishes modulo three. The first coordinate of every $U^j r$ is a unit. The obstruction test gives two laws. One explicit pair is $x=(1,1)$ and $y=D_2 x$. The orbit of $x$ misses both coordinate axes containing all singular images, and $H(x)+H(y)=2+10\beta^4< H(U^{-1}x)$. The orbit rule reads $(1,0)$ while the quadratic law reads the normalization of $(2,10\beta^4)$.
