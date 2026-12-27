# Ten counters suffice for one moving hyperplane and one kernel

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [List gate and parity reduction](odd-relations.md#one-variable-matrix) · [Functional criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) · [Checks](check_ten_counter.py)

## The theorem

**Existence of a probability law on lists is co-recursively-enumerable complete on ten integer counters**, with all the following restrictions at once.

* The rational algebra is $M_5(\mathbb Q(\sqrt5))$. There is a fixed hyperbolic return which is a lattice automorphism.
* Every mixed letter has the same fixed hyperplane image $W$ and the same fixed complementary kernel line over the quadratic field. The integer image is exactly the common lattice on $W$, and the restriction to that lattice is an automorphism.
* The orbit of $W$ is infinite and the normals span the full dual. The number of letters is fixed. At most **four distinct mixed matrices** vary, with repeated occurrences allowed.
* No finite place passes. The two infinite-place spectral radii are separated from one by fixed gaps. There are either no laws or multiple laws.

The [earlier cyclic construction](common-hyperplane-undecidable.md#result) also imposes a common invariant metric on the relative maps. Here we use two metrics. One controls a shift along infinite orbits, and one controls the group encoding the word problem. The same argument with a common metric gives **twenty counters** over a quartic field, below.

## Interpolation on infinite orbits

Take projective points $\Omega$ of a vector space over a number field, and a subset $C$. An invertible matrix $A$ preserves a positive definite quadratic or Hermitian form $Q$ at the chosen embedding. A group $\Gamma$ of matrices preserves a possibly different such form $Q_0$, and has a sign character $\varepsilon$. Write
$$
 S=\bigcup_{j\in\mathbb Z} A^j C,\qquad
 E=\{x\in\Omega:g x\in S\text{ for some }1\ne g\in\Gamma\}.
$$
Here matrices act on projective points. Assume that on **each** orbit the number of integer indices $i$ with $A^i x\in C\cup E$ is at most three. Count indices even if the points repeat. Thus any orbit meeting $C\cup E$ is infinite.

Write $Ra(y)=a(Ay)$ for substitution on functions of nonzero vectors. For a sufficiently small positive rational $\lambda$, put
$$
        L=(1+\lambda)I+R+R^2+R^3 .
$$
There is a nonzero nonnegative homogeneous function $a$, scaling by squared absolute value at the embedding and zero above $C$, with
$$
       La(y)=Q(y)+Q_0(y)h([y]),\qquad h(gx)=\varepsilon(g)h(x).   \tag{1}
$$
It is bounded relative to $Q$. All choices of $\lambda$ below are uniform in the action once the two forms are fixed.

Indeed $1+\lambda+z+z^2+z^3$ has no zero on the closed unit disk. Multiplying by $1-z$ gives $1+\lambda-\lambda z-z^4$, whose only zero there is $1$, by equality in the triangle inequality. The inverse power series has summable coefficients $c_n$ and
$$
 |c_n|\le 1/(1+\lambda).
$$
For the bound expand $(1+\lambda)/ (1+\lambda-\lambda z-z^4)$ with constant term one. Its subsequent coefficients are convex combinations of the coefficients one and four positions earlier, taking missing terms as zero. Take first differences and divide by $1+\lambda$. Since $R$ is isometric for the norm $\sup |a|/Q$, this series in $R$ inverts $L$.

On each orbit in $S$ choose a residue class of indices modulo four avoiding $C\cup E$, after choosing an origin. Put $a=Q$ at these positions and zero elsewhere in $S$. Exactly one of four consecutive positions is chosen, so $La=Q+\lambda a$. Set $h=\lambda a/Q_0$ on $S$. It vanishes on $E\cap S$. Each point of $S\setminus E$ has trivial stabilizer in $\Gamma$ and its $\Gamma$-orbit meets $S$ only once. Extend $h$ from these points by $\varepsilon$, setting zero on the remaining $\Gamma$-orbits. It has magnitude at most $\lambda\sup Q/Q_0$. Outside $S$, any nonzero value of $h$ is at a point of $E$.

On the complement of $S$ use the inverse series to solve (1). At every $y$ there the constant term on the right contributes $Q(y)/(4+\lambda)$. At most three summands of the other contribution are nonzero, so
$$
 \left|a(y)-Q(y)/(4+\lambda)\right|
 \le \frac{3\lambda}{1+\lambda}\ \sup(Q/Q_0)\sup(Q_0/Q)\,Q(y).
$$
Choose $\lambda$ making this strictly smaller than $Q(y)/(4+\lambda)$. This finishes the construction, with $a(0)=0$. In particular we need no invariance of $Q$ under $\Gamma$, or of $Q_0$ under $A$.

## A group with finitely many limiting matrices

Use the [positive odd relation or sign character](common-hyperplane-undecidable.md#four-nonzero-coordinates-for-every-group-element) on a fixed-length list $\mathcal T$ of pairs in $F\times F$ for an input word $w$. Its length is $d$ and only its last member depends on $w$. We will use the following construction for the whole direct product, with no dependence on the input.

Let $K_0=\mathbb Q(\sqrt5)$, $\alpha=(3+\sqrt5)/2$, $\delta=\alpha^2-1$ and use the [quaternion algebra](odd-relations.md#integral-transformations-with-four-disjoint-orbits) on $1,i,j,ij$ with $i^2=j^2=\delta$, $ij=-ji$. Write $\sigma$ for the embedding with $\alpha>1$ and $\tau$ for the other. At $\tau$ the norm
$$
                   Q_*(y)=y_1^2-\delta(y_2^2+y_3^2)+\delta^2 y_4^2
$$
is positive definite. The units $u=\alpha+i$ and $v=\alpha+j$ have norm one. At $\sigma$ use the split representation
$$
 i=\sqrt\delta\,\operatorname{diag}(1,-1),\qquad
 j=\sqrt\delta\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
 b=\alpha+\sqrt\delta>1 .
$$
Thus $u$ has diagonal entries $b,b^{-1}$. Embed each free factor using distinct generators from
$$
                         (u^s v u^{-s})^N
$$
for a fixed finite list of positive $s$ and a large integer exponent $N$. These are free even projectively by the cited construction. Let $(l,r)$ act by $y\mapsto l y r^{-1}$, with matrix $G$. This action is faithful projectively since a scalar action requires both factors to be scalar. The matrices and inverses are integral over $\mathbb Z[\alpha]$, and preserve the norm at $\tau$.

At $\sigma$, as $N\to\infty$ the projective matrices of **all nonidentity pairs** approach a fixed finite set $\mathcal B$ of nonzero singular matrices, uniformly in word length. Here is a proof. Use both signs of the unpowered letters. Their attracting lines have slopes $\pm b^{-2s}$, all distinct, and the repelling line of each is the attracting line of its inverse. Choose arbitrarily small disjoint neighborhoods about these lines. High positive powers take the complement of the inverse neighborhood into the attracting neighborhood. In eigenline coordinates the absolute ratio of the repelling to the attracting component is bounded on that complement, then multiplied by $b^{-2N}$. One bound suffices for the finite alphabet. Reading a reduced word from the right, each new input is again outside the next inverse neighborhood, so the same one-step estimate applies regardless of length. Thus the image of either of two independent test vectors outside all the neighborhoods by any nonempty reduced word is in the neighborhood for the first letter. The same argument applies to transposes in reverse order, since consecutive rank-one attracting projections have nonzero product unless the letters are inverse. In detail, a left attracting covector annihilates the repelling line, so its pairing with the next attracting vector is nonzero. The transposed letters have distinct attracting lines as well.

Consequently any limit after normalization to matrix norm one and fixing first and last letters has image the first attracting line and row space the last attracting covector line. Indeed both test vectors map into the limiting line or to zero, and likewise for the transpose. This leaves only finitely many projective rank-one limits for a nonidentity factor. Allow the identity for a trivial factor. For each choice $H,J$ of the two limits, using the inverse word in the right factor, take the matrix of $y\mapsto H y J$ on two-by-two matrices. Unless both factors are identities this map has rank one or two, since its rank is the product of the ranks. These matrices in quaternion coordinates give $\mathcal B$. Compactness after normalization proves the asserted uniformity.

The neighborhood bounds can be made effective by diagonalizing each of finitely many letters. Alternatively, to certify any prescribed open neighborhood of the stated matrix limits, test shrinking projective neighborhoods of the first and last lines on the two pairs of test vectors. On the normalized matrix sphere these are finite real algebraic containment tests, allowing zero images. The preceding limit argument ensures eventual success.

## Separating all integer positions

Put $M=K_0^5$, $W=\{\sum x_i=0\}$, with the integral basis $e_l-e_5$ for $1\le l\le4$. Take the pure return
$$
             U=\alpha^{b_0}\operatorname{diag}
                      (\alpha^2,\alpha,\alpha^5,\alpha^4,\alpha^3)
$$
with $b_0$ a positive integer. Its orbit of hyperplanes has normals spanning the dual by Vandermonde. For $k\ne0$, the equation of a contact $W\cap U^{-k}W$ in this basis is $n_k x=0$, with
$$
 n_k=(\alpha^{2k},\alpha^k,\alpha^{5k},\alpha^{4k})
                                    -\alpha^{3k}(1,1,1,1).
$$
Let $v_*=(0,1,-1,0)^t$, $\ell=(1,1,1,1)$ and use coordinates $y$ on $W$ with $x=J_* y$ for the unimodular shear $J_*=I+t v_*\ell$. At $\sigma$ we have
$$
             \max_l |n_{k,l}|\le|n_k v_*|,\qquad n_k v_*\ne0 .     \tag{2}
$$
This uses the two extreme powers, for either sign of $k$. The projective contact set $C$ in these coordinates is the union of the zeros of $n_k J_*$.

Let $A_0$ act on quaternions by $y\mapsto u^2 y u$. On the four matrix units in the split representation its eigenvalues are $b^{-3},b^{-1},b,b^3$ in increasing order. Let $P_*$ have these eigenvectors as columns in quaternion coordinates. The row $\ell P_*$ has no zero entries. Indeed the matrix units correspond up to scale to $1\pm i/\sqrt\delta$ and $j\pm ij/\sqrt\delta$. We will take $A=A_0^a$ with $a$ large. It preserves $Q=Q_*$ at $\tau$.

Conjugate the group matrices by a fixed $D_0\in\mathrm{GL}_4(K_0)$, writing $g=D_0^{-1}G D_0$ and $Q_0=Q_*\circ D_0$ at $\tau$. Choose $D_0$ so that for every $B\in\mathcal B$ all entries of each of the following rows at $\sigma$ are nonzero:
$$
    s P_*^{-1}D_0^{-1}B D_0 P_*,
              \qquad s=e_1^t,\ e_4^t,\ \ell P_* .                 \tag{3}
$$
This excludes finitely many proper algebraic conditions. For any fixed nonzero row $s$ and coordinate vector $e$, the condition $s Z^{-1}B Z e=0$ is proper on real invertible matrices. Choose $w$ with $w,Bw$ independent since $B$ is nonscalar, and choose a covector $q$ with $q w=s e$ and $q B w\ne0$. An invertible $Z$ giving $Ze=w,\ s Z^{-1}=q$ exists by matching bases for the vector and covector with the given pairing. Apply this with $Z=D_0P_*$ and use density. The conditions are effective over real algebraic numbers.

Now choose $N$ sufficiently large. By uniformity in the preceding section, (3) still holds for $G$ in place of $B$ for all nonidentity elements, with absolute values bounded above and bounded away from zero after dividing by the norm of $G$. We also require that $N$ be a multiple of one fixed integer so conjugation preserves integrality. Clear denominators of $D_0$ and $D_0^{-1}$ by an integer $c$. Take the powers of the finitely many generator matrices in both factors to be identities modulo $c^2$, using their orders in the finite matrix group. Then all conjugated letters and inverses are integral. Denote the resulting group by $\Gamma$.

We claim that at most three integer positions in any $A$-orbit meet $C\cup E$ for $E$ as in (1). Suppose four distinct positions $i_1,\ldots,i_4$ did. In eigenvector coordinates a nonzero vector would be killed by four rows, each of the form
$$
        n_k J_* P_*\, D_a^{-j}
               (P_*^{-1}g P_*) D_a^{i},\qquad
        D_a=\operatorname{diag}(b^{-3a},b^{-a},b^a,b^{3a}).       \tag{4}
$$
For a contact use $j=0,g=1$. For an exceptional position, $j$ is any integer with $A^{-j}g A^i[y]\in C$, $g\ne1$.

Here is a uniform estimate on (4) **before** the final diagonal.

* Divide the initial row by $t n_k v_*$. By (2) it is within $O(1/t)$ of $\ell P_*$, uniformly in $k$.
* For $j=0$ this gives a row with every entry bounded above and away from zero in absolute value for large $t$, after the group matrix is divided by $\|G\|$ in the nonidentity case. Use (3), or the entries of $\ell P_*$ for the identity.
* For $j>0$, also divide by $b^{3aj}$. Multiplication by this normalized $D_a^{-j}$ retains the first coordinate and shrinks the three others by at least a factor $b^{2a}$. For $j<0$ divide by $b^{3a|j|}$ and use the last coordinate. Apply (3) to the respective coordinate row. The error after the normalized group matrix is uniformly $O(1/t+b^{-2a})$.

Thus after row scaling the entries before $D_a^i$ have magnitudes in some fixed $[c_1,c_2]\subset(0,\infty)$ for all sufficiently large $t,a$. In the determinant the maximal exponent of $b^a$ comes from matching the increasing $i$ with the increasing exponents $-3,-1,1,3$. It is unique, and exceeds every other exponent by at least two by the strict rearrangement inequality and integrality. Choose $a$ large enough that $b^{2a}c_1^4>23c_2^4$. This term dominates the other 23 combined, proving the claim. All incidence estimates are at the expanding embedding. They imply nonsingularity over the field.

## The list and the reduction

Write $K=K_0$ for now and use the full lattice $\mathcal O_K^5$. Take
$$
 P=I-(1,1,1,1,-3)^t\mathbf1^t,\qquad D=\alpha^m P .
$$
The map $P$ is an integral projection onto $W$ along a complementary line. Take $\lambda=1/q$ for a sufficiently large positive integer $q$ in (1). For $j=0,1,2,3$ use
$$
        d\text{ copies of } A^j D,\qquad
                   A^j T D\quad (T\in\mathcal T),                 \tag{5}
$$
repeating the block $q+1$ times at zero and $q$ times otherwise. Here the matrices on $W$ are in the $y$ coordinates, and $\mathcal T$ denotes the corresponding conjugated group matrices. The sign character in the positive case need only be on the subgroup generated by $\mathcal T$. Apply the incidence result to this subgroup, since passing to it only shrinks $E$.

All maps in (5) carry the lattice onto $W\cap\mathcal O_K^5$ and act there by automorphisms. The rational algebra contains $M_5(K_0)$ since the diagonal entries of $U$ have distinct irreducible quadratic polynomials, giving separate copies of $K_0$ by Chinese remaindering, and $D$ has nonzero entries off the diagonal. The powers of $\alpha$ are units and $D$ has a unit eigenvalue, excluding every finite place.

The embedding $\sigma$ has spectral radius strictly above one on forms from the pure term. At $\tau$ choose $b_0$ and $m$ large enough for
$$
              \|U\|^2+2\sum_{B\text{ in (5)}}\|B\|^2<1 .
$$
This is uniform since $A$ preserves $Q$ and every $T$ preserves $Q_0$. The two fixed norms are equivalent, and the other coordinate changes, $q$ and $d$ are all fixed. This establishes the infinite-place claims.

It remains by the [functional criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) to check for a nonnegative nonzero homogeneous surplus on $W$ at $\tau$, constant between the ends of every contact and giving a quadratic mixed sum. Write
$$
                  (Bf)(y)=d^{-1}\sum_{T\in\mathcal T} f(Ty).
$$
The sum of the mixed readings in (5) is the pullback by $D$ of
$$
                            qd(I+B)L a .                          \tag{6}
$$
The order matters here since the shifts and group need not commute.

If $w\ne1$ in the presentation use (1). Then $B(Q_0 h)=-Q_0 h$ by the sign character, so (6) equals $qd(Q+BQ)$, a nonzero quadratic form. Both ends of each contact have value zero. This gives a law.

If $w=1$, a positive identity word of odd length $l$ gives $B^l=\eta I+(1-\eta)B'$ with $\eta=d^{-l}>0$ and $B'$ an average. On bounded ratios to $Q_0$, $B'$ has norm at most one. Thus $I+B^l$ is invertible by a geometric series, and the alternating polynomial in $B$ through degree $l-1$ gives an inverse for $I+B$ as well. Both this inverse and the inverse of $L$ preserve quadratic forms by convergence and finite dimensionality. The spaces of functions bounded relative to $Q$ and $Q_0$ coincide with equivalent norms.

Any admissible surplus lies in this space since $D$ occurs in (5), has a linear section and every summand is nonnegative. By that section (6) is quadratic. Applying the two inverses shows $a$ is itself quadratic. Equality at contacts extends by density to each real contact subspace. The [quadratic contact lemma](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil) gives $a=0$, impossible. This proves the reduction. The [finite certificate](2026-12-26-ranks.md#the-certificate-and-the-representation) and [singular-letter theorem](partial-fitting.md#finiteness-and-the-obstruction) give the upper computability bound and multiplicity.

## A common metric on twenty counters

One can keep the same four varying matrices and require that the relative maps be isometries of **one** fixed form at the contracting place. Replace $K_0$ by
$$
                    K=K_0(\sqrt\delta).
$$
It has degree four since $\tau\delta<0$. Use the real embedding extending $\sigma$ with $\sqrt\delta>0$ for the incidence argument. At the complex place use the Hermitian form with matrix
$H=\operatorname{diag}(1,-\delta,-\delta,\delta^2)$. Use the same $U,A_0,J_*$ and group matrices before conjugation.

In (3) one can choose $D_0$ over $K$ with $\overline{D_0}^{\,t}H D_0=H$, where the bar negates $\sqrt\delta$. Indeed matrices $X$ satisfying $\bar X^tH=-HX$ are dense at the specified real embedding in all real matrices. Write $HX=Y+\sqrt\delta Z$ with $Y$ skew and $Z$ symmetric over $K_0$. Thus the Cayley transforms $(I-X)(I+X)^{-1}$, which preserve $H$, are dense on the open set of real matrices with $I+D_0$ invertible. This suffices for the finitely many conditions (3). Clear denominators as before using the finite group modulo $c^2\mathcal O_K$. Now $Q=Q_0$ at the complex place.

Replace $D$ in (5) by $\alpha^m b P$ with $b=\alpha+\sqrt\delta$. This is a unit of relative norm one, so the lattice and contraction estimates persist. The rational algebra already contains diagonal matrix units over $K_0$ from $U$. Sandwiching $D$ gives entries proportional to $b$ on the off-diagonal units. Multiplying opposite such units gives $b^2$ on the diagonal. Since $b^2\notin K_0$, this supplies $K$ and hence $M_5(K)$. Both real embeddings are excluded by the pure term. At the complex place the incidence argument still applies to all $K$-points since it proves nonsingularity over $K$ at the chosen real embedding. Density at the complex place follows from the real and imaginary parts of $K$. The same functional proof applies.
