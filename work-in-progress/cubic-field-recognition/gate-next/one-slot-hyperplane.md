# A single varying mixed entry on a common moving hyperplane

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

[Operator construction](one-slot-interpolation.md#the-setting) · [List problem](odd-relations.md#one-variable-matrix) · [Checks](check_one_slot.py)

## The theorem

**Existence of a probability law on lists is co-recursively-enumerable
complete with just one varying mixed entry**, under all of the following
restrictions at once.

* There are **twenty integer counters**. The rational algebra is
  $M_5(K)$ for one fixed quartic field. The hyperbolic pure return is
  a fixed lattice automorphism.
* Every mixed entry has the same fixed hyperplane image $W$ and the
  same fixed complementary kernel line over $K$. Its image on the
  integer lattice is the whole lattice on $W$, and it acts there by
  an automorphism. The orbit of $W$ is infinite with normals spanning
  the dual.
* The list has fixed length. Every entry except one is fixed. The
  varying entry occurs **once**, with no repetition required.
* No finite place passes. The infinite-place spectral radii have fixed
  gaps from one on the indicated sides. The answers are no law or
  multiple laws.

With **forty counters** one may also require that all relative maps
are isometries of one fixed positive form at each contracting place.
The [ten-counter result](ten-counter-hyperplane.md#the-theorem) uses
four distinct variable matrices and repeated occurrences. Here all
interpolation shifts occur on the fixed part of the list.

## The finite group and the variable

Use the [parity reduction](odd-relations.md#an-undecidable-parity-of-products)
with the inverses of the fixed letters included as in
[the positive-word version](common-hyperplane-undecidable.md#four-nonzero-coordinates-for-every-group-element).
It supplies a fixed list in a product of two finite-rank free groups
and a single variable pair $(v,1)$ from a word $w$ in one fixed
presentation with recursively enumerable complete word problem.
When $w=1$ there is a positive odd identity word. Otherwise there is
a character on the generated subgroup sending each listed pair to
$-1$. We will adjoin a finite group on the right.

Put
$$
       K_0=\mathbb Q(\sqrt2),\quad \alpha=1+\sqrt2,\quad
       s=\sqrt{-\alpha},\quad K=K_0(s).
$$
The embedding $\sigma$ of $K_0$ with $\alpha>1$ extends to a complex
place, and the other extends to two real embeddings $\tau$ of $K$.
In particular $[K:\mathbb Q]=4$. Both $\alpha$ and $s$ are units.
Take the quaternion space $V$ on $1,i,j,ij$ with
$i^2=j^2=\alpha$, $ij=-ji$. At either $\tau$ use its positive norm
$$
 Q(y)=y_1^2-\alpha(y_2^2+y_3^2)+\alpha^2 y_4^2
$$
with coefficients evaluated at that place. Write
$$
     r=(1+i/s)/\sqrt2,\qquad t=j/s,\qquad
     u=\alpha+\sqrt2\, i,\qquad v_0=\alpha+\sqrt2\,j .
$$
These have norm one, using $\alpha^2-2\alpha=1$.
We have $r^4=t^2=-1$ and $trt^{-1}=r^{-1}$. The right actions of
$r,t$ give a dihedral projective group $H$ of order eight, with
$\xi(r)=-1,\xi(t)=1$. Its even subgroup $H_+$ has representatives
$1,i/s,j/s,ij/s^2$. Throughout, pairs act by $y\mapsto l y q^{-1}$
for $(l,q)$. A change of sign of a representative acts identically
on projective points and on functions homogeneous of degree two.

The $\mathcal O_K$-span $L$ of the sixteen lifts of $H$ is an order
since the lifts form a group, and contains the coordinate lattice
since $s$ is a unit. It contains $u,v_0$ and their inverses by the
norm-one formulas. Thus both left and right actions by all these
units are lattice automorphisms.

## Free words in the presence of the finite group

At the chosen extension of $\sigma$ write the split representation as
$$
 i=\sqrt\alpha\,\mathrm{diag}(1,-1),\qquad
 j=\sqrt\alpha\begin{pmatrix}0&1\\1&0\end{pmatrix},
 \qquad b=\alpha+\sqrt{2\alpha}>1 .
$$
Then $u$ has eigenvalues $b,b^{-1}$ in this order. In slope coordinates
on the projective line, $H$ acts by fourth-root rotations and inversion.
For each free factor take sufficiently many distinct positive $k$ and
use high powers, of one common exponent $N_0$, of
$$
                 v_0 u^k v_0 u^{-k}v_0^{-1}.
$$
Their attracting and repelling slopes are the images of
$\pm b^{-2k}$ under $v_0$. They are distinct in $(0,1)$:
$v_0$ acts there by $z\mapsto(z+\lambda)/(1+\lambda z)$ with
$\lambda=(b-b^{-1})/(b+b^{-1})>b^{-2}$. Thus on the right all
$H$-translates of all these signed slopes are distinct. Indeed the
eight translates of any such slope lie on four rays with modulus
either below or above one.

Move the finite group elements to the right end of a word. The
preceding letters are now powers of $H$-conjugates of the displayed
generators. In a reduced free product word no adjacent pair of these
letters is inverse: this would use the same conjugating element at
both and inverse original letters. The finite alphabet of conjugates
is free projectively for large $N_0$. To see this choose small
disjoint neighborhoods of its signed eigenlines. Each powered letter
takes the complement of its inverse neighborhood into the attracting
neighborhood by the eigenvalue ratio $b^{-2N_0}$. Applying this from
the right proves the assertion by testing on points outside all
neighborhoods. The free subgroup so obtained intersects $H$ trivially
by torsion-freeness. Hence the right factor is the free product of
the prescribed free group with $H$. The left factor is free by the
same argument without the finite group. The pair action is faithful
projectively, since a scalar action on all matrices forces both
factors scalar.

In case $w\ne1$, retract the right free product by killing $H$.
On the enlarged subgroup generated by the original list and $H$,
pull back the original sign character through this retraction and
multiply it by the character obtained by extending $\xi$ trivially
on the right free generators. The result has precisely the signs
needed in [the operator construction](one-slot-interpolation.md#the-setting).
The varying matrix $T$ is left multiplication, so commutes with $H$.

We will use a uniform statement for the **entire** product group.
As $N_0$ grows, projective matrices of all its nonidentity elements
on $V$ approach a fixed finite set $\mathcal B$ of nonscalar matrices.
Indeed for a nonempty reduced word in the powered alphabet, normalized
to matrix norm one, every limit with first and last letters prescribed
has image the first attracting line and row space the last attracting
covector line. For the image apply the neighborhood argument to two
independent test vectors outside all neighborhoods. It works with
arbitrarily small neighborhoods uniformly in word length. For the
row space use transposes in reverse order. The left attracting
covector of a letter annihilates its repelling vector, so the same
noncancellation and neighborhood argument applies over $\mathbb C$.
This gives finitely many projective rank-one limits. Allow the
terminal element of $H$ on the right and use the same description
for inverses. In the two factors take the limiting pair acting on
matrices by left and right multiplication. This operator is nonzero
with rank the product of the two ranks. If one word was nonempty
the rank is at most two. If neither was, keep the finitely many
nonidentity right actions of $H$ themselves. This proves the
uniform statement by compactness as in the
[earlier argument](ten-counter-hyperplane.md#a-group-with-finitely-many-limiting-matrices).
The limits are effective algebraic data. For any required open
neighborhood one can certify containment by shrinking the line
neighborhoods for the two test vectors and the two transposed tests
on normalized matrices, allowing zero images, then increasing
$N_0$ by the eigenvalue estimates. The compactness argument proves
that these finite real algebraic tests eventually succeed.

## Contact incidences for every time and word

Put $M=K^5$, $W=\ker\mathbf1^t$ and identify $V$ with $W$ by
$y\mapsto\sum_{i=1}^4 (J Z_0 y)_i(e_i-e_5)$, with
$$
 \ell=(1,1,1,1),\quad z_*=(0,1,-1,0)^t,\qquad
                        J=I+t_0 z_*\ell.
$$
Here $J$ is an integral shear for positive integer $t_0$. First choose
$Z_0\in\mathrm{GL}_4(K)$ so that $\ell'=\ell Z_0$ misses all the
left kernels of $B\in\mathcal B$, possible by density at $\sigma$.
For the pure return use
$$
 U=\alpha^{2b_0} U_*^a,\qquad
 U_*=\mathrm{diag}(\alpha^4,\alpha^2,\alpha^{10},\alpha^8,\alpha^6)
$$
with positive integers $a,b_0$. The orbit of $W$ has normals
spanning the dual by Vandermonde. Take $C$ to be all projective
points over $K$ in the contacts $W\cap U^{-k}W$, $k\ne0$.
In $y$ coordinates the contact rows are $n_k J Z_0$, where
$$
       n_k=(p^2,p,p^5,p^4)-p^3\ell,\qquad p=\alpha^{2ak}.
$$
Dividing by $t_0 n_k z_*$ gives $\ell'+O(1/t_0)$ at $\sigma$ uniformly
for $a\ge1$, $k\ne0$, since $p,p^5$ are the extremes.

The rows $\ell' h$ for $h\in H_+$ acting on $V$ are independent.
Indeed a nonzero $K$-linear combination of their right multipliers
is a nonzero quaternion by the displayed basis, hence invertible
by positivity at a real $\tau$. Thus its action cannot annihilate
$\ell'$. The determinant persists when different contact rows
replace $\ell'$ after normalization, provided $t_0$ is sufficiently
large. This proves (1) of the operator construction, counting
positions even if some projective points coincide.

Let $A_0 y=u^2 y u$ and let $P_*$ be the eigenbasis at $\sigma$ from
the four matrix units in order of increasing eigenvalues
$b^{-3},b^{-1},b,b^3$. Choose a fixed $Z\in\mathrm{GL}_4(K)$
and a large integer $q$ and take $A=Z A_0^q Z^{-1}$. Write $P_1=Z P_*$.
Require all entries in each of the following rows to be nonzero:
$$
       \ell' P_1,\qquad
       e_1^t P_1^{-1} B P_1,\quad e_4^t P_1^{-1} B P_1,\quad
                         \ell' B P_1\qquad (B\in\mathcal B).     \tag{8}
$$
The first and last rows impose proper exclusions by the choice of
$\ell'$. For the conjugacy rows each entry condition also excludes a
proper algebraic subset: since $B$ is nonscalar, choose $v$ with $v,Bv$
independent and a covector taking on $v$ the prescribed coordinate
pairing (zero or one) and nonzero on $Bv$. Match a basis vector and
the corresponding dual data to this vector and covector as in
[the conjugacy argument](ten-counter-hyperplane.md#separating-all-integer-positions).
Density at $\sigma$ gives all the finitely many open conditions.

Take $N_0$ sufficiently large for (8) to hold with uniform positive
lower bounds for the absolute entries when $B$ is replaced by any
nonidentity group matrix $g$ normalized to norm one. In eigenvector
coordinates the rows for positions $i$ of (2) in the operator
construction are
$$
      n_k J Z_0 P_1\,D_q^{-j}(P_1^{-1}g P_1)D_q^i,\qquad
      D_q=\mathrm{diag}(b^{-3q},b^{-q},b^q,b^{3q}).
$$
Here $g\ne1$ and $j$ is any integer for positions in $F$,
while $g=1,j=0$ for positions in $C$. Before the last diagonal
factor, after row scaling all entries have magnitudes between two
fixed positive constants $c_1,c_2$ when $q,t_0$ are sufficiently
large. Indeed at $j=0$ use $\ell' P_1$ and $\ell' g P_1$.
For $j>0$ divide also by $b^{3qj}$ to retain the first coordinate,
and for $j<0$ by $b^{3q|j|}$ to retain the last. The resulting
error is $O(1/t_0+b^{-2q})$ uniformly. For four different positions
$i$, the term of maximal exponent in the determinant pairs the
increasing positions and increasing exponents uniquely. Every other
exponent is smaller by at least two in units of $q$. Choose
$b^{2q}c_1^4>23c_2^4$. Thus four such rows cannot kill a nonzero
vector. This proves (2) for all words and indices.

For each $\tau$ all group matrices preserve $Q$, and the powers of
$A$ and their inverses are bounded since $A_0$ preserves $Q$. For
a homogeneous function on nonzero vectors divide by $Q$ to obtain
a projective function. The pullbacks then take exactly the form
of the operator construction, with shift weights
$Q(A^k y)/Q(y)$ uniformly bounded above and away from zero.
We may use one bound for the two places.

## The integer gate

Denote the identification above by $\iota$. In $M$ take
$$
 z=(1,1,1,1,-3)^t,\quad P_W=I-z\mathbf1^t,\quad
 \Lambda=\iota(L)\oplus\mathcal O_K z,\qquad
 D_*=\gamma\alpha^{2m_0} P_W,\qquad \gamma=-1+\sqrt2\,s .
$$
The projection has kernel $Kz$ since $\mathbf1^t z=1$. The scalar
$\gamma$ is a unit by relative norm $1+2\alpha=\alpha^2$.
Increase $q$ through suitable multiples so that $A$ preserves $L$
in both directions. Indeed $A_0$ is already a lattice automorphism,
and a high power is the identity modulo any prescribed integer.
Choosing that integer to clear the denominators of conjugation by
$Z$ gives the assertion for the power and its inverse. Likewise
choose $a$ a suitable multiple so that $U_*^a$ and its inverse preserve
$\Lambda$, using the two commensurable lattices $\Lambda$ and
$\mathcal O_K^5$. Explicitly if $c\mathcal O_K^5\subseteq\Lambda
\subseteq c^{-1}\mathcal O_K^5$, congruence to the identity modulo
$c^2$ suffices. These choices are compatible with the uniform
bounds for all large $q$ and every $a\ge1$.

Expand [(3) of the operator construction](one-slot-interpolation.md#three-projections-and-positive-coefficients).
For each pullback word take the corresponding matrix $G$ on $V$
in reverse product order and use the mixed entry $\iota G\iota^{-1}D_*$
with its indicated multiplicity. Use any of the stated lifts of
the projective finite group. All the matrices preserve the required
lattices and all the mixed entries map $\Lambda$ onto $\iota(L)$,
acting by automorphisms there. There is a single occurrence of
$\iota T\iota^{-1}D_*$ using the input word. In particular the list
is fixed in length. Although its fixed multiplicities can be very
large, no search bound depending on the input is used.

The identity term supplies $D_*$ among the mixed entries. By Chinese
remaindering on the distinct quadratic minimal polynomials of the
diagonal entries of $U$, the rational algebra contains the diagonal
coordinate projections and separate scalars from $K_0$ there.
Indeed the entries are distinct positive powers of $\alpha^2$ and
the conjugates are their reciprocals. Every off-diagonal entry of
$P_W$ is nonzero. Multiplying opposite off-diagonal matrix units
obtained by sandwiching $D_*$ gives the scalar $\gamma^2$ on each
diagonal after removing nonzero $K_0$ factors. Since $\gamma^2\notin
K_0$ this gives the whole field and then every matrix unit over it.

No finite place passes since $D_*$ has a unit eigenvalue. At the
complex place over $\sigma$ the pure term gives spectral radius
strictly above one on forms. At either real $\tau$ choose $b_0,m_0$
large enough that
$$
           \|U\|^2+2\sum_{\text{mixed entries }B}\|B\|^2<1 .
$$
This gives a uniform gap since the one varying quaternion action
is an isometry for $Q$ and all identifications are fixed. The return
is hyperbolic on the integer lattice. The construction makes all
these choices effective by finite algebraic tests and the uniform
bounds above.

## The two answers

Apply the [functional criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane).
At a contracting place the pullback sum of a homogeneous surplus on
$W$ is, after using the section of $D_*$ and dividing by $Q$ in $V$,
precisely the action of $\mathcal P$ on the ratio of the surplus to
$Q$. The common factor two in the criterion is immaterial.
The finite-dimensional space of ratios of quadratic forms to $Q$
is invariant under every pullback, including the weighted shift.

When $w\ne1$, case II supplies the ratio in the
[contact interpolation](one-slot-interpolation.md#exact-correction-and-positivity).
Multiplying by $Q$ gives a nonnegative surplus with quadratic sum,
since $\mathcal P1$ corresponds to a sum of pullbacks of $Q$.
The surplus is nonzero by (1) there. It vanishes at both ends of
every contact, as required.

When $w=1$, any surplus from the criterion has bounded ratio to
$Q$: its nonnegative term from $D_*$ is bounded by the quadratic
sum and $D_*$ has a linear section. Case I now makes the ratio a
quadratic ratio itself. Equality at contacts extends to real contact
subspaces by density. By the [quadratic contact lemma](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil)
this forces the surplus to be zero, since the orbit is not a pencil.
This excludes every contracting place.

The [rank certificate](2026-12-26-ranks.md#the-certificate-and-the-representation)
gives the co-recursively-enumerable upper bound, and the
[singular-letter result](partial-fitting.md#finiteness-and-the-obstruction)
gives multiplicity. This proves the theorem on twenty counters.

## A common invariant metric on forty counters

Extend $K$ to $K'=K(\sqrt\alpha)$, quadratic over $K$ by the real
places of $K$ where $\alpha<0$. The place used for incidence is
still over $\sigma$, and $K$ is dense there in $\mathbb C$.
The involution denoted by a bar fixes $K$ and negates $\sqrt\alpha$.
It is complex conjugation at each contracting place. Use
$H_*=\mathrm{diag}(1,-\alpha,-\alpha,\alpha^2)$ as Hermitian matrix
there. All the original norm-one quaternion actions over $K$
preserve it, since $K$ evaluates into the reals at those places.

Choose $Z$ in (8) over $K'$ with $\bar Z^t H_* Z=H_*$. This is
possible since the matrices with $\bar X^t H_*=-H_* X$ are dense
in all complex matrices at the incidence embedding. In fact
$H_* X=Y+\sqrt\alpha\,Z'$ with $Y$ skew and $Z'$ symmetric, both
over $K$, and the two parts can be approximated independently.
Cayley transformation gives the required density on the open set
with $I+Z$ invertible. Thus also $A$ preserves this same metric.
The estimates proving nonzero determinants at the chosen embedding
give independence over $K'$. In particular (1) still holds because
the four even rows were independent already over $K$ before passing
to the perturbed rows. No assumption of free action on all projective
points is needed.

Extend the lattices using $\mathcal O_{K'}$ and impose the congruence
conditions again. In $D_*$ replace $\gamma$ by
$\gamma'=\gamma(\alpha+\sqrt2\sqrt\alpha)$, a unit since the new factor
has relative norm one. The square $(\gamma')^2$ generates $K'$ over
$K_0$: in the basis $1,s,\sqrt\alpha,s\sqrt\alpha$ the product
$$
           (1-2\alpha-2\sqrt2\,s)
           (\alpha^2+2\alpha+2\sqrt2\,\alpha\sqrt\alpha)
$$
has all four coefficients nonzero. The extension is biquadratic over
$K_0$, so no nonidentity sign change fixes this product. The algebra
and place arguments therefore hold as before. At the contracting
places contact equality extends by complex density using $K'$.
Every relative matrix on $W$ is now an isometry of the same form
transported by $\iota$, proving the additional assertion.
