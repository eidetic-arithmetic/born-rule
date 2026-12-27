# One varying occurrence on ten counters

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

There are two independent operator proofs at this dimension. The [five-subspace proof](ten-counter-one-entry.md#five-subspaces) uses the arithmetic of the contracting unit to realize two character blocks. Here the operator lemma allows any positive algebraic reflection multiplier. It only requires incidence for the completed rows.

26 December 2026 · [Weighted contact lemma](weighted-contacts.md#what-can-be-rounded) · [Earlier one-entry theorem](one-slot-hyperplane.md#the-theorem) · [Earlier ten-counter theorem](ten-counter-hyperplane.md#the-theorem) · [Checks](check_one_on_ten.py)

## The result

For [integer gates on lists with an external return](odd-relations.md#one-variable-matrix), **existence of a probability law is co-recursively-enumerable complete with one varying occurrence on ten integer counters**. All the following hold together.

* The return is a fixed hyperbolic lattice automorphism. The list has fixed length and exactly one slot depends on the input, with coefficient one.
* The algebra is $M_5(\mathbb Q(\sqrt2))$. Every mixed map has the same fixed image hyperplane $W$ and complementary kernel line over the field, the same image lattice and an automorphism on that lattice. The hyperplanes in the orbit of $W$ are infinite in number and their normals span the full dual.
* No finite place passes, the two infinite-place spectral radii are uniformly separated from one on opposite sides and the alternatives are zero or multiple laws.

One may further require **one positive metric** preserved by all relative maps at each contracting place on **twenty counters**. In particular both dimensions of the [four-variable-matrix result](ten-counter-hyperplane.md#the-theorem) are attained with one occurrence.

The dimensional issue is already visible in the quaternion group. We need a finite set of transformations spanning all four quaternion directions, commuting with the variable and suitable for sign detection. Over the quadratic field a reflection completing the span has the wrong norm. Allowing this exact norm in the pullbacks saves the field extension. The [operator proof](weighted-contacts.md#the-operator) keeps the sign detection exact by averaging over **rotations only** there.

## Integral actions in the quadratic field

Write $K=\mathbb Q(\sqrt2)$, $\alpha=1+\sqrt2$, with $\sigma\alpha>1$ and $\tau\alpha<0$. Use the quaternion algebra $V$ over $K$ on $1,i,j,ij$ with
$$
                i^2=-1,\qquad j^2=\alpha,\qquad ji=-ij .
$$
Its norm $Q$ has diagonal $(1,1,-\alpha,-\alpha)$ and is positive at $\tau$. In particular every nonzero element of $V$ is invertible. Set
$$
       r=(1+i)/\sqrt2,\quad t=j,\quad
       u=\alpha+\sqrt2\,j,\qquad v_0=\alpha+\sqrt2\,ij .
$$
We have $r^4=-1$, $trt^{-1}=r^{-1}$ and $t^2=\alpha$. The projective right actions of $r,t$ form the dihedral group $H$ of order eight. The $\mathcal O_K$-span $L$ of $r^a t^b$, $0\le a<4$, $0\le b<2$, is an order containing $i,j$ and the inverses of $r,t$. It contains $u,v_0$ and their inverses since both have norm one. Use left and right multiplication, taking inverse right multipliers for a product action of two free groups. Choose the actual rotation and reflection letters to be right multiplication by $r,t$ themselves. At $\tau$ the pullbacks on functions homogeneous of degree two, after dividing by $Q$, use the factors $1$ and
$$
                        \omega=-\tau\alpha=\sqrt2-1 .
$$
The free group letters have factor one.

Use [the parity reduction](odd-relations.md#an-undecidable-parity-of-products), with inverses among the fixed letters as in [the positive-word reduction](common-hyperplane-undecidable.md#four-nonzero-coordinates-for-every-group-element). Its one variable $T$ is left multiplication and commutes with $H$. We require that adjoining $H$ on the right gives the free product of the right free group with $H$. Then a trivial input has a positive odd identity word using just the original letters. For a nontrivial input, retract the free product by killing $H$, pull back the original sign on the generated subgroup, and multiply by the character sending $r$ to $-1$, $t$ and all free generators to $1$. This gives precisely the second case of the [weighted lemma](weighted-contacts.md#what-can-be-rounded).

## Separating the words and both parity pairs

At $\sigma$ take
$$
 j=\sqrt\alpha\,\operatorname{diag}(1,-1),\qquad
 i=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad b=\alpha+\sqrt{2\alpha}.
$$
On projective lines $H$ acts by angle changes $\theta\mapsto\pm\theta+a\pi/4$ modulo $\pi$. Use distinct positive $k$ in each free factor and the same high power $N_0$ of the letters
$$
                         v_0 u^k v_0 u^{-k}v_0^{-1}.
$$
The signed eigenline slopes are the images of $\pm b^{-2k}$ under $z\mapsto(z+\lambda)/(1+\lambda z)$ with $\lambda=\sqrt{2\alpha}/\alpha$. They are distinct in $(\tan(\pi/8),1)$, since $\lambda>9/10$, $b>4$ and $\tan(\pi/8)=\sqrt2-1$. Thus all eight translates of all these slopes are distinct. The [free product and limiting-matrix argument](one-slot-hyperplane.md#free-words-in-the-presence-of-the-finite-group) now applies. More explicitly, move the finite letters to the right. The intervening powered letters are a reduced word in a finite alphabet of conjugates with disjoint signed eigenlines. High powers map the complement of the inverse neighborhood into the letter's own neighborhood by the ratio $b^{-2N_0}$. These conjugates are free, with trivial intersection with the finite group. This also works for transposes in reverse order, by nonvanishing of consecutive attracting covector and vector pairings.

Consequently at $\sigma$ all nonidentity projective matrices in the whole product group approach a fixed finite list $\mathcal B$ of nonscalar limits as $N_0$ increases, uniformly in the word. In each nonempty powered factor the image and row lines in a normalized limit are prescribed by the first and last letters, by testing two independent vectors in the preceding argument and its transpose. Include terminal elements of $H$. Multiplication on matrices on the two sides gives a nonzero operator of rank at most two if either factor limits to rank one.
 Otherwise keep the nonidentity elements of $H$. The action is faithful projectively since a scalar left-right action on all matrices forces both multipliers scalar. The estimates are effective by [the two test vectors and their transposes](ten-counter-hyperplane.md#a-group-with-finitely-many-limiting-matrices).

Use the coordinates, return and contact rows of [the one-entry construction](one-slot-hyperplane.md#contact-incidences-for-every-time-and-word) over our quadratic field. Thus $W=\ker\mathbf1^t\subset K^5$, $\iota:V\to W$ has matrix $J Z_0$ in the basis $e_i-e_5$, where
$$
 \begin{gathered}
 J=I+t_0 z_*\ell,\quad z_*=(0,1,-1,0)^t,\quad \ell=(1,1,1,1),\\
 U=\alpha^{2b_0}\operatorname{diag}(\alpha^4,\alpha^2,\alpha^{10},
                                      \alpha^8,\alpha^6)^a .
 \end{gathered}
$$
Let $C$ be the projective points of the contacts $W\cap U^{-k}W$, $k\ne0$. At $\sigma$ write $p=\alpha^{2ak}$ and $n_k=(p^2,p,p^5,p^4)-p^3\ell$. The rows $n_k J Z_0$ divided by $t_0 n_k z_*$ approach $\ell'=\ell Z_0$ with error $O(1/t_0)$ uniformly for every $a\ge1$ and $k\ne0$, since $p,p^5$ are the extreme powers.

For **either choice of parity in each of the two rows** of the weighted lemma, the four right multipliers in the selected pairs form a basis of $V$ up to nonzero scalars. Indeed in one row they span $K+Ki$ and in the other $(K+Ki)j$. The four rows $\ell' h$ are independent because a nonzero linear combination of their multipliers is invertible. Independence persists with four different normalized contact rows for large $t_0$.
 No point therefore has a whole contact pair in both rows. Fill the rows as in the lemma, so $C'\subseteq\bigcup_{h\in H}h^{-1}C$.

## Separating all shift positions after completing the rows

Take $A_0y=u^2yu$ and $A=Z A_0^q Z^{-1}$. Let $P_1=ZP_*$ with $P_*$ the basis of matrix units in order of increasing eigenvalues $b^{-3},b^{-1},b,b^3$ for $A_0$. Choose $Z_0$ so that $\ell' B\ne0$ for $B\in\mathcal B$, and choose $Z$ so all entries of
$$
 \ell'P_1,\quad \ell' B P_1,\quad
 e_1^t P_1^{-1} B P_1,\quad e_4^t P_1^{-1}B P_1
$$
are nonzero. These exclude only proper algebraic sets by the [conjugacy argument](ten-counter-hyperplane.md#separating-all-integer-positions). Both matrices can be chosen over $K$ by density. Increase $N_0$ so that the same bounds away from zero hold for the normalized matrices of all nonidentity group elements. In particular the bounds for $\ell'h P_1$ hold for each $h\in H$, including the identity.

For a visit to $C'\cup F_*$ at index $m$, the row in these coordinates is of the form
$$
        n_k J Z_0 h P_1 D_q^{-l}
               (P_1^{-1}gP_1)D_q^m,\qquad
        D_q=\operatorname{diag}(b^{-3q},b^{-q},b^q,b^{3q}).
$$
Here $h\in H$. For $C'$ take $g=1,l=0$. For $F_*$ use $g\ne1$ and arbitrary $l$. When $l=0$ the leading row before the last diagonal is $\ell' h g P_1$ up to scaling. The product $h g$ belongs to the whole group, possibly as the identity.
 Since $h$ ranges over a fixed finite set, normalizing $g$ or $hg$ changes bounds by at most a fixed factor. When $l>0$ or $l<0$, divide by $b^{3q|l|}$ to retain the first or last coordinate respectively. Use the corresponding conjugacy row for the normalized $g$. The errors are uniformly $O(1/t_0+b^{-2q})$.

Thus after row scaling the magnitudes just before $D_q^m$ are in some fixed $[c_1,c_2]\subset(0,\infty)$ for all large $q,t_0$. For four distinct positions the largest exponent in the determinant pairs increasing positions with increasing exponents. Its gap from every other exponent is at least two in units of $q$. Choose $b^{2q}c_1^4>23c_2^4$. This proves the required three-index bound, including the extra contacts from filling rows. At $\tau$ all powers of $A$ are bounded with bounded inverses because $A_0$ preserves $Q$. The shift weights $Q(A^k y)/Q(y)$ meet the hypothesis.

## The integer gate and the law

Take
$$
   z_*'=(1,1,1,1,-3)^t,\quad P_W=I-z_*'\mathbf1^t,\quad
   \Lambda=\iota(L)\oplus\mathcal O_K z_*',\quad D_*=\alpha^{2m_0}P_W .
$$
Choose $q$ and $a$ through sufficiently divisible multiples so $A$ and $U$ preserve their respective lattices in both directions. For $A$ take a power of $A_0$ congruent to the identity modulo the square of a common denominator of $Z,Z^{-1}$ on $L$. For $U$ use the same argument with the diagonal lattice and $\Lambda$, as in [the lattice step](one-slot-hyperplane.md#the-integer-gate). These choices preserve every preceding inequality.

For each word in [the operator (2)](weighted-contacts.md#the-operator) take its actual matrix $G$ in reverse product order with the indicated multiplicity and use $\iota G\iota^{-1} D_*$ as mixed map. The matrix $D_*$ occurs. The lattice and slot claims follow since all maps on $L$ are automorphisms. The diagonal entries of $U$ have distinct quadratic minimal polynomials with conjugates their reciprocals, so the rational algebra contains separate diagonal copies of $K$. Every off-diagonal entry of $D_*$ is nonzero, giving the full matrix algebra. The orbit assertion follows by Vandermonde. A unit eigenvalue of $D_*$ excludes every finite place. At $\sigma$ the pure term puts the spectral radius on forms above one. At $\tau$ increase $b_0,m_0$ until
$$
          \|U\|^2+2\sum_{\text{mixed }B}\|B\|^2<1 .
$$
This is uniform in the word since the only varying matrix on $V$ preserves $Q$.

By the [functional criterion](nonquadratic-images.md#an-exact-criterion-with-one-nonperiodic-hyperplane) the remaining question at $\tau$ is a nonnegative nonzero homogeneous surplus on $W$ agreeing at both contact ends and giving a quadratic mixed sum. Divide by $Q$ in $V$ and use the section of $D_*$. The sum on ratios is exactly $\mathcal P$ up to a common factor. The ratio is bounded for any admissible surplus by nonnegativity and the presence of $D_*$. The finite-dimensional space of quadratic ratios is invariant under $\mathcal P$.

On a nontrivial word the weighted lemma gives $a$ zero on the contacts, nonzero and nonnegative with $\mathcal P a=\mathcal P1$, so $Qa$ works. On a trivial word the lemma forces any admissible ratio to be quadratic divided by $Q$. Contact equality then holds on the real contact subspaces by density. The [quadratic contact lemma](hyperplane-spectrum.md#a-quadratic-surplus-can-live-only-on-a-pencil) forces zero since the orbit is not a pencil.
 The [finite rank test](2026-12-26-ranks.md#the-certificate-and-the-representation) gives the upper computability bound, and [the singular letter](partial-fitting.md#finiteness-and-the-obstruction) gives multiplicity whenever a law exists.

## One common metric on twenty counters

Extend once to $K'=K(\sqrt\alpha)$, quadratic by the sign at $\tau$. Use the positive real lift of $\sigma$ for incidence. At the complex lift of $\tau$ take the Hermitian metric with matrix $H_*=\operatorname{diag}(1,1,-\alpha,-\alpha)$. Replace the reflection multiplier $j$ by $j/\sqrt\alpha$. This has the same projective action and preserves the metric since $|\sqrt\alpha|^2=-\tau\alpha$ there. The divisor is a unit. The original norm-one multipliers preserve this metric as their coefficients are real at the contracting place.

Choose $Z$ satisfying $\bar Z^t H_* Z=H_*$ with bar negating $\sqrt\alpha$. At the selected real embedding these matrices are dense in the open set needed for the incidence estimates. Indeed $H_* X=Y+\sqrt\alpha\,Y'$ with $Y$ skew, $Y'$ symmetric over $K$ gives $\bar X^t H_*=-H_*X$, and at the real embedding these $X$ are dense in all real matrices. Use the Cayley transform on its open domain. Thus $A$ also preserves the common metric. Retain $Z_0$ over $K$. Independence of the four parity rows is witnessed by nonzero determinants over $K$ before extension, so remains valid. The eight-slot proof allows coincident slots. The weighted lemma now uses $\omega=1$.

Extend lattices to $\mathcal O_{K'}$, imposing the same congruences again, and in $D_*$ include the extra unit $\alpha+\sqrt2\sqrt\alpha$ of relative norm one. Its square generates $K'$ over $K$, giving the full algebra by multiplying opposite off-diagonal units as in [the twenty-counter metric construction](ten-counter-hyperplane.md#a-common-metric-on-twenty-counters).
 Both real places are excluded by the pure term. At the complex place use density of $K'$ in $\mathbb C$ for contact equality, and the proof is unchanged. All mixed restrictions differ there by isometries of the single transported metric.
