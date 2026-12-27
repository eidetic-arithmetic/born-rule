# One mixed map with a hyperplane image

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Line images](rank-one-lines.md#which-laws-exist) · [Ranked readings](2026-12-26-ranks.md#the-certificate-and-the-representation) · [A check on twelve counters](check_one_hyperplane.py)

## A decision including singular returns to the image

Let $K$ be a number field and $M=K^n$, $n\ge2$. A full integer lattice
in the rational space $M$ is preserved by two $K$-linear maps $U,D$.
Consider the [list problem](2026-12-26-all-paired.md#the-gate-and-the-criterion)
for
$$
            (x,y)\longmapsto (D(x+y),D(x-y),Ux,Uy).
$$
Assume that $U$ is nonsingular and has no eigenvalue of modulus one on
$M_{\mathbb R}$, that $W=DM$ is a $K$-hyperplane, and that the unital
**rational** algebra of $U,D$ is $\operatorname{End}_K(M)$.
The determinant of $U$ need not be a unit. Allow **every**
$D U^j:W\to W$ for $j\ge0$ to be singular.

**Theorem.** Existence on all lists is decidable. It is equivalent to
at least one of the following.

1. At a finite place of $K$, $U$ has unit determinant and every word
   involving $D$ is nilpotent on reduction on a stable local lattice.
2. At an embedding $\tau$ of $K$ where all eigenvalues of $U$ have modulus
   strictly below one, there is a positive definite form $F$ on $W$ with
   the following properties. Work at $\tau$, with real symmetric or
   complex Hermitian forms as appropriate. Put
   $$
       H(x)=2\sum_{j\ge0} F(DU^j x),\qquad B=F-H|_W.                \tag{1}
   $$
   Require
   $$
       B\ge0,\qquad B(v)=B(U^k v)\quad
       (k\ge0,\ v\in W\cap U^{-k}W).                                \tag{2}
   $$
   The subspaces in (2) are taken at the same embedding.

Whenever a law exists, two laws differ on a pair by the
[singular-image obstruction to uniqueness](partial-fitting.md#finiteness-and-the-obstruction).
The surplus $B$ can be essential, even with nontrivial intersections
in (2). The [example below](#a-sharp-transition-on-twelve-counters)
has rank three over a cubic field.

## Read the surplus on a whole orbit

The finite test gives the [local maximum rule](2026-12-26-noncentral-existence.md#sufficiency-and-finiteness).
Only finitely many primes need checking. Indeed for the order
$A=\mathbb Z[U,D]$ and the ideal $I$ spanned by words involving $D$,
we have $dA\subset I$ for some computable positive integer $d$ by
simplicity of the rational algebra and clearing denominators in an
expression for the identity. Away from $d$ uniform mixed decay is
then impossible. Test the reduced semigroup with a bit recording use of $D$.

For (1) the rows of the $D U^j$ span the dual, and the $U^j W$ span $M$,
already for $0\le j<n$. In fact the common kernel in the first assertion
and the span in the second are invariant, and generation of the full
algebra persists over the embedding. In particular $H$ is positive definite.
For $x\in M$ put $b(x)=B(v)$ if $x=U^a v$ for $v\in W$, $a\in\mathbb Z$,
and zero if there is no such representative. Evaluate at $\tau$.
By (2) this is well-defined and $U$-invariant. Then $f=H+b$ is positive
off zero, $f|_W=F$ and
$$
                f(x)-f(Ux)=2F(Dx).
$$
Polarization of $F$ gives the full joint balance, so normalizing $f$
on lists gives a law.

## A finite check for every intersection

Compute $H$ by solving $H-H\circ U=2F\circ D$, nonsingular as a linear
system on forms by contraction. Write $W=\ker a$ for a nonzero row $a$.
If $aU^k$ is proportional to $a$ for any $k>0$, (2) requires exactly
$B=0$ by iteration and contraction. This projective period test is finite.
In a Jordan basis all active components of $a$ must be left eigenvectors
in their blocks, and all ratios of active eigenvalues must be roots of
unity, as in the [projective test for lines](rank-one-lines.md#sufficiency-and-the-finite-tests).

Otherwise the two rows $a,aU^k$ are independent for every $k\ge1$.
On each triple of coordinate indices take the vector of signed two-by-two
minors, zero elsewhere. These vectors span the joint kernel, by fixing
any pivot pair. For $n=2$ the kernel is zero. Check on every pair of
these vectors that the bilinear or Hermitian pairing for $B$ agrees
before and after $U^k$. Extend $B$ by any fixed linear projection onto
$W$ when writing these expressions. Each difference is polynomial in
the entries of $U^k$ and their conjugates, of degree at most four.
It is therefore a matrix coefficient, or a sum of coefficients, of
powers of a fixed direct sum of tensor products of $U,\bar U$ of degrees
zero through four. By Cayley–Hamilton testing the first as many positive
indices as the dimension of this sum suffices. The remaining feasibility
problem is semialgebraic over real algebraic numbers.

## Get a whole hyperplane at one rank

Assume a law exists and test 1 fails. We first obtain a set $C$ of labels
of rank at most a fixed $\rho$, with its conserved nonnegative reading
$f$ at that rank, zero below. We need the following two facts.

* The $K$-spaces $X$ admitting a full integer lattice contained in $C$
  together span $M$.
* On one such lattice $g(x)=f(Dx)$ is a **nonzero** quadratic form.

Here full means spanning $X$ over $\mathbb Q$. We spell out the use of
[the bounded-rank argument for lines](rank-one-lines.md#bounded-ranks-on-a-union-of-lines),
since the intermediate images can have any rank. Apply the
[lattice lemma](2026-12-26-noncentral-existence.md#a-lattice-allowing-a-long-inverse-at-the-end)
using $dA\subset I$ as above. For any large $h$ it gives a full stable
lattice $L$, $b=O(h+1)$ and $\Gamma=U^{-b}L$ with
$\Gamma\subset U^{-b}I^h\Gamma$. As in the line proof take $O(h+1)$
words $P_i$ with at least $h$ mixed steps such that
$\Gamma\subset\sum_i U^{-b}P_i\Gamma$. Independent columns for the initial
index bound come from a fixed word expression for $d$ raised to the
$h$th power. The sum of the $P_i$ images spans $M$. Fix a real right
inverse for **their sum map** and apply it to $U^{-N}v_+$ and $U^Nv_-$
for the expanding and contracting parts of $v$. These tend to zero
uniformly on the unit ball. After rounding in the kernel as in the
line proof, one writes each $v\in\Gamma$ as a sum
of at most $2^h$ terms $U^j P_i z$ with $-N\le j\le N$, $z\in\Gamma$,
$\|z\|\le\|v\|/4+O(1)$, using the slots $j=-b,\pm N$.

The [two-halves induction](2026-12-26-noncentral-existence.md#how-to-control-a-backward-step-by-two-forward-experiments)
gives a greatest rank $\rho$ on $\bigcup_i\bigcup_{j\ge -N} U^j P_i\Gamma$.
Indeed the first $h$ mixed steps assemble the short sum to bound
the rank of $P_i v$. For a predecessor $U^{-k}P_i v$, bound its mixed
output using the two shorter halves of $v$, and its pure output using
the preceding bound. Each of these groups is a full lattice on its
$K$-space. The reading at $\rho$ is defined on $C$ by the
[rank theorem](2026-12-26-ranks.md#the-certificate-and-the-representation)
on rational labels, using common denominators on every finite test.
Joint and separate splits give the parallelogram identity for $g$ on
each additive subgroup of $C$. If $g$ vanished on all the displayed
groups, the first mixed level of each short-sum tree would have zero
mixed total, since all preceding pure steps stay in the groups. This
would give $f(P_i v)=0$ for all $i,v$, and then zero on all the groups
by the split equation, contrary to attainment. This proves both facts.

Call the spaces in the first fact admissible. If $X,Y$ are admissible
so are $UX$ and $D(X+Y)$, by applying the gate to the two lattices.
We claim **$W$ is admissible**. Let $s$ be the greatest admissible
dimension over $K$. If $s\ge n-1$, take the whole space or use a second
space outside a maximal hyperplane and apply $D$ to the sum.

Suppose $s<n-1$. Every admissible $s$-space $X$ contains the line
$\ker D$. Otherwise $DX$ has dimension $s$, forcing all admissible $Y$
into $D^{-1}DX=X+\ker D$ by maximality, contrary to spanning. Two
distinct admissible $s$-spaces have sum of dimension $s+1$ and its
image by $D$ is again an admissible $s$-space. Their entire family spans
$M$. Indeed $U$ preserves its span, and for each $X$ we can take any
admissible $Y$ outside $X$ to see that $DX$ lies in an admissible
$s$-space. Thus the span is invariant.

Consequently the $s$-spaces all contain the same $(s-1)$-space $R$.
To see this fix two of them, $X,Y$, and take $Z$ outside $X+Y$. Its
two intersections of dimension $s-1$ with $X,Y$ must coincide, since
otherwise they span $Z$. Hence $Z$ contains $R=X\cap Y$. This handles
all spaces outside $X+Y$, and those inside meet $Z$ in $R$. Now
$D^{-1}R$ has dimension $s$, since $R$ lies in an image $D(X+Y)$.
It is contained in the sum of **every** distinct pair because each
sum contains $\ker D$ and its image contains $R$. The intersection of
the three sums from $X,Y,Z$ is just $R$, a contradiction.

## Gluing the quadratic restrictions

Use the convention that an identity on fixed rational vectors may be
evaluated at all sufficiently divisible positive integers $t$, meaning
all multiples of some positive integer depending on the vectors and
the finitely many steps in use. This puts the arguments in the chosen
lattices. Put
$$
                  X_j=U^j W,\qquad Y_j=D X_j\subset W
                       \quad(j\ge0).
$$
On each $Y_j$ there is a positive semidefinite real quadratic form $F_j$
such that $f(ty)=t^2 F_j(y)$ for every $y\in Y_j$ with the convention
above. Indeed $g$ on a lattice in $X_j$ is quadratic and vanishes on
the kernel of $D$ there, so it descends. These forms agree on overlaps.
Further, for $y\in Y_j$, $z\in Y_l$, operating on lifts in $X_j,X_l$
and subtracting the pure contributions gives
$$
       f(t(y+z))+f(t(y-z))=2t^2(F_j(y)+F_l(z)).                    \tag{3}
$$
This only uses lifts separately in $C$. The sum of the lifts need not
belong to $C$.

If one $Y_j=W$ we already have a form on all of $W$. Otherwise
$\ker D$ is in every $X_j$, so the $Y_j$ are hyperplanes in $W$,
with the same incidence relations as the $X_j$ after quotienting out
$\ker D$. In particular $Y_0\ne Y_1$ since $UW=W$ would contradict
simplicity. Choose a fixed $K$-linear decomposition of $w\in W$ as
$y+z$ from $Y_0,Y_1$. Equation (3) gives
$$
               0\le f(tw)\le t^2 Q_+(w),\qquad
                 Q_+(w)=2F_0(y)+2F_1(z).                         \tag{4}
$$
Use $Q_+=F_j$ if $Y_j=W$. Some $F_j$ is nonzero. Otherwise (4) and
the nonzero quadratic $g$ found above contradict one another on
multiples of a vector where $g$ is positive.

Suppose $Y_0,Y_1,Y_l$ have independent normals for some $l$. Then $f$
again agrees with a form on $W$ at sufficiently divisible multiples.
Extend $F_0,F_1$ to a single real quadratic form $Q$ on $W_{\mathbb R}$
by freely specifying the cross term between complements of $Y_0\cap Y_1$.
Write $p_t(w)=f(tw)/t^2-Q(w)$. Equation (3) says
$p_t(y+z)+p_t(y-z)=0$ for $y\in Y_0,z\in Y_1$. Add the same $r/2$
to both $y$ and $z$, $r\in Y_0\cap Y_1$. This leaves the difference
unchanged, so $p_t(w+r)=p_t(w)$ at the common multiples. Project $W$
onto $Y_l$ by a $K$-linear projection $\pi$ along a line in $Y_0\cap Y_1$
outside $Y_l$. We have proved
$$
             f(tw)/t^2=Q(w)+(F_l-Q|_{Y_l})(\pi w).                \tag{5}
$$
Thus the unknown cross terms are fixed by one more hyperplane.
Nonnegativity on rational vectors implies positivity in the weak sense
on the whole real space.

## Choose a contracting embedding

For $x\in W$ define on its realification
$$
              G_h(x)=2\sum_{0\le j<h} F_j(D U^j x).
$$
Splitting $tx$ through $h$ pure steps gives, for every fixed rational
$x$ at sufficiently divisible multiples,
$$
                f(tx)=t^2 G_h(x)+f(tU^h x).                       \tag{6}
$$
Hence $G_h$ increases to a form $G\le Q_+$ by (4), with $G|_{Y_l}\le F_l$
for all $l$. These inequalities hold as forms by rational density.
Choose a nonzero diagonal infinite-place block of a nonzero $F_l$,
possible by positivity. Restrict all the forms to that place and, in
the complex case, average over multiplication by common unit complex
scalars to make them Hermitian. This preserves the inequalities and
nonvanishing of that block. All spaces and maps used here are over $K$.
Write $\tau$ for the embedding and keep the same symbols for these blocks.

In fact $G>0$ on $W$ there. The form $G$ is nonzero since $DU^l$ maps
$W$ onto $Y_l$ and $F_l\ne0$. If $N=\ker G$, then $D U^j N\subset N$
for every $j$ by $G|_{Y_j}\le F_j$ and the sum for $G$. The span of
all $U^j N$ is invariant under both letters. If nonzero, it is the
whole component and its image by $D$ forces $N=W$, impossible.
Now $G(D U^j x)\le F_j(D U^j x)\to0$ for $x\in W$. Thus
$D U^j|_W\to0$. The spanning assertions for the columns $U^a W$ and
the rows of $D U^b$ imply $U^j\to0$ on this entire component, by
applying the estimate with $j+a+b$. This is exactly the contraction
required in test 2.

If a single form $F$ on $W$ was obtained directly or by (5), take its
block at $\tau$ in the same way. We have $F\ge G>0$, $F|_{Y_j}=F_j$
and $H|_W=G$ for (1). On $W\cap U^{-k}W$, (6) gives
$F(x)=G_k(x)+F(U^k x)$, first as a real identity on the rational
subspace and then on its block. Subtract $G(x)=G_k(x)+G(U^k x)$
to get (2).

## The remaining pencil of hyperplanes

It remains to treat the case where all $Y_j$ are hyperplanes with normals
spanning dimension two. The $X_j$ then also form a pencil. Put
$R=\bigcap_{j\ge0}X_j=W\cap UW$. This is a $U$-invariant space of
codimension two in $M$ and contains $\ker D$. On $Y_l$ put
$B_l=F_l-G|_{Y_l}\ge0$ at $\tau$.

For every $x\in Y_l$ and $h$ such that $U^h x\in W$, (4) and (6) give
$$
               F_l(x)\le G_h(x)+ Q_+(U^h x).                      \tag{7}
$$
As before, obtain this inequality on the rational intersection, extend
as forms, then take the block. If $U^kW=W$ for some positive $k$, take
$h$ through its multiples. By contraction (7) gives $B_l=0$ everywhere
on $Y_l$. Take $F=G$.

Otherwise $W\cap U^{-k}W=R$ for every $k>0$. Taking $h\to\infty$ in
(7) on $Y_l\cap R$ gives $B_l=0$ there. A positive semidefinite form
vanishing on a subspace kills its cross terms too. Consequently each
$B_l$ is a nonnegative scalar times $|\lambda|^2$ on $Y_l$, where
$\lambda$ is any fixed nonzero linear functional on $W$ with kernel $R$.
All these scalars coincide. Indeed $DR$ is contained in every $Y_l$
and is not contained in $R$, since otherwise the nonzero proper $R$
would be invariant under both letters. The forms agree on $DR$.
Thus $F=G+c|\lambda|^2$ for the common scalar $c$ extends all $F_l$.
Here too $H|_W=G$, and the surplus vanishes at every contact with
positive time. This proves (2) and completes the theorem. $\square$

## A sharp transition on twelve counters

Take the real root $\alpha$ of $X^3-2X^2+X-1$ and the lattice
$\mathbb Z[\alpha]^4$. This is the [cubic unit from the line example](rank-one-lines.md#a-six-counter-law-missed-by-every-conserved-form).
For an integer $m\ge0$ set
$$
 U=\operatorname{diag}(\alpha,\alpha^2,\alpha^3,\alpha^4),\qquad
 D=\alpha^m
 \begin{pmatrix}
 1&1&1&1\\1&1&1&1\\1&2&1&1\\1&1&2&2
 \end{pmatrix}.
$$
Then **no law exists through $m=6$ and multiple laws exist for every
$m\ge7$**. None of the latter is given by a nonzero conserved positive
semidefinite form.

Indeed the distinct powers on the diagonal generate the cubic field
and have distinct minimal polynomials, by the unique expanding root
of each. Thus the algebra contains the diagonal fields independently,
and all off-diagonal matrix units follow from $D$. The image is
$W=\{x_1=x_2\}$ and the kernel is spanned by $e_3-e_4$. All $U^jW$
contain this line and no positive power returns $W$ to itself.
All the contacts are $R=\{x_1=x_2=0\}$. At finite places the trace
of $D$ excludes all primes except five. In characteristic five, if
$\operatorname{tr}(DU^j)$ vanished for $0\le j\le3$, group the four
powers $\alpha,\ldots,\alpha^4$ by their equal residues. Vandermonde
invertibility would make each group sum of coefficients from $1,1,1,2$
zero modulo five. Thus all four residues coincide, forcing $\alpha=1$
on reduction, impossible by its polynomial. This excludes test 1.

Write $z=\tau\alpha$ at the complex place, $\beta=|z|^2=1/\alpha$.
Use the three coordinates $(x_1,x_3,x_4)$ on $W$. Write $P$ for the
inclusion duplicating the first entry and $E$ for the rows $1,3,4$
of $\alpha^{-m}D$. The positive linear map
$$
     T_m F=2\sum_{j\ge0}F\circ(D U^j P)
$$
is the restriction of $H$ to $W$ in these coordinates. For $m\le6$
the $j=0$ term alone precludes $F\ge T_m F$ for positive definite $F$.
Indeed $EP$ has eigenvalue $(5+\sqrt{21})/2>9/2$ and
$2\beta^6(9/2)^2>1$.

For $m=7$ the [rational check](check_one_hyperplane.py) gives the
entrywise bound
$$
       \frac{2000\beta^7}{|1-\bar z^p z^q|}\le C_{pq}
       \quad (1\le p,q\le4),\qquad
 C=\begin{pmatrix}
 91&39&30&35\\39&58&40&34\\30&40&48&40\\35&34&40&44
 \end{pmatrix}.
$$
It uses $0.56984<\beta<0.56985$ and the traces of the first three powers
from $z+\bar z=2-1/\beta$. With $\odot$ denoting entrywise multiplication,
take
$$
 J=\begin{pmatrix}40&15&14\\15&11&10\\14&10&11\end{pmatrix}.
$$
The matrix $1000J-P^T(C\odot(E^TJE))P$ has every entry at least 361.
Summing each geometric series in $T_m$ first, we see that for $m\ge7$
the condition $|F_{ab}|\le J_{ab}$ gives
$|(T_m F)_{ab}|\le (P^T(C\odot(E^TJE))P)_{ab}/1000<J_{ab}$.
Thus $T_m$ strictly contracts in the entrywise weighted maximum norm.

Use $B(x)=|x_1|^2$ on $W$ and take $F=\sum_{r\ge0} T_m^r B$.
The form is positive definite already from $T_m B$, since the rows
$(z^j,z^{2j},z^{3j},z^{4j})$ for $0\le j<4$ span by Vandermonde.
Its surplus is exactly $B$, zero on $R$. This passes test 2.
Any conserved nonzero positive semidefinite form would vanish on the
expanding real summand by inverse iteration and have zero cross terms
there. Averaging its complex block over scalar phases preserves a
nonzero form. Telescoping along pure powers would then give a fixed
point of $T_m$ on $W$, necessarily zero, which by that same telescoping
forces the entire form to vanish. This proves the claims.
