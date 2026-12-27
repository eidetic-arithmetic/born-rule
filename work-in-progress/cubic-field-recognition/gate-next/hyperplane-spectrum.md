# Which moving hyperplanes can keep a surplus?

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [One mixed hyperplane](one-hyperplane.md#a-decision-including-singular-returns-to-the-image) · [Line images](rank-one-lines.md#which-laws-exist) · [The full path sum](forward-images.md#collect-all-paths-before-taking-the-limit)

## The spectral test

Let $M=K^n$ for a number field $K$, $n\ge2$. All maps below preserve
a full lattice over $\mathbb Z$. Use the [paired list gate](2026-12-26-all-paired.md#the-gate-and-the-criterion)
with nonsingular hyperbolic return $U$, one mixed map $D$ with image
a hyperplane $W$, and any number of additional mixed maps $D_i$ of
rank one over $K$, with image lines $L_i$. Write $\mathcal P$ for the
indexed mixed family, including $D$. Assume the unital rational algebra
of the letters is $\operatorname{End}_K(M)$ and **$UW\ne W$**.
This last condition is automatic with only $D$.

At each infinite place take the real linear operator on symmetric or
Hermitian forms
$$
              \Phi(Q)=Q\circ U+2\sum_{A\in\mathcal P} Q\circ A,
              \qquad r=\operatorname{spr}(\Phi).
$$
Use the following two geometric conditions over $K$.

* **Pencil.** The $U^kW$ for $k\in\mathbb Z$ are infinitely many distinct
  hyperplanes containing a common subspace of codimension two in $M$.
* **Free line.** Some $L_i$ has infinite projective orbit and
  $U^k L_i\not\subset W$ for every $k\in\mathbb Z$.

**Theorem.** There is a law on all lists exactly when at least one of
the following occurs.

1. At a finite place of $K$ the determinant of $U$ is a unit and all
   words involving a mixed letter are nilpotent on reduction.
2. At an infinite place $r=1$.
3. At an infinite place $r<1$ and either the pencil or the free line
   condition holds.

In particular for **a single mixed letter of corank one** there is only
a spectral-radius comparison per infinite place. Strict inequality works
exactly for an infinite pencil. With arbitrary extra line images,
[apply effective Skolem in both directions](integer-orbit-tests.md#the-line-test-is-decidable)
to decide the free line condition. The dimension of the span of the normals is computed
with the first $n$ powers, and projective periodicity by the
[Jordan test](one-hyperplane.md#a-finite-check-for-every-intersection).
The finite-place test is finite as in the same paper. All positive
cases give at least two laws by [singularity](partial-fitting.md#finiteness-and-the-obstruction).

## A quadratic surplus can live only on a pencil

Here $U$ acts on a real or complex vector space and $U^k\to0$ as
$k\to+\infty$. Suppose $B\ge0$ on $W$ is a nonzero symmetric or Hermitian
quadratic form and
$$
                 B(x)=B(U^k x)\quad (x\in W\cap U^{-k}W,\ k>0).     \tag{1}
$$
Then the orbit of $W$ is an infinite pencil and $B$ is a positive
multiple of the squared modulus of a functional on $W$ annihilating its
common intersection. Conversely every such form works.

Indeed periodicity would kill $B$ by iteration. Write $W=\ker a$.
The $(n-2)$-spaces $W\cap U^{-k}W$ can have only one accumulation point.
Every such limit is contained in $\ker B$ by contraction and (1).
Thus $B$ has rank one, and the spaces converge to $R=\ker B$.
Every projective accumulation point of the rows $aU^k$ therefore
annihilates $R$. Their span $E$ is $U$-invariant for the right action,
by invertibility and shifting the sequence in either direction. It has
dimension at most two. If the dimension is two, $E$ is the annihilator
of $R$, contains $a$ and contains its entire orbit. If it is one, its
generator $\ell$ is a left eigenvector, independent of $a$ by
nonperiodicity. Then $B$ is proportional to $|\ell|^2$ on $W$.
Since the eigenvalue has modulus less than one, (1) forces
$W\cap U^{-k}W\subset\ker\ell$ for **every** $k>0$. Again all normals
are in the annihilator of $R$. This proves the claim, including the
converse since all positive-time intersections then equal $R$.
The dimension and period conditions are unchanged by embedding $K$.

## A positive operator and the orbit condition

At each embedding $\Phi$ has a positive definite eigenform $Q$ of
eigenvalue $r>0$. Indeed apply Brouwer to $\Phi$ followed by trace
normalization on positive semidefinite forms of trace one. The norming
trace is positive by invertibility of $U$. The kernel of an eigenform
is invariant under all the letters, hence zero by the full algebra
hypothesis. In the order norm given by $-cQ\le F\le cQ$, positivity
bounds the operator norm by the eigenvalue, proving it equals $r$.
The trace adjoint has a positive definite eigenmatrix at the same
eigenvalue by the identical argument on the adjoint letters.
If $r\le1$, then $U^k\to0$. Indeed $Q\circ U\le Q$ and hyperbolicity
excludes equality in modulus for an eigenvalue.

Suppose that at such a contracting embedding we prescribe positive
semidefinite forms $B_X$ on $X=W,L_1,\ldots,L_m$ with
$$
             B_X(x)=B_Y(U^k x)
       \quad(x\in X,\ U^k x\in Y,\ k\in\mathbb Z).                 \tag{2}
$$
A nonzero family exists exactly under the pencil or free line condition.
Necessity for $B_W\ne0$ is (1). If $B_W=0$, any line with nonzero
surplus must avoid $W$, and periodicity kills its surplus by contraction.
Conversely on a free line take a positive form and transport it to all
other listed lines on its orbit, with zero elsewhere. In an infinite
pencil take the form from (1), transport it to all lines hitting $W$,
and put zero on the other lines. Agreement at different hits follows
from (1), so these prescriptions are consistent.

Condition 1 gives the [local maximum rule](2026-12-26-noncentral-existence.md#sufficiency-and-finiteness).
Condition 2 gives $Q$ itself. In condition 3 take a nonzero family from
(2) and set
$$
        S=2\sum_{A\in\mathcal P} B_{AM}\circ A,\qquad
        H=\sum_{j\ge0}\Phi^j(S).
$$
Then $S\ne0$, $H=\Phi(H)+S$, and $H$ is positive definite by invariance
of its kernel. Read $f=H+b$ on rational vectors, using the embedding,
where $b$ is the $U$-invariant extension of the prescribed values and
zero on orbits missing the listed spaces. The split equation holds
because $H-H\circ U=2\sum_A (H|_{AM}+B_{AM})\circ A$. Each mixed
contribution is quadratic, so the joint operation preserves the sum
of $f$. Normalization proves sufficiency.

For necessity it now suffices to obtain at some contracting embedding
a nonzero form $H\ge0$ with $H=\Phi(H)+S$ for a family as in (2).
Pairing with the positive definite adjoint eigenmatrix then gives $r=1$
if the family vanishes and $r<1$ otherwise. With a single mixed letter
this already follows from the [one-hyperplane theorem](one-hyperplane.md#a-decision-including-singular-returns-to-the-image)
and its formula for $H$. Below we derive the spectral test directly with extra lines.

## Separate the line terms before gluing

Assume a law exists and condition 1 fails. Use the [bounded-rank construction](one-hyperplane.md#get-a-whole-hyperplane-at-one-rank)
and call a $K$-space admissible when it has a full lattice of labels
of rank at most $\rho$. It gives admissible spaces spanning $M$, and
on a lattice in one of them the reading
$$
                      g(x)=\sum_{A\in\mathcal P} f(Ax)
$$
is a nonzero positive semidefinite quadratic form. Here $f$ is the
conserved reading at $\rho$. These two assertions use only the ideal
generated by all mixed letters, the short words and the split equation.
The tree takes whichever mixed letter occurs at each step. Zero total
mixed weight at the first level kills each of its mixed outputs.

The maximal-dimension argument in that proof still yields an admissible
$W$. For clarity, if the maximum $s$ is below $n-1$, each maximal $X$
contains $\ker D$ as before. For **any** admissible $Y$ outside $X$,
$D(X+Y)$ is another admissible $s$-space. Thus the span of the maximal
spaces contains $DY$ for every admissible $Y$, including $Y\subset X$
by first choosing one outside $X$. It contains $W$ by spanning, and
is $U$-invariant, hence all of $M$ since $UW\ne W$. The same three
pairwise sums now contradict the dimension of $D^{-1}R$ in the cited
proof. Finally $W+UW=M$, so every mixed image is admissible, as is
each nonnegative pure translate.

For each $A$ and $y\in AM$ choose $x\in W$, $z\in UW$ depending
$K$-linearly on $y$ with $A(x+z)=y$. On sufficiently divisible
multiples $t$ the joint operation gives
$$
                 f(ty)\le 2g(tx)+2g(tz).                          \tag{3}
$$
Indeed this is the total mixed weight and contains the indicated
output. The right side is bounded by a constant times the squared
Euclidean norm of $ty$ over all places, since $g$ is quadratic on the
two chosen lattices. The same bound holds for $f(tU^j y)$, $j\ge0$,
by splitting. These estimates also hold for any $t\in K$ putting the
vectors in the lattices used.

Choose an infinite place $\tau$ with a nonzero diagonal block of $g$
on the initial nonzero lattice. Take the [simultaneous scalar averages](rank-one-lines.md#average-the-scalar-on-all-the-lines-at-once)
of $f(ty)/|\tau t|^2$ for all $y$ in the countable union of the mixed
images and their forward pure translates. At stage $s$ average over
products of the first $s$ elements of $K^\times$ with independent
exponents uniform from $0$ to $s-1$, multiplied by a common scalar.
Choose that scalar by archimedean approximation to make the ratios
$|\sigma t|/|\tau t|\le1/s$ at all other places on the finite support
and its first $s$ translates. Multiply further by a common positive
integer to meet the lattice conditions for the first $s$ tests on
vectors, lifts, translations and identities. Each fixed finite test
is then available eventually. Inequality (3) gives bounded averages,
including on the translated supports. Pass to a common subsequence
and denote the limits by $p(y)$. Translation of one exponent changes
total variation by at most $1/s$, giving
$$
                 p(cy)=|\tau c|^2 p(y)\qquad(c\in K).
$$

Write $q(x)=\sum_A p(Ax)$ for all $x\in M$. On any of the admissible
lattices in use and their rational spans this is the diagonal block
of $g$ at $\tau$, averaged over phases in the complex case. Indeed
all other blocks disappear, and the mean of $\tau t/\overline{\tau t}$
tends to zero by translating by one fixed scalar with nonreal image.
In particular $q$ is nonzero somewhere. On each line $p$ is Hermitian
or real quadratic by its scalar homogeneity. Subtract all the line
terms from $q$. Thus on every $X_j=U^j W$, $j\ge0$, $p(Dx)$ is quadratic.
It descends to a positive semidefinite form $F_j$ on $Y_j=D X_j$.
Here and below positivity and identities of forms extend from the dense
embedded $K$-vectors.

For $y\in Y_j,z\in Y_l$ the joint operation on lifts in $X_j,X_l$
gives
$$
              p(y+z)+p(y-z)=2F_j(y)+2F_l(z).                      \tag{4}
$$
Indeed each extra line term cancels by its own parallelogram identity
after averaging. The bound (3) gives $p(y)\le C\|\tau y\|^2$ on each
mixed image with a fixed constant, by the same block calculation.

## Lower bounds on every mixed image

For each mixed image $X$ the form
$$
              G_X(x)=2\sum_{j\ge0} q(U^j x)\le p(x),\qquad x\in X,
$$
converges as a form. The inequality follows by telescoping the averaged
splits, and the quadratic upper bound just proved gives convergence
on the entire component. Every $G_X$ is positive definite there.
In fact with $N_X=\ker G_X$ we have
$$
                     A U^j N_X\subset N_{AM}
                \quad(A\in\mathcal P,\ j\ge0).
$$
To see this, on $U^j X$ bound $G_{AM}(Ay)\le p(Ay)\le q(y)$ on the
dense set and extend the outside quadratic forms. Put
$S=\sum_{X,j\ge0} U^j N_X$ with $X$ ranging over the mixed images.
For each **fixed** $A$ the displayed inclusions give $AS\subset N_{AM}$.
Thus $S$ is invariant under every letter. If nonzero it would be the
whole component, giving $AM=AS\subset N_{AM}$ for each $A$.
Hence all $N_X=X$. Then $q$ would
vanish on $W$ and $UW$. Applying (3) after averaging would give
$p=0$ on every mixed image, contradicting nonvanishing of $q$.
This proves definiteness. As $G_W(D U^j x)\le q(U^j x)\to0$ on
$W$, the mixed rows of $D$ see decay there. The same argument with
**all** $A$ and $X$ gives $A U^j|_X\to0$. The columns of the $U^a X$
span $M$ and the rows of the $A U^b$ span its dual by irreducibility.
Consequently $U^j\to0$ at $\tau$.

## Compare the next mixed step with a positive eigenform

Let $Q$ be the positive definite eigenform of $\Phi$ at $\tau$. We have
$p(x)\ge cQ(x)$ on **every** mixed image, with one $c>0$, from the
finitely many positive definite lower bounds $G_X$. Suppose $r>1$.
The eigenform equation summed along the pure path gives
$$
        2\sum_{j\ge0}\sum_A Q(AU^j x)
                 =Q(x)+(r-1)\sum_{j\ge0}Q(U^j x)\ge rQ(x).
$$
But $p(x)\ge 2\sum_{j\ge0}\sum_A p(AU^j x)$ on the mixed images by
the averaged split. Thus we may replace $c$ by $rc$ and iterate,
a contradiction. This proves $r\le1$ without any gluing assumption on
the individual mixed readings. If $r=1$, or a pencil or free line is
available, the necessity proof is complete.

Suppose then that neither geometric condition holds. We show $r=1$.
If $U^kW=W$ for some $k>0$, then $p=G_W$ on $W$ by telescoping along
multiples of $k$ and using $p(U^{mk}x)\le C\|\tau U^{mk}x\|^2\to0$.
Otherwise $p$ on $W$ is also a quadratic form. Indeed if some $Y_j=W$
this is immediate. In the other case all $X_j$ contain $\ker D$, and
their normals span dimension at least three by the failure of the
pencil condition. Their images $Y_j$ therefore also have three independent
normals in $W$. Apply [the simultaneous half-translation](one-hyperplane.md#gluing-the-quadratic-restrictions)
to (4), starting with $Y_0,Y_1$ and a third independent one. This
proves the assertion over the embedded field, with a continuous
quadratic extension.

Now $q$ on all of $M$ is quadratic. Put
$H(x)=2\sum_{j\ge0}q(U^j x)$, convergent by contraction.
The restrictions $B_X=p|_X-H|_X$ are positive semidefinite forms.
They agree as in (2) by telescoping the averaged splits, first on the
embedded rational subspaces and then by density. Hence they all vanish
by the failure of both geometric conditions. Consequently $H=\Phi(H)$,
and $H$ is nonzero since $H|_W=G_W>0$. Pairing with the positive
definite adjoint eigenmatrix gives $r=1$ as required. $\square$

## Further mixed maps of arbitrary rank

Keep the full algebra and the moving hyperplane $W=DM$. Allow the
remaining mixed maps to have **any** ranks. If no finite place passes,
existence requires $r\le1$ at some infinite place. In fact the proof
through (3), the scalar averages and the lower bounds $G_X$ use no
rank-one condition. Define $q$ as the sum of all the averaged mixed
readings. It is quadratic on each admissible space in use, and nonzero
somewhere. Skip only the subtraction of the line terms and (4).
The comparison with the eigenform then applies unchanged.

This gives two more exact tests when no finite place passes.

* Suppose $W$ has infinite pencil orbit with common intersection $R$
  and every mixed image projects to dimension at most one in $M/R$.
  Then existence is equivalent to $r\le1$ at some infinite place.
  For $r<1$ put a positive quadratic form on the line $W/R$ and transport
  it along its projective orbit in $M/R$. Put zero on all remaining
  vectors. The return acts on this quotient since $R$ is invariant.
  The resulting function pulled back to $M$ is invariant under $U$
  and quadratic on every mixed image. Use its restrictions in (2)
  and the same convergent series for $H$.
* Suppose each mixed image $X$ has $U^{k_X}X=X$ for some $k_X>0$.
  Then existence is equivalent to $r=1$ at some infinite place.
  Indeed the averaged reading $p$ agrees with $G_X$ there, by the
  quadratic upper bound on $X$ and contraction along the multiples
  of $k_X$. Thus every mixed term is quadratic, and the global
  $H=2\sum_{j\ge0}q\circ U^j$ is nonzero and satisfies $\Phi(H)=H$.

Both additional hypotheses are finite tests. For periodicity of a
subspace use the projective period of its exterior product line.
