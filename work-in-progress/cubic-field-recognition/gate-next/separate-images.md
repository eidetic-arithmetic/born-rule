# Separate mixed readings by restricting the inputs

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The moving hyperplane](hyperplane-spectrum.md#the-spectral-test) · [All integer-time contacts](integer-orbit-tests.md#contact-equations-when-the-intersection-dimension-changes) · [The rank construction](one-hyperplane.md#get-a-whole-hyperplane-at-one-rank)

## A decision in arbitrary image dimension

Use the [paired list gate](2026-12-26-all-paired.md#the-gate-and-the-criterion)
on a full integer lattice in $M=K^n$ for a number field $K$.
The return $U$ is nonsingular hyperbolic. The unital rational algebra
of $U$ and the nonzero mixed maps $A_i$ is $\operatorname{End}_K(M)$.
Write $W_i=A_i M$. At an infinite place let
$$
              \Phi(Q)=Q\circ U+2\sum_i Q\circ A_i,\qquad
                     r=\operatorname{spr}(\Phi)
$$
on real symmetric or complex Hermitian forms at that place.

**Theorem 1.** Suppose there is one mixed map $D$ of any positive rank
and any number of further rank-one mixed maps. Write $W=DM$. If
$$
                D U^a W=W\quad\text{for some }a\ge0,               \tag{1}
$$
existence on all lists is decidable. It holds exactly when one of
the following tests passes.

1. At a finite place of $K$, $U$ has unit determinant and every word
   involving a mixed letter is nilpotent on reduction.
2. At an infinite place $r=1$.
3. At an infinite place $r<1$ and there is a nonzero family of positive
   semidefinite forms $B_i$ on the $W_i$ such that
   $$
          B_i(x)=B_j(U^k x)
           \qquad (x\in W_i,\ U^k x\in W_j,\ k\in\mathbb Z).       \tag{2}
   $$

The hypothesis (1) is finite to test. If $d=\dim_K W$, the determinant
of $DU^a|_W$ is a coefficient of the powers of $\bigwedge^d U$, so
test $0\le a<\binom nd$. The finite place test uses
[reduction of the word semigroup](one-hyperplane.md#read-the-surplus-on-a-whole-orbit).
The [pivot test on progressions](integer-orbit-tests.md#contact-equations-when-the-intersection-dimension-changes)
reduces (2) to finitely many linear equations over algebraic numbers
even if the dimensions of the intersections jump. Normalize the sum
of traces to one and use real algebraic feasibility. If all mixed
letters are singular, every positive decision gives multiple laws by
[the singular-image obstruction](partial-fitting.md#finiteness-and-the-obstruction).

The theorem is an immediate application of the more general criterion
below. The proof recovers quadratic readings on mixed images by using
a smaller input space for each term of the sum. The existence of a
nonzero scalar quadratic reading on the entire lattice is not assumed.

## A finite certificate for several mixed maps

Use the following rules to supply $K$-spaces. Only a finite derivation
and ordinary linear algebra over $K$ are needed.

* Supply every rank-one image $W_i$. Also supply $\operatorname{im}P$
  for any forward word containing a mixed letter with
  $\operatorname{rank}P=\operatorname{rank}P^2$.
* If there is a moving mixed hyperplane, or two distinct mixed
  hyperplanes, supply every mixed image. The same rule applies in
  dimension three if there is even one mixed hyperplane.
* From supplied spaces $X,Y$ supply their subspaces, $UX$, and
  $A_i(X+Y)$ for each $i$.

For the next step allow as **test spaces** all supplied spaces and
also $X+Y$ for supplied $X,Y$ if some supplied $Z\subset X+Y$ satisfies
$$
                     Z+(X\cap Y)=X+Y.                             \tag{3}
$$
Allow restrictions of the test spaces to arbitrary $K$-subspaces.
A test space need not itself be supplied.

**Theorem 2.** Start with all rank-one letters processed. Order the
remaining letters so that for each next $i$ there is a test space $V_i$
with
$$
               A_i V_i=W_i,\qquad
               \dim_K A_j V_i\le1\quad
                      \text{for each later }j.                     \tag{4}
$$
Then the same three tests in Theorem 1 decide existence. A certificate
is sufficient. Failure to find one is not an obstruction.

For (1) use $P=DU^a$ with image $W$ and take $V=U^a W$.
For another example suppose two rank-$d$ mixed maps have invertible
restrictions to their own images, and the first restricts the second
to rank at most one in the sense $\dim A_2 W_1\le1$. Use $V_i=W_i$
in order. The argument does not require a common image dimension.

### Why the spaces can be used

Assume there is a law and test 1 fails. Use the
[bounded-rank construction](one-hyperplane.md#get-a-whole-hyperplane-at-one-rank)
with all mixed letters as in the
[extension to several maps](hyperplane-spectrum.md#separate-the-line-terms-before-gluing).
At one rank $\rho$ there is a closed set $C$ of labels of rank at most
$\rho$ with a conserved reading $f$, zero below $\rho$. Call a $K$-space
admissible if it has a full integer lattice contained in $C$.
The admissible spaces span $M$ and
$$
                          g(x)=\sum_i f(A_i x)
$$
is quadratic on each such lattice, nonzero on at least one of them.

We can arrange that all supplied spaces are admissible. Indeed in the
short list of words with at least $h$ mixed letters, include $P^h$
for each of the finitely many stable images requested. It has exactly
the required image, and the additional fixed number of slots still
fits in the binary tree for large $h$. A rank-one image is obtained by
applying its letter to a space in the spanning family. The closure
rules follow from the joint gate. For a moving hyperplane use the
[maximum-dimension proof](hyperplane-spectrum.md#separate-the-line-terms-before-gluing).
For two distinct hyperplanes use the same proof. If the maximum $s$
is below $n-1$, the span of the maximal spaces contains both hyperplanes
by applying the argument separately to their defining letters. This
is the whole space, and the three pairwise sums in the
[dimension contradiction](one-hyperplane.md#get-a-whole-hyperplane-at-one-rank)
can be used with either letter. If $s\ge n-1$ two admissible spaces
already sum to $M$. In dimension three $s<2$ would force every
admissible line to equal the kernel of a fixed rank-two letter,
contrary to spanning.

Each $W_i$ is therefore admissible. Indeed (4) makes it $A_i(X+Y)$
for some supplied $X,Y$, using $Y=0$ if necessary. For each line
letter use $A_i X=W_i$ on some admissible $X$ by spanning. In either
case choose lifts $y=A_i(x+z)$ with $x\in X,z\in Y$ depending
$K$-linearly on $y\in W_i$. For multiples meeting the lattice conditions,
$$
                     f(ty)\le 2g(tx)+2g(tz).                      \tag{5}
$$
This follows by counting the entire mixed output at a joint step.

### Why the readings separate

Choose an embedding $\tau$ on which some diagonal block of the initial
nonzero $g$ is nonzero. Use the [common scalar averages](hyperplane-spectrum.md#separate-the-line-terms-before-gluing)
with (5) as the upper bound. More explicitly, average $f(ty)/|\tau t|^2$
on the countable union of the mixed images and their pure translates
in nonnegative time. Dilate the multiplicative boxes to concentrate
at $\tau$ and clear all lattice conditions on a growing finite set
including the lifts and the test equations. Pass to simultaneous
limits $p(y)$. Then $p(cy)=|\tau c|^2p(y)$ for $c\in K$. On each
mixed image $0\le p(y)\le C_i\|\tau y\|^2$. The function
$$
                        q(x)=\sum_i p(A_i x)
$$
on $M$ is nonzero, and is quadratic at $\tau$ on every admissible
space in use, by restriction to the diagonal block and phase averaging.
In particular each line restriction of $p$ on a mixed image is
quadratic. All the averaged split equations hold along the designated
pure paths.

For admissible $X,Y$ and $x\in X,y\in Y$ the joint step gives
$$
               q(x+y)+q(x-y)=2q(x)+2q(y).
$$
Extend the restrictions to $X,Y$ by one quadratic form on $X+Y$,
choosing the cross term freely. Subtract it from $q$. Translating
both inputs by the same half-vector in $X\cap Y$ shows that the
residual on $X+Y$ is constant along $X\cap Y$. Under (3) it is thus
the pullback of its quadratic restriction on $Z$ by a linear section
of the quotient. This proves quadraticity of $q$ on every test space.

On $V_i$ subtract the contributions of all processed letters from $q$
and then those of the later ones, each quadratic by the dimension
bound in (4) and scalar homogeneity. The remaining form $p(A_i x)$
descends to a form on $W_i$ since $A_i V_i=W_i$. The form is positive
semidefinite by density, and its kernel contains the kernel of the
restriction before descending. This completes the induction. In
particular $q$ is now quadratic on **all** of $M$.

### Pass to the spectral tests

For $x$ in each $W_i$, telescoping gives
$$
                H(x)=2\sum_{a\ge0} q(U^a x)\le p(x).
$$
This series converges as a form on the whole real or complex component.
Indeed it is finite on the pure translates of the image spaces by the
same estimate on the tails, and these translates span by irreducibility.
Bound the increasing forms on a basis. Then
$H\ge\Phi(H)$ since $H(A_i x)\le p(A_i x)$. The kernel of the nonzero
$H$ is invariant, so $H$ is positive definite. It follows that $U^a\to0$
by hyperbolicity. The surplus forms $B_i=p|_{W_i}-H|_{W_i}$ meet (2)
by telescoping between two hits. This holds first on the embedded
$K$-subspace of each contact and then on its completion. Finally
$$
                   H=\Phi(H)+2\sum_i B_i\circ A_i.
$$
Pair with the [positive definite adjoint eigenmatrix](hyperplane-spectrum.md#a-positive-operator-and-the-orbit-condition).
If the surplus vanishes we obtain $r=1$, otherwise $r<1$.

Conversely the finite place gives the local maximum rule and $r=1$
gives a positive conserved form. In case 3 use
$H=\sum_{t\ge0}\Phi^t(2\sum_i B_i\circ A_i)$. It is positive definite
by irreducibility. Extend the $B_i$ along pure orbits using (2), with
zero on all other orbits. Adding this invariant function to $H$ gives
a positive reading, quadratic on the mixed images and satisfying the
split equation. Polarization gives every joint balance, as in the
[spectral construction](hyperplane-spectrum.md#a-positive-operator-and-the-orbit-condition).
This proves both theorems. $\square$

## A dimension-three consequence

Let $n=3$. Allow any number of rank-one maps and any nonempty family
of rank-two maps whose kernel lines are **linearly independent**
(one nonzero vector from each forms an independent set). The same
three tests decide existence. The return may stabilize every plane.
There are at most three rank-two maps under this independence condition.

All mixed images are admissible by the dimension-three argument.
Write $\mathcal H$ for the planes obtained by nonnegative pure
translates of the rank-two images. If their normals span dimension
three, choose three independent ones. Their planes satisfy (3) with
$X+Y=M$. For each rank-two map, choose a plane containing the kernels
of the other rank-two maps and missing its own kernel line in the
sense of intersecting it trivially. Independence ensures this choice.
The restriction to this plane has full image for the chosen map and
rank at most one for each other map. This proves (4).

If the normals span at most two dimensions and some plane has infinite
orbit, its orbit is an infinite pencil whose common intersection is
contained in every rank-two image. All further images project to
dimension at most one modulo that intersection. The
[arbitrary-rank pencil decision](hyperplane-spectrum.md#further-mixed-maps-of-arbitrary-rank)
therefore applies and gives exactly the three tests above.

In the remaining case every rank-two image is periodic. Two admissible
spaces sum to $M$, by taking an admissible plane and an admissible
space outside it. Obtain (5), $p$ and $q$ as before. On each mixed
image $X$ the quadratic form $G_X(x)=2\sum_{j\ge0}q(U^j x)$ is
positive definite, and $U^j\to0$ at the chosen embedding by the
[image lower bound](hyperplane-spectrum.md#lower-bounds-on-every-mixed-image).
For this use of that proof, if all $G_X$ vanished then $q$ would
vanish on all nonnegative pure translates of mixed images. These
translates span $M$, so take an image plane and a translate outside
it in (5) to deduce $p=0$ on every mixed image, again a contradiction.
On a periodic image the averaged split gives $p=G_X$ by the quadratic
upper bound along the returning subsequence. On a line $p$ is already
quadratic. Thus $q$ is quadratic everywhere and the preceding spectral
argument finishes. In the two cases with normal span at most two no
independence of kernels is needed.
