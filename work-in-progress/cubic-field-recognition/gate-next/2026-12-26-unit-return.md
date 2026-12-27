# What a reversible integer return can hide

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Original field recovery](../sections/recover.tex#L48) · [The relative cubic norm](../sections/minimum-gate.tex#L1) · [Quartic examples and checks](check_unit_return.py)

## Cubic or quartic

Start from integer endomorphisms of $\mathbb Z^n$, with no
multiplication of labels assumed. Let $\mathcal P$ be a nonempty
list of these maps and $U$ a designated member. Use just one gate
$$
   (x,y)\longmapsto
   \big((D(x+y),D(x-y))_{D\in\mathcal P},\ Ux,\ Uy\big).          \tag{1}
$$
Let $\mathcal D$ denote two copies of the list and one extra
$U$, counting all multiplicities. For a nonconstant
$f:\mathbb Z^n\to\mathbb Q$ assume that at every integer
reference $a$ the gate conserves the sum of the readings
$$
              B_f(a,x)=f(a+x)+f(a-x)-2f(a).
$$
All integer pairs of inputs are tested. Use either of the two
following minimum hypotheses from the
[relative norm theorem](../sections/minimum-gate.tex#L22-L73).

* For some $0<c<1$ and lattice points $x_j$ of Euclidean lengths
  $N_j\to\infty$, the score at $x_j$ exceeds the least lattice
  score within $cN_j$ by $o(\max_{\|y\|\le2N_j}|f(y)|)$.
* The polynomial determined by the score has an ordinary ambient
  real local minimum.

In the first case take the leading homogeneous part at a limit
of $x_j/N_j$. In the second take the polynomial itself at such
a minimum. Call the respective polynomial $g$, the minimum
point $p$, and the Hessian there $H$.

**Theorem 1.** In this setting the degree is three or four.
Assume also rational irreducibility, meaning no common proper
nonzero rational invariant subspace. Then the alternatives are
as follows.

1. **Cubic.** The rank of $H$ is $2n/3$. The endomorphisms
   commute and generate a field $K$ acting on itself, cubic over
   a totally real field $E$ with local algebra $\mathbb R\oplus
   \mathbb C$ at every place of $E$ above infinity. In field
   coordinates
   $$
        f(x)=\operatorname{Tr}_{E/\mathbb Q}\big(b N_{K/E}(x+a)\big)
                                      +\ell(x)+c
   $$
   for $b\in E^\times$, $a\in K$, rational linear $\ell$ and
   rational $c$. At an ordinary minimum $\ell=0$. One conserved
   nonnegative label reading up to scale, or uniqueness of
   scalar list probabilities, forces $E=\mathbb Q$.
2. **Quartic.** The rank of $H$ is $n/2$ and $\det U=\pm1$.
   There is a real invariant direct sum $V_{\mathbb R}=W\oplus Z$
   with $W=\ker H$. The leading part is homogeneous of degree
   two in each summand separately. If there is a single ray of
   conserved nonnegative label readings, its leading form is
   $$
                        Q(w)\,H(z,z) \qquad(w\in W,\ z\in Z),    \tag{2}
   $$
   with $Q$ nondegenerate and indefinite. When $n>4$ in this
   last statement, this is a rational multiple of the norm of
   a quadratic form over a real quadratic field. One conjugate
   form is definite and the other indefinite. The endomorphisms
   act linearly over the quadratic field. When $n=4$ it is a
   rational multiple of a quartic field norm of signature $(2,1)$.

Thus in the irreducible case one may replace the exclusion of
**every** algebraic unit eigenvalue of the return by the single
integer test $|\det U|\ne1$. Even without testing $U$, curvature
in more than half the dimensions, or a change under reversal of
the leading scaled score, selects the cubic. In dimension four
the other case occurs. In arbitrarily large dimensions it
occurs with a full matrix algebra of noncommuting substitutions
and a unique probability law, even on the actual lists of a
single gate. [Theorem 2](#one-law-with-noncommuting-substitutions)
gives the constructions.

## The fourth derivative and the flat of minima

Let $V=\mathbb Q^n$. The [repeated-factor interpolation lemma](../sections/recover.tex#L83-L139)
using the second input zero makes $f$ a rational polynomial.
It uses the power sums of the operators $T_x+T_{-x}$ for lattice
translations $T_x$, and bounds the degree by $4(|\mathcal D|-1)-1$.
All the identities now hold over the reals. For a symmetric
tensor $A$, invariance in a pair of slots means
$$
                A(x,y,\ldots)=\sum_{D\in\mathcal D} A(Dx,Dy,\ldots).
                                                               \tag{3}
$$
The Hessian identity from the single-input test implies (3)
for every derivative of order at least two at every reference,
by differentiating in the reference. In particular it applies
to each homogeneous coefficient tensor. It also holds for
the top part by itself.

For each reference, put $G(x)=\sum_{D\in\mathcal P}B_f(a,Dx)$.
The single-input and pair identities imply the parallelogram
law for $G$ and
$$
                     B_f(a,x)=2G(x)+B_f(a,Ux).
$$
Thus $G$ is quadratic. Comparing powers of $x$ gives, for
the fourth derivative at every reference,
$$
           A(Ux_1,Ux_2,Ux_3,Ux_4)=A(x_1,x_2,x_3,x_4).             \tag{4}
$$
For the top tensor of any degree at least four this holds on
**any four slots** with all others fixed, by differentiation.

The choice of $g$ really has a local minimum at $p$. For the
large-scale hypothesis, divide by $N_j^{\deg f}$ and round points
in the open limiting ball. The difference from the minimum
tends to zero and the scaled polynomials converge uniformly on
the ball to the top part. The full and leading polynomials
both obey centered conservation, by simultaneous scaling of
all variables. A linear function is excluded by the minimum.

Since $H\ge0$ obeys (3), $W=\ker H$ is invariant and the maps
on the quotient contract in its induced metric by at least the
factor $1/\sqrt2$ in the sense $\|Dx\|_H\le\|x\|_H/\sqrt2$.
A nonzero rational positive semidefinite invariant form cannot
exist. Its rational kernel would yield an integer lattice
quotient on which products of sufficiently large common length
all vanish by strict contraction. Iterating (3) gives a
contradiction. This excludes a quadratic score.

Here is a stronger consequence of the minimum.
**The score $g$ is constant on $p+W$.**
If it were nonconstant there, its first nonzero Taylor term
on $W$ would be a nonnegative even form $F$ of degree $j\ge4$,
by stationarity and the definition of $W$. Centered conservation
at $p$ would give
$$
                F(x)=2\sum_{D\in\mathcal P}F(Dx)+F(Ux).
$$
Using equal inputs in the same gate gives
$2F(x)=2^j\sum_{D\in\mathcal P}F(Dx)+2F(Ux)$.
Thus every summand vanishes, including $F(Ux)$ since $U$ is
in $\mathcal P$. This forces $F=0$, a contradiction. In particular
$H\ne0$. Every nearby point on $p+W$ is also a local minimum,
so the gradient vanishes on the entire flat by polynomial
identity. For the top tensor $T$ of degree $d$ this gives
$$
                         T(W^{d-1},V_{\mathbb R})=0.             \tag{5}
$$
The same nonnegativity argument excludes any nonzero
nonnegative homogeneous score of even degree at least four
on the whole space.

## A degree bound with no arithmetic test on the return

Suppose $d\ge5$. Modulo the radical of $T$, $U$ is invertible.
Indeed (4) on a slot and three others shows that the preimage
of the radical under $U$ lies in the radical. Finite dimension
then gives equality and invertibility on the quotient. Compare
the two identities on slots $(1,2,3,4)$ and $(1,2,3,5)$.
The first three transformed entries can be chosen arbitrarily
modulo the radical. Hence an application of $U$ can be moved
from slot four to slot five. By symmetry it can be moved between
any two slots. Now put all four applications in (4) on one slot.
We obtain
$$
                       (U^4-1)V_{\mathbb R}\subseteq\operatorname{rad}T .
$$
On $V_{\mathbb R}/W$ the operator $U^4-1$ is invertible by
contraction. Thus each vector equals a vector in $W$ modulo
the radical of $T$. This contradicts (5). We have proved the
degree bound without irreducibility, including for a minimum
of the full polynomial.

If $d=3$, the [relative norm proof from its trilinear tensor onward](../sections/minimum-gate.tex#L100-L282)
applies with (3) and (5). Those steps use rational
irreducibility and the minimum, and no condition on the unit
eigenvalues. This gives all the assertions in the first
case of Theorem 1.

## The quartic has exactly two visible slots

Let $d=4$ and impose rational irreducibility. Use the
[decomposition and pairing argument](../sections/minimum-gate.tex#L115-L164)
for the rational algebra $\mathcal A$ generated by the maps.
We give the details that matter in the presence of multiplicities.
On complexification,
$$
             V_{\mathbb C}=\bigoplus_{i\in J} V_i,\qquad
             V_i=L_i^{\oplus h},
$$
with pairwise inequivalent simple modules $L_i$ of common
dimension $s$. Indeed the faithful irreducible algebra is
simple, and over $\overline{\mathbb Q}$ it is a product of full
matrix algebras indexed by the embeddings of its centre. These
summands are permuted transitively by Galois. Write $\bar i$
for conjugation of the index.

Call an index active if $V_i$ is not contained in $W_{\mathbb C}$.
The kernel is a submodule. On each active simple type there is
a positive definite Hermitian metric in which
$x\mapsto (D_i x)_{D\in\mathcal D}$ is an isometry. Use the
restriction of the Hermitian extension of $H$ to any nonnull
simple copy. At least one type is inactive. Otherwise give
every copy the corresponding metric and take the orthogonal
sum. The integer contraction argument would contradict
isometry of the column.

For two active types, the space of bilinear pairings satisfying
(3) is zero unless $j=\bar i$, and has dimension at most one
with every nonzero member nondegenerate. In fact such a
pairing gives a map $S:L_j\to\overline{L_i}$ satisfying
$S=\overline{W_i}^{\,*}(\oplus S)W_j$, where $W_i$ is the
isometric column. On a maximizing unit vector of $S$, equality
requires all the $D_j$ images in the top singular space, and
$(\oplus S)W_j=\overline{W_i}S$ there. By simplicity this space
is the entire source. The assertion follows by intertwining
and Schur's lemma.

Take any ordered quadruple of indices on whose summands $T$
is nonzero. Repetitions are allowed. All Galois translates
also occur. Every such quadruple has at least two active
positions by (5). It cannot have three. Otherwise restrict
to simple copies and fix the fourth variable so as to retain
a nonzero trilinear form on three active copies. By pairing
in each of the first two and first and third slots the
result has both descriptions
$$
             B_{12}(x,y)\lambda(z)=B_{13}(x,z)\mu(y).
$$
If $s>1$, take a nonzero $y$ killed by $\mu$ and a $z$ with
$\lambda(z)\ne0$, contrary to nondegeneracy. If $s=1$, the
three indices must all be equal and fixed by conjugation
since every pair consists of conjugates. Some Galois image
puts that repeated index on an inactive type, again impossible.

Consequently each occurring quadruple has **exactly two**
active positions. Transitivity and averaging over the finite
Galois action give active fraction $1/2$. Let $Z$ be the real
form of the sum of the active summands, and $Y$ the real
form of the sum of the others. These exist because the
index sets are stable under conjugation. The top polynomial
has bidegree $(2,2)$ on $Y\oplus Z$.

We check that no part of an active summand is lost, even at
an ordinary minimum where the Hessian may use lower terms.
Let $N$ be the radical of $T$. It is rational. By bidegree its
complexification splits into its intersections with the two
sums. Its intersection with $Z_{\mathbb C}$ is a submodule.
Indeed for each pair of fixed inactive vectors the bilinear
form on the active sum couples only $V_i$ to $V_{\bar i}$.
There it is a single nondegenerate pairing on simple factors
times a matrix on the multiplicity spaces, or zero. Its kernel
on the active sum is a submodule. Intersect these kernels
over the two fixed inactive vectors.

A proper rational subspace $N$ cannot contain a nonzero
complex submodule after extension. The equations
$\mathcal A v\subseteq N$ are rational linear equations, so
a nonzero complex solution would give a nonzero rational
submodule in $N$, contradicting irreducibility. Thus
$N_{\mathbb C}\cap Z_{\mathbb C}=0$. Now $W\cap Z$ lies in
$N$ by bidegree and (5), using $Y\subseteq W$. Therefore
$W=Y$ since the kernel is a submodule and splits by types.
We get $\operatorname{rank}H=n/2$. Also $N\subseteq W$.
The intersection $W\cap V$ is a rational invariant subspace
and hence zero, so $N=0$.

Finally $T$ defines an injective rational linear map
$v\mapsto T(v,-,-,-)$. Equation (4) identifies this map
with its composition with $U$ on the input and three copies
of $U$ on the other slots. In particular $U$ is invertible.
Its inverse on $V$ is intertwined by this injection with the
third tensor power of $U^{\mathsf T}$. All inverse eigenvalues
are therefore algebraic integers. Both $\det U$ and its
reciprocal are rational algebraic integers, proving the
unimodularity assertion.

## With one reading, a norm appears again

Every positive semidefinite invariant form gives a conserved
nonnegative label reading under (1). The converse is the
[parallelogram and return argument](../sections/recover.tex#L140-L155).
In the irreducible case the kernel of any nonzero such form
meets $V$ only at zero. Distinct rays give distinct
normalized laws on some integer pair by polarization.
Thus uniqueness on lists also suffices here.

For $w,w'\in W$, the form $T(w,w',-,-)$ is invariant and
kills $W$ by (5). Both signs of a sufficiently small multiple
can be added to $H$ while preserving positive semidefiniteness.
It is therefore proportional to $H$. Bidegree gives (2), with
the factor from polarization included in $Q$. The quartic has
zero radical, so $Q$ is nondegenerate. Definite $Q$ would make
one sign of the quartic nonnegative everywhere, already excluded.
In particular $n\ge4$.

For $n>4$, both quadratic factors have rank at least three,
so are absolutely irreducible. Their coefficient lines are
algebraic by unique factorization over $\overline{\mathbb Q}$
and over $\mathbb C$. Galois must interchange them, since
otherwise $H$ would be proportional to a rational invariant
form. Normalize one common nonzero coefficient to one, changing
rational basis first if necessary. The two factors are conjugate
over a real quadratic field $E$ and the overall multiplier is
rational. Let $F$ be the factor proportional to $H$ on $V_E$.
The rational map $V\to V_E/\ker F$ is injective by
complementarity of the conjugate kernels and an isomorphism
over $\mathbb Q$ by dimension. Each generator preserves
$\ker F$ so acts $E$-linearly there. This gives the claimed
norm of a quadratic form.

For $n=4$ there are four independent linear factors, two real
coefficient lines from $Q$ and a nonreal conjugate pair from
$H$. They are one Galois orbit. Otherwise an orbit disjoint
from the nonreal pair gives a nonzero rational subspace of
$W$ by taking the common kernel of the factors outside that
orbit. Normalize a factor at a rational vector with nonzero
quartic value. Its coefficients generate a quartic field with
two real embeddings and one nonreal pair. It identifies $V$
with that field by independence of the four conjugates. The
product is the norm times the quartic value at the normalizing
vector. This proves Theorem 1. $\square$

## One law with noncommuting substitutions

**Theorem 2.** For every $h\ge1$ there are integer gates (1)
with $4h$ counters and a rational quartic score satisfying
both minimum tests, rational irreducibility and the full
centered conservation law. The algebra generated is
$\operatorname{Mat}_h(\mathbb Q(\sqrt[4]2))$. The return is
unimodular. The probabilities on every list of labels in
the lattice or its rational span are uniquely proportional
to the sum of the $h$ squared marked moduli of a label.
The proof uses only permutation equivariance, zero padding,
preservation of outside probabilities and preservation of
the combined probability of the operated pair.

Let $\theta=\sqrt[4]2>0$, $K=\mathbb Q(\theta)$,
$E=\mathbb Q(\sqrt2)$, $B=\mathbb Z[\theta]$ and let
$\iota$ send $\theta$ to $-\theta$. Take the lattice $B^h$
and score
$$
          P(x)=N_{E/\mathbb Q}\left(\sum_{j=1}^h x_j\iota x_j\right).
                                                                    \tag{7}
$$
Use coordinates $X,Y\in\mathbb R^h$ at $\theta,-\theta$
and $z\in\mathbb C^h$ at $i\theta$. Then
$P=(X^{\mathsf T}Y)\|z\|^2$. Both minimum tests hold by taking
$X^{\mathsf T}Y>0$ and $z=0$, and rounding large multiples
of this point for the first test. The minimum Hessian there
has rank $2h$.

### A scalar identity in four embeddings

Put $u=3+2\theta^2$ and $v=7+5\theta^2$. First use the
following list $\mathcal P_0$ of scalar multipliers, with
$u$ designated as return.
$$
 \begin{array}{c|r}
         \text{multiplier} &\text{multiplicity in }\mathcal P_0\\\hline
          u &3\\
          v &2\\
          \theta u &2\\
          \theta v &2\\
          u(1-\theta) &1\\
          3+4\theta+2\theta^2+3\theta^3 &1\\
          4+3\theta^2 &1\\
          v+\theta u &1
 \end{array}
$$
Write $\mathcal D_0$ for the corresponding doubled list with
one extra $u$. For all distinct embeddings $r,s$ of $K$,
$$
 \sum_{b\in\mathcal D_0} r(b)s(b)=1,\qquad
       N_{K/\mathbb Q}(u)=1,\qquad
 \sum_{b\in\mathcal P_0}N_{K/\mathbb Q}(b)=0 .                  \tag{8}
$$
For an exact check form the Gram matrix $G$ of coefficient
columns in the basis $1,\theta,\theta^2,\theta^3$ over the
list $\mathcal D_0$, using indices $0,\dots,3$. The required
Gram identities are
$$
 G_{00}-2G_{22}=1,\quad G_{01}=2G_{23},\quad
 G_{02}=G_{11}=2G_{33},\quad G_{03}=G_{12},\quad G_{13}=G_{22}.
$$
Indeed $G-e_0e_0^{\mathsf T}$ then has entries $c_{i+j}$
with $c_{j+4}=c_j/2$. Such a matrix is a linear combination
of $(r(\theta)^{-i-j})_{ij}$ over the four embeddings by
Vandermonde inversion. Evaluating on two distinct root
vectors kills each summand by the fourth-root geometric
sum. In the displayed order the integer norms of the eight
types are $1,1,-2,-2,-1,-7,4,7$. See the
[exact calculation](check_unit_return.py).

### Inserting signed permutations without changing the score

Let $\Gamma$ be the full signed permutation group on $h$
letters. Choose $m$ so large that $(7^m-1)/2>|\Gamma|$ and
$2m7^{m-1}>|\Gamma|$. Form the indexed list of all products
of length $m$ from $\mathcal D_0$. It is two copies of a list
$\mathcal P$ and one extra $U=u^m$. Indeed each position
except the extra $u$ in $\mathcal D_0$ has a designated twin.
A word using a paired position can be matched by toggling
the first such position. The unmated word is $u^m$.
The pair sums in (8) are still one by multiplication, and
the sum of norms in the doubled list with return is one,
so $\sum_{\mathcal P}N_{K/\mathbb Q}=0$.

There are at least $(7^m-1)/2$ copies of $u^m$ and
$2m7^{m-1}$ of $v u^{m-1}$ in $\mathcal P$, by counting words
in those types alone. For each $S\in\Gamma$ take a fresh
pair of these entries and change them into the maps
$$
                          u^m S,\quad v u^{m-1} S .
$$
Keep the distinguished return and the unused copies scalar.
All entries are integral on $B^h$. Conjugating by a signed
permutation permutes the list, fixing the return.

Let $T$ polarize (7). Every term uses one slot of each of
the four embeddings. On the two real slots and on the
conjugate pair the coordinate indices meet by dot products.
For invariance (3) on either such pair, orthogonality of
$S$ leaves the scalar identity unchanged. For a pair with
one real and one nonreal slot the two coefficients of the
changed entries in the sum cancel since
$$
 r(u)s(u)+r(v)s(v)=N_{E/\mathbb Q}(u)+N_{E/\mathbb Q}(v)=1-1=0.
$$
They cancel both before and after applying the same $S$
to the two corresponding inputs. This proves (3) on every
pair. Also $P(b Sx)=N_{K/\mathbb Q}(b)P(x)$. Consequently
the degree-four part of the centered identity holds by the
zero sum over $\mathcal P$ and the unit norm of the return.
The degree-two part holds by (3) and the parallelogram law.
These are all the terms of $B_P$.

The generated algebra contains the scalar multiplications by
$u^m$ and $\theta u^m$, the latter from a word with one
$\theta u$. It therefore contains $K$, since an invertible
matrix has its inverse in its unital rational algebra. Now
it contains all of $\Gamma$. Individual sign changes give
the coordinate projections, and permutations then give
the matrix units. This proves the algebra and irreducibility
claims.

### Why the actual list law is unique

A useful extension of the [one-gate proof](../sections/onegate.tex#L61-L145)
holds for any gate (1) with invertible entries in $\mathcal P$
over $\mathbb Q$, each permuting the paired list by conjugation
and commuting with the return. A word $t$ in the entries has
the same property. A circuit on a root $A$ can run on $tA$
with output exactly $t$ times its original list by reordering
each gate's paired arms. This applies to our construction.

On any nonzero root list the column $\mathcal D$ obtained by
using zero as second input has a duplicate for every position.
For two circuits producing $x$, split the root into copies
$D A$ indexed by $\mathcal D$ and run the circuits on twin
copies with the indicated reordering. The $D x$ outputs
have equal probability by symmetry. Altering one copy does
not affect the other. Thus either circuit gives the same
probability for the label on each copy. Summing recovers its
original probability because running a reordered circuit on
every copy gives the same list as splitting every output
of that circuit. This defines $w(x)$ on reachable labels.
Zeros have probability zero by padding.

Take their additive group $M$, stable under every letter.
For $x\in M$ and all sufficiently long words $t$, the
label $t x$ is reachable. Induct on expressions built by
addition and subtraction. A single reachable label can be
split successively. For $x=x_1\pm x_2$, write $t=D E t'$,
use $E$ to create twin copies of the root, and on those
copies run reordered circuits for $t'x_1,t'x_2$ to get
$E t'x_1,E t'x_2$. Use the paired arm $D$ to finish.
The same argument with one reserved letter makes $t x,t y$
available simultaneously for any fixed $x,y\in M$.

Set $F(x)=\sum_{t\in\mathcal D^k}w(t x)$ for all sufficiently
large $k$, with indexed words. Splitting makes this stable,
and $F=w$ on reachable labels. Apply (1) to $t x,t y$ and
sum. For each $t$ the multiset of $D t$ over $D\in\mathcal P$
equals that of $t D$ and the return commutes with $t$. Thus
$$
 F(x)+F(y)=G(x+y)+G(x-y)+F(Ux)+F(Uy),\qquad
                     G(x)=\sum_{D\in\mathcal P}F(Dx).
$$
The parallelogram law holds for $G$ by the instances with
one input zero. Since $0\le F(Ux)\le G(x)\le F(x)/2$,
iteration gives $F(x)=2\sum_{j\ge0}G(U^j x)$, so $F$ obeys
the same law. Polarization extends it to a nonnegative
invariant quadratic form on the rational span, and hence
on the real span. The rational span is all $K^h$ by
irreducibility.

In our example $U$ multiplies both real vectors by the
same number greater than one. Nonnegativity and
$F(Ux)\le F(x)$ kill this entire subspace and all its cross
terms. On $\mathbb C^h$ the form equals a convex average of
its orthogonal transforms by the normalized letters, with
strictly positive weights $|\tau b|^2$ over $\mathcal D$
for $b S$ and $\tau(\theta)=i\theta$. The weights sum to one
by (8) and the product construction. All transforms have
the same Frobenius norm. Strict convexity of the squared
norm implies equality to each transform separately. The
unmodified $\theta u^m$ gives invariance by $i$, hence a
Hermitian form. The $u^m S$ give invariance under all signed
permutations. Thus the form is a nonnegative scalar times
$\|z\|^2$. Normalization gives exactly the stated law at each
root, and (8) ensures that law is valid. This proves Theorem 2.
$\square$

## Consequence for field selection

The determinant criterion distinguishes all nonunimodular
returns under the stated minimum and irreducibility hypotheses.
A unimodular return can still be cubic, as happens in the
[unit construction of the paired gate](../sections/onegate.tex#L23-L34).
The quartics show why the ambient minimum and a unique probability
rule alone cannot choose cubic amplitudes. Detecting a nonzero
odd part of the leading scaled score suffices. In the other
direction (7) supplies arbitrarily large invisible spaces with
an irreducible signal algebra. It remains to classify the
integral realizations of (2) and the possible quartics with
several independent positive readings.
