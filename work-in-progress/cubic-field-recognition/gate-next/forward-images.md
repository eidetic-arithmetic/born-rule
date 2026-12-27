# A quadratic obstruction from a family of singular images

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) · [Ranks from balances](2026-12-26-ranks.md#the-certificate-and-the-representation) · [Place tests](2026-12-26-periodic-places.md#what-the-tests-mean)

## Which quotient must occur

On a nonzero lattice consider the integer gate
$$
 (x,y)\longmapsto \big((D(x+y),D(x-y))_{D\in\mathcal P},Ux,Uy\big).
$$
Use any finite indexed mixed family. **Every mixed letter may be singular.**
Write $M$ for the rational space, or any nonzero invariant rational
subspace with its intersection lattice. In a word $W$ put $m(W)$ equal to
the number of mixed letters. Include the empty word. All words are forward.

**Theorem.** If there is a law on all lists, at least one of the following
holds on $M$.

1. On a simple rational quotient at some finite place of its center field,
   $W$ tends uniformly to zero as $m(W)\to\infty$.
2. On a simple rational quotient at some infinite place of its center field,
   the products $2^{m(W)}W$ are uniformly bounded.
3. On $M_{\mathbb R}$ there is a nonzero positive semidefinite quadratic form satisfying
   $$
           H(x)\ \ge\ H(Ux)+2\sum_D H(Dx).                         \tag{1}
   $$

There is no assumption about the spectrum or determinant of $U$ in this
theorem. Multiplicities matter in (1). The second alternative concerns
individual products, while (1) controls the sum over **every path at once**.
We prove the theorem below.

**Decision for a hyperbolic lattice automorphism.** Suppose $\det U=\pm1$,
there is no eigenvalue of modulus one, and on every simple rational
composition factor, at every infinite place of its center field, $U$ has
an eigenvalue of modulus greater than one. Then existence is decidable.
It is equivalent to condition 1 on **each simple composition factor**
with possibly different places. In particular the decision applies
whenever all the centers are $\mathbb Q$. In this case the determinant
on a nonzero rational factor is a nonzero integer, precluding strict
contraction of the entire factor.

Indeed, a bounded family in 2 gives bounded pure powers there. In 3, the
kernel is invariant and the pure powers are bounded on the resulting nonzero
real quotient in the norm of $H$. Pass to a simple real quotient and use
the [semisimple head under base change](2026-12-26-periodic-places.md#what-the-tests-mean).
Either conclusion would give an infinite component with bounded pure
powers, excluded by hypothesis. Thus 1 must hold. Remove that simple
quotient and restrict any law to the kernel. This produces a composition
series and proves necessity by Jordan–Hölder. Conversely each quotient has
unit determinant for $U$ at every finite place by integral invertibility.
Use the [local maximum rule](2026-12-26-noncentral-existence.md#sufficiency-and-finiteness)
on the first nonzero projection of a list down the series. Uniform decay
is the finite nilpotence test there. When a mixed letter acts nontrivially
on a simple factor, an integer multiple of its identity lies in the span
of mixed words by simplicity of the image algebra. Only primes dividing
that integer need checking. For zero mixed action every place works.

In the positive case there are multiple laws. Indeed a unique law would
require a conserved nonzero form on $M$ by the
[automorphism theorem](2026-12-26-noncentral.md#an-exact-uniqueness-decision-without-commutation),
contrary to the exclusion of (1). For a general nonsingular hyperbolic
$U$ the same necessity of 1 still holds under the infinite-place
hypothesis. Its sufficiency by this argument requires a unit determinant
at the chosen places.

## Bound the ranks using only forward images

Suppose 1 and 2 both fail. Write $A=\mathbb Z[U,\mathcal P]$ with identity
and $I$ for the additive span of all words using a mixed letter, a two-sided
ideal. There exists a stable full lattice $L$ with $IL=L$. Here and below
a sum of lattice images means their additive sum. For completeness,
start at the intersection lattice $L_0$ and descend through $I^j L_0$.
The first span must be full since otherwise the quotient by that span
has a simple quotient with zero mixed action. Hence all spans are full.
Only primes dividing $[L_0:IL_0]$ can see a change. At any such prime the
local intersection must have full span. Otherwise project away its span.
The nested compact images then decrease to zero, by compactness in every
fiber. All words with at least $j$ mixed letters take the initial lattice
into the $j$th one. Uniform decay passes to a simple local quotient,
giving 1 by the same head calculation. Full span gives finite index
and stabilization. This is the [descending lattice argument](2026-12-26-periodic-places.md#removing-a-quotient)
with mixed count in place of length.

Put $d=\dim_{\mathbb Q} M$. For each $h\ge1$ choose $O(h+1)$ words $P_i$
with $m(P_i)\ge h$ such that $\sum_i P_i L=L$. Indeed fix finitely many
words witnessing $IL=L$ and take their $h$-fold products. First choose $d$
independent image columns. Their index is at most $\exp(O(h))$ in a
basis of $L$ by the fixed bound on each factor. Add entire word images,
at least halving the remaining index each time.

On $M_{\mathbb R}$ fix a Euclidean norm. Every nonzero real functional
$\ell$ has unbounded orbit $\ell\,2^{m(W)}W$. Otherwise the functionals
with bounded orbit are a nonzero invariant dual subspace. A basis gives
a uniform bound on the corresponding quotient, and a simple quotient
thereof supplies 2. Choose $h$ so large that the number of chosen words
plus $d$ is at most $2^h$. We claim every $v\in L$ is a sum of at most
$2^h$ terms
$$
        2^{m(W)} W P_i z,\qquad z\in L,\qquad
                      \|z\|\le\|v\|/4+C,                            \tag{2}
$$
using fixed slots $(W,i)$ and a fixed $C$.

Include all $(1,i)$ for integral preimages. For real preimages the
symmetric convex hull of the vectors $2^{m(W)} W P_i u$ with $\|u\|\le1$
contains arbitrarily large balls, already with finitely many vectors
for each ball. In fact its support function is infinite in every nonzero
direction since the $P_i$ together span, so use compactness of the dual
unit sphere and separation. For a ball of radius four take $d$ vectors
from that finite set of maximum absolute determinant. Cramer's rule bounds
each coordinate of every point of its symmetric convex hull by one. Thus
just these $d$ additional slots give real preimages of $v$ with every
input norm at most $\|v\|/4$. Round the difference from the integral
preimage in the kernel lattice, full in the real kernel by rationality.
This proves (2), as in the [bounded-width argument](2026-12-26-width.md#a-uniform-bound-by-descent).

Take [ranks on rational labels](2026-12-26-ranks.md#the-certificate-and-the-representation),
clearing denominators for each finite test. The greatest rank on the
union of the $P_i L$ exists and is attained at a nonzero label. Indeed
take the maximum $\rho$ for arguments in a fixed ball containing a basis
and large enough that the inputs in (2) are shorter outside it. Induct
on length in $L$. An operand of rank at most $\rho$ gives its doubled
mixed image at the same bound by pairing it with another copy of itself.
Hence all summands in (2) have that bound. To make $P_i v$ pad them with
zeros to $2^h$ leaves and merge pairs at the first $h$ mixed steps of
$P_i$ in time, applying the intervening pure steps to each operand.
Complete the word singly using zero partners. This proves the induction.
There is no rank bound claimed on all of $L$.

## A functional paid for by the first mixed step

On the set of labels of rank at most $\rho$ use the conserved nonnegative
reading $f$ at $\rho$, zero below. Call this set $C_\rho$. It is closed
under the gate. Put
$$
     g(y)=\sum_D f(Dy),\qquad c(y)=2\sum_{a\ge0}g(U^a y)\le f(y)
           \quad(y\in C_\rho).
$$
The estimate follows by telescoping $f(y)=f(Uy)+2g(y)$. On any additive
subgroup in $C_\rho$, $g$ is quadratic by comparing a joint operation
with separate splits. In particular $c(ny)=n^2 c(y)$ for integer $n$
whenever $\mathbb Zy\subset C_\rho$, since the same holds on each pure
translate of this group. The function $f$ need have no such homogeneity.

Take $Y$ to be the union of the **rational** image spaces $W P_i M$.
Extend $c$ to $Y$ by $c(y)=c(ay)/a^2$ for any positive integer $a$ with
$\mathbb Z ay\subset C_\rho$. Indeed choose $ay=W P_i z$ with $z\in L$. Then $nay=W P_i(nz)\in C_\rho$ for every integer $n$ by the rank bound on $P_i L$ and forward closure. Thus such an $a$ exists, and
common multiples show independence. This extension is rationally
homogeneous of degree two.

**Claim.** There is a nonzero real functional $\ell$ with
$$
                          |\ell y|^2\le c(y)\qquad(y\in Y).          \tag{3}
$$

Otherwise the symmetric convex hull of $y\in Y$ with $c(y)\le1$ contains
arbitrarily large balls. Indeed a finite bound in a nonzero direction
would give (3) after rescaling, by rational homogeneity, including on
zero-cost vectors. Choose a finite subset for a ball of radius $R$ and
keep a maximum-determinant basis $y_1,\dots,y_d$ as above. For any fixed
$v\in L$ write $v=\sum_j t_j y_j$ with $|t_j|\le\|v\|/R$. All $t_j$
are rational. Choose a common positive integer $a$ so the operands
$at_j y_j$ and all their integer multiples are in $C_\rho$.

Apply the same tree to make $aP_i v$ from these operands, now with
**ordinary** leaves. At the first mixed step the two operands $u,w$
may belong to different groups. The total of the mixed outputs is exactly
$2g(u)+2g(w)$ by subtracting the two pure readings. The cost at this
step, including any preceding pure steps, is therefore at most the sum
of the original leaf costs $c$. All further steps can only decrease the
selected total. Thus
$$
       a^2 c(P_i v)=c(aP_i v)\le f(aP_i v)
                 \le a^2 \sum_j t_j^2 c(y_j)
                 \le a^2 d\|v\|^2/R^2 .
$$
Letting $R$ grow gives $c=0$ on every $P_i L$. It then vanishes on $Y$
as well. Indeed all forward descendants by pure steps keep zero cost,
and a mixed step from such a label has zero $f$ by the split. Now in
(2) even a doubled mixed step on a zero-cost operand has zero mixed
total. The tree for $P_i v$ consequently gives $f(P_i v)=0$ for every
$i,v$, contradicting attainment of $\rho$. This proves (3).

## Collect all paths before taking the limit

Put $\Phi(Q)=Q\circ U+2\sum_D Q\circ D$ on real quadratic forms.
Take a basis of $M$ from the union of the $P_i L$. For every such basis
element $y$, every $t\ge0$ and $Q=\ell^2$ we have
$$
 \Phi^t(Q)(y)=\sum_{|W|=t}2^{m(W)}|\ell Wy|^2
       \le\sum_{|W|=t}2^{m(W)} f(Wy)=f(y).
$$
The last equality iterates the split. Positivity and the basis bounds
give boundedness of the forms. If the partial sums $\sum_{t=0}^N\Phi^t(Q)$
are bounded, they increase to a nonzero $H$ with $H-\Phi(H)=Q$.
Otherwise divide them by their traces and pass to a subsequential limit.
The two boundary terms stay bounded before division, so the limit has
trace one and satisfies $H=\Phi(H)$. This proves (1) and the theorem.
$\square$

## Three singular maps on nine counters

Use the [cubic unit](rank-one-lines.md#a-six-counter-law-missed-by-every-conserved-form)
$\alpha$ with $\alpha^3-2\alpha^2+\alpha-1=0$ and $5/3<\alpha<2$.
On $\mathbb Z[\alpha]^3$ use $U=\operatorname{diag}(\alpha,\alpha^2,\alpha^3)$
and three mixed letters $\alpha^2 S_{ij}$ for $1\le i<j\le3$, where
$S_{ij}$ exchanges coordinates $i,j$ and kills the third. There is **no law**.

Indeed the diagonal entries of $U$ generate the cubic field with distinct
minimal polynomials, since their real images are distinct and greater
than one while the other images have modulus below one. The diagonal
fields and the exchanges give the full matrix algebra. Each mixed letter
has a unit eigenvalue at every finite place. At the real place $U$ expands.
At the complex place write $\beta=|\tau\alpha|^2=1/\alpha\in(1/2,3/5)$.
The doubled exchange has spectral radius $2\beta>1$. This rules out 1 and 2,
although every product with a factor $\sqrt2$ per mixed step is bounded
at this place, since $\sqrt2\,\beta<1$.

For (1) the expanding real block must vanish by applying the inequality
to inverse pure powers. On the remaining realification of the complex
block the mixed terms alone have trace $4\beta^2\operatorname{tr}H$,
since each coordinate occurs twice. This is strictly greater than
$\operatorname{tr}H$ for nonzero positive $H$. Positivity rules out
cross terms with the vanishing block, proving the assertion.

The inequality (1) is necessary here once the two place tests fail.
It need not decide existence by itself. In particular surplus on a mixed
image must still be compatible wherever a pure orbit meets another image,
as in the [line test](rank-one-lines.md#which-laws-exist).
