# Which noncommuting gates force the probabilities?

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [Field and probability handoff](HANDOFF-2026-12-26.md) · [The question about histories](../../cubic-transfers/Handoff-2026-12-26.md#look-for-two-probability-laws-in-what-survives-every-circuit)

The eventual-space conjecture in the handoff holds. A second law on actual lists is always detected by two conserved forms on one rational invariant space. The substitutions may be singular. Even a rule on the descendants of just one starting list gives the starting probabilities by a conserved quadratic form, provided every gate must preserve the operated mass, including when all of its outputs are zero.

## The gate and the criterion

Let $\Lambda$ be a nonzero free abelian group of finite rank, $V=\mathbb Q\Lambda$. Fix a finite nonempty list $\mathcal P$ of integer endomorphisms with a designated member $U$. The only gate takes two occurrences $x,y$ to the list
$$
             \big((D(x+y),D(x-y))_{D\in\mathcal P},\,Ux,Uy\big).
$$
Write $\mathcal D$ for two copies of $\mathcal P$ and one further $U$. Positions are indexed even when maps agree. Applying the gate to $x,0$ gives the **split** $(Dx)_{D\in\mathcal D}$ and a zero. Every letter occurs at least twice.

Use the [list axioms](2026-12-26-commuting.md#the-experiment). Probabilities are nonnegative, normalized on every list having a nonzero label, equivariant under permutations, and unchanged on old entries by zero padding. A gate preserves every outside probability and the operated total. Equal labels in one list have equal probabilities. A zero has probability zero by padding another zero. We require that the operations preserve a valid experiment. In particular erasing the entire nonzero list cannot preserve its total. Without this convention on all-zero outputs, operating inside two copies of a nonzero pair with zero outputs already contradicts the global axioms.

For a rational invariant space $M$ put
$$
 \mathcal H(M)=\left\{H\in\operatorname{Sym}^2(M_\mathbb R^*):
       H\ge0,\quad H(v)=\sum_{D\in\mathcal D}H(Dv)\right\}.
 \tag{1}
$$
Use $H(v)$ for the diagonal reading. Write $M(B)$ for the smallest rational invariant space containing a list $B$ and $K(B)$ for the eventual value of
$$
       M_0=M(B),\qquad M_{j+1}=\sum_{D\in\mathcal D} D M_j .
$$
Equivalently, $M_j$ is spanned by $wb$ with $b$ in $B$ and words $w$ of length at least $j$. Products act on the left, so the rightmost letter acts first. The spaces decrease and equality propagates.

**Theorem 1.** Suppose a law exists on all lists. The following are equivalent.

1. There is just one law on all lists.
2. For every nonzero rational invariant $M$, the cone $\mathcal H(M)$ is a ray.
3. The same test holds just for nonzero rational $K$ with $K=\sum_D DK$.
4. The test in 2 holds just on the invariant spans of lists of at most two labels.

Existence itself is decidable by the [semidefinite flag](2026-12-26-invisible-labels.md#deciding-whether-a-list-law-exists). For a specified nonzero list $B$, its possible probability vectors over all global laws are **exactly**
$$
       \left\{(H(b))_{b\in B} : H\in\mathcal H(M(B)),
                    \quad\sum_{b\in B}H(b)=1\right\}.             \tag{2}
$$
Thus a specified list is decidable by real algebraic elimination. In particular no promise of label-wise context independence is needed.

The hard part is necessity in (2). We prove it with only the descendants of $B$. The [commuting proof](2026-12-26-commuting.md#all-the-data-from-one-specified-start) and its [conjugation extension](2026-12-26-unit-return.md#why-the-actual-list-law-is-unique) can pass a split through a whole circuit. Here that would change labels. We first grow a forest of ordinary splits. Only its terminal branches carry additions. The split forest can be shared between two different calculations even if a requested word for one is a prefix of a requested word for the other.

## A comparison on disjoint branches

Throughout the proof fix $B$ and a rule on its descendants. In reasoning about a procedure we can keep track of occurrences. The rule itself reads only the resulting list. A procedure on designated entries uses a fixed sequence of operations on positions and fresh zeros. When an independent procedure operates on other positions the two can be run in either order. Their final lists agree up to permutation, including multiplicities. The probability of an output left alone is its probability before the independent procedure. We will also use this observation for procedures with a common initial part.

First split occurrences of $B$ against zero in arbitrary finite trees. Select $L$ terminal occurrences whose depths are at least $n$, subject to
$$
                               4L\le 2^n .                       \tag{3}
$$
Run any procedure on just these occurrences and fresh zeros, retaining all unused entries as spectators. Mark one output. Call this a presentation of its label. Its input paths from each root are prefix-free in chronological order. A fresh zero alone can present zero.

**Comparison lemma.** Two presentations of the same label give the same probability.

*Proof.* Two presentations can be run together if among their selected paths from the same root no path of one is a prefix of a path of the other, including equality. Take the union of the required initial split trees and run the two procedures on their disjoint selected leaves. Unnecessary splits outside the selected paths can be dropped or added without changing the marked reading. Indeed either original presentation can be run first, then missing splits in its unused branches and the other procedure. Both orders give the union experiment, and the two equal marked labels have equal probabilities there.

For general presentations take $n$ to be the larger of their two depth cutoffs, and make a third copy of the presentation with that cutoff. Color the indexed choices of each matrix in a split by two colors, both present. Any particular sequence of matrices is realizable with any prescribed sequence of colors. At each root reserve distinct length-$n$ color strings for the new selected paths. Avoid the color prefixes of the two old sets of paths. An old path of length $d$ forbids at most $2^{n-\min(d,n)}$ strings, by excluding all extensions of a shorter path or just the initial string of a longer one. If its presentation used cutoff $m\le n$, the whole presentation therefore forbids at most $L2^{n-m}\le 2^n/4$ strings. At least half the strings remain, enough for the new copy.

Keep the matrix words of the copied paths and use these new initial colors, completing longer paths arbitrarily with the specified matrices. They give precisely the old input labels to the copied procedure. They have no prefix conflict with either original set. Compare the new copy separately with each original as in the first paragraph. No comparison between the probabilities of two different preparations was assumed. $\square$

Write $w_B(x)$ for this common probability when a presentation exists. In particular a single sufficiently deep split path qualifies. These readings are allowed to depend on $B$.

## Summing over long words

Let $L_B$ be the additive group generated by all $pb$ with $b$ in $B$ and $p$ any matrix word, including the empty one. This group is invariant and spans $M(B)$.

For any finite collection in $L_B$, including repetitions, and every sufficiently long word $t$, we can present the whole collection multiplied on the left by $t$ simultaneously, with one common bound (3). To see this, write each expression as a binary tree of sums and differences of generators and zeros. Insert additions of zeros to have common depth $k$, padding leaves as needed. Write $t=as$ with $|a|=k$. For each generator occurrence $pb$ request a leaf $spb$ in the split forest. Their number is fixed, independent of $t$. Take distinct initial color strings of length $|s|$ for these paths, long enough for (3). They are disjoint even when the words $p$ have different lengths. At the first level of additions use the rightmost letter of $a$, choosing the paired plus or minus output as required. Continue through $a$ toward the left. This works also for an extra return letter since $U$ is a paired member. All unwanted outputs stay on the list. The same selected leaves suffice for any subsequent operations on these results.

Define
$$
                     F_B(x)=\sum_{|t|=j} w_B(tx)
                \qquad (j\text{ sufficiently large}).           \tag{4}
$$
All words here and below are on the indexed split alphabet. Splitting $tx$ one more time leaves a presentation for each new output, so the sum stabilizes exactly. For an original occurrence $b$ the sum is its starting probability by splitting it uniformly down to depth $j$ and preserving its mass. Every terminal occurrence in that tree has the one-path presentation, with all other splits off its path acting on spectators.

For fixed $x,y\in L_B$ and all sufficiently long $t$, set
$$
                 g_t(z)=\sum_{D\in\mathcal P} w_B(Dtz).
$$
Use simultaneous presentations for $tx,ty$. The gate and the individual split identities give
$$
 \begin{aligned}
     w_B(tz)&=2g_t(z)+w_B(Utz),\qquad 0\le w_B(Utz)\le w_B(tz)/3,\\
     g_t(x+y)+g_t(x-y)&=2g_t(x)+2g_t(y).
 \end{aligned}                                                    \tag{5}
$$
The first line applies to $z=x,y,x+y,x-y$. Its bound uses $U\in\mathcal P$. The same cutoff works for every $U^i t$, since the construction works for **all** sufficiently long words. Thus
$$
                   w_B(tz)=2\sum_{i\ge0} g_{U^i t}(z).
$$
The tail after $i$ steps is bounded by $3^{-i}w_B(tz)$. The parallelogram law passes to $w_B(t\,\cdot)$ on this test and hence to $F_B$ by (4). Polarization gives a nonnegative quadratic form on $L_B$, extending by rationality of the domain and then continuity of the polynomial to a positive semidefinite form on $M(B)_\mathbb R$.

Finally
$$
       \sum_{D\in\mathcal D} F_B(Dx)
         =\sum_{D\in\mathcal D}\sum_{|t|=j}w_B(tDx)=F_B(x).
$$
This time a letter is appended on the **right**. Both enumerations run over all indexed words of length $j+1$. No two matrices have been interchanged. This proves necessity in (2). Conversely any form in (2) gives a descendant assignment by reading the same form throughout, since the parallelogram law and (1) preserve the total.

## Extending the choice and testing pairs

For any gate $B\to B'$,
$$
                  M_1(B)\subseteq M(B')\subseteq M(B).
$$
Indeed $D(x+y),D(x-y)$ recover $Dx,Dy$ by rational linear combinations and untouched labels remain available. Iteration gives $K(B')=K(B)$, as in the [eventual span calculation](../../cubic-transfers/Handoff-2026-12-26.md#look-for-two-probability-laws-in-what-survives-every-circuit). This conclusion also holds for zero padding and permutation.

For every invariant $M$ the restriction of (1) to its eventual space $K$ is a cone isomorphism. Its inverse takes a form $J$ on $K$ to
$$
                      x\longmapsto\sum_{|w|=j} J(wx)              \tag{6}
$$
on $M$, with $j$ so large that all these words map $M$ into $K$. Increasing $j$ on the left does not change the sum, and enumerating the longer words by their rightmost letter proves (1). Iteration of (1) proves the inverse assertion.

Assume global existence. By (4) on a spanning list every nonzero invariant $M$ admits a nonzero form and hence has $K\ne0$. For one chosen $K$ and one nonzero $J\in\mathcal H(K)$, use (6) normalized on **each** list with that eventual space, keeping an existing rule elsewhere. The normalization is possible because a zero total would put the generators of $M(B)$ in the kernel of (6). That kernel is invariant by (1), contradicting $J\ne0$. For a gate use the same sufficiently large $j$ on both lists, so the forms agree on their common domain. The positive total is preserved, as are the outside probabilities. This proves (2) globally.

If the nonzero cones are rays then (2) forces uniqueness. If a cone on $M$ has two nonproportional members, take a lattice basis in $M$ and append all pairwise sums. Agreement of the normalized readings on this list implies proportionality by polarization, so (2) gives two global laws. The restriction isomorphism proves equivalence with 3.

In fact, choose a common positive lattice label $a$ for both forms on $M$ by avoiding their two proper kernels. Scale them to agree at $a$. They differ at some lattice $b$, again by polarization. Their restrictions to $M(a,b)$ are different and nonproportional. This gives 4 and proves that some **pair of inputs** distinguishes any failure of global uniqueness, in the sense that two global rules can be chosen to differ on that pair. $\square$

The argument identifies the set of possible probabilities at a specified start. It does not presume that in a nonunique system the probabilities of an arbitrary rule at every later list are given by the very same form extracted at the start. The [finite decision theorem](2026-12-26-paired-decision.md#removing-one-layer-at-a-time) eliminates the quantifier over rational pairs. For returns outside the mixed family see [the decomposition by paths](2026-12-26-external.md#stop-at-the-next-mixed-position).
