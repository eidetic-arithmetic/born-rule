# One comparison on four scalar wires

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Scalar experiment](twin-unary.md#a-comparison-at-a-single-kind-of-gate) · [Exact checks](check_four_wires.py)

## The extra comparison

Use $\theta^3=\theta^2+1$ with $\theta>1$ and the scalar gate
$$
 G(x,y)=(\theta^3x+\theta^2y,\ -\theta^2x-\theta^3y,\ \theta^4(x+y)).
$$
Keep probability, free zeros, equality at simultaneous identical labels, interchange of disjoint operations and the single operated total, with arbitrary circuit memory.

**Theorem.** It suffices to compare one reading at the following four distinct nonzero occurrences
$$
                           x,\quad x,\quad z,\quad -\theta^{-1} z .
$$
Split the first as $G(x,0)$ and require the reading of the third occurrence to be unchanged. Then the Born law holds at every history from every nonzero scalar starting list.

The four occurrences may be in any surrounding list. No comparison is assumed at a mixed gate, a second-slot split, or a first-slot split without a twin. The supplementary test also makes no reference to readings before selecting its labels.

## Recovering the spectators of one split

Call the first-slot split $S$ and the second-slot split $T$, suppressing the scalars in the input zero slots. Fix $u=S(x)$ with a spare $x$. For any other occurrence $v$ apply $T$ to it in a separate experiment. Its three children in exponent order are
$$
                 \theta^2 v,\quad -\theta^3 v,\quad\theta^4 v .
$$
The middle and last readings are protected against $u$ by their respective predecessors. For the first reading, split that first child again by $T$. Its outputs have exponents $4,5,6$ with signs $+,-,+$ on $v$. All three have predecessors, using the untouched old $-\theta^3 v$ for the first one. Doing $u$ last protects all three, so interchange and the second split's operated test give protection of the first child before the second split. Backing up the first split in the same way gives protection of $v$. Every required predecessor came from these two splits, disjoint from the operated $x$ and its spare. Finally the reading on the spare is unchanged by normalization and the operated sum. Hence **all** spectators are protected at $S(x)$ with a spare $x$.

## Building copies with just the first slot

In exponent order the children of $S$ are
$$
                    -\theta^2 x,\quad \theta^3 x,\quad \theta^4 x .
$$
Their multiplicative semigroup reaches both signs at every exponent at least eight. Indeed $3,4$ give every exponent at least six with positive sign. Prepend exponent two to obtain negative sign two levels later.

This reachability and the bounded first-passage probabilities give the same [strip argument](unused-copies.md#passing-to-all-labels-in-the-module) with a single slot and the two signs as states. In the last step of a prescribed passage to four consecutive exponents one can still use exponent four.

Two copies are enough to begin the construction if one split is unrestricted. Split the first and then the second. Keep the second triple untouched. Starting with both triples, sweep the occupied exponents in increasing order. At each signed label split all but one copy by $S$. For each sign represented in the second triple leave its member untouched at its exponent. These splits are protected. Here are the multiplicities just before processing each exponent, including arrivals from all smaller exponents.

| Exponent | Positive sign | Negative sign |
|---:|---:|---:|
| 2 | 0 | 2 |
| 3 | 2 | 0 |
| 4 | 3 | 0 |
| 5 | 0 | 2 |
| 6 | 1 | 3 |
| 7 | 4 | 0 |

In particular we have four equal copies while every member of the second triple has kept its reading since that triple was formed. The arrival at the already occupied exponent four matters.

For $b\ge4$ copies, split $b-1$ and then $b-2$ at each child. At exponents $5,6,7$ the respective signs $-,-,+$ each occur $2(b-2)$ times among the grandchildren. Split all but one in these three groups. They supply
$$
                             3(2b-5)
$$
copies of $-\theta^9 x$. This exceeds $b$ and iteration is unbounded. At every iteration all witnesses are internal. For arbitrary high exponents first use a common amplification reaching a level between eight and sixteen below the least target. The sign of the common label can be corrected on a bounded final path, performed on all but one of the available copies at each step.

## Applying the scalar argument with one slot

Here are the details of the transfer to [the scalar proof](twin-unary.md#a-reference-with-many-copies). They specify every place that needs a choice of slot.

* For the initial group comparison use two sets of four and the preceding amplification. Put $b_0=4$ and $b_{l+1}=3(2b_l-5)$. With $b_2=39$, every signed power of exponent at least $h=26$ can be prepared with two copies. Amplify to $9l$ with $l=\lfloor(e-8)/9\rfloor$, then use a path of exponent between eight and sixteen, of length at most eight. Thus the same protected finite expansion to depth $13$ works with $m=8+2\cdot13+2$ and one can use $M=m+4$ for a reference group. Any fixed sign in a new reference scale can be absorbed into the prescribed target signs.
* In the [insertion and removal identities](twin-unary.md#inserting-a-copy-to-protect-the-reference), take the split of the high label only in slot $S$. Its spectators are all protected once the insertion has made a twin, as just proved. All unit supplies use $S$. Hence the reference is invariant under $S$ on that high orbit, and $S$ protects the readings of the orbit's other high labels. The two arithmetic mixed gates are unchanged.
* The [comparison within the high orbit](twin-unary.md#identifying-the-high-orbit) now needs only $S$. To see this directly from a singleton, compare paths from two different children of the first split. Each reaches every sufficiently high signed power. Individual spectator protection within this family and interchange compare those paths in either order, giving one function of the high labels. Harmonicity and the strip argument make its ratio constant. Back up by the operated sums to every earlier path. If the first split leaves three children, any path on one of them can be compared with a path on a different child. Arbitrarily large supplies of any fixed multiplicity at a later level are obtained by first branching into that many sources and then using reachability. The binomial comparison and the proof for several groups use only these preparations, the operated equations and interchange.
* In [combining two ideals](twin-unary.md#combining-two-principal-ideals), reference invariance is again needed only for $S$. For two equal copies use the sweep above instead of the second-slot construction. The untouched second triple keeps its readings, the four new copies amplify by protected first-slot splits, and the three individual paths used to recover the second triple use $S$. From one copy use the same trials of two successive exponent-two choices, now in $S$. The product of their two negative signs is positive, so the selected label is exactly the exponent-four sibling. Each trial has success probability $\theta^{-4}$. This gives the identical lower bound and hence the nonincreasing ratio in the construction of an ideal generator.
* For the [initial defect](twin-unary.md#from-a-defect-to-one-generator) try these same two-step trials from a deficit, stopping with a deficit at a pair of identical labels by the nonnegative martingale argument. The first split of this pair preserves the second reading. The second split therefore leaves a deficit on its own triple. The sweep and amplification preserve that deficit, and a path on the deficit to a high power of the new group gives a deficit on the group at a continuation. All these steps use $S$. The final maximality and backward induction arguments use no other spectator comparisons.

This proves the theorem. $\square$

The one-total question without a supplementary comparison therefore has a specific necessary failure. A scalar counterexample must change the third reading in the four-occurrence test above at some continuation of every defective history.

## Persistence on an arbitrarily fine path

In fact the comparison may be imposed only as a limit. Fix a history with $u=S(x)$ available and a spare $x$, and a different occurrence $v$ outside that pair. Follow any infinite path of second-slot splits of $v$, selecting one child at each step. At its $n$th history denote the selected label by $z_n$, and let $P_n,Q_n$ be its readings respectively with and without $u$. Put
$$
                     D_n=\frac{P_n-Q_n}{P_n+Q_n}
$$
when the denominator is positive, and zero otherwise. Call a step eligible if a predecessor $-\theta^{-1}z_n$ is present outside the two copies of $x$ and the selected occurrence, before performing $u$. The predecessor can always be taken among the current or previous siblings for at least one step of every two consecutive steps after the first. Indeed the exponents three and four always qualify, and immediately after exponent two **all three choices** qualify by the two-level calculation above.

**Corollary.** It suffices that each such path have $\liminf |D_n|=0$ along its eligible steps. More precisely, a non-Born law has a fixed history, twin pair and outside wire for which a positive-measure set of paths satisfies
$$
                              D_n\longrightarrow D_\infty\ne0
$$
along the entire path. The absolute values of the marked labels tend to zero exponentially, and the same split on the same twin pair witnesses the discrepancy throughout.

Indeed if a spectator ever changes at a first-slot split with a twin, then some spectator outside the selected pair changes, by the single operated total and normalization. Such a split must occur in a non-Born law by the theorem. Fix that history and changed outside wire. On its path tree $P_n$ and $Q_n$ separately add from the children back to their parent by interchange and the single operated tests. Normalize their sum by its positive initial value to get a probability measure on paths. Then $D_n$ is a bounded martingale with nonzero starting value. Its almost sure limit has that same expectation, so is nonzero on a set of positive measure. Finally $q(z_n)\le\theta^{-2n}q(v)$ and the indicated predecessors keep appearing. This proves the corollary. $\square$

In particular the supplementary test can have relative error tending to zero as the observed label tends to zero, for each fixed pair and initial context. It can even be restricted to arbitrarily late eligible steps on each path as long as the lower limit condition holds there. The measure in the corollary uses the two observed laws. It need not be absolutely continuous relative to the Born measure on paths.
