# The three-output Born law when the apparatus remembers the circuit

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

27 December 2026 · [The integer gate](2026-12-26-three-sharp.md#the-gate-and-its-minimum) · [Combined totals](aggregate-conservation.md#what-to-measure) · [One identity](2026-12-26-one-identity.md#the-bound) · [Exact checks](check_causal_histories.py) · [Handoff](HANDOFF-2026-12-26.md)

Two preparations may end with the very same list and have different readings. Suppose only that interchanging independent operations has no effect and that two equal labels **present together** have equal probabilities. A single aggregate conservation test still forces the vector Born law at every circuit. Matrix labels exhibit the limit of this conclusion. From one identity matrix there are exactly two independently selectable density matrices, one per choice of first input slot. One comparison on a shared final list identifies the two.

## Experiment and result

Let $\epsilon>1$ solve $\epsilon^3=\epsilon^2+1$, let $K=\mathbb Q(\epsilon)$, $\mathcal O=\mathbb Z[\epsilon]$, and choose a nonreal embedding $\tau$. Set $a=\epsilon^3$, $b=-\epsilon^2$, $c=\epsilon^4$. On $d$ by $r$ matrices over $\mathcal O$, let $S$ cycle the rows and $R$ change the sign of the first row. Use just
$$
              G(X,Y)=(aSX+bRY,\ bSX+aRY,\ c(SX-RY)).             \tag{1}
$$
Use any $d,r\ge1$ and any fixed nonzero starting list $B$. Let $W$ be the $K$-span of all its rows. For a positive semidefinite Hermitian form $q$ on the complex span of $\tau W$, put
$$
                   H_q(X)=\sum_i q(\tau X_{i,*}).
$$
The [isometry calculation](2026-12-26-three-sharp.md#losslessness) shows that (1) preserves the sum of $H_q$ for every such $q$.

A history records the gates, the ordered inputs of each, and the occurrences on which they act. Wires may be reordered, transporting their readings. Zeros have zero mass, may be added and dropped freely, and need no record. Ignore operations on two zeros. Identify histories related by interchanging adjacent gates on disjoint occurrences, with their wires and subsequent uses carried along. Thus a circuit has no preferred ordering of independent operations. There is **no** identification of different circuits merely because their final lists agree.

Give a probability distribution at every history. Equal labels in a single distribution must have equal readings, even when their wires have different pasts. At any history choose three distinct positions $X,Y,Z$, with fresh zeros allowed. Require
$$
       P_{\rm after}\big(G(X,Y)\ \text{and}\ G(0,Z)\big)
                     = P_{\rm before}(X,Y,Z).                  \tag{2}
$$
This compares two sums, with all six outputs in one sum. Taking $Z=0$ tests one gate. The [combined-total proof](aggregate-conservation.md#three-disjoint-splits) applies word for word on histories. Its only identifications are the two orders of disjoint operations and their continuations. Thus every gate preserves all individual outside readings. One may equivalently impose the single test and just the no-gain direction of (2).

**Theorem 1.** For vector labels ($r=1$) there is exactly one assignment. At every history $H$ ending at $L$,
$$
                     P_H(X)=\frac{\|\tau X\|^2}
                                   {\sum_{Y\in L}\|\tau Y\|^2}.
$$
For arbitrary $r$, there is a bijection between assignments and families of forms $q_H$ indexed by the histories, with these three conditions.

1. Each $q_H$ is positive semidefinite Hermitian on the complex span of $\tau W$ and $\sum_{X\in B}H_{q_H}(X)=1$.
2. Across a gate the two forms agree on the complex span of the marked rows of the untouched entries.
3. Across a split $G(0,X)$ the two forms are identical.

The readings are $P_H(X)=H_{q_H}(X)$. Condition 3 fixes a convention for recovering the forms from the readings, using the second slot throughout.

**Theorem 2.** If deleting any two occurrences from $B$ leaves its full row span, a single form works at every history. Here and below deletion of *up to* two occurrences is meant. From a single $I_d$, after the first split all continuations of that split share one density matrix. The density matrices for the two first slots are otherwise independent. For $d\ge2$, comparing $d^2-1$ selected occurrence probabilities at one common final list reached in the two ways forces equality. The comparison can use $13+N_d$ gates on each side, where [the single-list cost](2026-12-26-one-identity.md#the-bound) is $N_d=(3/4)d^2+O(d)$.

## A transfer for arbitrary gates

Here is a general reason why a theorem on actual lists can govern a device that retains its preparation history. A fixed split producing duplicates is enough. We use only the interchanges above, equality of simultaneous identical labels, and preservation of individual spectators and operated totals.

**Lemma 3.** Allow any collection of gates on labels, acting on arbitrary disjoint occurrences with free zeros. Suppose a fixed finite circuit on one input and fresh zeros has outputs
$$
                         E(x)=(T_s x)_{s\in J},
$$
with these properties.

* Each $T_s$ takes zero to zero and commutes with the gates, meaning that applying $T_s$ to the inputs acts by $T_s$ on each output. The transformed gates are available, with a step on all zeros allowed as a null step.
* For each $s$ there is some $t\ne s$ with $T_t=T_s$ as maps.

Then at every history $H$ with list $L$ there is a nonnegative function $F_H$ on the labels reachable from $L$, with $F_H(0)=0$, satisfying all of the following.

1. $F_H(X)$ equals the present reading of every $X$ in $L$.
2. Reading each occurrence by $F_H$ gives a probability law on all actual lists reachable from $L$, preserving every spectator and every operated total.
3. If $H'$ follows $H$ by one gate, $F_H(X)=F_{H'}(X)$ for every label $X$ obtainable by any circuit on just the spectators and fresh zeros.

Thus on the descendants of a fixed starting list the set of possible initial probability vectors is identical under the two models. The reverse inclusion holds by simply reading an actual-list law at the end of each circuit. In particular, if the actual-list laws force the starting probabilities from **each** reachable start, the whole circuit law is forced, even with memory.

*Proof.* Apply $E$ separately to each occurrence of $L$. This produces disjoint copies $T_s L$ indexed by $s$. To read a reachable $X$, take any circuit producing $X$ from $L$. Run that circuit on copy $s$, with all labels transformed by $T_s$, and record the probability $w_s(X)$ of its marked output $T_s X$.

The number is independent of which circuit gave $X$. Fix a circuit producing $T_t X$ on a twin copy $t$. Run either candidate circuit on $s$ alongside this fixed one on $t$. Their marked labels are equal in this one experiment. Each marked probability agrees with its reading when its own circuit runs alone, since either circuit can go first and its output remains untouched by the other. This compares both candidates with the same number on $t$. No gate is moved through the common initial split.

Set $F_H(X)=\sum_s w_s(X)$. At a present occurrence $X$ use the empty circuit, then sum the probabilities of the outputs of its split. This recovers its present reading. For any reached list and any next gate, take one circuit giving that list. Run the transformed circuit and gate on each copy separately. The input and output readings are the corresponding $w_s$ values by what we just proved. Summing their conservation identities gives conservation for $F_H$. Since its starting sum is one, this supplies the asserted law.

Finally, let $C$ be the spectator list at the step from $H$ to $H'$. To read a label produced using only $C$, first split just $C$ by $E$ and run the transformed circuit on its $s$ copy. All operations on the other occurrences can be deferred until afterwards. Those operations can be the $E$ splits of the old inputs, or the step itself followed by the $E$ splits of its outputs. Neither choice affects the marked reading. This gives equality of the two $w_s$ values and then of the sums. $\square$

The lemma constructs an auxiliary law on all future lists which matches the present readings. Different future histories can still select different auxiliary laws. This distinction is essential for the two states from one identity.

## Applying the transfer to the three-output gate

Two full levels of second-slot splits give the scalar column $D$ with entries $(-\epsilon)^j$ for $j=4,5,6,7,8$, with multiplicities $1,2,3,2,1$. This uses $R^2=I$. Form the [fixed split with duplicates](2026-12-26-three-sharp.md#getting-scalar-copies-from-two-noncommuting-rotations) by using three levels of $D$, except that branches beginning with exponent 5 stop at depth two, and those beginning with 7 stop at depth four. Every scalar in this split $E$ occurs at least twice. A repeated first choice gives duplicates and so does any later repeated choice under 4 or 8. Among words using only 4 and 8, mixed words can be permuted, and $12=5+7$, $24=7+5+6+6$ give duplicates for the constant words. Scalars commute with (1).

At each history the starting row span for Lemma 3 equals $W$, since the first two outputs recover $SX,RY$ over $K$ and $S,R$ are invertible. By the [actual-list theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) its auxiliary law has the form $F_H(X)=H_{q_H}(X)$ for a unique $q_H$. The form is normalized on the current list and hence also on $B$ by isometry.

## Which parts of the form can change

Let $C$ be the untouched sublist at one step. By Lemma 3 the two auxiliary laws agree on every label obtainable from $C$ alone. If their common total on $C$ is positive, divide by it and use uniqueness of the representing form in the [actual-list theorem](2026-12-26-three-sharp.md#why-the-weights-are-quadratic) starting at $C$. This identifies the two restrictions on its row span. If that total is zero, positivity puts each of the rows in both radicals, giving the same conclusion. This proves condition 2.

Call a list protected if deletion of up to two entries preserves $W$. For every proper hyperplane $U$ of $W$, count occurrences with some row outside $U$. Protection means every count is at least three. No count decreases at (1). If just one input lies outside, all three outputs do. If both do, at most one output lies entirely in $U$, since **any two** coefficient rows recover the inputs up to $S,R$. Their determinants are $a^2-b^2$ and $\pm c(a+b)$ up to sign, all nonzero. Protection persists. Condition 2 thus makes the extracted form constant throughout the continuations of a protected list.

For any $H$, make a protected extension $\bar H$ by splitting each nonzero occurrence once in the second slot. The extracted form at $H$ equals the one at $\bar H$. Indeed, the initial split $E$ in Lemma 3 begins with $\bar H$. Hence every $w_s(X)$ there equals $H_{q_{\bar H}}(T_s X)$ by protection. Summing over $s$ gives $F_H(X)=H_{q_{\bar H}}(X)$ on every reachable label since the scalar column has sum of squared marked moduli one. Uniqueness of the representing form gives $q_H=q_{\bar H}$. Now if $H'$ is obtained by one second-slot split, $\overline{H'}$ is a continuation of $\bar H$ up to interchanging independent splits. This proves condition 3.

Conversely any family with conditions 1–3 supplies normalized readings. Each individual outside reading is preserved by condition 2. Conservation of the operated total follows by subtraction, and (2) follows by doing the two operations in sequence. Equal labels at the same history always agree. The family is recovered uniquely from its readings. On a protected continuation it is constant by condition 2, so the summation in Lemma 3 extracts it back. At all other histories condition 3 identifies it with that of $\bar H$. This proves the asserted bijection. In the vector case $W=K$, so normalization leaves just the scalar squared norm law. $\square$

## Two states from one identity and a single comparison

Start at $I_d$. Each possible first split gives three invertible labels and hence a protected list. Each branch therefore has a single density matrix throughout. There is no interchange of disjoint gates changing which slot took the first nonzero input. Conversely choose any two trace-one positive semidefinite Hermitian matrices. Use the first or second according to that initial slot and give the root probability one. There is no spectator constraint on the first gate, and its three output probabilities sum to one for either choice. These are all assignments, including when the two matrices differ.

Write $A$ for a full level of first-slot splits and $B'$ for a full level of second-slot splits. Compare the histories
$$
                         A B' B'\qquad\text{and}\qquad B' B' A
$$
in chronological order. Each uses $1+3+9=13$ gates. Both end at the same multiset of 27 nonzero scalar multiples of $S$, since the two $B'$ levels together form the scalar column $D$. Choose one matching copy $hS$ and append the same [one-identity tomographic experiment](2026-12-26-one-identity.md#reading-a-whole-cyclic-diagonal-at-once) to it on each side, leaving the other copies alone. Where the identity experiment gives a label $X$, this gives $hXS$. Its reading is $|\tau h|^2$ times the reading for the conjugated density matrix $S\rho S^*$. Equality of these final readings forces equality of the two states. The common trace and $d^2-1$ independent final readings suffice. Fewer scalar equalities between corresponding probabilities cannot suffice, since on the traceless Hermitian space a nonzero kernel direction permits opposite small perturbations of $I_d/d$. This proves Theorem 2. $\square$

The initial choice between two branches is observable through later tests if the states differ. The single comparison removes exactly that freedom. For arbitrary starting lists, condition 2 locates the possible changes in the state at gates whose untouched rows fail to span the space.

The equality test within one circuit matters even for vectors. Start from one nonzero label and mark its wire. Give all probability to the marked wire. Whenever it is consumed, move the mark to the first nonzero output of that ordered gate. Independent operations commute and the combined test is exact. In the fixed tree $E$ every output has a twin, yet just one wire carries the mark. This rule violates precisely the equality requirement within a circuit.
