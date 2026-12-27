# A repeated contracting factor on vector labels

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Gate and conventions](mixed-erasures.md) · [Alternating pairs](unary-skew.md#seven-arithmetic-comparisons) · [Unary periods](unary-orders.md#periods-in-the-number-of-unary-splits) · [Plane](plane-phase.md#products-on-unary-gates)

## Two arbitrary factors, allowing extra erasures

Use the standard vector gate in any dimension, single operated totals, probability, simultaneous equality and interchange. Let $f=p-q$ denote deviation from Born, and let $T_i$ perform either unary split on wire $i$.

**Theorem.** Let $z$ be any complex number. If for some fixed $m\ge0$,
$$
                      T_J(T_i-z)(T_j-z) f(k)=0
$$
for any $m$ disjoint unary splits $J$ and two further disjoint unary splits $i,j$, on every surviving wire $k$ at every history, then $p=q$ throughout. Additional distinct simple factors of arbitrary complex multipliers other than $0,1,z$ are allowed. In particular **every product of two arbitrary unary factors suffices**. No condition on the change of a spectator at a mixed gate is required.

The point is that a skew matrix need only vanish within a single unary orbit. Positivity and the different lengths of paths to the same label then exclude the entire deviation. This last step uses actual probabilities and would fail for general signed readings with no lower bound.

### Restricting to one orbit

The [separation by extra splits](unary-skew.md#isolating-a-repeated-multiplier) removes all distinct simple factors other than one, because (2) there for a single position forces zero. This use needs no dimension restriction. If the two multipliers are different, the [ordinary differences and erasures theorem](unary-orders.md#no-restriction-on-mixed-spectator-changes) then finishes. For repeated $z$ we can assume $z\ne0,1$ by that same theorem.

Reserve $J$ and let $u=T_J f$ on all remaining wires and their continuations. In particular $u\ge-q$. For distinct wires there define
$$
                            B(i,j)=(T_i-z)u(j).
$$
This is skew by the separated sum identity. To see this directly, apply the product of the $m+2$ factors to the total of $f$ at all corners. The surviving wires drop out by hypothesis. Every operated block cancels along its own direction except for the scalar $1-z$ on the two distinguished blocks, or $1$ on the other blocks. Do the same after one more unary split on a spare wire. The two distinguished terms acquire the factor $z$, and every other term becomes zero by the hypothesis. Hence $B(i,j)+B(j,i)=0$ for every independent slot choice. This also proves independence of the slot in the definition. We may first restrict to lists with at least three nonzero wires on the complement of $J$, a restriction preserved by all operations.

For fixed $i$ this is a signed reading with exact operated totals on the other wires, by interchange. Thus $B$ has both transfers by skew symmetry. It has unary spectator multiplier $z$ by the two-factor hypothesis. Its variation in each argument with the other fixed is bounded by $2(1+|z|)$. The [one-orbit calculation](unary-skew.md#unary-paths-in-a-skew-matrix) and [seven gates](unary-skew.md#seven-arithmetic-comparisons) therefore give
$$
                T_i u(j)=z u(j)
                 \quad\text{if }x_j=\theta^e P x_i,\quad
                  e\in\mathbb Z,\quad P\in\langle S,R\rangle .
                                                                  \tag{1}
$$
For $|z|=1$ the same assertion follows already from the [unary character rule](unary-orders.md#what-a-unary-phase-requires). To prove $u\ge0$ on lists with fewer than three nonzero wires it suffices to prove it after splitting a given wire, then sum its children's readings.

### Comparing the lengths of unary paths

Fix a nonzero wire $x$ at any history. Work on the unary tree of $x$ alone. Every pair of wires there satisfies (1). If $|z|>1$, split a sibling repeatedly, keeping a selected child untouched. Boundedness forces its reading zero. If $z$ is nonreal, reality already gives the same result. The unit-modulus cases of the theorem are covered by the [unary period theorem](unary-orders.md#periods-in-the-number-of-unary-splits) with its [planar completion](plane-phase.md#products-on-unary-gates).

Let $0<|z|<1$ be real. After $n$ splits replace the readings by $z^{-n}u$. They now protect spectators on this tree and multiply the operated total by $z^{-1}$. Use the [duplicate tree](causal-histories.md#applying-the-transfer-to-the-three-output-gate) once. For each output $y$ of that fixed tree we have a disjoint twin of the same label. Leave the twin untouched. Any marked descendant of $y$ in this scaled law has a value depending only on its label: produce the alternative label on the twin, compare on the common list, and use spectator protection. Write $F$ for these readings on the descendants of this particular $y$. The exact identity
$$
                   F(y)=z^l\sum_{\text{paths of length }l}F(v)
                                                                  \tag{2}
$$
holds by summing successive splits, for instance always using the first slot. The sum counts multiplicities.

A path of length $l$ ends at $v=\theta^e P y$ with $2l\le e\le4l$. The same label is reachable in $e/4+O_d(1)$ individual splits. Indeed first use a bounded word for the signed rotation. Then use a first-slot word of length $h$ divisible by $d$ with $4h$ just above the remaining exponent. Increase $h$ by one full cycle if needed. Replacing a bounded number of exponent-four letters by exponent-three letters attains the desired exponent without changing signs. This works for all sufficiently large $l$.

Write $s=|z|$. On this shorter history the bound $u(v)\ge-q(v)$ gives
$$
                     F(v)\ge -C_{d,z} s^{-e/4}q(v)
$$
when $z>0$, with a constant also depending on $z$ and the fixed duplicate tree. For negative $z$, one further split on a spare gives the bound with the opposite sign as well, using (1) and the same lower bound. Thus in that case $|F(v)|\le C_{d,z}s^{-e/4}q(v)$. Inserting these estimates in (2) gives in either case
$$
                F(y)\ge -C_{d,z} q(y)
                \left(\theta^{-2}s^{1/2}+\theta^{-3}s^{1/4}
                                      +\theta^{-4}\right)^l .
$$
The base is strictly below one, since the three Born fractions sum to one. Consequently $F(y)\ge0$ for positive $z$, and $F(y)=0$ for negative $z$ by the corresponding absolute estimate. Reverse the fixed duplicate tree using its scaled operated equations and protection. This proves $u(x)\ge0$ at the starting wire.

We have proved nonnegativity after any $m$ pending unary gates. When $m=0$ use normalization. Otherwise add one more unary split, on the wire being read. Every spectator after all $m+1$ splits has nonnegative deviation by viewing any one split as already performed at the base. Each operated block has nonnegative total deviation by doing it last. Normalization forces all block totals to vanish, giving $T_J f=0$ on the surviving wires. The [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) finishes the proof. $\square$
