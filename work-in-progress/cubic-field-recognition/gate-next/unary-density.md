# Following one wire through unary splits

**Arbitrary orders.** [The Markov bridge argument](unary-bridges.md#the-unary-product-theorem) removes every multiplicity restriction below. It uses the one-factor calculation and phase reductions in this note.

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment and gate](mixed-erasures.md) · [Unary phases](unary-orders.md#what-a-unary-phase-requires) · [The two-factor argument](unary-pairs.md)

## Every nonunit multiplier up to multiplicity three

Use the standard vector gate in any dimension, with probability, simultaneous equality, interchange, the zero convention and conservation of each single operated total. Write $f=p-q$ for the deviation from Born. Suppose on every disjoint unary family at every history, on every surviving wire,
$$
       T_J\prod_{\nu=1}^k\prod_{i\in I_\nu}(T_i-z_\nu)f=0,
       \qquad |J|=m,\quad |I_\nu|=h_\nu .
$$
Here $m\ge0$ is fixed, the $z_\nu$ are distinct nonzero complex numbers of modulus different from one, and $1\le h_\nu\le3$. Each split can use either slot with the same multiplier.

**Theorem.** Then $p=q$ everywhere. Up to the last application of the [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) the proof needs only unary continuations. In particular if $m=0$ there is no need for any mixed gate.

### A variation bound along one path at a time

Take one nonzero wire and a finite tree of unary choices starting there. At a leaf read the wire after performing **only the steps of its path**. Slots can be chosen at each internal node and depths can vary. The sum of these probabilities over the leaves is the starting probability by the operated equations. Consequently, for any fixed finite linear combination $u$ of the readings $p,q$ with auxiliary disjoint gates performed or withheld, the sum of the absolute values at these leaves is bounded by the sum $M$ of the absolute coefficients. The same bound holds on every continuation of the complement. Interchange allows the auxiliary gates to be done first.

The unary orbit of $x$ consists of $\theta^e P x$, $e\in\mathbb Z$, $P\in\Gamma=\langle S,R\rangle$. A step in slot $T=S,R$ has children of exponents $j=2,3,4$ with rotations $P_{T,j}$ respectively $-S,S,S$ and $-R,R,-R$. The Born fractions are $b_j=\theta^{-j}$.

### One multiplier on an orbit

Suppose on a family in one orbit and its unary continuations each unary split of the family multiplies every other reading of $u$ there by $z\ne0$. Put $s=|z|$, $\lambda=z/s$, and choose $r>0$ by
$$
                   s(r^2+r^3+r^4)=1,\qquad \pi_j=s r^j.
$$
Either $u$ vanishes there or there is a character $\chi$ of $\Gamma$ with
$$
      \chi(S)=\chi(R)=\lambda,\qquad \chi(-I)=1,
$$
trivial on the stabilizer of $x$. In the latter case, at each history the readings in the family are proportional to
$$
                   \psi(\theta^e P x)=r^e\chi(P)^{-1}.              \tag{1}
$$

Indeed rescale by $z^{-n}$ after $n$ splits of that family. Spectators are now protected. With at least three sources, readings on single paths to sufficiently high labels depend only on the label. Compare two paths by a third from an unused source, using [reachability](vector-extreme.md#a-product-of-disjoint-differences) and equality in the simultaneous preparations. Denote these rescaled readings by $F$. On the high levels the function $R(e,P)=r^{-e}F(\theta^e P x)$ satisfies
$$
        R(e,P)=\lambda\sum_j\pi_j R(e+j,P_{T,j}P).
$$
At first entry into a remote strip of four exponents, choose the slots fairly and the children with probabilities $\pi_j$. The expected absolute value of $R$ there is at most $r^{-e_0}M$ from an initial source of exponent $e_0$. In fact along a path of length $n$ the factor $s^n r^{e-e_0}$ in its probability cancels the scaling of its absolute reading. Condition on all slot choices and apply the preceding variation bound.

Each state of the remote strip has probability at least a fixed $\epsilon>0$. First stop in a strip a sufficiently large fixed distance earlier. From each state there the [unary paths](vector-extreme.md#a-product-of-disjoint-differences) reach every specified endpoint, using a final exponent-four step so that entry is at that endpoint. Thus $R$ is uniformly bounded on the tail. If two words have the same exponent and rotation but unequal phase products, iterating to a strip beyond both endpoints gives a strict loss in the sum of absolute coefficients, since the two contributions to that state combine. The loss is uniform in the initial state. Iteration would give zero. Otherwise the [phase argument](unary-orders.md#what-a-unary-phase-requires) applies unchanged. On the high tail all rotations occur, and appending exponent three or four in the first slot shows that the phase depends only on rotation. Concatenation gives the character, with the stated values by the child rotations. Multiplying $R$ by $\chi(P)$ gives an ordinary harmonic function, constant by iterating the strip oscillation contraction with common mass at least $\epsilon$. A nontrivial stabilizer phase would force this constant to vanish. Backing up the path equations gives the claim at the sources. If necessary first split to have three sources, then use the operated total and undo the nonzero spectator factors to recover the assertion at the original list.

### Two equal factors and the change of probabilities

Now suppose $(T_i-z)(T_j-z)u=0$ on every surviving wire for disjoint splits in that family, and $s\ne1$. If (1) is impossible then every $(T_i-z)u$ vanishes on the complement by the preceding result, and applying it again gives $u=0$. Otherwise define at each continuation
$$
                     V=z^{-n}u/\psi .
$$
Along a path $V$ at a parent is the $\pi$-average of the three values at the children, since $\psi$ changes by $r^j/\lambda$. A split of another wire **preserves the differences** of $V$ on any two simultaneous spectators. Indeed the change in $V$ on a spectator is $z^{-n-1}(T_i-z)u/\psi$, independent of the spectator by (1) on the complement of $i$.

Consider the three child values minus their $\pi$-average. These increments are unchanged by any disjoint preparation before the split. To see this, perform the preparation after the split by interchange. All three children are spectators, so their pairwise differences are unchanged. In particular the increments computed on two disjoint paths to the same parent label, with the same final slot, agree. Run both paths and both final splits together and use simultaneous equality for the corresponding children. Starting from a chosen wire, its first split supplies three independent sources. For all sufficiently high labels a third disjoint path therefore identifies the increments on any two paths from these sources, even if the latter have a common prefix. We can fix the initial slot throughout this comparison.

These increments are uniformly bounded. Stop the random path with child probabilities $\pi$ at first entry into a strip beginning at the desired high exponent. As above the specified label occurs with probability at least $\epsilon$, and the expected absolute value of $V$ is at most $M/|\psi(x_0)|$ for starting wire $x_0$. Extend the paths hitting this label by the specified slot. The expected absolute value after the extra split has the same bound. On the event of hitting this label and choosing child $j$, the difference of the two values is the fixed increment just proved independent of the path. Its absolute value is thus at most $2M/(\epsilon\pi_j|\psi(x_0)|)$. The finitely many early paths and either initial slot only change the bound by a constant. Hence $|V|\le C(1+n)$ along every path of length $n$.

Choose instead the Born child probabilities $b_j$, still with fair slots. Write $u_n,q_n$ for the readings at the chosen endpoint with only its own path performed. We have
$$
   \mathbb E_b \sqrt{|u_n/q_n|}
     \ \le\ C'\sqrt{1+n}
                 \left(\sum_{j=2}^4\sqrt{b_j\pi_j}\right)^n
                  \ \longrightarrow\ 0 .                         \tag{2}
$$
Indeed $|u_n|=|\psi(x_0)|\,|V|\prod\pi_j$ along that path, with the product over its successive choices, and $q_n=q(x_0)\prod b_j$. The base is strictly below one by Cauchy–Schwarz since $s\ne1$. One factor is included by adding a second.

The same convergence holds for any product on this family in which each nonunit, nonzero multiplier occurs at most twice. Induct on its length. If two distinct factors occur, fix a spare unary split $i$. The two readings $(T_i-z)u$ and $(T_i-w)u$ on its complement each satisfy a shorter product. Their difference is $(w-z)u$, so (2) in the sense of convergence to zero follows by subadditivity of the square root. When a spare is missing, condition on the first split and child to supply one. The empty product already asserts zero.

### Losing one copy of each multiplier

Fix $\nu$, write $z=z_\nu$, $h=h_\nu$ and reserve all gates outside $I_\nu$, including the erasures. Let $w$ be the reading obtained by applying those reserved factors to $f$. We claim on any one orbit in the complement that
$$
                    \prod_{i\in L}(T_i-z)w(j)=0
                            \qquad (|L|=h-1,\ j\notin L).          \tag{3}
$$
We may assume at least $2h+1$ wires of the orbit are available. Otherwise split the observed wire sufficiently often, keeping the pending gates, and back up by the operated totals.

By [separation of the multipliers](unary-skew.md#isolating-a-repeated-multiplier), for every $h$-set $E$ of these wires,
$$
                 \sum_{j\in E}
                    \prod_{i\in E\setminus\{j\}}(T_i-z)w(j)=0 .
$$
For clarity, applying the full product to the total zero of $f$ gives the sum over all operated inputs of their omitted-factor readings times $1-z_i$, taking $z_i=0$ for an erasure. Each omitted-factor reading acquires precisely its omitted multiplier under any extra disjoint unary step. Successive splits of a spare separate the distinct multipliers by Vandermonde interpolation, and $1-z\ne0$.

Fix the slot at each wire arbitrarily. For fixed $L$ the left side of (3) as a function of $j$ satisfies the one-multiplier rule on the complement, with the required path variation bound by expansion. Thus it vanishes or equals $c_L\psi(j)$. Divide the sum for $E$ by $\prod_{j\in E}\psi(j)$. The numbers $a_L=c_L/\prod_{i\in L}\psi(i)$ satisfy $\sum_{j\in E}a_{E\setminus\{j\}}=0$. Such numbers all vanish on at least $2h-1$ vertices. Indeed subtract the equations with one vertex replaced by another. Induction on $h$ applied off those two vertices gives equality under every one-vertex replacement, hence constancy and then zero. The case $h=1$ is immediate. This proves (3).

On a given orbit take $u=T_J f$ and allow all other factors only on that orbit. Equation (3) removes any one factor from the full product. It follows that the product with **one copy of each distinct factor removed together** annihilates $u$ there. Indeed two products with a common part and one remaining factor each, of different multipliers, imply annihilation by their common part by subtraction using the same extra split. Iterate this argument, supplying a spare as before. Every remaining multiplicity is at most two.

Apply (2) and its product extension on the chosen wire. Since $u_n/q_n\ge-1$, the negative part is at most $\sqrt{|u_n/q_n|}$. The expectation of $u_n/q_n$ is $u_0/q_0$ by the operated totals. We obtain $T_J f\ge0$ on every survivor. For $m=0$ normalization gives equality. Otherwise add one more disjoint unary split. Every spectator has nonnegative deviation by treating one of the $m+1$ splits as already done. Each output block has nonnegative total deviation by doing its own split last. Normalization forces all block totals to vanish, giving $T_J f=0$ by choosing the extra split on the observed wire. The [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) concludes. $\square$

## Extra factors of unrestricted multiplicity

**Corollary.** With the full standard vector gate, an arbitrary finite product of unary factors suffices on $f$ or on $p$ if each real multiplier $z$ with $0<z<1$ occurs at most three times. All other multipliers are unrestricted, including ordinary differences, erasures and arbitrary phases. For a product on $p$, append one ordinary difference to obtain a product on $f$.

### Ordinary differences in a mixed product

Suppose $r_0>0$ factors have multiplier one. Reserve $r_0-1$ of those differences and let $w$ be the resulting signed reading on the remaining wires. It has total zero by [complement cancellation](single-cubes.md#the-complement-identity). Write
$$
                   A=\prod_{i\in D}(T_i-z_i)
$$
for the other factors, so each $z_i\ne1$, possibly zero. For fixed gates in $D$, the law $Aw$ on their complement protects all unary spectators by the hypothesis. It has bounded variation by expansion. By [signed unary protection](unary-orders.md#signed-unary-protection) it equals $c q$ on the complement at this history. We may assume there are at least two spare nonzero wires outside $D$, by splitting the observed wire first if necessary and backing up by the operated totals. The coefficient is unchanged by unary splits of those spares, using an untouched wire.

If one gate $i\in D$ is replaced by a disjoint spare split $g$ with its same multiplier, the new coefficient is again $c$. Indeed on a second spare perform both factors together with the common ones. The two orders give the respective coefficients times $(1-z_i)q$ on that spare.

For the input of gate $i$ write $x_i=A_{-i}w(i)$, with the indicated factor omitted. After one further spare split $g$ its value becomes
$$
                      x_i'=z_i x_i+c q(i),
$$
by the replacement just proved. Apply $A$ to the zero total of $w$ after $n$ successive splits on a spare, leaving another untouched. The operated blocks contribute $(1-z_i)x_i^{(n)}$ by their own single operated equations. The complement contributes $c$ times its fixed Born mass. Thus, with $Q$ the positive Born mass on the domain of $w$,
$$
          0=cQ+\sum_{i\in D} z_i^n\big((1-z_i)x_i-cq(i)\big)
                                      \qquad(n\ge0).
$$
Use $0^0=1$ here. Vandermonde separation of the constant term gives $c=0$, including the case $D=\varnothing$. This removes one ordinary difference. Iterate.

### Removing the other extra multipliers

Omit a nonzero factor and apply the others to $f$ on the complement of their gates. This law has the omitted unary multiplier. If its modulus exceeds one, repeated splits of a spare contradict boundedness unless the law vanishes. If its phase is nonreal, (1) is impossible since $R^2=I$. A negative real multiplier in odd dimension is likewise impossible by $S^d=I$. These arguments apply on the unary descendants of each observed wire, splitting first if needed.

For the remaining phase $-1$ in even dimension above two the [negative-phase exclusion](unary-orders.md#eliminating-the-common-negative-phase-above-dimension-two) gives zero. In the plane the [signed classification](plane-phase.md#the-signed-classification) gives a common multiple of the signed area on the complement. Use the incidence proof of (3) with the area in place of $\psi$ and the whole complement in place of one orbit. Explicitly, an observed wire of zero area already reads zero. Fix any zero-area wires among the $h-1$ selected inputs of multiplier $-1$. In the separated identity all terms omitting one of those inputs vanish. On the remaining positions use arbitrary wires of nonzero area, as many as needed by splitting the observed wire, whose children all have nonzero area. Divide by the product of their areas and apply the same subset argument. Thus a factor $-1$ can be removed globally.

### Arbitrarily many negative contractions

There remain positive contractions of multiplicity at most three, negative contractions of arbitrary multiplicity, and erasures. If there are negative factors, group them and the erasures as
$$
                    B=T_J\prod_{i\in D}(T_i+a_i),
                    \qquad 0<a_i<1.
$$
All coefficients in the expansion are nonnegative. In the proof of (3) for each positive multiplier reserve $B$ along with the other pending factors. The same proof then applies to $u=Bf$ on a chosen orbit. Its endpoint ratios have the lower bound $-\prod_i(1+a_i)$, and it has the path variation bound by expansion. Hence (2) and the operated equations again give $Bf\ge0$ on every survivor. With no positive factors this already follows from the hypothesis.

Apply two disjoint copies of $B$ to the zero total of $f$. Every surviving term is nonnegative by expansion of one copy. Each operated block contributes its omitted-factor reading times $1+a_i$, or times one for an erasure. Each such reading is nonnegative because it still contains a full copy of $B$. Thus all the omitted-factor readings vanish. Omit a fixed negative factor in one copy. We obtain a product of erasures and negative factors alone annihilating $f$. To use it on any prescribed survivor, take that wire as the input for the omitted split.

Write this new product as $T_{J'}\prod_{i\in D'}(T_i+a_i')$. Its expansion gives $|T_{J'}f|\le Cq$ on every survivor. Indeed the term with all negative-factor gates withheld has strictly positive coefficient, and each other reading is at least $-q$. When necessary first split the observed wire to supply enough spare inputs for $D'$ and back up by the operated equations.

Omitting a remaining negative factor of multiplier $z$ now gives a law bounded in absolute value by a constant times $q$, by expansion of the other factors. By (1) the absolute value along an isolated path always choosing exponent four changes at each step by $s r^4$. But
$$
            s r^4=\frac{r^4}{r^2+r^3+r^4}>\theta^{-4}
$$
since $s<1$ implies $r>\theta^{-1}$ and the displayed fraction increases strictly with $r$. The bound by $q$ forces zero. This removes all negative factors. The [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) finishes the proof. $\square$
