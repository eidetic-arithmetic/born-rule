# Arbitrary multiplicities on unary cubes

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment and gate](mixed-erasures.md) · [Path variation and the one-factor calculation](unary-density.md#a-variation-bound-along-one-path-at-a-time) · [Ordinary differences and phases](unary-density.md#ordinary-differences-in-a-mixed-product) · [Exact checks](check_unary_bridges.py)

## The unary product theorem

Use the standard vector gate in any dimension with probability, zero readings on zeros, simultaneous equality, interchange and conservation of each single operated total. Suppose at every history, on every disjoint family of unary splits in either slot, each surviving wire satisfies
$$
                        \prod_{\nu=1}^k(T_{g_\nu}-z_\nu)f=0,
                           \qquad f=p-q,
$$
for a fixed finite list of complex numbers, the same for either slot.

**Theorem.** Then $p=q$ at every history. The multipliers have arbitrary multiplicities. A product imposed on $p$ itself also suffices by adjoining one ordinary difference. No extra condition on the effect of a mixed gate on spectators is needed.

For nonzero multipliers of modulus different from one the proof uses only unary continuations. The new step is to treat a repeated multiplier on a single orbit. A path reading, after rescaling, is a polynomial of bounded degree in the transition indicators of a finite chain indexed by exponent. This allows a uniform bound on every path from the absolute first moment under just one choice of transition probabilities.

## A bound on paths of a finite Markov chain

Consider a fixed finite irreducible aperiodic Markov chain, allowing distinct edges with the same initial and final states and assigning every available edge a strictly positive probability. A bridge of length $N$ has any fixed feasible initial and final states. On paths of length $N$ use the indicators of taking a specified edge at a specified time. For a complex polynomial $P$ of degree at most $D$ in these indicators,
$$
             \max_{\rm bridge}|P|
                 \ \le\ (1+CN)^D\,\mathbb E_{\rm bridge}|P|.       \tag{1}
$$
The constant depends only on the chain. The same conclusion holds, with a constant factor, when just the initial state is specified.

Indeed every positive entry of every nonnegative power of the transition matrix is bounded below by a common $\eta>0$. Some fixed power is strictly positive by primitivity, all later powers are stochastic averages of its rows, and there are only finitely many earlier powers. At any one time on a bridge, every feasible edge has conditional probability at least $\delta=\eta^2$ times the minimum positive edge probability, by the two path segments on either side. Here the conditioning is only on the two endpoints.

Induct on $D$, starting with constants. Reveal the edges successively and take the differences of the conditional expectations of $P$. Fix an edge at time $n$ (starting at zero). On that event the preceding path is a bridge of length $n$. The difference from revealing the edge is a polynomial of degree at most $D-1$ on that preceding path. In fact monomials involving only earlier times cancel. In every other monomial the current or future factors are averaged conditionally on the current state and the final state, with or without the specified edge. The resulting coefficients are constants on this event by the Markov property. At most $D-1$ earlier factors remain. Its conditional absolute first moment is at most $2\mathbb E_{\rm bridge}|P|/\delta$ by conditional expectation and the edge probability bound. Induction bounds the difference pointwise by this number times $(1+CN)^{D-1}$. Sum over $N$ differences and include the initial expectation to obtain (1) with $C=2/\delta$. In the unconditioned case each feasible endpoint has probability at least $\eta$, which proves the final assertion.

## The highest difference sees only the labels and slots

Fix a nonzero $z$ of modulus $s\ne1$. On a single unary orbit let $u$ be a signed reading with the operated equations, equality and interchange, with the [variation bound along paths](unary-density.md#a-variation-bound-along-one-path-at-a-time) on its continuations. A finite linear combination of probability and Born readings with fixed auxiliary gates has this bound. Suppose $k$ copies of $T_i-z$ on disjoint splits annihilate $u$ on surviving wires, at every continuation of this family.

Use $s(r^2+r^3+r^4)=1$, $\pi_j=s r^j$ for $j=2,3,4$, and the orbit weight $\psi(\theta^e P x)=r^e\chi(P)^{-1}$ from the [one-multiplier calculation](unary-density.md#one-multiplier-on-an-orbit). If the required character is impossible, omit one factor and apply that calculation to the rest. This removes one factor and iteration gives zero. Otherwise at a history after $n$ further splits put
$$
                    V=z^{-n}u/\psi,\qquad D_i=T_i-1 .
$$
The $k$-fold ordinary differences of $V$ vanish, and each parent value is the $\pi$-average of its children. Products of $D_i$ with pending gates preserve this averaging on the complement. For $k=1$ the value of $V$ is constant throughout the orbit family and its unary continuations by the one-multiplier calculation and the average equation.

Suppose $k\ge2$. For $k-1$ pending gates $I$ the value of $D_I V$ is thus constant over the surviving family and protected under every unary preparation away from $I$. This use of the one-multiplier calculation is legitimate since undoing the scaling gives a fixed linear combination of readings with auxiliary gates. We show that any one pending gate can be moved to an equal input with the same slot without changing this constant, provided there is a spare.

Fix the other $k-2$ gates and write $W$ for their difference applied to $V$. A disjoint split changes $W$ by the same amount at all its spectators, by the preceding observation. Let $i,i'$ be equal inputs, and $l$ a spare. After splitting $i$, compare each child value of $W$ to the value on $l$ by subtraction. These differences are unchanged on also splitting $i'$. In the opposite order the corresponding differences for the children of $i'$ are unchanged on splitting $i$. They coincide on the common history by simultaneous equality. Taking their $\pi$-averages gives
$$
                W(i)-T_i W(l)=W(i')-T_{i'}W(l).
$$
Since $W(i)=W(i')$, the two candidate highest differences agree.

In particular, retain $k-1$ unused sources in the orbit and one extra spare. For any sufficiently high labels on the other wires, the highest difference at those inputs depends only on their labels and slots, independently of all preparations on the other wires since the sources were retained. Prepare matching copies from separate sources by [unary reachability](vector-extreme.md#a-product-of-disjoint-differences), move the pending gates onto the copies one by one, and read on the spare. With the pending gates on those copies all preparations on the other wires can be omitted by protection. The height threshold depends only on the retained sources. No history with a prescribed output list has been identified with another such history.

## A polynomial on exponent paths

Index a path from a nonzero wire $x$ by integer exponents starting at zero. At a decision time $e$ the current label is $\theta^e P x$. Choose the slot $T$ fairly and the child exponent $j$ with probabilities $\pi_j$. Send the chain from $(0,P)$ to $(j-1,P_{T,j}P)$ in one time step, recording the slot and child as the edge. Here the child rotations $P_{T,j}$ are $-S,S,S$ in the first slot and $-R,R,-R$ in the second, in order $2,3,4$. From $(a,P)$ with $a>0$ the only edge goes to $(a-1,P)$. The chain is finite, with $0\le a\le3$. Its decision states reach one another in every sufficiently large time by unary reachability, and the countdown states can all be reached using a last exponent-four step. Hence it is primitive. At time $N$ the path has made precisely the splits whose decision times were below $N$. Its marked label is at exponent $N+a$, the first exponent at least $N$.

**Claim.** On these paths $V$ at the marked label, with only the steps of the path performed, is a polynomial in the time and edge indicators of degree bounded independently of $N$. The degree bound can depend on $k$ and the dimension.

Induct on $k$, with $k=1$ already proved. First fix a bounded initial segment of actual splits. Among the siblings left by the first $k$ splits retain $k-1$ sources and an extra spare. Continue the marked path for a bounded number of further splits until its exponent is high enough for every subsequent label to be matched from any of those sources. A common number of initial splits suffices because exponents advance by at least two and the reachability threshold for all rotations is uniform. Conditioning on a particular such prefix costs bounded degree, by multiplying by its edge indicators and summing over the finitely many prefixes. Horizons too short to guarantee this prefix have bounded length and admit a polynomial by enumerating their paths.

After this prefix, for every attainable decision state at every exponent choose one path to it, using only the marked wire. Call this its chosen preparation, with the fixed prefix included. For the first state take the prefix itself. For every possible split edge from one such state to the next decision state, compare two preparations of the latter.

* The first uses the chosen preparation of the starting state and then that split.
* The second is the chosen preparation of the ending state.

The difference of the two $V$ readings, continued on the marked output and its descendants alone, has **order at most $k-1$**. Indeed at every further unary history on these descendants, the two evaluations of any highest difference $D_I V$ agree by the retained-source argument. All corresponding labels and slots agree and all exponents are high enough. The new signed law fits the induction hypothesis. Explicitly, for preparations $H_1,H_2$ of lengths $n_1,n_2$ and common ending label $y$, take on a further unary history $K$
$$
            u'(K)=\frac{z^{-n_1}u(H_1 K)-z^{-n_2}u(H_2 K)}{\psi(y)} .
$$
Rescaling this by the future split count and the orbit weight based at $y$ gives exactly the difference of the two $V$ readings. The path variation bound is finite for this difference. Its size need not be uniform in the chosen preparations, since the induction concerns only degree.

Now telescope. The actual reading is the chosen preparation's reading at the final state, plus, for every split taken, the difference just described evaluated on the remaining suffix. Indeed replace the actual prefix by the chosen one after each successive split, keeping the remaining path unchanged. For a split with exponent increment $j$ at time $e$, the suffix starts at $e+j$ and has horizon $\max(0,N-e-j)$. When this is zero the difference is simply its current value. Otherwise induction expresses it by a polynomial on the suffix, using relative rotations from its fixed starting state, which just relabels the edges. Multiply by the indicator of this split edge at time $e$ and sum over times and edges. The final chosen reading is a function of the chain state at $N$, hence a linear combination of last-edge indicators. This increases the inductive degree by at most one in addition to the bounded prefix cost. The claim follows.

## Returning to Born probabilities

For the chain just defined, the path variation bound gives $\mathbb E_\pi |V|\le M/|\psi(x)|$ at every horizon, by cancellation of the factors $s^n r^e$ exactly as in the one-multiplier calculation. Consequently (1) and the claim give $|V|\le C'(1+N)^D$ on **every** stopped path. A path of $n$ actual splits ends at some exponent $N\le4n$ and is itself such a stopped path. Therefore under the Born child probabilities $b_j=\theta^{-j}$ and fair slots,
$$
           \mathbb E_b\sqrt{|u_n/q_n|}
                \ \le\ C''(1+4n)^{D/2}
                    \left(\sum_{j=2}^4\sqrt{b_j\pi_j}\right)^n
                         \ \longrightarrow\ 0.
$$
Here $|u_n|=|\psi(x)|\,|V|\prod\pi_j$ and $q_n=q(x)\prod b_j$ along the chosen path. The base is strictly below one by Cauchy–Schwarz since $s\ne1$.

The convergence extends to every product of nonzero multipliers off the unit circle. Induct on the number of factors. For two distinct multipliers $z,w$, fix an extra split $i$ on a spare. Both $(T_i-z)u$ and $(T_i-w)u$ on the complement satisfy shorter products. Their difference is $(w-z)u$, so convergence follows by subadditivity of the square root. If needed, condition on the first split and child to obtain a spare. The empty product already gives zero.

For the theorem first [remove ordinary differences and the other unit phases](unary-density.md#ordinary-differences-in-a-mixed-product). That argument has no multiplicity restriction and uses only the original normalization and the signed classification results. Reserve any remaining zero factors as a family $J$ of unary erasures. Apply the convergence to $u=T_J f$ on the unary descendants of any surviving wire. Since $u_n/q_n\ge-1$, its negative part is bounded by $\sqrt{|u_n/q_n|}$. The expectation of $u_n/q_n$ equals $u_0/q_0$ by the operated totals. This proves $T_J f\ge0$ on every survivor. If $J$ is empty normalization finishes. Otherwise add one split on the observed wire. Every spectator has nonnegative deviation by treating one of the splits as already done, and every output block has nonnegative total deviation by doing its own split last. Normalization forces every block total to vanish. This gives $T_J f=0$ and the [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) concludes. $\square$

## Finite checks

[The checker](check_unary_bridges.py) uses $r=2$, $z=1/28$ and exact integer arithmetic after clearing denominators. A truncated polynomial in an auxiliary variable gives simultaneous examples of orders one through four satisfying the operated equations. On all 1,296 ten-step paths of the scalar chain it checks the telescoping identity, including 2,184 changes of preparation across paths. It computes every bridge difference twice, first from complete prefixes and then by multiplying a polynomial on the preceding path by coefficients obtained from the endpoint and the current edge. There are 3,920 nonzero differences across paths. The examples exercise the signed calculation without requiring probability normalization.
