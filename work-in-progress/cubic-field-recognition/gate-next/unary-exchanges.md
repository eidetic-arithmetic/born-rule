# Arbitrary unary counts and bounded dependence on the individual splits

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment and gate](mixed-erasures.md) · [Exchanges including mixed gates](exchange.md) · [Two slot multipliers](unary-slots.md) · [Exact arithmetic](check_unary_exchanges.py)

## The unary exchange theorem

Use the standard vector gate with probability, zero readings on zero wires, simultaneous equality, interchange of disjoint steps and conservation of each single operated total. A unary split uses one nonzero input, in slot $S$ or $R$. Write $f=p-q$ for deviation from Born. For two different wires $a,b$ write
$$
                     E_t(a,b)=T_a^t-T_b^t
$$
for choosing which wire to split in slot $t$. Suppose that for some fixed $k\ge1$ at every history on every disjoint family of $k$ pairs and on every surviving wire,
$$
                      \prod_{i=1}^k E_{t_i}(a_i,b_i) f=0.           \tag{1}
$$
The slots may be chosen independently between pairs. The same test on $p$ is identical.

**Theorem.** Then $p=q$ at every history, in every dimension. No test of mixed spectator changes is needed.

In particular one may use arbitrary functions of the two unary counts as coefficients of a polynomial of degree below $k$ in the individual unary switches, separately on each cube. Equivalently, every non-Born law has a single unary slot whose balanced choices attain full degree at every order somewhere on the continuations of any history with nonzero deviation, with the slot allowed to depend on that history. This follows from the [balanced slice argument](exchange.md#full-degree-on-one-balanced-slice-at-every-order) with just the two unary types.

The proof uses the signed laws obtained when all but one exchange have been fixed. They have two commuting shifts. We first identify their possible continuous range of multipliers by following one branch. Normalization of the original law then leaves just finitely many multipliers. No normalization is assumed on the complement of a fixed exchange.

## A signed law with one exchange

Let $u$ be a signed or complex law on all continuations of a list, with the single operated totals, zero and simultaneous equality rules and interchange. Suppose $E_t(a,b)u=0$ on surviving wires. Work on histories with at least eight nonzero wires. As in the [construction of the shifts](exchange.md#three-commuting-shifts-on-signed-readings), define $X,Y$ on laws by splitting any one other wire in slot $S,R$ respectively. One can choose the split away from an equality test, an operated block or another exchange, so the shifts preserve all these rules and commute. Write $D_S=X,D_R=Y$. A split in slot $t$ replaces a spectator reading by that of the law $D_tu$ at the old history.

We require the [path variation bound](unary-density.md#a-variation-bound-along-one-path-at-a-time) uniformly for all $X^iY^j u$. On a finite unary tree from a marked wire, the sum of absolute readings, each leaf read after only its own path, is bounded by a constant $M$. In our applications $u$ is a fixed finite linear combination of probabilities and Born readings with disjoint operations reserved. To realize the shift powers on a tree, perform them all on another spare and its descendants before starting the tree. The bound holds with the sum of absolute coefficients by the operated totals.

### One fixed shift works for all path lengths

Write $\Gamma=\langle S,R\rangle$ and $J=-I$. A letter $(t,j)$ of a path selects slot $t$ and the child with exponent $j=2,3,4$. The rotation $P_{t,j}$ is respectively $-S,S,S$ or $-R,R,-R$. Say that a marked wire $x$ has a neighbor if there is another wire $\theta^a P x$ with $|a|\le2$, $P\in\Gamma$. Every child just after a unary split has a neighbor.

There is an integer $C$ depending only on the dimension such that for the law $X^C Y^C u$, from any marked wire with a neighbor, path readings are invariant under arbitrary permutations of letters. We will also use replacements of up to four consecutive letters by another word of the same length with the same slot counts, exponent and rotation.

Choose $h$ large enough for all $\theta^e P x$, $e\ge h$, to be reachable on individual paths both from $x$ and from any neighbor, by [unary reachability](vector-extreme.md#a-product-of-disjoint-differences). Let $m$ bound the word length of all rotations in the generators $S^{-1},R$, and take
$$
                    B=h+20+4(m+2d),\qquad C=2(B+2).
$$
Here $d$ is the dimension. At a history with the indicated marked wire and neighbor, for $h\le e\le B$ form
$$
             V(e,P)= (X^{C-a}Y^{C-b}u)(w)
$$
where $w$ is any path from $x$ with endpoint $\theta^e P x$ and slot counts $a,b$. The notation on the right means reading its endpoint. The shifts act on the law, so further shifts may also be applied to these expressions. This value is independent of $w$. Indeed take a path $v$ from the neighbor to the same label with counts $a',b'$. At the simultaneous preparation,
$$
               (X^{a'}Y^{b'}u)(w)=(X^aY^b u)(v).
$$
Apply $X^{C-a-a'}Y^{C-b-b'}$ to this identity, valid for all shifted laws. The exponents are nonnegative by the length bound. The result compares every choice to the same value on $v$.

Let $L$ denote forward shift of $e$, and let $J$ act on the rotation by multiplication. The operated equations, whenever the indices fit, give
$$
 \begin{aligned}
 V(e,S^{-1}P)&=X(JL^2+L^3+L^4)V(e,P),\\
 V(e,R P)&=Y(JL^2+L^3+JL^4)V(e,P).                                 \tag{2}
 \end{aligned}
$$
These right sides commute, including the central sign. Thus at levels $h$ through $h+19$ a product of up to $m+2d$ generators in the rotation argument may be reordered freely. In particular for any $P$ in front, two consecutive child rotations on the right may be interchanged. Write $P$ by at most $m$ generators and each $S$ by $d-1$ copies of $S^{-1}$, keeping the central signs.

Keep the four levels $h,\ldots,h+3$ for every rotation. They determine the reading $(X^C Y^C u)(x)$ by expansion to first entry into the four levels. Indeed a path with counts $a,b$ contributes $X^aY^b V(e,P)$. After one letter $(t,j)$ the four levels at the new marked wire are
$$
                    D_t V(e+j,P P_{t,j}),\qquad h\le e<h+4 .
$$
This follows by prepending the letter to the defining paths. **These new levels are polynomials in the shifts applied to the old four levels.** For $t=S$, (2) expresses $X V(e+4,P)$ by $V(e,S^{-1}P)$ and $X$ times the two intermediate levels. Iterate for levels up to $h+7$. For $t=R$ use the second equation, moving the sign as needed. This uses no inverse shifts.

Compare now the four levels after swapping two successive letters. Both are obtained by prepending the two letters in the defining paths. For example, if the two rotations are $A_1,A_2$ and the counts and exponent of the two letters together are $a,b,e_0$, the entry for $(e,P)$ after those letters is
$$
                X^aY^b V(e+e_0,P A_2 A_1)
$$
in the original list. The powers of $X,Y$ agree after the swap, and the two rotations may be interchanged as proved above. The same comparison works for the stated replacements of up to four letters, using levels at most $h+19$. The polynomial update transports the equality through **every suffix**, since the comparison holds also for all shifted laws. Each prefix leaves a neighbor available. Recovering the current reading from the four levels proves the assertion. The fixed shift bound has not grown with the length of the suffix.

### Signed mixtures on the path

From such a marked wire use the six-letter alphabet with a factor $1/2$ for each slot choice. For the law $X^C Y^C u$, the quantities $2^{-n}$ times the readings of words of length $n$ form consistent complex cylinder masses of total variation bounded by $M$. To see the variation bound, preselect the slots fairly and independently at every internal vertex, then average the path bound. The masses are invariant under permutations.

Consequently the reading at a word $w$ has the form
$$
                         \int \prod_{(t,j)\in w} p_{t,j}\,d\mu ,
               \qquad p_{t,j}\ge0,\quad\sum_{t,j}p_{t,j}=2.        \tag{3}
$$
Indeed push the length-$n$ masses forward to twice their empirical frequencies. Take a weakly convergent subsequence on the compact simplex, available by the variation bound. At each fixed length the frequencies from a random ordered sample without replacement give the cylinder masses by permutation invariance. Sampling with replacement changes the answer by a quantity tending to zero, by the collision bound times $M$. This proves (3), with a unique measure by polynomial approximation. Its variation is at most $M$.

Each identity on appended letters valid after every prefix gives the corresponding polynomial identity almost everywhere for this measure, since multiplying by any monomial still gives equal integrals. This use of uniqueness applies to complex measures as well. Each slot sums to one by the operated equations. In slot $t$, four choices of exponent three match two choices of two and two choices of four. Two copies of $(S,i)$ followed by two of $(R,j)$ match the word with $i,j$ interchanged. These have identical exponents and rotations, with unchanged slot counts. Thus
$$
       p_{t,3}^2=p_{t,2}p_{t,4},\qquad
       p_{S,i}p_{R,j}=p_{S,j}p_{R,i},
$$
by nonnegativity of the variables. Hence both slots have the same probabilities
$$
             p_j=\frac{r^j}{r^2+r^3+r^4},\qquad 0<r<\infty,
$$
also allowing $r=0,\infty$ by continuity. View $\mu$ as a measure on this compactified interval.

Put $l=2d$. In either slot $t$ compare $l$ letters of exponent four with $2l$ letters of exponent two. They have the same exponent and rotation. By the same finite path comparison, applied to these terminal words after any prefix,
$$
                    p_4^l\,\mu(D_t^{2l}u)
                       =p_2^{2l}\,\mu(D_t^l u).                    \tag{4}
$$
Here $\mu(v)$ always uses the preliminary shift $X^C Y^C$ on the indicated law $v$. The word exponents $4l$ fit the upper bound for a comparison of four levels. More explicitly, prepending these two words in the definitions of the four levels gives equality after applying $D_t^{2l}$ and $D_t^l$ respectively. Recover the readings from those levels and use all prefix monomials in (3).

The endpoint atoms disappear after $2l$ further shifts in each slot by (4). On the interior the ratio $p_2^2/p_4$ is
$$
                         s=\frac{1}{r^2+r^3+r^4}.
$$
Writing $C_0=C+2l$ and now using the law $X^{C_0}Y^{C_0}u$, each additional $l$ shifts in either slot multiplies the measure by $s^l$. The uniform variation bound for all powers forces support in $0<s\le1$. Use $s$ as the measure coordinate.

### Separating the two shifts

For a wire with no neighbor define its measure to be the sum of the three child measures after one split. This is independent of the slot. Indeed its moments against $s^{ln}$ are exactly the readings of $X^{C_0+ln}Y^{C_0}u$ there, by the operated identities. These moments determine a finite measure on $[0,1]$ by polynomial approximation in $s^l$. They also show that all measures, on wires with or without neighbors, preserve the operated equations, equality and interchange. A spectator measure at a slot-$t$ split is the measure of $D_t u$ before the split. Write $\mu_{ij}$ for these measures using $X^{C_0+i}Y^{C_0+j}u$. We have
$$
                 \mu_{i+l,j}=\mu_{i,j+l}=s^l\mu_{ij},\qquad
                 \mu_{ij}(\{0\})=0 .
$$

For $l$th roots of unity $\alpha,\beta$ separate the simultaneous components by
$$
       \nu_{\alpha,\beta}
            =\frac{1}{l^2}\sum_{i,j=0}^{l-1}
                        \alpha^{-i}\beta^{-j}s^{-i-j}\mu_{ij}.     \tag{5}
$$
Work on every compact interval away from zero. The two shift actions on this component are multiplication by $z_S=s\alpha,z_R=s\beta$. Fourier inversion recovers $\mu_{ij}$ as the sum of $z_S^i z_R^j\nu_{\alpha,\beta}$. At a wire with a neighbor the measure on its child of exponent $j$ after splitting it is $p_j$ times its own, for every component. This follows from (3) by appending arbitrary suffixes and using uniqueness of the child measure.

We may argue at a fixed $s$ outside a common null set. Indeed all histories, reserved finite families and wires used below form a countable set. Take densities with respect to one positive measure dominating all the component measures on the countable collection $[1/n,1]$, for instance by summing their variations with sufficiently small positive weights. All the linear identities then hold simultaneously almost everywhere.

If a component is nonzero it has the orbit rule
$$
          w(\theta^e P x)=r^e\chi(P)^{-1}w(x),
          \qquad \chi(S)=\alpha,\quad\chi(R)=\beta,\quad
                 \chi(-I)=1,                                       \tag{6}
$$
on coexisting wires. Here $w$ denotes the density and $\chi$ a character of $\Gamma$. For detail, start at a nonzero reading with a neighbor, obtained if needed by splitting and using conservation. A path of length $n$ and exponent $e$ has reading $s^n r^e$ times the starting reading. Compare two paths with equal exponent and rotation by a third path from a neighbor, appending a common long suffix first if needed. At the common list the extra path on the other wire contributes the product of its spectator multipliers. Consequently equal exponent and rotation give equal phase products. The [path character argument](unary-orders.md#what-a-unary-phase-requires) gives $\chi$ as stated. For any two coexisting wires with neighbors in the same orbit, prepare matching high descendants by disjoint paths and compare in both orders. This gives (6), including vanishing when a stabilizer has nontrivial phase. For arbitrary coexisting wires split both first. The children have neighbors, and summing over either split and undoing the other split's spectator factor gives (6) for the parents. Thus (6) needs no pointwise bound for a projected signed law.

## A finite exceptional set for skew pairings

We need the following consequence of the [two mixed gate comparisons](unary-slots.md#two-mixed-gates-in-opposite-orders-of-the-inputs). Suppose a skew matrix on distinct wires at all continuations has simultaneous equality, the orbit rule (6) and transfer through every operated gate in each argument. This means that against a fixed outside wire the sum on the outputs equals the old sum on the inputs. A disjoint unary split multiplies entries by $s\alpha$ or $s\beta$.

**Lemma.** Apart from a fixed finite set of $s\in(0,1]$ the matrix vanishes.

As in the slot proof, it vanishes between two representatives of one orbit. For three occurrences in one orbit divide each argument by its relative weight in (6), then use equal rows and columns off the diagonal and skew symmetry. To get three, first split one occurrence and back up by transfer. For $\alpha^2\ne\beta^2$ the two mixed gates with interchanged rotated inputs again give the contradiction $(\alpha^2-\beta^2)[U,V]=0$ at a nonzero pairing. In fact disjoint copies may be prepared freely by unary splits. After dividing the matrix by the product of all unary spectator multipliers in the preparation, its pairings of represented labels are unchanged in their original scales and orientations. This follows from (6) and transfer, since the three unscaled child readings against a marker are proportional to $s r^j$.

It remains to consider $\epsilon=\alpha/\beta=\pm1$. Use the [44 formal labels](unary-slots.md#forty-four-formal-labels), their indices starting at zero. In a mixed comparison with rotated inputs $X_i,\pm\theta^h X_j$, the formal input sum is now, up to the common factor $\beta$,
$$
                      \epsilon X_i+r^h X_j .
$$
An output $\pm\theta^a X_t$ contributes $r^a X_t$. The row pairing these two sums is zero whenever all the labels are represented, by the same argument with pre-existing copies of the outputs. Thus the entries are Laurent polynomials in $r$.

Use the same input and output ranges as in that calculation. Discard every row using any of the following pairs of indices, even before combining like terms,
$$
\begin{array}{rrrr}
 (6,16)&(6,19)&(6,22)&(7,17)\\
 (7,18)&(7,23)&(22,38)&(23,39)\\
 (26,39)&(27,38)&(28,38)&(29,39).
\end{array}
$$
[Exact enumeration and elimination](check_unary_exchanges.py) leave 230 rows including repetitions, using just 171 columns before any coefficient cancellation. They include all 29 target pairings. At $r=2$ over $\mathbb F_5$ the rank is 171 for each choice of $\epsilon$. Thus for each sign some maximal minor is a nonzero Laurent polynomial. Exclude the finitely many $s$ corresponding to its positive roots for either sign, and also exclude $1,1/3$.

The [preparation proof](unary-slots.md#retaining-a-pairing-during-preparation) now applies. To specify all changes, the initial comparison for $X,DX$ has coefficient $\epsilon r^2+r^3$ instead of $\theta^{-3}-\theta^{-2}$, nonzero since $r\ne1$. The same coefficient allows the preparation of $DX$ preserving a pairing with an outside marker, using the return gate if necessary. In every other step of the preparation one of the inputs pairs to zero with the marker and the other pairs nontrivially. Its contribution remains nonzero for either sign and any $r>0$. The norm descent concerns the actual labels, hence is unchanged. Thus one can supply the list retaining a nonzero target pairing, contrary to the full column rank. This proves the lemma.

## Turning an exchange into a finite product

Fix a finite exceptional set $\mathcal S$ as in the lemma, including $1,1/3$. Put
$$
           \mathcal Z=\{(s\alpha,s\beta):
                 s\in\mathcal S,\ \alpha^l=\beta^l=1\}.
$$
At an intermediate stage suppose the known identity on every disjoint family is
$$
                   A\prod_{i=1}^k E_{t_i}(a_i,b_i) f=0,              \tag{7}
$$
where $k\ge1$ and $A$ consists of arbitrary fixed factors $T_g-z(\sigma(g))$ with $z\in\mathcal Z$ or $z=(0,0)$. The symbol $\sigma(g)$ gives the slot. Initially $A$ is empty. We will replace one exchange by a block of such factors. We can work with eight additional untouched wires throughout the comparisons, supplying them by splitting an observed wire if needed and using the operated sums to recover earlier readings.

### Normalization on pairs

Write
$$
                 u_i=A\prod_{j\ne i} E_{t_j}(a_j,b_j) f.
$$
On the complement of its reserved gates $u_i$ has the single exchange, the path variation bound and the two shifts. Apply the full product in (7) to the zero total of $f$. Survivors drop out. Pair $i$ contributes
$$
              (1-D_{t_i})\big(u_i(a_i)-u_i(b_i)\big).               \tag{8}
$$
Indeed splitting $a_i$ gives its own old reading as its operated sum and changes the other reading by the shift, and conversely for $b_i$. Here and below a shift in an evaluation means evaluating the shifted law. Each individual factor in $A$ contributes its omitted-factor reading at its input times $1-z(\sigma(g))$. By (7) that reading has unary spectator multipliers $z$, so after shifting both slots sufficiently the erasures vanish and the other terms have support in $\mathcal S$.

The resulting sum identity holds with arbitrary shift powers applied to every term, by using a spare and its descendants. More precisely first advance this common spare, then apply (7) at the new base and expand its total. By interchange each omitted law is evaluated on the advanced complement, so the same monomial in $X,Y$ has acted on every omitted law. For a reserved factor the omitted law is an eigenvector for each slot because (7) holds for every placement of that factor outside the other reservations. Hence it holds on each component (5), by uniqueness of the measures and the Fourier formula. Fix $s\notin\mathcal S$ and one phase pair, outside the common null set. Write $w_i$ for the corresponding signed reading from $u_i$ and $z_t=s\chi(t)$ for its multiplier, using $\chi(S)=\alpha,\chi(R)=\beta$. A component with no admissible character already vanishes. Equation (8) gives
$$
                  \sum_{i=1}^k (1-z_{t_i})
                          \big(w_i(a_i)-w_i(b_i)\big)=0 .          \tag{9}
$$
Each coefficient $1-z_t$ is nonzero.

### A formal argument of mass one and reading zero

The last argument of (9) is a difference of readings. To obtain individual readings we use auxiliary wires. Prepare a wire $v$ and three distinct copies of its first-slot child labels $v_j$ on other wires. This is possible, for instance by splitting one of two equal copies from the [duplicate tree](causal-histories.md#applying-the-transfer-to-the-three-output-gate). On these wires use the formal combination
$$
                     H=\frac{v-z_S\sum_j v_j}{1-3z_S}.
$$
Its coefficients sum to one. Every projected reading under consideration gives $H$ value zero whenever its wires are outside the reservations, by (6) or by performing the split at $v$ and comparing its children with the copies. This remains true through all preparations on the other wires. The denominator is nonzero since $1/3$ was excluded.

Prepare $k$ disjoint such groups and leave them aside. Their preparation by unary splits multiplies any already specified projected reading on the remaining wires by a nonzero factor. To prove vanishing of a particular omitted-exchange reading, extra sources for the groups can first be obtained by splitting its observed wire and recovering by the operated sums. Keep the original reserved gates untouched.

In (9) use $k$ distinct ordinary wires $x_i$ for $a_i$ and take the weighted sum over choices $b_i$ from separate groups $H_i$. Average over all permutations of the assignments of the groups. The terms observing a group wire cancel by its zero reading, since all other group assignments are disjoint from it. The observation of an ordinary wire is unchanged by summing over its unused group, whose mass is one. Divide by $\prod_i(1-z_{t_i})$.

This gives an array on $k$ positions, with zero sum over which position is observed. In the first $k-1$ positions it uses the exchanges with the assigned groups divided by $1-z_t$, averaged over distinct group assignments, and in the last it uses an individual projected reading. It is symmetric in the first positions, with their slots, and independent of the observed slot. Its last variable has the equality, orbit and transfer rules on the other ordinary wires, and a unary split outside all positions multiplies it by $z_t$. The coefficients of the groups are fixed for this component. The array is defined on all continuations on the ordinary wires.

### Alternation and recovery

Induct on the order of such arrays, starting with one position where the zero sum gives zero. A slot difference in one first position, with its wire fixed, gives the lower-order zero sum since the term observing that position is independent of its slot. Hence every first position is independent of its slot. The same induction proves equality, the orbit rule and operated transfer in every first position. For an orbit comparison fix the two wires and subtract with the specified relative factor, and for transfer subtract the old input sum from the new output sum. Work on the complement of the fixed wires or gate. The terms observing the designated position cancel by the last-variable rules. The other terms form exactly the lower-order array with the same rules, by interchange. This argument also propagates the vanishing required by a nontrivial stabilizer phase.

A fully symmetric array vanishes by its zero sum. Otherwise fixing all but two positions and subtracting the result of exchanging the last two gives a nonzero skew pairing with the hypotheses of the lemma. This is impossible at the chosen $s$. Thus the array vanishes.

To recover $w_i$ on any specified $k-1$ oriented pairs, subtract in each first position the evaluations for the two possible ordinary wires of its pair, keeping the same slot. The terms using the auxiliary group cancel in every such difference. The average over assignments therefore gives the original projected reading divided by the nonzero product of $1-z_t$ over its pairs. Indeed the measure extraction is linear in the signed law, using the same outside spares for every term and all its shifts. This proves vanishing away from $\mathcal S$ for every such reading.

## Finite replacement and conclusion

Fix the reservations of $A$ and $k-1$ exchanges, and call the resulting law $u$. The components of $X^{C_0}Y^{C_0}u$ are supported in $\mathcal S$ by what we just proved. There is no mass at zero. By Fourier inversion, for **every** choice of a slot $t_z$ for each pair $z\in\mathcal Z$,
$$
              (XY)^{C_0}\Pi u=0,\qquad
                 \Pi=\prod_{z\in\mathcal Z}(D_{t_z}-z(t_z)).
$$
Each component is killed by the factor for its own pair.

We recall the [uniform one-erasing-type implication](exchange.md#removing-the-extra-shifts). For a signed law $v$ with the single unary exchange, $Yv=0$ implies $X^b v=0$ for a uniform $b$, and conversely with the slots interchanged. Only the two unary shifts are used in that implication. Explicitly, if no such bound existed take an array of counterexamples of increasing depth, indexed also by the forward powers of $X$. Quotient by arrays killed eventually by a single fixed power of that shift, so $X$ becomes invertible by padding at index zero. On the unary descendants of a marked root the equality tests can be stabilized by taking a diagonal subsequence. The root remains nonzero as in the [array argument](exchange.md#making-shifts-invertible-with-a-uniform-conclusion). The [one-erasing-type proof](vector-extreme.md#exactly-one-unary-type-erases) then applies to the vector-valued law, using only unary splittings, equality and preservation of nonvanishing by the invertible spectator shift. This contradicts the nonzero root.

Apply this implication to $X^{C_0}Y^{C_0-1}\Pi u$, and iterate to remove each $Y$. Reverse the procedure starting from the original identity to remove each $X$. We obtain a uniform $K$ such that
$$
                         X^K\Pi u=Y^K\Pi u=0 .
$$
Thus the last exchange in (7) can be replaced by one factor for each pair in $\mathcal Z$ and $2K+8$ unary erasures. The erasures guarantee that the complement of the reservations has at least eight wires to start, and at least $K$ erasures have the same slot. All the shift monomials can be realized on the prescribed disjoint wires.

The new identity has the form (7) with one fewer exchange. Iteration leaves a finite product of unary factors with separate slot multipliers, precisely the [two-slot theorem](unary-slots.md#separate-slot-tests). That theorem proves $p=q$ and completes the argument. $\square$
