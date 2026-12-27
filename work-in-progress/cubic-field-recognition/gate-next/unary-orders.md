# Finite differences only on unary splits

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Gate and conventions](mixed-erasures.md) · [Complement cancellation](single-cubes.md#the-complement-identity) · [The unary protection theorem](mixed-erasures.md#protecting-spectators-only-under-unary-splits)

## No restriction on mixed spectator changes

Use the standard vector gate and require only the single operated total, simultaneous equality, interchange and the probability and zero conventions. A unary split uses one nonzero input in either slot. Let $T_g$ perform a gate $g$ disjoint from the reading in question. Write $f=p-q$ for the probability deviation from Born.

**Theorem.** Let $m,r\ge0$ be fixed integers. Suppose that at every history, on every disjoint family of $m+r$ unary splits partitioned as $J,D$ of sizes $m,r$, each surviving wire $i$ satisfies
$$
                 T_J\prod_{g\in D}(T_g-1)f(i)=0.                 \tag{1}
$$
Then $p=q$ at every history. For $r>0$ one can state (1) identically on $p$. The mixed gates are subject only to the original axioms, whatever their effect on spectators.

In particular a bounded degree cut-off in the switches on **unary cubes alone** suffices. The proof also allows zero multipliers in the same product. Here is the signed extension needed to remove ordinary differences when the readings have no fixed sum on a complement.

### Signed unary protection

Let $u$ be complex readings on all continuations from any single list, of uniformly bounded sum of absolute values, preserving the single operated totals and protecting individual spectators under both unary splits. Keep the simultaneous equalities, interchange and zero conventions. Then the current readings are proportional to squared norm. No normalization is needed.

The [unary protection proof](mixed-erasures.md#protecting-spectators-only-under-unary-splits) works with the following modification. At an arbitrary history the [signed duplicate transfer](single-cubes.md#the-complement-identity), applied only to unary gates, realizes the readings by a function on unary descendants. Its variation on every reachable list is at most the original uniform bound $M$, by running the unary trees on all indexed copies together. For a nonzero starting label $x$, the ratio to $q$ is harmonic on all sufficiently late levels $\theta^k P x$, $P\in\langle S,R\rangle$, with the same random choice of slot and child as in the [strip argument](mixed-erasures.md#ratios-under-unary-splits).

At first entry into any remote strip of four consecutive levels, the expected **absolute** ratio is at most $M/q(x)$. Indeed preselect the slots at every internal node of the finite stopped tree. Conditional on these choices the probability of a leaf $y$ is $q(y)/q(x)$. The expectation is the absolute variation on that unary list divided by $q(x)$. This also holds as a bound after averaging the choices. Each state in the strip has probability at least the same fixed $\epsilon>0$, by stopping first one strip spacing earlier and using reachability in the last transition. Thus the ratios are uniformly bounded there. The diameter of their values contracts by the factor $1-\epsilon$ or better in each backward step by the common atom, equally for complex values. This proves constancy on the unary classes exactly as before.

The [binomial comparison](mixed-erasures.md#a-binomial-comparison) now bounds each absolute ratio by $M$ divided by the fixed spare weight. The [seven-state return argument](mixed-erasures.md#returns-to-smaller-coordinate-supports) uses the same bound on its seven sources. All averaging weights in both proofs are Born fractions, independent of the signs or phases of the readings. The two comparisons therefore prove signed proportionality on the current list.

### Removing the factors

Suppose $r>0$. Reserve $r-1$ unary splits $D_0$ and let $w=\prod_{g\in D_0}(T_g-1)f$ on the remaining wires and their continuations. This signed law has bounded variation by expansion and total zero by [complement cancellation](single-cubes.md#the-complement-identity), also for $D_0=\varnothing$. For any further $m$ pending unary splits $J$, (1) makes $T_J w$ protect every spectator under each unary split of the remaining wires. Signed proportionality gives $T_J w=c_J q$ there. When $m=0$ the zero total gives $c_J=0$ immediately.

Suppose $m>0$ and $T_J w$ has a nonzero reading. Split one such wire to leave two or more nonzero wires on the complement. There is still a nonzero reading by conservation and the coefficient $c_J$ is unchanged by summing over that split. Add a further unary gate on one of the remaining nonzero wires, leaving a separate spare, to obtain a family of $m+1$ gates. Every $m$-subfamily gives a coefficient by signed proportionality. The spare identifies them all, since the missing gate protects that spare in the signed law for the subfamily. After all $m+1$ gates, doing each last identifies its block total with this same coefficient times the block's Born mass. All other wires have the same proportional readings by unary protection. The zero total of $w$ forces that coefficient to be zero, a contradiction.

This removes one ordinary difference. Iterate down to $r=0$ and apply the [unary erasure theorem](mixed-erasures.md#a-finite-number-of-unary-gates-suffices). $\square$

When $m=0$ the same argument works without a uniform cut-off if there is no infinite nested sequence of nonzero differences on disjoint unary gates. Indeed a nonzero difference on the complement cannot protect every unary spectator there, by signed proportionality and the zero total. At some continuation on that complement one more unary difference is nonzero. All earlier gates remain pending, as in the [nested sequence argument](single-cubes.md#the-complement-identity).

## Periods in the number of unary splits

**Theorem.** If $d\ne2$, the preceding result permits **any** finite product
$$
                         \prod_j(T_{g_j}-z_j)f(i)=0                 \tag{2}
$$
on disjoint unary splits, provided each $z_j$ is zero or has modulus one. The same scalar $z_j$ is used for either slot. For example this covers arbitrary fixed periods in the total number of unary splits together with bounded degree in their individual switches and an initial transient. In dimension one each $z_j$ may even be a separate function of the occupied slot with values zero or of modulus one. In dimension two the argument here covers the common phases other than $-1$. The [planar signed classification and incidence proof](plane-phase.md#products-on-unary-gates) completes the theorem, even with separate slot phases in that dimension.

The next argument gives some separate-slot versions in every dimension. It explains why a single signed parity calculation in the plane would require a further step. In that dimension $\operatorname{Im}(\overline{\tau x_1}\,\tau x_2)$ times the parity of all gates already gives a nonzero signed reading with spectator multiplier $-1$, without a zero-total condition.

### What a unary phase requires

Let $u$ be a bounded-variation signed law satisfying the single operated and simultaneous equality equations, with unary spectator multipliers $z_S,z_R$ of modulus one. If $u$ is nonzero, there must be a character $\chi$ of $\Gamma=\langle S,R\rangle$ with
$$
              \chi(S)=z_S,\qquad\chi(R)=z_R,\qquad\chi(-I)=1.
$$
At every history, two coexisting labels differing by $\theta^k P$ have ratios to $q$ differing by the factor $\chi(P)^{-1}$.

Indeed divide out the product of the spectator phases on all unary steps from a fixed history. The resulting reading protects unary spectators, and a unary split in slot $T$ multiplies the operated total by $z_T^{-1}$. Use the signed transfer as before, weighting each indexed copy by the product of the phases along its path to recover the starting reading, as in the [weighted duplicate transfer](disjoint-total.md#a-signed-law-with-a-fixed-multiplier-on-spectators). Its variation bound is unchanged. In the strip argument the ratio at each parent is now the average of the child ratios multiplied by the phase of that slot. The same stopping proof bounds absolute ratios.

A unary path has an exponent increment $k$, a signed rotation $P$ and a product of slot phases. If two words give the same $(k,P)$ with different phases, they have fixed positive probabilities under the random slot and child choices. Iterate to a strip beyond their endpoints. The two contributions to the same intermediate state combine with a strict loss in the sum of absolute coefficients. Thus for sufficiently large fixed strip spacing the supremum norm contracts in every backward step by a fixed factor less than one. Boundedness forces zero.

Consequently the phase is a multiplicative function of the pair $(k,P)$ on the path monoid. At each sufficiently large exponent all rotations occur, by [reachability](vector-extreme.md#a-product-of-disjoint-differences). Appending the first-slot letters of exponents three and four to the same word gives equal phases at consecutive high levels with the same rotation. Hence the phase on the tail depends only on $P$, and concatenation makes it a character. Appending the exponent-two and exponent-three first-slot letters gives $\chi(-I)=1$. Appending either slot with exponent three identifies its phase. Multiplying the ratios at $(k,P)$ by $\chi(P)$ now makes them ordinary harmonic functions, so the signed strip proof gives the assertion, also on earlier levels by expansion.

If $z_S\ne z_R$ and some involution $P$ has $\chi(P)=-1$, this factor is impossible. From a nonzero ratio take unary copies giving rotated inputs $x,Px$ up to common scale. The new ratios on these copies are nonzero: after undoing phases the coexisting daughters have identical ratios, with a nonzero operated sum. The input sum of the two copies is nonzero since its two terms have relative factors $z_S,-z_R$ referred to the common scale and direction. But the first two outputs are related by $P$ and cancel. The last output $v$ has $Pv=-v$, so its ratio vanishes by $\chi(-I)=1$ and the character rule applied to $-P$. This is impossible.

In particular in dimension one both phases must be one. For a common phase in any dimension, $R^2=I$ leaves only $1,-1$, and $S^d=I$ excludes $-1$ in odd dimension.

### Eliminating the common negative phase above dimension two

Let $d\ge4$ be even and suppose $z_S=z_R=-1$. The preceding character negates any single coordinate sign change. A wire with a zero coordinate therefore has zero reading. Multiply the law by $(-1)^n$ after $n$ further gates of any type. This protects unary spectators, and every operated sum now reverses.

The [scalar comparison](mixed-erasures.md#a-binomial-comparison) applies with a sign convention. Fix the orientation of the reference vector $x$ and measure every ratio in that direction, correcting a rotated copy by its character. Along unary preparations the corrected ratio is preserved: the child rotation and the operated sum both negate it. In each of the two arithmetic mixed gates the **rotated** inputs are multiples of $x$. Thus the readings on the actual inputs are negatives of the corrected readings, while the gate itself reverses the operated sum. Its outputs are multiples of $x$ with no rotation correction. These two signs cancel, giving exactly the same binomial and preparation identities as before. The bound on absolute ratios follows from the reserved wires and bounded variation. The common-multiple comparison therefore identifies ratios on coexisting field multiples in the same orientation.

Take any full-support $x=U+V$, with $V$ supported on exactly two coordinates and $U$ on the remaining ones. Using unary copies, first take rotated inputs $U+V,U-V$ up to common scale, then use the class of $Z=U+D V$ where $D=a-b$ to take rotated inputs $U+D V,-U+D V$. Keep a fixed spare of $x$. The [two output identities](mixed-erasures.md#returns-to-smaller-coordinate-supports) give respectively
$$
       Z,\ U-D V,\ 2cV,
       \qquad D(U+V),\ -D(U-V),\ 2cU .
$$
Every sign change within each indicated pair has even support, so it preserves the corrected ratio. Each last output has zero reading. As before the reversal of the operated sum compensates the sign from undoing the slot rotation. Writing $r_0$ for the original ratio on $x$ and $r_2$ for the ratio on the spare after the two steps gives
$$
                       r_0=|\tau D|^2 r_2.
$$
Indeed the intermediate ratio is multiplied first by $q(Z)/q(x)$ in the backward calculation and then by $|\tau D|^2 q(x)/q(Z)$. By losslessness on opposite rotated inputs $|\tau D|^2=1-2|\tau c|^2<1$. Repeat on further copies, using the fixed spare to bound the final absolute ratio. This forces $r_0=0$.

To finish (2), omit a factor and apply the others on the complement of their pending gates. This produces a bounded-variation signed law with the omitted unary multiplier. The exclusions just proved remove the corresponding factors. A factor erasing just one unary type can also be removed by the [one erasing type argument](vector-extreme.md#exactly-one-unary-type-erases), which needs only unary operations on the complement. Now only zeros and ordinary differences remain, so (1) applies. $\square$

[Exact checks](check_unary_orders.py) cover the path phases, the strip transitions and the alternating two-coordinate comparison.
