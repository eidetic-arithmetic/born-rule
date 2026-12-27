# Arbitrary functions of the gate counts and bounded dependence on individual choices

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment](matched-generations.md#experiment-and-conclusions) · [Erasing spectators](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) · [Checks](check_exchange.py)

## Exchanging operations of the same type

Use the standard vector experiment. The gate is
$$
 G(x,y)=(aSx+bRy,bSx+aRy,c(Sx-Ry)),\qquad
 (a,b,c)=(\theta^3,-\theta^2,\theta^4),\quad \theta^3=\theta^2+1
$$
on $\mathbf Z[\theta]^d$, with $S$ a cycle and $R$ negating the first coordinate. Use probabilities on occurrences at each history, with free zeros of mass zero, simultaneous equality for identical labels, and interchange of disjoint gates with their subsequent uses transported. Require conservation of the operated total of **one gate**. Count only gates of types $10,01,11$ according to which inputs are nonzero. Write $T_g$ for performing $g$ on other wires and $f=p-q$ for the deviation from the normalized squared norm at a nonreal embedding.

**Theorem 1.** Suppose there is a fixed $r$ such that at every history and on every set of $2r$ disjoint gates grouped in pairs $(g_j,h_j)$ of equal type within each pair, every surviving occurrence $i$ satisfies
$$
                    \prod_{j=1}^r (T_{g_j}-T_{h_j})f(i)=0.            \tag{1}
$$
Then $p=q$ throughout. For $r>0$ one can equally test $p$ itself.

For example, on every disjoint cube let the spectator reading on subset $A$ be
$$
        \sum_{|I|<r} c_I\big(n_{10}(A),n_{01}(A),n_{11}(A)\big)
                              \prod_{i\in I}\mathbf1_{\{i\in A\}} .    \tag{2}
$$
The $n_t$ count the performed gates of type $t$. All the coefficient functions may be arbitrary, even different for every observer, cube and history. Indeed the corners in (1) have the same three counts. Each monomial misses at least one pair and cancels along its exchange. This permits unbounded memory of **how many** operations of each kind were performed. The constraint is on the dependence on **which** ones. It includes all the [fixed finite commuting counters](mixed-erasures.md#a-finite-number-of-unary-gates-suffices), their analogues with arbitrarily many states, and arbitrary bounded-degree interactions with the individual switches.

The proof first treats the last exchange in a signed reading. On the part where three formal shifts are invertible, having the same effect for all gates of one type forces an equation in the three shifts of bounded degree. We then recover the neglected part with erasures. This order matters because signed readings on a complement have no normalization after an exchange.

## Three commuting shifts on signed readings

On a starting list and all its continuations consider arbitrary complex readings $u$, with the same rules of simultaneous equality, zeros, interchange and single operated totals. Require no positivity, total sum or bound. Say that $u$ satisfies the single exchange if $T_g u(i)=T_h u(i)$ for disjoint $g,h$ of the same type avoiding $i$. Restrict provisionally to histories with at least eight nonzero wires. This restriction persists, since any nonzero input pair gives at least two nonzero outputs, and a unary split gives three.

Define $X,Y,Z$ on such readings by performing any one gate of type $10,01,11$ respectively away from the wire being read. These are well-defined commuting endomorphisms of the space satisfying the single exchange. Even two overlapping choices can be compared using a third disjoint choice of the same type. To check simultaneous equality, choose a gate avoiding both wires. For an operated total choose it outside the whole block and do it first. For a new single exchange choose it outside both blocks and the observed wire, and again do it first. These choices are possible with eight wires. Commutation follows by disjoint choices. In particular on a disjoint family, any monomial in these shifts can be realized by the indicated gates, whenever that family is available.

Write $\Gamma=\langle S,R\rangle$, a finite group of signed permutations. On functions of $P\in\Gamma$ use
$$
               Bv(P)=\frac{v(S^{-1}P)+v(R^{-1}P)}2 .
$$
Take the nonzero roots $\lambda_1,\ldots,\lambda_l$ of the characteristic polynomial of $B$, with multiplicities. In particular $1$ occurs. Let $\mathcal P$ consist of the finitely many products
$$
           \Pi=\prod_{j=1}^l(D_j-\lambda_j),\qquad D_j\in\{X,Y,Z\}.
$$

**Lemma 2.** There is an integer $M$ depending only on $d$ such that every signed reading with the single exchange satisfies
$$
                      X^M\Pi u=Y^M\Pi u=0
                           \qquad(\Pi\in\mathcal P).                 \tag{3}
$$
All equations are required throughout the restriction to at least eight wires.

### Making shifts invertible with a uniform conclusion

We give the full uniformity argument. Let $D$ be a product of distinct shifts to be inverted. Suppose there is no uniform exponent $N$ for an assertion
$$
                              D^N C u=0
$$
on some class of these laws, for a fixed polynomial $C$ in the shifts. For each $n$ choose a law, a history and a nonzero occurrence $x_n$ at which $(D^n C u_n)(x_n)\ne0$. Use only descendants of this single occurrence in the following experiment, keeping all other initial wires available. There are countably many finite circuits on it. Pass to an infinite subsequence so that for each fixed finite circuit every equality test and every zero test on its labels eventually stabilizes. This is a diagonal selection on binary choices. We continue to use the original indices $n$ along the subsequence.

One may thus work with labels given by sequences up to eventual equality, starting with $x=(x_n)$. All circuits under discussion have the indicated types eventually. Linear operations of the gate act entrywise. In particular a nonzero field scalar times a nonzero label remains nonzero. At any one occurrence in any such circuit take the array
$$
      \big((X^iY^jZ^k u_n)(\text{occurrence at that history})\big)
                                  _{n,\ i,j,k\ge0}.
$$
For the finitely many exceptional indices of that circuit fill in zeros. Arrays have the three commuting forward shifts. Identify with zero every array which vanishes after applying **one fixed power of $D$** for all sufficiently large $n$, at all indices $i,j,k$. This is a linear shift-stable subspace. In the quotient each shift in $D$ is invertible. It is injective by the definition and surjective by padding a zero layer before the array.

The resulting vector-valued law has simultaneous equality, zero on zeros and exact single operated totals, since each shifted law does. Each spectator is multiplied by the shift of the gate type, by the definition of the endomorphisms. Any additional operator identity valid everywhere on the input laws passes to this law. At the root, applying $C$ gives a **nonzero** vector. Indeed, if some fixed $D^N$ killed the resulting array eventually, evaluating at the extra shift $D^{n-N}$ would contradict the choice for $n\ge N$.

Thus any vector-valued proof of the desired identity in this experiment gives a uniform finite exponent. There is no compactness assumption on the magnitude of the signed readings.

### All shifts invertible

Take $D=XYZ$ and $C=\Pi$. Undo spectator changes by multiplying every reading by the product of the inverse shifts along its circuit. The resulting law protects each spectator and a gate of shift $T$ multiplies its operated sum by $T^{-1}$. This convention respects interchange.

Use the [duplicate transfer](causal-histories.md#a-transfer-for-arbitrary-gates) on the single starting occurrence. The scalar duplicate tree $E$ there uses second-slot splits only. If its leaf $s$ has path length $d_s$ in individual splits, multiply the auxiliary reading from copy $s$ by $Y^{d_s}$ before summing. This recovers the original value at $x$ by reversing the splits with multiplier $Y^{-1}$. On each copy the comparison of two circuits via a twin is unchanged, because spectators are now protected. Scalar copying preserves every gate type and all three shifts commute. We have a function $w$ of reachable labels, agreeing at $x$ with the original vector and satisfying the operated equation with multiplier $T^{-1}$ on any simultaneously reachable inputs. This proof uses only finite sums and equalities.

For clarity we need the [simultaneous lattice construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice) only on the scalar lines $sP x$ for $P\in\Gamma$ and $s\in\mathbf Z[\theta]$. Write $D_0$ for the scalar column of two full second-slot levels, with letters $(-\theta)^j$ of exponents $4$ through $8$. For a fixed finite list of the indicated labels, every sufficiently long scalar word $h$ in $D_0$ makes their multiples by $h$ simultaneously reachable. Indeed unary paths reach $\pm\theta^k P x$ for every sufficiently large $k$ by [the signed power argument](vector-extreme.md#a-product-of-disjoint-differences). The operation selecting $\theta^{6d+1}(u-v)$ is available by taking $2d-1$ first-slot and second-slot steps on the respective arguments with multiplier $a$, then the third mixed output, allowing zeros. A fixed depth of these subtraction trees realizes any prescribed finite sums with a common scaling. First obtain enough copies of $\theta^{6m}x$ by $m$ levels of $D_0$ using its three repeated exponent-six letters. Before summing, append unary powers to match the exponent required for the chosen $h$ after allowing for all tree factors. Both signs are available. The argument is uniform for these formal labels.

Define for sufficiently large $m$
$$
          F_P(s)=Y^{2m}\sum_{h\in D_0^m}w(hsP x).
$$
Each multiplicity is included. Two levels of refinement show independence of $m$ and agreement with $w$ on the indicated reachable labels. In particular $F_I(1)$ is the original root reading. On rotated scalar inputs $sP x,tP x$ the mixed equation gives
$$
 \begin{split}
 F_P(as+bt)+F_P(bs+at)+F_P(c(s-t))
       =Z^{-1}\big(F_{S^{-1}P}(s)+F_{R^{-1}P}(t)\big)
                       \quad (s,t\ne0).                            \tag{4}
 \end{split}
$$
When $s\ne0,t=0$ the corresponding equation uses $X^{-1}$, and when $s=0,t\ne0$ it uses $Y^{-1}$.

We verify that the mixed equation extends over the punctures with the **same** $Z^{-1}$. Each output row is $\alpha_i s+\beta_i t$ with $\alpha_i,\beta_i$ units. Use ordinary additive differences with increments $(v,-\alpha_i v/\beta_i)$ for the three rows and $(v,0)$ once. If $s,s+v,\ldots,s+4v$ are nonzero, take $t$ avoiding the finitely many forbidden translates. Each output disappears in its own difference and the last difference removes the right-hand term in $t$. Thus $\Delta_v^4 F_{S^{-1}P}(s)=0$. This applies to every rotation.

Each $F_P$ agrees off zero with a polynomial in the three integral coordinates of $s$, separately of degree at most three, with coefficients in our vector space. On a coordinate line with another coordinate nonzero, vanishing fourth differences give ordinary cubic interpolation. Start from the grid $\{1,2,3,4\}^3$ and extend one coordinate at a time, setting a prescribed nonzero coordinate first. This gives the assertion. Now (4) for these polynomials holds by density, initially away from the zero arguments and the three output zeros. At $s=t\ne0$ the only missing comparison is the value at $0$ on the third output since $a+b=1$. Comparing with (4) shows that the polynomial takes the actual value zero there. Hence (4) holds at the punctures too. Polynomial identities with vector coefficients reduce to scalar identities on their finite coefficient spans.

Comparison to the two unary equations gives $X F_P(s)=Y F_P(s)=Z F_P(s)$ for every $s,P$. Setting $s=t$ gives
$$
                Z F_P(s)=\tfrac12(F_{S^{-1}P}(s)+F_{R^{-1}P}(s)).
$$
By Cayley–Hamilton the characteristic polynomial of $B$ in $Z$ kills each such vector. Discard the zero roots since $Z$ is invertible. Each factor may equally use $X$ or $Y$ by commutation. This proves $\Pi F_I(1)=0$, a contradiction. We obtain one $N$ with $(XYZ)^N\Pi u=0$ simultaneously for the finite list.

### Removing the extra shifts

Two implications for signed exchange laws follow by exactly the same array argument.

* If $Zu=0$ then $(XY)^a u=0$ for some uniform $a$.
* If $Yu=0$ then $X^b u=0$ for some uniform $b$, and conversely after exchanging $X,Y$.

For the first invert $X,Y$ and for the second invert just the surviving unary shift, taking $C=1$. In the quotient an erased spectator has value zero. The [mixed erasure proof](vector-extreme.md#only-the-mixed-type-erases) in the first case and the [one unary erasure proof](vector-extreme.md#exactly-one-unary-type-erases) in the second work verbatim with vectors and invertible operators. To specify the scope of this transfer, the proofs only follow a nonzero child by conservation, compare equal labels after commuting disjoint gates and use that an invertible spectator multiplier preserves nonvanishing. In the mixed case two identical copies give twice a nonzero reading. The finite list of twelve slopes and the signed rotation classes are identities of the labels, hence also hold for sequences up to eventual equality. No step takes an order or an absolute value of a reading. The contradiction at a nonzero root proves both implications.

Apply the first implication to $(XY)^N Z^{N-1}\Pi u$ if $N>0$, and repeat until $Z$ has disappeared, obtaining $(XY)^j\Pi u=0$ for uniform $j$. Apply the second to $X^jY^{j-1}\Pi u$ and repeat until $Y$ has disappeared. The reverse order leaves a power of $Y$ alone. Take the larger exponent to prove Lemma 2. $\square$

## From exchanges to a finite product

Apply (1) with $r-1$ pairs reserved. On the complement of all their wires the signed reading
$$
                     u=\prod_{j<r}(T_{g_j}-T_{h_j}) f
$$
satisfies the single exchange. All its required rules follow by linear combination on every continuation of the complement. By Lemma 2 we can replace the final exchange in (1) by a block of
$$
              2M+8 \text{ unary operations } T_j,\qquad
                     \prod_{k=1}^{l}(T_{a_k}-\lambda_k)
                                                                  \tag{5}
$$
where the $a_k$ are of any type. Indeed the unary operations ensure enough initial wires in this complement, and at least $M$ use one unary type. Expand the product at the observed wire using the commuting endomorphisms and apply (3).

More generally, if some exchanges have already been replaced by (5), reserve every gate of every such block as well as all but one of the remaining pairs. On the complement the expanded signed law still satisfies the single exchange by the new identity. The same argument replaces one more pair. At the end for some $m$ and a fixed list of nonzero constants $z_i$ we have
$$
                    T_J\prod_i(T_{a_i}-z_i)f=0                      \tag{6}
$$
whenever $J$ consists of $m$ disjoint unary gates, with all the $a_i$ also disjoint from each other, $J$ and the observer.

The [factor reduction with pending unary gates](vector-extreme.md#what-remains-for-arbitrary-finite-counters) applies to (6). To recall its hypotheses, the nonzero factors other than $1,-1$ are removed on the complement by the signed multiplier classification. Variation there is bounded by expanding the fixed list of factors on the original probabilities. For the parity factors, interpolate on faces with the $m$ unary switches already on. The zero total used in the incidence calculation belongs to the law with ordinary differences only, before any unary reservations. The extra switches in that proof can all be unary. Thus (6) requires no test of $T_J$ at a mixed gate. After the ordinary factors are removed it gives $T_J f=0$ for these unary families. [Unary erasure and the mixed comparison](mixed-erasures.md#a-finite-number-of-unary-gates-suffices) give $p=q$ as claimed. $\square$

The finite product was **derived** from the exchange hypothesis. No recurrence for a function of the counts, no consistency of the coefficients between different cubes in (2), and no dimension bound on a memory space entered the proof. A counterexample now requires nonzero products of same-type exchanges of arbitrarily high order. As in [the ordinary difference argument](single-cubes.md#the-complement-identity), one may reserve disjoint gates on the current list and advance the base on the rest. The proof here uses a uniform bound on the order at every such base.

## Full degree on one balanced slice at every order

**Corollary 3.** For a non-Born experiment there is a **single type** such that for every $r\ge1$, somewhere on $2r$ disjoint gates all of this type, a surviving spectator has degree exactly $r$ on the choices of $r$ gates. This remains necessary on continuations of any history with a nonzero deviation. The degree means least total degree of a multilinear polynomial in the switch indicators on those choices.

Indeed if for each type $t$ some order $r_t$ had all its exchanges zero, so would every order $1+\sum_t(r_t-1)$ in (1). Fix all other pairs at each corner and apply the type identity at the advanced base. The proof of Theorem 1 uses no earlier history. A nonzero exchange of order $r$ precludes degree below $r$, while the indicators of the individual $r$-sets have degree $r$.

In fact (2) on all disjoint cubes is **equivalent** to (1). Here is a proof of the converse. On a fixed product of slices, take uniform measure. The operator $\prod_{j=1}^r(1-\tau_j)$ for disjoint within-type transpositions is self-adjoint and kills the reading. At any subset where a pair has equal bits this is automatic. Otherwise it is (1) with all other performed gates already on. Consequently the reading is orthogonal to every product of $t\ge r$ disjoint within-type differences of indicators. Each such product changes sign under the first $r$ transpositions.

We show these products, together with polynomials of degree below $r$, span the functions on the slice. Complement the switches in any type with count above half its size, which preserves all degrees and only changes signs. In one type of size $n$ and count $k\le n/2$, for a fixed set $I$ of size $a\le k$ average
$$
                \prod_{i\in I}(x_i-x_{\phi(i)})
$$
over all injections $\phi:I\to I^c$. Put $s=\sum_{i\in I}x_i$ and write $(z)_j$ for the falling factorial. Expanding the average on the slice gives
$$
           \sum_{j=0}^a (-1)^j\binom{s}{a-j}
                                      \frac{(k-s)_j}{(n-a)_j}.
$$
As a polynomial in $s$ the coefficient of $s^a$ is strictly positive since all contributions are positive. Thus after multilinear reduction the average is a positive multiple of $\prod_{i\in I}x_i$ plus terms of smaller degree. Multiply the three averages and induct on total degree. Monomials using more than the count in some type vanish on this slice. This proves spanning. Products with $t\ge r$ are orthogonal to all degrees below $r$ by an unused pair, so the spanning is orthogonal between the two spaces. The reading therefore has degree below $r$. Choose the coefficients independently on each product of slices, giving (2). $\square$
