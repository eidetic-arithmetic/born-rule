# One operated mass and the order of dependence on disjoint gates

Jason Gray and Nick Etz · Eidetic Arithmetic research programme · research draft.

Use the [standard arithmetic gate and history conventions](matched-generations.md#experiment-and-conclusions), including equal simultaneous readings. Keep only the test
$$
       e^{-\delta}P_H(A)\le P_{gH}(A')\le e^\delta P_H(A)
$$
for a single gate on $A$ with output block $A'$. There is no joint measurement. All results apply also on actual lists. Write $\Delta_g f(H)=f(gH)-f(H)$ on occurrences outside the gate. Differences on disjoint blocks commute. In a product $\Delta_I$ use one difference for each gate in a finite disjoint family $I$. Zeros can always be private to a gate.

**Theorem 1.** At zero tolerance, if there exists a finite $r\ge1$ such that every $r$-fold difference of every surviving individual reading vanishes, the law is Born on all histories. More strongly, any failure produces a nested sequence of nonzero differences of all positive orders. The base history may advance on the unused wires at each stage, while all previously selected gates remain available, disjoint and unperformed. For an infinite sequence the assertion concerns its finite prefixes.

In particular, allowing the reading to be a sum of functions each involving at most $r-1$ of the independent switches in each cube cannot produce a counterexample. No bound on the number of summands is needed. This is a restriction on joint dependence, not on the length of a remembered circuit.

## The complement identity

Fix $k\ge1$ disjoint gates $I$ available at a history and let $C$ be all remaining wires. Run any continuation on $C$ alone. At its end, write $C'$ for its current wires and set
$$
  f_I(j)=\sum_{J\subseteq I}(-1)^{k-|J|}p_J(j),\qquad j\in C',
$$
where $J$ means that precisely those pending gates have also been performed. This is a signed assignment on the entire forward experiment on $C$. It respects simultaneous equalities and the commutation and null conventions. At zero tolerance it conserves every single operated total there, by subtraction. Moreover
$$
                         \sum_{j\in C'} f_I(j)=0.                 \tag{1}
$$
Indeed at each corner the total is one, partitioned into $C'$ and the $k$ blocks, each in its input or output version. In the alternating sum the contribution of block $i$ cancels along its own direction by the single test. This works for all continuations without ever comparing combined totals.

Suppose $f_I$ protects every spectator throughout this complement experiment. Then it vanishes. Here is a proof that avoids a positivity assumption on the signed assignment. Its total variation norm (sum of absolute values) on each list is at most $2^k$. At the start of any complement continuation use the [duplicate transfer](causal-histories.md#a-transfer-for-arbitrary-gates) on its current wires. The proof by commuting operations on twin copies and summing their readings is linear, yielding a full signed actual-list law matching the present values. On every future list this law still has norm at most $2^k$. Indeed run the chosen future circuit on **all** copies at once and use protection to read every summand on this single distribution of signed values. The triangle inequality proves the bound.

By the [signed polynomial argument](matched-generations.md#what-the-signed-probes-require) the transferred law on a nonzero vector list is evaluation of a polynomial on the generated lattice. Its rational span is $K^d$ by the unit and matrix-unit argument. The only summand with contracting eigenvalues under $T:F(x)\mapsto F(\theta^6 x)$ is a multiple of $|x|^2$. To see that the rest disappears, for any reachable label $x$ produce $3^m$ simultaneous copies of $\theta^{6m}x$ by repeating the exponent-6 column. Hence $|F(\theta^{6m}x)|\le 2^k3^{-m}$. Finitely many reachable evaluations determine the polynomial, so $T^mF\to0$. Inverse powers on the complementary summand are bounded. Thus only the scalar Born form remains, and (1) makes its coefficient zero. An all-zero complement is immediate.

Consequently, if a difference is nonzero, somewhere on that complement there is a gate $h$ changing an untouched $f_I(j)$. This gives a nonzero difference for $I\cup\{h\}$ at the advanced base. At order zero the same starting implication follows from the full [history theorem](causal-histories.md#experiment-and-result) with individual spectators, since protection implies the combined test by sequencing. Recursing proves Theorem 1. $\square$

The proof even allows the bound on the order to vary, provided there is no infinite nested sequence of the indicated kind. A finite number of internal states by itself does not imply the difference condition. For example a parity bit can have nonzero differences of every order.

## Linear stability at fixed arithmetic data

The exact descent has a quantitative counterpart. Take **absolute** error at most $\xi$ on each single operated total. This includes the relative test with $\xi=e^\delta-1$. Suppose that at every history the mixed differences of order $r$ on untouched individual readings are bounded in absolute value by $\eta$.

**Theorem 2.** Fix a finite set $V$ of nonzero vector labels and an integer $B\ge1$. Consider lists of $n$ nonzero entries of the form
$$
                         s\theta^{a_i}v_i,\qquad v_i\in V,\quad
  s\in K^\times,\quad a_i\in\mathbb Z,
$$
with gaps between consecutive occupied exponents at most $B$. Only actual labels need be integral. Uniformly on such lists at arbitrary histories,
$$
                  \|p-q\|_{\rm TV}\le C_{V,B,r}\, n^r(\xi+\eta),       \tag{2}
$$
where $q$ is Born. The constants are effective. The tolerance exponent one is sharp on fixed preparations in general, already for $r=2$ and $\eta=0$. Take any function $b$ of labels in $[0,1]$ and set
$$
             p_i=q_i\left[1+t\left(b(x_i)-\sum_j q_j b(x_j)\right)\right],
             \qquad t=\tanh(\delta/2).
$$
Every operated total is within factors $1\pm t$ of its Born total at both ends, giving the required relative tolerance and also absolute error at most $2t$. On a cube the Born denominator is unchanged, and the weighted mean is a sum of separate block contributions. Hence second differences of spectator readings vanish. On $(e_1,2e_1)$ choose opposite endpoint values for $b$, giving total variation $4t/25$.

The gap condition allows the span of the exponents to grow. Arbitrary fixed preparations qualify simply by putting all their entries into $V$. Unlike the [combined test](matched-generations.md#experiment-and-conclusions), the bound does not control the dependence on $V$.

### A strict spectral separation for signed laws

We need a detail stronger than bounded inverse powers in [the signed reconstruction](matched-generations.md#what-the-signed-probes-require). On actual vector labels at a fixed nonzero start with full exact signed spectator and operated equations, the polynomial space has **strictly expanding** complement to the Born line under $TF(x)=F(\theta^6 x)$. Here are the details.

The duplicate column, simultaneous construction and four differences in the cited proof work without positivity or normalization. For a vector start the lattice spans $K^d$ over the rationals. In embedding coordinates the substitution $-\theta$ acts diagonally on monomials of degrees one through three with eigenvalues $u$ satisfying
$$
       (u^2+u^3+u^4)^2-1=(u+1)(u^3+u-1)(u^4+u^3+u^2+1)=0 .
$$
The only possibility inside the unit circle is the Hermitian eigenvalue $\theta^{-1}$, as in the cited proof. Its row invariances leave just $|x|^2$. On the unit circle the quartic factor divided by $u^2$ has imaginary part $\Im u$, and the cubic divided by $u$ has real equation $\cos(2t)+1=\cos t$ and imaginary equation $\sin(2t)=-\sin t$ for $u=e^{it}$. These have no common solution for the cubic. Thus only $-1$ is possible.

The moduli of the embedding factors then require one real and two nonreal factors. They must use the two different complex embeddings since the square of a nonreal conjugate is not its squared modulus. Such a component is trilinear in the three embedding coordinates, which are independent on complexifying. In the gate identity put the real and first complex variables in the first input and the other complex variable in the second. After absorbing the invertible row maps $S,R$ into the variables, the mixed coefficient multiplying this entire trilinear form is
$$
             \bar b_\tau/\bar a_\tau-\bar a_\tau/\bar b_\tau-1 ,
$$
where $\bar a_\tau=\overline{\tau(a)}$ and similarly for $b$. Indeed the three norms of $a,b,c$ are $1,-1,1$ and the last row has opposite signs. This coefficient cannot vanish since $\bar b_\tau/\bar a_\tau$ is nonreal and $t^2-t-1$ has real roots. The right mixed coefficient on the input sum is zero. Hence the trilinear component vanishes. Separating by multidegree is valid because the gate respects each embedding. On the remaining complement $\|T^{-m}\|\le C\kappa^m$ for some $\kappa<1$.

### Finite probes at a pair without initial twins

Fix any ordered pair $X=(x,y)$ of nonzero templates. Here we use formal **vector** descendants of this particular pair, retaining all arithmetic equalities rather than replacing the pair by independent matrix columns. For an exact unnormalized signed history law protecting spectators, use the scalar duplicate tree $E$ on both entries, and for every desired probe on the pair sum the corresponding readings obtained by running that probe on the indexed copies. Call this summed experiment the auxiliary law. As in the duplicate transfer, the auxiliary law is a function of the reached label alone and agrees with the two initial readings. It is therefore evaluation of a polynomial $F$ in the preceding space.

An arbitrary prefix followed by a fresh duplicate transfer need not compute the old auxiliary law. We therefore iterate only on pairs already equipped with twins.

More explicitly, the two assertions needed for the estimate are as follows.

* On a pair with a disjoint equal twin use finite determining probes for the signed polynomial space, reconstructing by a linear left inverse. The predictions for the current readings and the relation $\widehat F_{\rm next}=T\widehat F$ for restriction to one exponent-6 pair are exact signed linear consequences of the spectator, operated, simultaneous-equality and history rows. Indeed the formal next probes are old probes with labels multiplied by $\theta^6$, and a sibling pair is the new twin. Old twins can stay passive. Each prediction has a finite row certificate by linear separation on finitely supported rows. This is the [finite row argument](relative.md#signed-laws-and-a-contraction). Only a fixed finite set of circuits is needed for the predictions and the one-step relation.
* For an untwinned pair it suffices to apply $E$ once and sum the two families separately. Under exact protection this recovers the original two readings. All final indexed pairs are twinned and their squared ratios are identical. This uses only finitely many further rows. No compatibility of the polynomial reconstructions on different indices is assumed.

### Descent with growing lists

At any cube of order $k<r$ take the complement at its current base, of length $N$ after zeros are dropped. For $k=0$ put $f_\varnothing=p$. At each complement gate the operated error of $f_I$ is at most $2^k\xi$, and a spectator change is precisely an order $k+1$ difference. The proof of (1) gives
$$
              \left|\sum_{j\in C} f_I(j)\right|
                     \le k2^{k-1}\xi\quad(k\ge1).                  \tag{3}
$$
In particular the normalization error for a difference is independent of $N$.

We prove by downward induction for **every** finite $V,B$ that each order $k\ge1$ individual difference on such a complement is bounded by $C_{V,B,r}N^{r-k}(\xi+\eta)$. At order $r$ this is the hypothesis. At order zero the conclusion will be (2). Empty complements can be ignored.

Suppose the order $k+1$ estimate holds and put $h=r-k-1$. Compare two entries of the complement with exponent difference at most $B$. Up to common scaling there are only finitely many such pairs. Apply the preceding finite probes to $f_I$ on them. At restriction step $m$, every row residual needed there is bounded by
$$
                     C(N+m+1)^h(\xi+\eta).                         \tag{4}
$$
Here is the uniformity check.

The initial $E$ and all fixed probe certificates on the pair or its twins use only finitely many templates after dividing out the common multiplier of the pair. At each successive restriction the selected pair has an additional factor $\theta^{6m}$. The unselected siblings remain in the list. Each completed restriction leaves copies at its output scale, including untouched siblings of exponent 6. Consequently, relative to the original representation, one can assign to the new nonzero entries the exponent of the original pair's first member plus $6l$ at layer $l$, absorbing the bounded offsets and fixed circuit coefficients into a finite enlarged template set. The initial split leaves passive copies at the starting scale, and every completed intermediate layer leaves at least one unused entry at that layer. During any fixed comparison circuit only a bounded number of wires can be removed, including the inputs of the extra pending spectator gate for the induction hypothesis. Deleting $b_0$ positions from a list with occupied gaps at most $B_0$ leaves gaps at most $(b_0+1)B_0$. Thus throughout, both the enlarged template set and the new gap bound are independent of $m,N$. The complement length is at most $N+O(m+1)$. Applying the induction hypothesis with these enlarged data proves (4). The original pending gates are still disjoint and the new base can include arbitrary preceding operations on their complement.

The reconstruction stays bounded by a fixed constant times $2^k$ since the cube readings are bounded. Project the approximate recurrence onto the expanding complement and solve backwards. The terminal term tends to zero and the errors are at most
$$
        C(\xi+\eta)\sum_{m\ge0}\kappa^{m+1}(N+m+1)^h
                         \le C'(N+1)^h(\xi+\eta).
$$
The reconstructed Born line and the current-reading predictions give, after summing over the initial twins, the estimate
$$
       |f_I(y)-(|y|^2/|x|^2)f_I(x)|\le C N^h(\xi+\eta)              \tag{5}
$$
for the neighboring entries. Here $x,y$ now denote the actual pair. The same estimate applies within one occupied exponent.

Compare now a reference at the largest occupied exponent with an entry at any smaller exponent. Use one representative at each intervening occupied exponent. The error from a link ending at exponent $a$ is multiplied in telescoping by at most $C_V\theta^{-(a_{\rm end}-a)}$, since $\theta>1$ contracts at the marked place. With at most one extra link within a level the geometric sum is bounded. Thus (5) holds from that reference to every entry, uniformly in the exponent span. If $w$ is the vector of squared sizes, $f_I$ is within $C N^{h+1}(\xi+\eta)$ in $\ell^1$ of a multiple of $w$. For $k\ge1$ use (3) to bound that multiple's $\ell^1$ norm by the same order. This proves the induction step. At $k=0$ normalization instead gives (2) by the triangle inequality. All finite template choices, spectral bounds, determining evaluations and finite row certificates are effective by enumeration and algebraic linear algebra. $\square$
