# The Born law from arbitrary multipliers on unary cubes

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment and gate](mixed-erasures.md) · [Signed unary laws](unary-orders.md) · [Exact minor checks](check_unary_skew.py)

Use the standard vector gate and the history conventions, including simultaneous equality and interchange. Require conservation only of the single operated total. Write $p$ for the probabilities, $q$ for the Born readings and $f=p-q$. Use
$$
 G(x,y)=(aSx+bRy,bSx+aRy,c(Sx-Ry)),\qquad
 (a,b,c)=(\theta^3,-\theta^2,\theta^4),\qquad \theta^3=\theta^2+1,
$$
where $S$ cycles the coordinates and $R$ negates the first.

## Arbitrary multipliers on unary cubes

**Theorem.** Suppose at every history and on every disjoint family of unary splits in either slot each surviving reading satisfies
$$
                   \prod_{j=1}^r(T_{g_j}-z_j)f(i)=0                 \tag{1}
$$
for a fixed finite list of arbitrary complex numbers $z_j$. Then $p=q$ throughout for scalar labels. The same conclusion holds when (1) is imposed on $p$, by adjoining one ordinary difference. The constants do not depend on the choice of slot. No spectator test on mixed gates is used.

This strengthens the [unary phase theorem](unary-orders.md#periods-in-the-number-of-unary-splits). There is a genuine obstacle to eliminating individual signed multipliers. Give each nonzero wire reading $3^{-a_0}(2/3)^{b_0}$, where $a_0$ counts unary splits and $b_0$ counts mixed gates with three nonzero outputs. This bounded-variation signed law conserves the operated totals and has unary spectator multiplier $1/3$. Its sum need not be one. We will instead use normalization to find **two alternating arguments** with a common multiplier.

### From normalization to an alternating pair

Fix $z\ne0,1$. Consider complex arrays $U(i_1,\ldots,i_{k-1};j)$ on distinct nonzero wires at all continuations of a list. They are symmetric in the first $k-1$ positions. For fixed first positions, the last variable is a signed reading on the remaining wires. It has simultaneous equality, exact single operated totals and zero on zeros. A unary gate disjoint from all positions multiplies the value by $z$. For $|z|=1$ also assume uniformly bounded variation in the last position with the others fixed. Suppose
$$
                   \sum_{j\in L}U(L\setminus\{j\};j)=0
                       \qquad (|L|=k).                             \tag{2}
$$
We show that all these arrays vanish for scalar labels. The skew calculation below also works on any one field line in arbitrary vector dimension.

Induct on $k$, starting with the immediate case $k=1$. Every first position also has simultaneous equality and transfer through any gate. Indeed for a designated first position take the difference of its values at two equal wires, or take its sum over the outputs of a gate minus its sum over the inputs. Work on the complement of those two wires or of that gate, including all independent continuations. The resulting array of order $k-1$ has the required rules by interchange. For (2) insert the designated wire into a set of $k-1$ others and apply the same difference or transfer. The terms where it occurs last cancel by the original last-position rules. Thus induction proves the assertion.

For $|z|=1$ the [unary phase calculation](unary-orders.md#what-a-unary-phase-requires) applies to the last variable. On any one orbit under powers of $\theta$ and $\Gamma=\langle S,R\rangle$, its values are proportional to $q$ times the inverse character of the rotation. If the required character does not exist the array is already zero. The same orbit rule holds in every first position by repeating the preceding lower-order argument taking the difference between two wires in the same orbit after applying the specified relative factor. This works even when a stabilizer forces both readings to vanish.

If $U$ is symmetric in all positions it vanishes by (2). Otherwise fix $k-2$ positions and subtract the values obtained by exchanging the last two. On the remaining wires this gives a nonzero skew matrix $B$ with simultaneous equality and transfer through **every** gate in either argument. For inputs $A$, outputs $A'$ and an outside wire $j$ this means
$$
              \sum_{v\in A'} B_{gH}(v,j)=\sum_{v\in A} B_H(v,j).
                                                                  \tag{3}
$$
A unary split disjoint from both arguments multiplies their pairing by $z$. In the unit-modulus case the orbit rule already holds in both variables, so $B$ vanishes within each orbit. First split one of the two arguments so that there are at least three distinct wires in that orbit. For any three of them, divide the two arguments of the skew matrix by their nonzero character weights. The resulting off-diagonal entries in each column are equal, as are those in each row. A triple and skew symmetry force zero. Cases with a stabilizer forcing zero already vanish. Transfer back gives zero for the initial pair.

### Unary paths in a skew matrix

Set $t=1/z$ and multiply $B$ by $z^{-n}$ after $n$ further unary splits. We continue to denote the result by $B$. Unary spectators are now protected, and the transfer (3) has the multiplier $t$ on its right for unary splits only. Mixed transfer is unchanged.

For any represented orbits, pairings of sufficiently high labels $\theta^m P x$ with $P\in\Gamma$ are well defined on the unary continuations, once enough initial sources in each orbit are present. Indeed use separate unary paths from separate sources. Compare two choices by a third pair of paths from unused sources. The paths can be run together and the pairings agree by simultaneous equality, since disjoint unary operations protect a pairing. Eight sources per orbit suffice for comparing two paths in each of two constructions. The same reasoning compares any pair appearing in a larger unary circuit to this value by retaining separate sources. We are free to start with arbitrarily many sources by unary branching. All sufficiently high exponents and rotations are reachable by the [path lemma](vector-extreme.md#a-product-of-disjoint-differences). A pairing of old labels is recovered by repeated unary transfers in the two arguments. Thus vanishing on all high labels implies vanishing at the start. When one needs more sources at the outset, split each initial label first and back up by (3).

For $|z|\ne1$ we next prove vanishing within each orbit. On the tail use $L$ for forward shift in exponent and $J$ for the rotation $-I$. All formal relations below are valid in either argument, since every pairing against an independent label satisfies them. The two unary equations give
$$
             t S^{-1}=J L^2+L^3+L^4,\qquad
             t R^{-1}=J L^2+L^3+J L^4.                             \tag{4}
$$
These identities hold for every rotated starting label. The rotations therefore commute in these relations. Indeed the right sides commute with each other and with every rotation, so the two orders have equal pairings. Since $J$ is the product of the $d$ conjugates of $R$ by powers of $S$, it acts as $R^d$. Split into the two $R$ eigenvalues $+1,-1$. Each component is determined by four successive values. On the plus component $L^4=t-L^2-L^3$. On the minus component one has
$$
           L^4=-t-L^2-L^3\quad(d\text{ even}),\qquad
           L^4=t-L^2+L^3\quad(d\text{ odd}).
$$
In particular $L$ is invertible in these recurrences. For even dimension $S^{-1}=R$ on both components.

### Seven arithmetic comparisons

Suppose the two orbits of $X=x$ and $Y=(a-b)x$ are represented. Denote $\theta^j X$ by $X_j$ and use the same convention for $Y$. The table lists rotated inputs and actual outputs. It follows by $\theta^3=\theta^2+1$.

| Rotated inputs | Outputs |
|---|---|
| $X_0,X_0$ | $X_0,X_0,0$ |
| $X_2,X_3$ | $0,Y_0,-X_4$ |
| $X_0,X_2$ | $-X_1,X_4,-Y_0$ |
| $X_1,X_4$ | $-Y_0,Y_2,-X_7$ |
| $Y_0,X_3$ | $X_6,-X_1,X_6$ |
| $Y_0,X_4$ | $X_5,X_3,X_3$ |
| $Y_0,X_5$ | $X_2,X_6,-X_5$ |

Write $A$ for the formal sum of the two **actual** inputs after undoing the rotations, and $C$ for that of the outputs. For every common sufficiently high exponent applied to a table row,
$$
                                B(A,C)=0.                          \tag{5}
$$
Indeed prepare the two inputs and two disjoint copies of each nonzero output. Apply (3) to the inputs against one copy of the output list. On the new history pairings between different output labels cancel by simultaneous equality and skew symmetry. For an equal-label pairing there are at least three occurrences, counting the second copy. Equality against a fixed occurrence and skew symmetry then force zero. The two rotated inputs may also be acted on together by $R$, or interchanged, which negates the last output and switches the first two.

Here is the finite linear calculation with [executable details](check_unary_skew.py). Its conclusion is that every pairing of $X$ with itself or $Y$ vanishes. Use the sixteen formal vectors given by four consecutive powers for each of $X_+,X_-,Y_+,Y_-$, in that order. Compute later powers and rotations by (4). Each row of (5) has coefficients $A_i C_j-A_j C_i$ for $i<j$. Two $Y$ arguments never occur together. Adding and subtracting the equation with the simultaneous $R$ rotation separates the $44$ unknowns with matching $R$ signs from the $48$ with different signs.

For even dimension, at each common exponent increment $0,\ldots,7$ take table rows two through seven, then row one in the different-sign case only. For odd dimension, at each increment $0,\ldots,3$ take the seven rows, each followed by its interchanged version, multiplying the equation by $t$ to clear the denominator in (4). The two maximal minors specified by the check have monic polynomial gcd as follows.

| Dimension | Signs | Degrees of the minors | Monic gcd |
|---|---|---|---|
| Even | Matching | $94,98$ | $t^{56}(t^2-1)^3$ |
| Even | Different | $88,88$ | $t^{52}$ |
| Odd | Matching | $85,96$ | $t^{52}(t-1)^3$ |
| Odd | Different | $104,115$ | $t^{50}$ |

Use `python3 -B check_unary_skew.py --minors` for the integer determinants and exact interpolation. The powers $L^j$ have degree at most $\lfloor j/4\rfloor$ in $t$. In even dimension the largest input and output exponents are at most $12$ and $14$ respectively, giving an entry bound of degree six. In odd dimension the input exponents are at most eight before multiplying by $t$ or applying shifts through four more steps, and the output exponents are at most ten. This gives degree at most five. The check uses one more sample than the corresponding determinant degree bound. The common roots are excluded since $t\ne0$ and $|t|\ne1$. This proves the conclusion, also in case some formal labels specialize to the same label.

If only $X$ is available, run the second or third table row at high exponents, keeping extra $X$ sources. This creates $Y$. The result just proved and (3) give zero for the pairing of the input sum against every $X$ source. To see that this suffices, the two input sums after shifting exponents are
$$
                     (S^{-1}+R L)X,\qquad (S^{-1}+R L^2)X .
$$
Use these also on $RX$ to separate the two components. On each component their difference is $\pm(L^2-L)X$. Wherever $S^{-1}=R$, the polynomials $1+L,1+L^2$ are coprime. The only remaining case is the minus component in odd dimension, where $L=1$ is excluded by its recurrence since $t\ne1$. Thus in all cases the pairing vanishes within a single orbit.

### Producing a remainder while keeping a nonzero pairing

In either variable all high rotated powers are controlled by the high unrotated powers, and conversely. For $|z|=1$ this follows from the orbit rule. For $|z|\ne1$ it follows from (4), since $J$ itself can be expressed using $L$ on the two components. In even dimension $J=I$. In odd dimension the two components of $L$ are separated by their coprime recurrences. The two monic polynomials differ by $2L^3$, and both have nonzero constant term. Thus the sign projections are polynomials in $L$ by Bézout.

We call two represented orbits paired when some entries between them are nonzero in some further unary preparation. This property persists if we first supply enough representatives by unary splitting, provided we use the disjoint prepared copies that witness the nonzero pair. In particular, from a nonzero entry, arbitrarily deep unary splitting of its two arguments leaves a nonzero entry between their descendants by (3). Against some marker in the second orbit one can then find a nonzero pairing from the **first slot input** $\theta^m S^{-1}x$ for arbitrarily high $m$, where $x$ is any chosen representative of the first orbit. Otherwise the rotation relations and transfer back to the old pair would force zero.

Suppose $x,y$ are paired. We have a third representative $v$ whose orbit pairs to zero with the orbit of $y$ throughout the continuations under consideration. This includes $v=y$. Given a signed unit power $w$, prepare rotated inputs $\theta^m x,\theta^m w v$, keeping a disjoint marker in the orbit of $y$ against which the actual first input has nonzero pairing, as just shown. We can use the second source freely once the scale is sufficiently high. The actual second input pairs to zero with the marker. Therefore (3) gives a nonzero pairing between the marker and some output. Up to signed powers the three outputs are
$$
                    x-\theta^{-1}w v,\quad x-\theta w v,
                    \quad x-w v .
$$

Consequently for any $s\in\mathbb Z[\theta]$ one can produce $x+s v$ up to a signed power, while keeping **some** nonzero pairing. Indeed for $|N(s)|>1$ choose $w$ so all three $s+\theta^j w$, $j=-1,0,1$, have smaller absolute norm. Here $N$ is field norm. This is exactly the reverse gate in the [two arithmetic gates](mixed-erasures.md#the-two-arithmetic-gates), applied to $s,-w$ and divided by the three units $a,b,c$. Real normalization of $s$ there merely scales $w$ by a signed power. Continue from an output paired with the marker, using the new coefficient. At absolute norm one $s$ is a signed power by the same arithmetic computation. Take $w=-s$ to produce the requested label, keeping whichever output has nonzero pairing. At zero coefficient the label is already present. All previously needed representatives can be retained by preparing unary copies. We do not assert that the requested label itself carries the nonzero pairing.

### On a line

Restrict to one field line, permitting rotations of its labels before use. Consider its labels in a fixed scale as scalar coefficients in $\mathbb Z[\theta]$. For an arbitrary initial pair $x,y$ on this line up to rotations, this is possible by clearing denominators. Use only the preceding operations generating labels on this line up to rotations. All their coefficients stay integral in this scale.

First suppose a representative $v$ is available. Any two coexisting integral multiples $s v,h v$ pair to zero, allowing arbitrary signed unit powers and rotations. Induct on $|N(s)|+|N(h)|$. For two coefficients of absolute norm one we already know this. If $|N(s)|>1$, use a gate on $s v,w v$ with $w$ chosen as in the reverse arithmetic gate so every output coefficient has smaller absolute norm than $s$. Keep a marker from the orbit of $h v$. If the first orbit had a nonzero pairing with it, make the actual first input carry a nonzero pairing against a suitable marker as above. The second input pairs to zero by induction, and every output pairs to zero by induction because a spare of $v$ is retained. This contradicts (3).

We recall a short division argument. For any $u$ in the field with $|N(u)|\ge1$, take a signed power $w$ whose real ratio $w/u$ lies in $[1/\sqrt\theta,\sqrt\theta]$. Then
$$
       |N(u-w)|/|N(u)|
        \le(\sqrt\theta-1)(1+\theta^{1/4})^2<1.
$$
The bound uses $|\tau(w/u)|^2\le\sqrt\theta$ and $\theta<1.47$. Repeating gives a remainder of absolute norm less than one, since a common denominator stays fixed. Thus one can divide with remainder of strictly smaller absolute norm in this order.

Assume some pairing survives on the line. Among the histories obtainable as above that still have a nonzero pairing on the line, take the least positive absolute norm $m$ of **any** represented coefficient, and denote a minimizing coefficient by $v$. If any coefficient of norm $m$ occurs in a nonzero pairing, choose such a history and take $v$ to be this endpoint. Use the other endpoint $x$ as the first argument, $v$ as the marker. If $v$ divides $x$ this contradicts the integral-multiple result. Otherwise produce the nonzero remainder of $x$ modulo $v$ by the preceding construction, contradicting minimality.

In the remaining case every coefficient of norm $m$ pairs to zero whenever represented. Take any nonzero pairing at the history of $v$. Both endpoints cannot be divisible by $v$. Use a nondivisible one as $x$, the other as the marker, and $v$ as the third representative. Producing the remainder again contradicts minimality. This proves the claim on a line and finishes the array induction in dimension one.

### Isolating a repeated multiplier

Remove ordinary differences last. For now apply them to $f$ with their unary gates reserved. The resulting signed reading $w$ on the complement has total zero by [complement cancellation](single-cubes.md#the-complement-identity), also when no gates were reserved.

Let $D$ index the remaining factors of (1). At any allowed choice of their unary gates the total of $w$ is zero at every corner. Apply the product to the total, summing an operated block over its inputs or outputs as appropriate. The surviving wires contribute zero by (1), and each block has its own operated identity. Hence
$$
             \sum_{j\in D}(1-z_j)\prod_{i\ne j}(T_{g_i}-z_i)w(j)=0,
$$
where $j$ on the right is the input wire. The summand indexed by $j$ is multiplied by $z_j$ after any extra disjoint unary split by (1). Thus the sum over each distinct multiplier vanishes separately, by Vandermonde interpolation using repeated splits of an extra spare.

Fix a nonzero multiplier $z$ occurring $k$ times. Reserve all other factors, and use the remaining $k-1$ factors of multiplier $z$ on the first $k-1$ positions of an array, reading the last. Restrict for now to histories with at least $k+1$ nonzero wires on the complement of the reservations. This restriction persists under continuation and supplies the spare.

Write each slot-specific factor as the average of its two versions plus or minus half their difference. Fix a subset $I$ of the $k-1$ wires for the difference terms, and also reserve those wires. In the separated identity for $z$ on a set of $k$ wires containing $I$, take a slot difference at every wire of $I$ and a slot average at every other wire. A summand whose observed wire lies in $I$ drops out since it did not depend on that slot. The result is (2) on the remaining $k-|I|$ positions, with average factors at the first $k-|I|-1$ positions. This includes $I=\varnothing$. The averaged array is symmetric there. Interchange supplies the last-position transfer and equality rules. The extra unary multiplier follows by expanding the fixed differences and applying (1) with one further factor, and variation is bounded by expansion. The array result therefore kills every term of the slot expansion. If necessary first split the observed wire, retaining the pending gates, and back up by the operated total. This removes one factor.

Iterate for every nonzero multiplier other than one. What remains is precisely the [ordinary differences with pending unary erasures](unary-orders.md#removing-the-factors), which proves the theorem. $\square$
