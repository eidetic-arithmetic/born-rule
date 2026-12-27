# Which Born experiments survive small errors?

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

27 December 2026 · [Exact vector and matrix theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) · [Aggregate tests](aggregate-conservation.md#what-to-measure) · [Checks](check_stability.py)

The vector Born law is unique. Even so, on two inputs of nearly equal marked size one can give the first probability exactly one with arbitrarily small conservation errors. In the scalar experiment a family of starts has uniform stability **if and only if it contains just finitely many projective tuples** over the cubic field. For vectors the precise replacement is a finite cover by linear spaces with proportional Gram matrices.

Here is why density matrices enter a question about vectors. Two scalar labels always have a linear relation over the field. The coefficients needed to see it can grow without bound. At any fixed circuit size the two labels can then behave as two independent formal coordinates. The full set of limiting noisy readings is exactly the set of states of this enlarged experiment. Both directions matter. A state on the formal labels has to extend to an approximate law on **all actual lists**, where gates leading backwards into the experiment can impose extra constraints.

## The test and the answer

Use the [standard gate](2026-12-26-three-sharp.md#the-gate-and-its-minimum) on $\mathcal O^d$, with $\theta^3=\theta^2+1$, $\theta>1$, $\mathcal O=\mathbb Z[\theta]$, $K=\mathbb Q(\theta)$ and nonreal embedding $\tau$. With $S$ the cycle and $R$ changing the first sign, the gate is
$$
 G(x,y)=(aSx+bRy,\ bSx+aRy,\ c(Sx-Ry)),
 \qquad (a,b,c)=(\theta^3,-\theta^2,\theta^4).
$$
Allow any list with at least one nonzero entry. Impose exact probability, permutation and null-padding conventions. Use an absolute tolerance $\delta$ on one total, the probability of the three chosen occurrences $x,y,z$ compared with the probability of all outputs of $G(x,y)$ and $G(0,z)$ together. Taking $z=0$ supplies the single test. The split $G(0,z)$ is repeatable with fresh zeros. Thus the exact test recovers every outside comparison by the [aggregate theorem](aggregate-conservation.md#what-to-measure).

All positive stability conclusions below need only that test, even just on forward descendants of the start. All examples of instability work with a single law on actual lists throughout the lattice. They even work if one allows **arbitrarily many disjoint gates in parallel** and requires total variation error at most $\delta$ between the two distributions grouped into operated blocks and individual untouched occurrences. Total variation is the maximum absolute discrepancy on a union of groups.

Fix $d$ and a starting length $n$, including any zeros. Flatten a starting tuple $X$ as a column in $\mathcal O^{dn}$ in label order. Write $p^*(X)$ for its normalized squared marked norms. Uniform stability on a family $\mathcal F$ means
$$
 \lim_{\delta\downarrow0}\ \sup_{X\in\mathcal F,\,P}
             \|P(X)-p^*(X)\|_{\rm TV}=0
$$
over laws passing the indicated tests. No uniformity is imposed on the size of the entries.

For a nonzero $K$-linear subspace $U\subset K^{dn}$ choose a basis as columns of $A$ and clear denominators. This gives blocks $A_1,\ldots,A_n$ of size $d$ by $r=\dim U$. Write
$$
          M_j=(\tau A_j)^*\tau A_j,\qquad M=\sum_j M_j>0.
$$
Say that $U$ has **proportional Gram matrices** if $M_j=\alpha_j M$ for every $j$. This is independent of the basis and passes to nonzero subspaces. The $\alpha_j$ are nonnegative with sum one.

**Theorem 1.** Uniform stability holds exactly when $\mathcal F$ lies in a finite union of $K$-linear spaces with proportional Gram matrices. For a given finite cover there is a computable modulus. In dimension one the spaces are exactly the lines. More generally their dimension is at most $d$, since at least one $M_j$ must have full rank.

For example two vector labels $(v,Tv)$ with fixed signed permutation $T$ have stable initial readings $(1/2,1/2)$ even as the direction of $v$ varies freely. The theorem concerns the readings at the start. To test other fixed circuits read their final blocks as well, as in Theorem 2.

## Which states can survive?

Call a sequence $X_m$ in $U$ generic in $U$ if every $K$-linear functional nonzero on $U$ is eventually nonzero at $X_m$. This is an eventual avoidance condition for **each fixed** hyperplane. Every sequence of starts has a subsequence of this kind for some $U$, by taking a space of least dimension containing infinitely many terms.

**Theorem 2.** On such a generic sequence take errors tending to zero. The possible limiting readings on all fixed forward circuits simultaneously, allowing the errors and laws to vary with $m$, are exactly the following. Choose
$$
                  H=H^*\ge0,\qquad \operatorname{tr}(HM)=1.        \tag{1}
$$
Run each circuit on the matrix labels $A_j$. For each resulting label $D$, give its occurrence the reading
$$
               h_H(D)=\operatorname{tr}\big(H(\tau D)^*\tau D\big). \tag{2}
$$
In particular the possible initial limits are the vectors $(\operatorname{tr}(HM_j))_j$. In the realization direction one law at each $m$ works simultaneously on the whole lattice under the stronger parallel tests.

The tolerance sequence in the realization is chosen in the proof. The theorem does not prescribe success for an arbitrarily fast decrease of the tolerances.

### Necessity

Write $X_m=A z_m$ over $K$. For any fixed matrix circuit, the actual output labels are $D z_m$. For every fixed finite collection of circuits all comparisons between their labels, including equality to zero, agree eventually with comparisons of the matrices. Indeed a nonzero row of a matrix difference defines a nonzero functional on $U$ in the chosen basis. There are only finitely many comparisons at a time.

Pass to limits on the countably many circuits, taking a diagonal subsequence if needed. The limits give a law on actual matrix lists, including the required identifications when two circuits agree up to permutation and zeros. It passes the exact aggregate test, hence all outside and block comparisons. The [matrix theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) applies. The rows of $A$ span $K^r$, so its conclusion is exactly (1)–(2).

### Realization, including inverse gates

Use the undirected graph of actual lists modulo permutations and zeros. Take **one entire parallel layer** as an edge, keeping every grouping of occurrences. Discard blocks of all zeros and untouched zeros. This changes neither test. The graph is locally finite. In the forward direction each nontrivial block needs an input occurrence. In the reverse direction each needs a nonzero output occurrence, since the gate has a left inverse over $K$. Explicitly for outputs $(u,v,w)$ recover $Sx,Ry$ from their sum $u+v$ and difference $w/c$. Test all three outputs after reconstruction. Zero slots can be supplied or removed as needed. There are finitely many choices on any finite list, including choices matching equal occurrences.

Fix a radius $L$. Start with the **formal** list $A$ and make the same finite exploration, allowing matrices over $K$ at inverse steps. Equivalently enumerate all groupings and permutations to depth $L$, retaining even failed inverse candidates for purposes of comparison. Compare labels, zeros, the equations testing inverse candidates and all reidentifications of lists and their occurrences. The finite comparison argument above applies to this entire exploration, and also to one extra step. In particular for all sufficiently large $m$ every actual path of length at most $L$ from $X_m$ lifts to a formal path. Integrality on the actual path need not imply integrality of the formal matrices. All lifts to the same actual list have the same formal list with matching equalities. Every edge with both endpoints in the ball respects these lifts, by the extra step.

Give the lifts the readings (2). They are normalized everywhere in the ball. Indeed the matrix Gram sum is conserved in both directions, by [losslessness](2026-12-26-three-sharp.md#losslessness), over $K$ as well as $\mathcal O$. They satisfy all grouped comparisons exactly.

At distance $s\le L$ mix this rule with the ordinary vector Born law, giving the lifted rule weight $1-s/L$. Elsewhere use Born. Along each edge the mixture coefficient changes by at most $1/L$. Comparing the grouped distributions at the same weight gives equality, and varying one weight costs at most $1/L$ in total variation. At the boundary the lifted weight is zero. This defines one global law with error $1/L$ and the exact requested readings at the root. Let $L$ increase to infinity sufficiently slowly with $m$. At any fixed forward depth the weight tends to one. This proves Theorem 2. $\square$

## Uniform stability and finite certificates

There is a useful one-way observation without any genericity. For **every** specialization $X=A z\ne0$, pull a law at $X$ back to all forward matrix descendants by evaluating $D\mapsto D z$ occurrence by occurrence. A formerly nonzero matrix may become zero. Give it the resulting zero reading. The evaluated list as a whole stays nonzero by conservation of the marked norm. All matrix identifications, tests and error bounds hold after evaluation. Extra identifications cause no difficulty in this direction.

Suppose a space in the cover of Theorem 1 is given. All exact matrix laws read $\alpha_j$ at the start, and the ordinary vector law does too for every specialization. By compactness the initial readings of all approximate matrix laws converge uniformly to this vector as $\delta$ tends to zero. Otherwise take a diagonal limit on the circuit lists as above to get a different exact reading.

This gives a terminating algorithm. Enumerate depth $k$ forward matrix lists with tests through depth $k-1$, identifying permutations, equal occurrences and zeros. Impose the tests with tolerance $1/k$ in a rational linear program. For each subset of the initial occurrences maximize its excess probability over its prescribed total. Comparing to the algebraic $\alpha_j$ is effective. Stop when every excess is below the requested positive rational accuracy. Nontermination would give a sequence of feasible finite assignments and a fixed violating subset, hence by diagonal extraction an exact violating law. Take the smallest resulting tolerance for the finitely many spaces. Pullback proves sufficiency.

Conversely, if no such finite union covers $\mathcal F$, choose $U$ of least dimension for which $\mathcal F\cap U$ has no such cover. Each proper $K$-subspace cuts out a family with a finite cover. Enumerate the proper hyperplanes of $U$ and choose starts escaping the first $m$ at stage $m$. This is possible by the finite-union assumption. The sequence is generic. Some $M_j$ is not proportional to $M$. The smallest and largest eigenvalues of
$$
                         M^{-1/2} M_j M^{-1/2}
$$
differ. The corresponding pure states in (1) give these two probabilities. By Theorem 2 both can be realized at the same starts with tolerances tending to zero. At least one differs from the Born reading by half the gap or more. This proves necessity and Theorem 1. $\square$

The same argument gives the criterion for any **finite specified set of circuits**. Require proportionality to $M$ for every output Gram matrix in the specified readings. For **all fixed circuits**, with convergence separately on each circuit, the criterion becomes a finite union of lines in every dimension. Indeed if no finite union of lines suffices, use the minimal-space argument with lines to get a generic sequence in dimension $r\ge2$. Distinct normalized forms are distinguished on some finite circuit by the injectivity in the matrix theorem. Conversely on a line every output Gram matrix is proportional. This last assertion gives no uniformity in circuit depth.

## A two-entry experiment of controlled height

For a positive integer $L$ put $B=2\cdot32^{L+2}$ and choose $N$ with $\theta^N>B^3$. On the scalar start
$$
                            (1,\,1+\theta^N)
$$
the two marked sizes tend to one as $L$ grows. Every prescribed probability pair is realized **exactly** at this start by a global law with parallel error $1/L$. On $(1,\theta^N)$ the same conclusion holds. In particular for each fixed positive tolerance the supremum of the discrepancy on two entries is one. This still holds for starts with total marked squared norm between one and two, using the second example. They are primitive since the first coordinate is one. One may take $N=O(L)$, so the power-basis entries have $O(L)$ bits.

To verify the claims use the formal start $((1,0),(0,1))$ of row matrices. At depth $s$ the two coefficients of each formal occurrence, multiplied by $2^s$, are integral and bounded in every embedding by $32^s$. Indeed in each embedding
$$
       2(|a|+|b|),\quad 4|c|,\quad 2+|c^{-1}|
$$
are all less than 32. These cover forward gates and the displayed inverse, since $c$ is a unit. A difference to be checked through the extra step, including the forward check after any inverse, thus has coefficients $p,q\in\mathcal O$ bounded in every embedding by $B$ after clearing $2^{L+2}$. If $q\ne0$, its absolute real value is at least $B^{-2}$ by the integer norm. Neither second entry at the real embedding can cancel $p$ against $q$ times that entry. With $q=0$ there is nothing to check. Thus the whole radius-$L$ construction works. A diagonal state with the desired probabilities suffices. The bit bound follows by the fixed recurrence for powers of $\theta$.

## One fixed start and arbitrarily deep circuits

There is a much stronger failure if the depth is allowed to vary. For **every** $\delta>0$ and **every** nonzero vector start, a single global law passing the stronger parallel tests has supremum total variation discrepancy one on its descendants. Even a single occurrence suffices to see discrepancies tending to one.

Fix $L$ with $1/L\le\delta$. Split a selected nonzero input along one chosen branch for $h$ generations, always using $G(x,0)$, retaining its first output each time. Keep the resulting occurrence $v_h$ untouched. Its Born mass is the original mass times $|\tau a|^{2h}$, tending to zero. Refine **every other occurrence** by $m$ full generations of this split. Each marked norm there is at most $C\lambda^m$ with $\lambda=\max(|\tau a|,|\tau b|,|\tau c|)<1$ and $C$ the original total norm in quadrature. There is at least one such other occurrence for $h\ge1$.

Lift the resulting list to two columns. Put $v_h$ only in the first column and each other vector only in the second. Actual evaluation adds the columns. We claim that every comparison in the radius-$L$ construction agrees for $m$ large with $L,h$ fixed. Through depth $L+2$, a formal wire uses at most $3^{L+2}$ original occurrences and coefficients from a fixed finite set of matrices. This includes reverse steps and their forward tests. Every first-column difference in the comparisons is therefore drawn from a finite set depending only on $v_h,L$. Its nonzero marked norms have a positive lower bound. Every second-column difference has marked norm at most $C_L C\lambda^m$. Thus evaluation cannot cancel a nonzero first-column difference. If the first-column difference vanishes, evaluation is exact on the second. This proves the claim, independently of the growing number of other occurrences.

In fact $m=O_X(L+h+1)$ suffices. Take $D\ge1$ bounding every original coordinate under every embedding. After clearing $2^{L+2}$, the first-column coordinate differences have conjugates bounded by $2D\cdot 8^h 32^{L+2}$ by the same row estimates as above. A nonzero one has marked absolute value before clearing at least
$$
                  2^{-(L+2)}(2D\cdot 8^h 32^{L+2})^{-1/2}.
$$
The second-column marked norms are bounded by $2\cdot32^{L+2}C\lambda^m$ using the operator norms of signed permutations. This proves the depth assertion.

Read only the first column, normalizing by $\|\tau v_h\|^2$. This is a state on the two columns since the matrix Gram sum is conserved. The mixture on the ball gives the selected occurrence probability one. The centers for increasing $h$ can be chosen so far apart that their radius-$L$ balls have no common vertex or edge between them. Indeed choose increasing $m$ as needed. The center lengths tend to infinity and the graph is locally finite. Use the mixture on all these balls and Born elsewhere. This proves the assertion. $\square$

Consequently the restriction to fixed circuits in the positive results is essential even for the one-element preparation $(1)$. No uniform error modulus in depth follows from exact uniqueness.

## Computing the worst error at a fixed list

Fix a nonzero list, rational $0<\delta<1$, and either test convention above. For global laws the set of attainable probability vectors there can be computed in total variation to any positive precision by finite rational linear programs. At radius $L$ the Hausdorff error is at most $(1-\delta)^L$.

Indeed take the graph for the chosen tests, with only the corresponding edges. Impose the test inequalities on all edges inside the ball, together with the exact list conventions. The projection onto the center is a rational polytope containing all attainable vectors. Conversely let a feasible assignment be given. Mix it with Born at distance $s$ with weight
$$
                        w_s=1-(1-\delta)^{L-s}
$$
on the assignment, using Born alone outside. If the incident weights are $w\ge w'$, the error is at most
$$
              w'\delta+(w-w')\ \le\ w'\delta+\delta(1-w')=\delta .
$$
The estimate compares both endpoints at the smaller weight first. It applies to grouped total variation as well as to one sum. Thus the mixed law is globally feasible. At the center the cost of mixing is at most $(1-\delta)^L$, proving the claim. Maximizing over subsets as above gives the worst error. At $\delta=0$ the answer is the exact Born vector.

This computation does not give a useful complexity bound. The sharp dependence on bit size and depth for this gate with **absolute** errors remains open. For the distinct relative experiment see [matched generations](matched-generations.md#experiment-and-conclusions). The examples show why simply estimating the kernel of a fixed small linear operator misses these obstructions. For the noisy experiment the number of formal coordinates that survive the tests can itself change.
