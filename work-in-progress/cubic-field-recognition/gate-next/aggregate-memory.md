# One noisy total when histories need not agree

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

27 December 2026 · [One total on actual lists](relative-aggregate.md) · [Circuit conventions](causal-histories.md#experiment-and-result) · [Checks](check_aggregate_memory.py)

The collision circuit on an orbit of signed permutations returns to its starting list. An apparatus remembering its history can change the readings there. Run **two** such circuits on disjoint lists. Their repetition counts are two independent coordinates. The comparison of three paths in this grid controls the drift even if the two lists form a tiny part of the whole probability space.

## The result

Use the standard gate, relative combined comparison (1) and notation of [the one-total experiment](relative-aggregate.md#an-exact-loop-for-signed-readings). Use the [history convention](causal-histories.md#experiment-and-result) instead of identifying circuits with the same list. In particular require equal readings of equal labels present together, interchange of disjoint steps with their continuations, and the same probability and zero conventions. Use any one nonzero start.

**Theorem.** For sufficiently small $\delta>0$ put $e=\delta\log(2/\delta)$. At every history,

1. A gate on $A$ changes an untouched reading at $j$ by at most $C_d e(P(A)+p(j))$.
2. Any two occurrences with $|y|\le |x|$, $x\ne0$, satisfy
   $$
                  \left|p(y)-p(x)\frac{|y|^2}{|x|^2}\right|
                             \le C_d e\,p(x).                       \tag{1}
   $$
3. On a list with $n\ge2$ nonzero entries the total variation distance from Born is at most $C_d e\log^2 n$.

The constants are independent of the start, depth and arithmetic heights. The only required comparison of histories is interchange of independent steps.

## What the signed equalities imply on histories

Start with exact signed, unnormalized readings. For the chosen second-slot split write $K(i,j)$ for the change at $j$ under splitting $i$. All identities in the first two paragraphs of [the signed argument](relative-aggregate.md#an-exact-loop-for-signed-readings) use only interchange of disjoint operations. Thus $K$ is skew, unchanged by disjoint gates, and additive through any gate in either variable. The change at $j$ under a gate on $A$ is $\sum_{i\in A} K(i,j)$. Write $K(A,B)$ for the corresponding double sum on disjoint sets.

A layer of disjoint gates operating on **all** of $A$ preserves its total. Indeed a gate on a block $D$ preserves its own total and changes the rest of $A$ by $K(D,A\setminus D)$, written on the original occurrences by additivity and disjoint invariance. These changes cancel in pairs. The same layer changes the reading on a disjoint set $B$ by $K(A,B)$.

The following deduction will be used with fixed finite circuits. Each exact linear consequence of the signed equations on a formal matrix start has error $O(\delta m)$ on a corresponding active experiment of initial mass $m$, with constant depending on the deduction. As in [the finite argument](relative-aggregate.md#local-error-without-an-ambient-normalization), the active mass at each fixed depth is $O(m)$ using the two relative tests. Take one variable per circuit occurrence and include rows identifying simultaneous equal labels and independent interchanges. The exact consequence is in the finite linear span of these rows and the test equations by linear duality. These identities transfer when specializing formal labels to actual labels. One can find any required finite certificate by enumeration. In particular a fixed layer of disjoint gates has relative error $O(\delta)$ on the whole operated set, by taking that set alone active.

## Two returning layers

Take two disjoint groups $A,B$, each with a fixed layer operating on all its entries and returning the same multiset up to zeros. Choose once how to match outputs to inputs for the next repetition. Write $a(r,s),b(r,s)$ for the masses after $r$ repetitions on $A$, $s$ on $B$. They are well defined by interchange. Write $m=a(0,0)+b(0,0)$.

The relative error on $a$ along each horizontal step is $O(\delta)$, on $b$ along each vertical step it is $O(\delta)$, and on $a+b$ along each positive diagonal step it is $O(\delta)$ by applying the layer argument to the union. The constants are uniform in the grid. For $0\le r,s\le N=\lfloor1/\delta\rfloor$ all masses are $O(m)$. Indeed the diagonal bound controls the diagonal since the masses are nonnegative. To control $a(r,s)$ go horizontally from $(s,s)$, in either direction. Likewise bound $b$ vertically from $(r,r)$.

Put
$$
            A_s=a(0,s)-a(0,0),\qquad B_r=b(r,0)-b(0,0).
$$
Across $h$ diagonal steps from $(r,s)$ the sum changes by $O(h\delta m)$. Use the horizontal and vertical bounds at both ends to get
$$
             A_{s+h}-A_s+B_{r+h}-B_r
                           =O((r+s+h)\delta m)
$$
whenever the four indices stay in the square. Use $(r,s)=(0,0),(0,h)$ to get $A_{2h}-2A_h=O(h\delta m)$, and likewise for $B$. Divide by $2h$ and double to the last power of two at most $N$. The final quotients are $O(\delta m)$. This proves
$$
                  |A_1|+|B_1|=O(\delta\log(2/\delta)\,m).
$$
Since $B_1=K(A,B)+O(\delta m)$ by the signed calculation, we have $|K(A,B)|\ll e m$.


### The tolerance logarithm in the grid calculation

The three grid inequalities alone do require this logarithm. For $0<\delta<1/4$ let $N=\lfloor1/\delta\rfloor$ and use on the whole nonnegative quadrant
$$
       f(r,s)=\max(0,\log(N/(1+r+s))),\qquad
       a=1+\tfrac14\delta s f,\qquad b=1-\tfrac14\delta r f.
$$
Both masses are in $[3/4,5/4]$, by $t\log(1/t)\le1$ for $0<t\le1$. Under a horizontal step $a$ changes by at most $\delta/4$, since $|\partial_r f|\le1/(1+r+s)$ on the nonconstant piece. The same holds for $b$ vertically. On a diagonal step $s-r$ is fixed so the sum changes by at most $\delta/2$. Thus the three relative bounds hold with factors $e^{\pm\delta}$, whereas $a(0,1)-a(0,0)=(\delta/4)\log(N/2)$. These numbers illustrate only the grid inequalities. Extending them to probabilities on all circuits would require additional identities.

## From two occurrences to two layers

We prove an exact finite linear identity expressing $K(i,j)$ as a combination of $K(A,B)$ for such returning groups in fixed continuations. Work first with signed exact equations on a formal matrix pair at the given history.

Apply the [fixed scalar column with duplicates](2026-12-26-three-sharp.md#getting-scalar-copies-from-two-noncommuting-rotations) to each occurrence. By additivity it suffices to treat the value of $K$ on one output from each. Denote the two outputs by $x,y$. Each now has a disjoint twin on its own side.

Produce any one marked occurrence $u$ from $x$ on the first side, and any $v$ from $y$ on the other. Then $K(u,v)$ depends only on these labels, giving a function $F(u,v)$. To verify this, produce the same labels by any other two circuits on the twins. The two values of $K$ agree by reading them in the common continuation. Disjoint operations preserve each value. With the first argument fixed, two equal second labels give equal changes since they agree both before and after splitting the first. For equality in the first argument use skew symmetry. This argument works even when the marked labels themselves coincide, because the four occurrences are disjoint. The function $F$ is additive through gates in each argument.

For all sufficiently long indexed words $h,t$ in the two-level scalar column, form two copies of each distinct member of the orbits $\Gamma(hx)$ and $\Gamma(ty)$ on their respective sides, with $\Gamma=\langle S,R\rangle$. This is possible by the [simultaneous construction](2026-12-26-three-sharp.md#one-functional-equation-on-an-entire-lattice). Keep all other outputs passive. Use these two groups as $A_h,B_t$. Each group returns under the layer of gates
$$
                       G(S^{-1}w,R^{-1}w)=(w,w,0)
$$
over its orbit. Additivity of $F$ gives the finite harmonic identity separately on each orbit, so $F$ is constant on their product by propagation of a maximum. Thus at a common sufficient depth, with multiplicities,
$$
                K(x,y)=\sum_{h,t} F(hx,ty)
                       =\sum_{h,t}\frac{K(A_h,B_t)}{|A_h||B_t|}.
$$
The first equality uses full scalar splitting. The second can use a different continuation for every summand. The orbit sizes and matchings are those on formal labels. On evaluation extra coincidences are harmless, and formal slots evaluating to zero are retained by padding.

This proves the fixed linear identity. When the readings pass the noisy tests, specialize the identity on the two original occurrences, with residual $O_d(\delta(p(i)+p(j)))$. The total of every fixed pair of groups used is $O_d(p(i)+p(j))$ by the fixed-depth bound. The grid estimate therefore gives
$$
                       |K(i,j)|\ll_d e(p(i)+p(j)).
$$
Applying the finite linear version of the general gate change formula with the two inputs and one spectator active proves the first assertion of the theorem.

## The arithmetic return with memory

Here are details connecting the estimate to the rest of the theorem. At a history with two disjoint identical copies of a bounded active tuple, the [probe comparison with memory](relative.md#when-the-apparatus-remembers-the-circuit) works with fixed-circuit errors $O_d(e m)$ for the indicated fixed probes. Indeed all active totals at fixed depth are $O(m)$, where $m$ is the total of one copy, and each individual spectator error inside the two copies and their descendants is $O_d(e m)$. Run the alternate probe circuit on the twin as there. Equalities of the marked outputs in one list compare the two original readings to this accuracy. Thus the signed finite reconstruction, positivity by compactness and contraction using an exponent-6 copy all go through. In the contraction the active mass after one step is at most $(1+O_d(e))m/3$. Repeat the step on both copies, postponing the second copy's operations until after the next probes when comparing readings.

Apply [the first repeated remainder argument](relative-aggregate.md#a-comparison-at-the-first-repeated-remainder) to a pair with a twin, running each bounded step on both copies. When the third reference occurrence is retained, keep a twin triple as well. The strict margins in (6) there only need fixed small errors on the active total. At the return the two labels still coincide in one history. This gives the coarse bound $p(y)\le 9p(x)$ for such pairs. Hence the joint active error is $O_d(e p(x))$ throughout the subsequent matrix digit argument. The [geometric transport sum](relative.md#transport-down-the-expansion) gives (1) on the pair with a twin.

For arbitrary occurrences split both by the fixed duplicate column. On every scaled pair the estimate just proved applies with the same size ratio. The sums over each side differ from the two initial readings by $O_d(e(p(x)+p(y)))$, using the first assertion on this fixed experiment. Summing (1) over the scaled pairs and absorbing the error involving $p(y)$ proves (1) as stated, also when $p(x)=0$.

Finally the [moving comparison for many entries](relative-aggregate.md#many-entries-from-one-moving-comparison) uses only the additive spectator estimate, (1), a uniform coarse comparison, and the relative first-daughter estimate for one input. The last estimate follows by applying (1) among the three daughters, whose nonzero squared size ratios are fixed, then using the relative operated total. Thus that proof gives the last assertion with $e$ replacing its tolerance. $\square$

The grid argument gives one logarithm in the tolerance. The [matched generations proof](matched-generations.md#matched-generations) uses additional arithmetic comparisons to remove it, and [merging bins from below](matched-generations.md#a-single-logarithm-for-the-whole-distribution) removes the extra logarithm in list length. Thus this argument is an independent estimate via two returning layers. The remaining problem asks what one operated total alone forces without a parallel split.
