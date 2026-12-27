# Two obstructions to recovering a probability law from copies

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research note with OpenAI Codex assistance in proof and exposition

[Pair transfer](active-pairings.md#a-transfer-condition-on-pairs) · [Disjoint trials](disjoint-pair-trials.md#switching-to-unused-copies-at-every-gate) · [Checks](check_copy_obstructions.py)

Use $\theta^3=\theta^2+1$, $\theta>1$, $\mathcal O=\mathbf Z[\theta]$, $a=\theta^3$, $b=-\theta^2$, $c=\theta^4$, $D=a-b$ and the scalar gate
$$
                G(x,y)=(ax-by,bx-ay,c(x+y)).
$$
Write $Q(x)=|\tau x|^2$ at a nonreal embedding. This gate preserves the sum of $Q$. Use the [circuit conventions](causal-histories.md#experiment-and-result) and the total of one gate only. The results concern two possible routes to the unrestricted theorem. The first uses a restricted menu of gates. The second allows every gate and studies one specific inference from the observed totals.

## A failure of equal-row reconstruction

Start with $m\ge2$ copies each of $1,-1$. For **every cube of disjoint gates on these original wires**, including both unary slots and every ordered mixed choice, there is one strictly positive assignment satisfying the tests on all such cubes but having no skew lift. This holds for every $m$. One may even include all histories of any bounded depth formed from the following operations, with the size of the perturbation depending on the depth.

* Use every unary split, and mix any two equal nonzero labels.
* Mix labels having opposite real signs and the same absolute field norm. In particular this includes every nontrivial mixed gate with a zero output, whose input ratio must be $-1,-\theta$ or $-\theta^{-1}$.

Here the depth is the maximum number of gates along a causal chain. The assignment is common to all experiments through the chosen depth.

To see this let $\sigma$ denote the real embedding and set
$$
        w(x)=\operatorname{sgn}(\sigma x)\,|N_{K/\mathbf Q}(x)|^{1/3},
                 \qquad K=\mathbf Q(\theta).
$$
Use $w(0)=0$. A unary gate preserves its operated sum because $w(\theta x)=w(x)$ and both unary columns have two positive signs and one negative sign. For equal inputs we have
$$
                   G(x,x)=(Dx,-Dx,2cx),\qquad w(2cx)=2w(x).
$$
Thus $w$ conserves that total too. At the first gate of the second kind the two input values sum to zero. Put $f=w$ on each wire while no gate of the second kind has occurred, and $f=0$ on all wires as soon as one has occurred. This signed law has total zero. The erasure preserves the single operated sum, respects interchange and never separates two equal labels. Its definition makes sense even at unbounded depth.

Let $q=Q/(2m)$. At any fixed depth only finitely many nonzero labels can occur, so $p=q+\delta f$ is strictly positive for all sufficiently small $\delta>0$. At depth one one can take $\delta=\theta^{-4}/(4m)$. Indeed $Q(D)=1-2\theta^{-4}>1/2$, $|w(D)|=\sqrt[3]3<2$, and $Q(2c)=4\theta^{-4}$. The other nonzero labels before any erasure are signed powers $\theta^j$ with $0\le j\le4$.

Suppose a skew matrix $B$ at each history has row sums $p-q$, identical rows at identical labels and transfer in either argument whenever the other occurrence is untouched. At the root operate on $1,-1$, giving $1,1,0$. Test transfer against an extra $1$. On the new list, equal rows and skew symmetry give zero for both pairings against it. Hence even at the old list
$$
                       B(-1,1)=0.
$$
The root matrix vanishes by equality and skew symmetry, contrary to its row sums. Already one disjoint layer, including all collisions and the two slot orders, therefore fails to justify equal rows when extending a pairing.

### The first additional slope

The signed example cannot be used as it stands for the full problem. From a split of one $1$ in the second slot keep $\theta^2$, along with another $1$. If both orders on $1,\theta^2$ preserved the operated $w$-sum, their output sums would add to $4$. The first two outputs cancel between the two orders by oddness. The third is $c(1+\theta^2)=c\theta^3$ in both orders, giving only $2$. Erasing at either new gate would also violate its operated total. Moreover along repeated unary splits from $-1$ following the third output, $w$ stays at $-1$ while $q$ tends to zero. Neither the signed example at infinite depth nor the positive examples on finite tests decide the unrestricted law.

## A uniform contraction even with unlimited extra copies

Suppose the nonzero inputs of a first gate are given. At every subsequent step one may use **any** nonzero labels among the outputs of the immediately preceding gate, with unlimited extra copies and free zero padding. In particular one can take two copies even of a label produced only once. Ignore gates on two zeros. Write $M_n$ for the largest $Q$ of an output of gate $n$, and $E$ for the sum of $Q$ on the first inputs.

**Theorem.** There are constants $C<\infty$, $0<\rho<1$ depending only on this gate with
$$
                              M_n\le C\rho^n E .
$$
In particular the directed graph on actual ordered input pairs, where the next inputs are chosen by this rule, is acyclic. The scale of a pair is part of the vertex.

First consider transitions that retain two different output positions and take no extra copy. Every two successive retentions contract the total squared norm by a uniform factor $\kappa<1$. Indeed equality requires discarding a zero at both steps. At the first step only the three mixed ratios listed above can give a zero. At $-1$ the other two labels are equal. At $-\theta$ and $-\theta^{-1}$ the two remaining labels, divided by the first input, have absolute field norms three and one in some order. Consequently at the next step their ratio is neither $-1$ nor either of $-\theta,-\theta^{-1}$. This reasoning also holds for arbitrary complex inputs at $\tau$, since the first cancellation already fixes their ratio. Compactness of the complex unit sphere and finiteness of the choices prove the uniform strict bound.

Call a step starting from one label $u$ with zero padding or from $(u,u)$ a restart. Break a sequence at each restart. For a segment of length $\ell$ beginning with a restart, including that step, the preceding estimate gives
$$
                          M_{\rm end}\le
                2\kappa^{\lfloor(\ell-1)/2\rfloor} Q(u).          \tag{1}
$$
We need strict loss also for every short segment. In the unary case the first step has maximum fraction $\theta^{-2}<1$. At the first retention a nonzero output is dropped, so the remaining total is strictly smaller than $Q(u)$ thereafter.

For a duplicate restart divide all labels by $u$. Begin at $(1,1)$ and retain two positions in either order. Discard a branch of this enumeration once its retained total is strictly less than one. The remaining steps on such a branch, until the next restart, can never have an output as large as one. Here is the [exact computation](check_copy_obstructions.py) before discarding. Repeated pairs in the next row are counted just once.

| Step | Ordered pairs entering | Ordered pairs retained with total at least one, after removing repetitions |
|---|---:|---:|
| 1 | 1 | 6 |
| 2 | 6 | 10 |
| 3 | 10 | 12 |
| 4 | 12 | 4 |
| 5 | 4 | 0 |

Every single output tested has $Q<87/100$. The calculation uses the power basis for the operations and the exact identity $Q(z)=N(z)/\sigma z$ for nonzero $z$, or its quadratic polynomial continuation at zero. Thus every segment starting with a duplicate also has $M_{\rm end}<Q(u)$.

For each fixed $\ell$ there are finitely many normalized segments of that length. Their maximum fraction has $\ell$-th root strictly less than one. By (1) the limsup of these roots is at most $\sqrt\kappa$. Take $\rho<1$ bounding all of them, increasing it to at least $\sqrt\kappa$ if needed. At every new restart the value $Q(u)$ is bounded by the previous maximum. Multiplying the bounds gives the claimed result, since the initial segment before any restart has the same two-step estimate with $E$ in place of $2Q(u)$. A directed cycle could be repeated forever, contradicting the estimate. $\square$

### What the contraction excludes

Suppose $p-\alpha q$ is nonnegative on every future history. Knowing that it vanishes on both inputs forces it to vanish on every output, and on every simultaneous copy of an output. On a disjoint cube, consider the procedure starting from any such known zeros at the empty corner. Advance one switch at a time by this inference. At each new corner take the union of the output labels certified in all ways of reaching that corner. Simultaneous equality on disjoint copies is allowed at every stage.

For every nonempty corner reached this way there is only one possible order of the gates, even with this union rule. Induct on the number of switches used. Before the last step the induction hypothesis makes the available certified labels outputs of a single last gate, so any proposed ordering is a directed path through all the gates in that corner. Two different orders would place two gates in opposite relative orders and hence yield a directed cycle. Two gates with the very same input pair cannot both occur in a path, also by acyclicity.

In particular this forward inference cannot use different permutations of the same disjoint tests to accumulate an arbitrarily large set of distinct minimal-ratio labels at one corner. It still permits every prescribed individual slope at a suitably small scale in the [disjoint pair trials](disjoint-pair-trials.md#every-pair-of-scalar-labels-can-be-tested-independently-at-the-limiting-deficit). The argument does not apply to backward use of the equations, to the normalization identity or to linear combinations of tests with cancellations.
