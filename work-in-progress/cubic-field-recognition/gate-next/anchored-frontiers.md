# Finite scalar preparations that retain a probability deficit

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Standard gate](mixed-erasures.md) · [Scalar shear identities](active-pairings.md#exact-scalar-shears-using-only-the-latest-two-outputs) · [Matrix checks](check_active_pairings.py) · [Preparations and restricted law](check_anchored_frontiers.py)

## Arbitrary companion labels at a common scale

Take the scalar gate, with $\theta>1$, $\theta^3=\theta^2+1$, $\mathcal O=\mathbb Z[\theta]$, $a=\theta^3$, $b=-\theta^2$, $c=\theta^4$,
$$
                  G(u,v)=(au-bv,bu-av,c(u+v)).
$$
On every history use probability, zero padding, equality at simultaneous copies and interchange of disjoint operations. Assume only the single operated total. Write $q$ for Born probabilities and $r=p/q$ at nonzero labels.

**Theorem.** Suppose at some history a wire has $r<\gamma$ for $0<\gamma<1$. For every finite list $t_1,\ldots,t_m\in\mathcal O$ there is a continuation with wires
$$
                          x,\quad t_1x,\quad\ldots,\quad t_mx,        \tag{1}
$$
with $x\ne0$ and $r(x)<\gamma$. All these wires can be descendants of the single selected wire. Repetitions in the list are allowed, including arbitrarily many copies of $1$. The whole family may be one of arbitrarily many disjoint such families prepared in sequence, retaining the bound on the newest marked wire. There is no claim that earlier readings persist.

One may also attach any fixed finite test to (1) that first operates on the marked wire alone and then at each step uses only wires from the immediately preceding step, together with free zeros. All nonzero wires set aside by that test can be required to have readings $r<\gamma$ at the respective times they are set aside. In particular the claim includes all three nonzero children at the first split on the marked wire. The other wires in (1) need not be touched.

### Preparing the list in reverse order

For each $t\in\mathcal O$ the [eight-step matrices and their translations](active-pairings.md#exact-scalar-shears-using-only-the-latest-two-outputs) give a fixed sequence taking a wire $u$ to two outputs
$$
                              \lambda u,\qquad \lambda t u
$$
up to the free reordering of wires, where $\lambda$ is a nonnegative power of $\theta$ depending just on the sequence. The initial pair uses $(u,0)$ or two children of the first-slot split of $u$. Each next operation takes only the latest outputs. One may always use at least one operation by inserting a translation and its inverse.

Determine the sequences in order $i=m,m-1,\ldots,1$. Once the later scales $\lambda_{i+1},\ldots,\lambda_m$ are determined, use the sequence for
$$
                        t=t_i\prod_{j>i}\lambda_j .
$$
This is still integral. Now perform them in forward order, retaining the first output for the next sequence and leaving the second untouched. From $u$ the final first output is $x=(\prod_i\lambda_i)u$. Each second output has label $t_i x$ exactly. All unselected outputs can remain on the list. The backward choice avoids any need to enlarge an earlier wire after it was set aside.

### Repeating a trial without a spectator equation

For a sequence of this kind, record nonzero outputs the moment they are set aside, and record the last outputs as well. Their individual probabilities at these possibly different histories sum to the initial probability by the operated tests, and their Born weights sum to its Born weight. Their Born fractions $\pi_j$ relative to the initial wire are fixed, independent of the history and of the nonzero value of $u$, since all labels are fixed scalar multiples of $u$.

Choose one record at random with probabilities $\pi_j$, and continue from its own history and its own wire, dropping any later operations from that trial. This is just a random choice of a forward experiment. Repeat on that wire. The ratios $R_n$ of the chosen records form a nonnegative martingale since
$$
                            \sum_j \pi_j r_j=R_{n-1}.                \tag{2}
$$
In fact for the basic assertion no convergence theorem is necessary. Always select the designated final first output with probability $\rho>0$, stopping at its first selection. The probability of failing $n$ times is $(1-\rho)^n$. At the stopping time truncated to $n$ the expected ratio equals the initial ratio. If every successful trial had ratio at least $\gamma$, nonnegativity on failures would give an initial ratio at least $\gamma(1-(1-\rho)^n)$ for every $n$, a contradiction. The same construction may be applied again to the final marked wire, leaving all earlier companions untouched. Include an extra companion with $t_i=1$ each time to keep a whole disjoint copy of (1) while continuing on the marked wire.

For the attached test, repeat the same random trials without stopping. On an event of positive probability the limiting ratio $R_\infty$ is strictly below $\gamma$, by nonnegative martingale convergence and Fatou's inequality. On almost every such path all the finitely many possible next ratios in (2) converge to that same limit. Indeed if a next ratio differs from $R_{n-1}$ by at least a fixed $\epsilon$ infinitely often, the conditional probability of selecting such a ratio at those trials is at least $\min_j\pi_j>0$. The probability of avoiding selection on $k$ successive opportunities is at most $(1-\min_j\pi_j)^k$. Thus such discrepancies contradict convergence, taking a countable sequence of $\epsilon$ tending to zero. Include the attached test at the end of the repeated program. At a sufficiently late trial all records, including those in the test, have ratio below $\gamma$, and the marked wire just before the test has the weighted mean of its own records. This proves the theorem. $\square$

## Two ways to use an anchored set

The following reductions apply in any dimension. They describe what needs to be established at a finite preparation in order to recover older readings.

### Backward induction from an exact common density

Fix a finite set $L$ of nonzero labels represented by wires which remain unused. Give every wire outside $L$ a finite tree of unary splits with leaves in $L$. Stop a branch as soon as its label is in $L$. Consider every partial execution of these trees, including arbitrary interleavings. Suppose that at each resulting list the readings on $L$ have a common ratio to Born, allowed to depend on the history.

Then every reading at every one of these lists is Born. Induct on the number of tree nodes still to be split. With none remaining this follows by normalization. At any earlier stage split one of the wires outside $L$ next. The induction hypothesis and its operated total give the Born reading at that wire. This works for each wire outside $L$ separately. Normalization then determines the common ratio on $L$.

For example, the tree hypothesis holds when $L$ contains all signed multiples in four consecutive powers of $\theta$ of each required scalar representative and all corresponding wires outside $L$ are at lower exponents. Take first passage to those four levels. In dimension $d$ include the rotations as well.

### A derivative identity from normalization

At a fixed history take distinct disjoint reserved gates in families of types $g$, here specifying the actual input and output labels. All nonzero labels in these gates lie in a fixed finite set $L$. Let $a_g,b_g$ be their input and output count vectors on $L$. Retain an unused representative of every label in $L$. Let $D_g$ advance by one gate in its family in a fixed order. Use only counts within the available ranges. At the history of counts $n=(n_g)$ write $v(n)$ for the vector of the current readings of the representatives. Simultaneous equality gives
$$
                  a_g\cdot v(n)=b_g\cdot v(n+e_g).
$$

Let $P$ be a polynomial with $P(1,\ldots,1)=0$. Suppose that $P(D)v=0$, also after each of the additional continuations needed below. Assume each remaining wire outside $L$ can be expanded into readings at labels of $L$ by following finite unary paths on that wire. Then
$$
             \sum_g (b_g-a_g)\cdot
                     D_g(\partial_g P)(D)v=0.                       \tag{3}
$$
All shifts in (3) already occur in $P$.

Indeed, on the count grid write the total as
$$
       \left(N+\sum_g n_g(b_g-a_g)\right)\cdot v(n)+
                 \sum_{i\ \mathrm{outside}\ L}p_i(n)=1,
$$
where $N$ is the starting count vector on $L$. The extra continuations consist of the individual paths to the leaves of the stipulated expansions, with reserved gates untouched. By interchange and the operated totals each $p_i(n)$ is a sum of readings of those leaves at their respective histories, each equal to the reading of a representative there. Hence $P(D)p_i=0$. Apply $P(D)$ to the displayed total and commute it past multiplication by $n_g$ to obtain (3). This derivation also works if the outside readings admit any fixed finite linear expansions into representative readings on disjoint continuations.

These are conditional uses of (1). A common scale for arbitrarily many copies does not ensure exact equality of the ratios at different labels. Earlier unselected outputs from the preparation itself must be included among the outside wires in either reduction.

## An obstruction to comparisons confined to the prepared family

There is a strictly positive non-Born law if one retains **all unary splits** and allows arbitrary mixed gates only within one of the two initial families. In particular the full use of the gate within the family carrying (1), including its mixed operations and every further disjoint unary probe of the other family, does not suffice to anchor its ratios.

Start with the scalar labels $2,1$. Call their descendants $A,B$ respectively. Give all wires in $A$ every internal operation and allow only unary operations in $B$, with no gate between the families. Nonzero labels in $A$ lie in $2\mathcal O$ and those in $B$ are units. Thus simultaneous equality never compares the two families.

For each nontrivial gate $g$ in $A$ let $m_g,n_g$ count its nonzero inputs and outputs. Put
$$
           C_H=\prod_{g\text{ in } A}\frac{m_g}{n_g},\qquad
           L_H=C_H\cdot\#\{\text{nonzero wires in } A\}.
$$
Each nonzero wire in $A$ assigned the value $C_H$ satisfies the single operated totals by definition. Also $0<L_H\le1$. Indeed $n_g\ge m_g$ since no two output rows vanish on a nonzero pair, so the assignment on spectators in $A$ can only decrease. The total starts at one.

Write $Q_A=4/5$, $Q_B=1/5$ for the fixed Born totals of the two families. For any $0<\epsilon<Q_A$ put, on nonzero wires,
$$
              p_H(i)=
              \begin{cases}
                 \epsilon C_H & i\in A,\\
                 (1-\epsilon L_H)q(i)/Q_B & i\in B.
              \end{cases}
$$
These readings are strictly positive and normalized. Gates in $A$ preserve their operated sums by the multiplier calculation. A gate in $B$ leaves $L_H$ unchanged and conserves its own Born sum. Interchange holds since the factors are attached to the individual gates and the two families remain separate. Equality holds within each family, and zeros are assigned zero throughout.

The initial ratio at $2$ is $\epsilon/Q_A<1$. For **this same law** every finite list and test in the first theorem can still be obtained in $A$ for any fixed $\gamma$ between $\epsilon/Q_A$ and one. Yet two simultaneously prepared labels $x,\theta x$ there have equal probabilities and unequal Born weights. This also shows why the expansion hypothesis on outsiders in (3) matters. The other family cannot reach $2\mathcal O$ using its allowed operations. In the full experiment the [latest two outputs](active-pairings.md#divisibility-by-feedback-on-the-latest-two-outputs) in $B$ alone can produce a nonzero multiple of $2$, and gates between the families are also available. The example does not give a law for that experiment.
