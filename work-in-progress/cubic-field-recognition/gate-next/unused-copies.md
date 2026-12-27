# The Born law from gates with an unused copy of their inputs

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Experiment](causal-histories.md#experiment-and-result) · [Harmonic ratios](selected-readings.md#a-deficit-gives-an-exact-source) · [Actual lists](2026-12-26-three-sharp.md#the-gate-and-its-minimum) · [Checks](check_unused_copies.py)

## Which gates need spectator comparisons?

Use $\theta>1$, $\theta^3=\theta^2+1$, $\mathcal O=\mathbf Z[\theta]$, and a nonreal embedding $\tau$. For vectors in $\mathcal O^d$ let $S$ cycle coordinates, $R$ negate the first coordinate, and set
$$
 G(x,y)=(aSx+bRy,\ bSx+aRy,\ c(Sx-Ry)),\qquad
 a=\theta^3,\quad b=-\theta^2,\quad c=\theta^4 .
$$
The apparatus may remember the circuit. Require probabilities, zero padding, equality on simultaneous identical labels, interchange of disjoint gates and conservation of each single operated total. As usual
$$
         q(x)=\frac{\|\tau x\|^2}{\sum_{\rm start}\|\tau z\|^2},
              \qquad f(x)=p(x)-q(x)
$$
uses a fixed nonzero starting list and the [isometry](2026-12-26-three-sharp.md#losslessness). Write $\Gamma=\langle S,R\rangle$. A deficit is $f<0$, and a defect means that some deviation is nonzero.

**Theorem.** Consider the gates for which the entire nonzero input block has a disjoint identical copy present. For a second-slot split $G(0,x)$ also include the case where the other wire carries $-Rx$ instead of $x$. At these gates suppose the reading of a spectator $z$ is preserved whenever another untouched occurrence has label
$$
                    z,\qquad \pm\theta z,\qquad
                    \text{or}\qquad \pm\theta^{-1}z .
$$
Then $p=q$ at every history.

For a gate on two equal nonzero inputs the test asks for two further copies. A unary gate needs just one other occurrence. In dimension one $-R=I$. The test depends only on the current labels and the gate. Every child of a unary split has such a neighbor among its siblings whenever the three children stay together. A counterexample with one total alone must change a spectator with a neighbor at one of these gates.

Call a gate meeting the stated label condition protected. During preparations all the witnesses to protection will be supplied on the wires of that preparation. Two such preparations on disjoint wires can be compared in either order. Every output left with a neighbor on its own side has the same reading with or without the other preparation, by interchange and spectator protection.

## Creating arbitrarily many equal copies

Write $T$ for a second-slot split. Its children, in increasing order of exponent $j=2,3,4$, have the form
$$
                 \theta^j P_j x,\qquad (P_2,P_3,P_4)=(-R,R,-R).
$$
A group of $b\ge3$ copies of $x$ can provide $3(b-2)$ copies of $\theta^6x$ by protected gates alone. Split $b-1$ of the copies by $T$, then $b-2$ of each child label by $T$. At each step there is an unused copy of the input. The exponent-six outputs all agree since $P_2P_4=P_3^2=P_4P_2=I$.

Already three copies suffice to increase the supply. In their two-level construction, the outputs from the second level at exponents $5,6,7$ are respectively two copies of $-\theta^5x$, three of $\theta^6x$ and two of $-\theta^7x$. Split all but one in each group. Exponent nine receives four copies of $\theta^9 R x$. From any $b\ge4$, iteration of $b\mapsto3(b-2)$ now gives arbitrarily large groups. The original untouched copy can stay unused throughout.

**Lemma 1.** From a deficit on $y$ one can use only unary gates on its descendants to reach a defective history with any prescribed number of equal copies of a label $\theta^k P y$, $P\in\Gamma$. The initial part of the construction needs only the single operated test.

Follow a path of $T$ splits, choosing a child of exponent $j$ with the Born fraction $\theta^{-j}$. The ratio $p/q$ on the chosen wire is a nonnegative martingale by the operated test. Try two splits at a time until the selected exponents are $2,2$. The success probability at each trial is $\theta^{-4}$. Some finite success ends with a deficit. Indeed if every success had ratio at least one, the expectation at the first success truncated to $n$ trials would be at least $1-(1-\theta^{-4})^n$, contradicting the initial ratio for large $n$.

At success the chosen wire is $x=\theta^4 z$, with $z$ the label at the start of that trial. A sibling from the first split carries $v=-Rx$. Split $v$ by $T$, leaving $x$ protected as a spectator with its own siblings from the second split. Now split $x$ by $T$, with no spectator claim. Some child of $x$ has a deficit. Each child of $v$ has a companion among the children of $x$ under the map $-R$, which commutes with every $P_j$. Split all three children of $v$ by $T$ with those companions left untouched. The deficit persists, and the three exponent-six grandchildren of $v$ agree exactly. Amplify those three copies as above, still leaving the deficit and both its siblings alone. $\square$

Thus the resulting deficit belongs to an intact triple of unary siblings disjoint from the new group.

## Readings determined by a collection of groups

For fixed $d$ we give a finite number $m$ that works for every collection of labels. Suppose there are disjoint groups of $m$ copies of each of $u_1,\ldots,u_s$, with $s\ge1$ and every $u_j$ nonzero. Put
$$
                 M=\sum_{j=1}^s\ \sum_{P\in\Gamma}\mathcal O P u_j .
$$
This is a submodule of $\mathcal O^d$, stable under all the gates and inverse unary multipliers.

**Lemma 2.** At this history there is one number $t\ge0$ such that all the $u_j$ have ratio $p/q=t$. For every $z\in M\setminus\{0\}$ the same is true on any additional occurrence of $\theta^k Pz$ with $k\ge h(z)$, $P\in\Gamma$, that has a neighbor also outside the groups. The bounds $h(z)$ depend only on the chosen labels and the dimension. These conclusions apply afresh at every history keeping the groups, with possibly different $t$.

### Two independent preparations

Use four copies of every $u_j$ for one preparation and four more for another. Within either set, for any finite list $z_i\in M\setminus\{0\}$, repetitions allowed, we can supply the labels $\theta^k z_i$ simultaneously for all sufficiently large $k$ by protected operations.

First consider rotations of a single $u_j$. Take $h_0$ so that for every $e\ge h_0$ and $P\in\Gamma$ there is a unary path giving $\theta^e P u_j$. This is the [unary reachability calculation](vector-extreme.md#a-product-of-disjoint-differences). Let $b_0=4$, $b_{l+1}=3(b_l-2)$. At exponent $6l$ we can have $b_l$ copies of $u_j$ times that power. To reach $e$, take $l=\lfloor(e-h_0)/6\rfloor$. The remaining path has length at most $(h_0+5)/2$. With two more copies than its length it can be performed by protected steps, splitting all but one of the available copies at each stage and taking the indicated children, retaining at least two at the end. Thus two copies of a single target always work at
$$
             e\ge h=h_0+6l_0,\qquad b_{l_0}\ge2+(h_0+5)/2 .
$$
For any finite number of targets with fixed exponent offsets, use a common initial amplification ending before the least required exponent by between $h_0$ and $h_0+5$. The remaining path lengths are bounded and the number of available copies tends to infinity.

Every $z_i$ is a sum of finitely many signed rotations and unit powers of the $u_j$ by the power basis of $\mathcal O$. To make $w+w'$ use the third output on $S^{-1}c^{-1}w,-R^{-1}c^{-1}w'$. Recursing through a fixed addition tree requires only finitely many of the preceding targets with fixed offsets. Make separate copies of the subtrees for witnesses to protection at each gate. Zero arguments are free. This proves the supply assertion.

Let $F(X)$ be the reading at a label $X$ obtainable with a neighbor in each of the two preparations. Any two ways of obtaining it on the first set of wires are compared with a fixed way on the second set. Equal labels agree in the joint experiment, and running the disjoint operations last preserves the other reading. Thus $F$ is well-defined. An occurrence already present outside the two sets at the same label and with a neighbor outside the sets has reading $F(X)$ by the same argument. At every fixed finite collection of gates on $M$, after multiplying all labels by $\theta^k$ for large enough $k$, $F$ satisfies their operated identities. On one set supply the inputs with duplicate witnesses, and in advance supply one extra copy of every nonzero output label. Each input before the gate and each output afterwards thus has a neighbor for comparison with the other set. Put $F(0)=0$.

### Passing to all labels in the module

For each $z\ne0$ in $M$, the values $F(\theta^kPz)/q(\theta^kPz)$ for all large $k$ and all $P\in\Gamma$ are nonnegative and harmonic under both unary splits, with probabilities $\theta^{-j}$. They are constant. Here is the argument to include the boundedness issue. Choose the slots fairly. From any sufficiently distant earlier level, each prescribed state at first passage to a strip of four consecutive levels has probability bounded below by a fixed positive number. First stop a fixed large distance before the strip. From any of the four possible offsets and any rotation, reach the prescribed state's exponent-four predecessor by unary reachability and take the final step. All strict prefixes stay below the strip. The finite choices give the bound.

Consequently one fixed earlier value bounds all sufficiently high values by a fixed multiple of itself. For successive strips spaced by the same large distance the oscillation on an earlier strip is bounded by a factor strictly below one times that on the next, by the common positive part of their hitting distributions. Iterating and then backing up the averages proves constancy.

Define $F_0(z)=\theta^k F(\theta^k z)$ for sufficiently large $k$, and $F_0(0)=0$. This is independent of $k$. It satisfies all the single gate equations on $M$ by scaling. Hence $F_0(z)=t q(z)$ throughout $M$. Indeed for any two nonzero labels in $M$ with positive sum of $F_0$, normalize by that sum and use $F_0$ on all their descendants. This is an actual-list law preserving individual spectators, so the [actual-list theorem](2026-12-26-three-sharp.md#the-gate-and-its-minimum) identifies their ratio. If $F_0$ vanishes everywhere take $t=0$.

For $z=u_j$ the harmonic argument can start at $h$. Each preparation supplies two copies of each individual target at all exponents $\ge h$. A unary split of one copy has a witness. Its children are neighbors and their labels are available with neighbors on the other set. Thus $F(\theta^k P u_j)=t q(\theta^k P u_j)$ for every $k\ge h$.

Finally let $n=\lceil h/2\rceil$ and take $m=8+2n+2$. The $2n+2$ extra copies of each $u_j$ allow a protected expansion to unary depth $n$. At each node split all but two copies and carry the child groups on separately. Every leaf is at exponent at least $h$, so its reading is known by comparison with the two disjoint preparations. The two copies retained at each node protect each other throughout the later steps. From the first creation of a child label until its second copy is made, it has its original siblings, since all splits of a given parent group are completed before starting on its children. Thus every child reading agrees at creation with its retained value. Backing up the operated sums therefore gives $p(u_j)=t q(u_j)$. This proves Lemma 2. $\square$

## A maximal module and the cost of every outside label

Suppose there is a defect. By normalization there is a deficit. By Lemma 1, among all defective histories there is at least one with a group of $m$ equal copies. Choose a module $M$ maximal by inclusion among all the modules in Lemma 2 from all such histories and all nonempty choices of groups leaving an intact triple of unary siblings with a deficit outside the groups. Lemma 1 provides this extra condition. This is possible since $\mathcal O^d$ is a finitely generated abelian group. Fix a defective history and groups realizing $M$.

Whenever groups of $m$ copies generating $M$ are present, **every label outside $M$ has nonnegative deviation**. Indeed if there were an outside deficit, apply Lemma 1 to it. The old groups remain present. The new group generates the same module as its initial label under $\Gamma$ and $\mathcal O$, since the unary coefficients are units. The resulting defective history also has the required triple on the new descendants and therefore realizes a strictly larger module. This argument does not require the old readings to survive.

Arrange one extra occurrence $a_*$ of a generating label outside the chosen groups. Use four copies of $u_1$ in the protected amplification to produce at least $m+1$ copies of $\theta^{6l}u_1$ for some $l$. Replace the first group by $m$ of these and take another as $a_*$. The module is unchanged. The designated deficit persists, since its entire sibling triple is outside the groups and stays untouched. Treat the unused old copies and all the additional outputs as ordinary wires.

Keep these groups and $a_*$ unused. At any continuation on the other wires, Lemma 2 gives a common ratio $t$ on the groups and $a_*$. For each outside wire $z\notin M$ we also have
$$
                 f(z)\ge0,\qquad f(z)\ge(1-t)q(a_*).              \tag{1}
$$
Indeed operate on $z,a_*$ as a separate test. All three outputs are outside $M$ because the coefficient acting on $z$ in each row is a unit times a rotation. The groups remain available. Thus the sum of the output deviations is nonnegative by maximality, which gives the second inequality by the single operated test.

### Recovering the earlier readings

For each remaining nonzero wire in $M$ choose a full unary tree of fixed positive depth large enough that every leaf is among the high labels of Lemma 2 for that original wire. At any partial execution of these trees, every finished leaf is present with its siblings, so has the same $t$ as the groups and the spare. The remaining unexpanded nodes will be called unfinished. Permit arbitrary interleaved unary splits on outside wires. Their children stay outside since $M$ is stable under inverse unary multipliers.

Induct on the number of tree nodes remaining to be split, uniformly over all these histories and all outside counts. At the given stage, every unfinished wire reads Born. This assertion is empty at the base. Otherwise split any particular unfinished wire next and apply the induction hypothesis and the operated total. Hence only the groups, spare, finished leaves and outside wires can have nonzero deviations.

Let $Q_*>0$ be the sum of $q$ on the groups, spare and finished leaves, and let $N$ count the outside wires. By normalization and (1),
$$
                 (1-t)Q_*=\sum_{z\ \mathrm{outside}} f(z)
                   \ \ge\ N(1-t)q(a_*),\qquad t\le1.
$$
When $N>1/q(a_*)$, necessarily $t=1$ and every outside deviation vanishes. For smaller $N$ descend on $N$ at the same tree stage. If $N>0$, split any outside wire to increase $N$ by two. The larger-count conclusion and the operated identity give zero deviation on that wire. Thus every outside deviation vanishes, and normalization gives $t=1$ also for $N=0$.

This proves the induction. At the original stage all readings must therefore have been Born, contradicting the retained defect. $\square$

## The remaining comparison

The argument uses the operated test alone on every split of the outside wires and on every gate used in (1). The passage from many high copies to the original history thus does not require spectator protection on those operations. The extra comparison enters earlier, when making equal copies while keeping one deficit and when identifying the readings of two independent preparations. The unrestricted one-total problem still requires a replacement for those uses.
