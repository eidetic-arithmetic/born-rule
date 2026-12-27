# The Born law from spectator comparisons at selected readings

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Experiment](causal-histories.md#experiment-and-result) · [Arithmetic insertion](mixed-erasures.md#the-two-arithmetic-gates) · [Unary paths](vector-extreme.md#a-product-of-disjoint-differences) · [Checks](check_selected_readings.py)

## Which comparisons suffice?

Let $\theta>1$ satisfy $\theta^3=\theta^2+1$, let $\mathcal O=\mathbf Z[\theta]$, let $\tau$ be a nonreal embedding, and write $|x|=\|\tau x\|_2$. Use vectors in $\mathcal O^d$ for any $d\ge1$. The gate is
$$
 G(x,y)=(aSx+bRy,bSx+aRy,c(Sx-Ry)),\qquad
 a=\theta^3,\quad b=-\theta^2,\quad c=\theta^4,
$$
where $S$ cycles coordinates and $R$ negates the first. Start at any list containing a nonzero vector. Require probability, zero padding, equality at simultaneous identical labels, interchange of disjoint steps and preservation of the **single** operated total. The apparatus may remember the entire circuit. Put
$$
 q(x)=|x|^2/\sum_{\rm start}|z|^2,\qquad
 f(x)=p(x)-q(x),\qquad r(x)=f(x)/q(x)\quad(x\ne0).
$$
The total squared norm is [invariant](2026-12-26-three-sharp.md#losslessness). We call $r$ the deviation ratio. An input with $r<0$ has a deficit, one with $r>0$ an excess.

**Theorem.** It suffices that a gate preserve the individual spectator readings in the following cases.

1. A unary split at a wire with nonzero deviation, in either slot.
2. A mixed gate with the same **nonzero** deviation ratio at both inputs.
3. A mixed gate with a deficit at one input and zero deviation at the other.

Then every reading at every history equals $q$. In particular the conclusion holds if spectator changes are confined to gates whose operated total agrees with Born. It also holds if, at every step, the new spectator deviations are proportional to their old values with an arbitrary factor depending on that step and its history. Indeed, whenever the operated deviation is nonzero the sum of the spectator deviations is nonzero and unchanged, so the factor has to be one.

The three cases allow unrestricted changes at a unary split of a Born wire. They allow unrestricted changes at a mixed gate on opposite deviations or on unequal nonzero ratios of the same sign. The theorem requires an additional comparison beyond the operated total. A counterexample with just one total would require a spectator change in at least one of the displayed cases.

## Experiments on separate wires

Use only the three kinds of gates above in the proof. Call a finite experiment allowed when each step falls under one of the cases at its own history. We may work on a sublist of the current list, using gates only on its wires and their descendants, with zeros as needed. Its total need not be one.

**Disjoint preparations.** Suppose two allowed experiments have disjoint starting wires. Their interleavings are allowed. Readings on the wires of each experiment after every prefix agree with those obtained by running its own part of that prefix alone. Indeed, at the common start both first gates are allowed. Each protects every input of the other, keeping it allowed. Interchange gives a common history after both. Doing either gate last shows that the readings of the other experiment have been preserved. The same argument on every square proves the claim by induction on the two prefix lengths. It applies also to any finite number of separately allowed experiments by grouping them.

Write $\Gamma=\langle S,R\rangle$, including all coordinate sign changes. A unary child of $x$ is $\theta^j P x$ for $j=2,3,4$ with $P$ a signed rotation in $\Gamma$. Its Born fraction is $\theta^{-j}$. There exists $h$ depending only on $d$ such that every $\theta^k P x$, $k\ge h$, $P\in\Gamma$, is reachable by a unary path if readings are ignored. This is the [unary path calculation](vector-extreme.md#a-product-of-disjoint-differences). In brief, one can first realize any required rotation up to a sign and a bounded exponent. A first-slot word of length $\ell$ with $u$ choices of exponent two and $v$ of exponent four contributes exponent $3\ell+v-u$ and sign $(-1)^u$ along with $S^\ell$. Taking $\ell$ a multiple of $d$ near one third of the remaining exponent permits either parity and every sufficiently large exponent.

Call a wire a **source at ratio $t\ne0$** if every path of unary splits down that wire, selecting one child at each step, has ratio $t$ throughout, including at the wire itself. The splits are then allowed. By disjoint preparations, whole unary trees can be grown from a source with this same ratio on all their leaves. Each leaf is again a source. For a fixed finite list of signed rotations and exponent offsets, one can produce the requested occurrences of
$$
                       \theta^{k+j}P x
$$
from a source $x$ at ratio $t$, all at that ratio, for every sufficiently large common $k$. Branch first into sufficiently many separate sources and then use the unary paths. One can always keep another disjoint source aside.

## A deficit gives an exact source

**Lemma 1.** From a wire $x$ with $r(x)<0$ one can produce a source in its unary orbit, using only allowed unary splits. Its ratio $t$ can be required to satisfy $t<r(x)+\epsilon$ for any $\epsilon>0$.

Follow one path, choosing slots fairly and children with the Born fractions. Stop at the first nonnegative deviation ratio. Keep the ratio fixed thereafter. The process $1+r=p/q$ is a nonnegative martingale by the single operated identities. It converges almost surely, and the limiting expectation is at most its initial value. For any $\eta$ with $0<\eta\le\epsilon$ and $r(x)+\eta<0$, there is positive probability of a path with limiting deviation ratio
$$
                      t<r(x)+\eta<0.
$$
On this event the path never stops.

Almost surely along such a path, for each fixed $L$, **all** continuations of length at most $L$ in the stopped process have ratios tending uniformly to $t$ as their starting point runs out along the path. Indeed if some such continuation differs from the current value by at least $\delta>0$ arbitrarily late, the conditional probability of observing such a discrepancy within the next $L$ choices at each opportunity is bounded below by $(\theta^{-4}/2)^L$. Take successive opportunities at least $L$ steps apart. The probability of avoiding the discrepancy at $n$ consecutive opportunities, when all are reached, is at most $(1-(\theta^{-4}/2)^L)^n$. Convergence precludes infinitely many discrepancies. Use positive rational $\delta$ and integer $L$. Thus all these short continuations eventually use only deficit wires.

Fix such a path. At a sufficiently late split keep the chosen child as the first branch and a different deficit child as the second. From the second one choose another path with the same convergence and continuation properties and a negative limit. Each branch, on its own, can now produce **every** sufficiently high $\theta^k P x$ by an allowed path, with ratios tending uniformly to its limit. Indeed follow the chosen path to the last exponent at most $k-h$. The gap is between $h$ and $h+3$, so a bounded number of further steps suffices for any required rotation. The short continuations are all negative for large $k$.

Use these two disjoint branches to define $F(k,P)$ as the deviation ratio on the given high label. Any allowed path from the first branch giving that label can be compared with the chosen path from the second branch by simultaneous equality and disjoint preparations. The same holds with the branches reversed. In particular the two limits agree and $F(k,P)\to t$ uniformly in $P$. At all sufficiently high labels the ratio is negative, so either split there is allowed. Each child can be compared with the other branch, including if its ratio was initially unknown. Hence $F(k,P)$ is the Born average of the next three values. Iterating, all endpoint exponents tend to infinity, so $F(k,P)=t$ exactly. A path from the first branch to any such high label produces a source. To test its further paths, compare each successive child with the second branch, which was only used in separate comparisons. $\square$

We also use the following consequence on the positive side.

**Lemma 2.** From a wire $y$ with $r(y)>0$, either an allowed unary path reaches a split with a nonpositive child and an excess sibling, or $y$ is a positive source.

If the first case never occurs, every unary path has only positive ratios, since the children of a positive parent cannot all be nonpositive. Every unary tree is then allowed and all its disjoint splits protect spectators. The [unary harmonic argument](mixed-erasures.md#ratios-under-unary-splits) shows the ratio is constant. For detail, use separate children of the first split as above to compare all sufficiently high paths. The nonnegative function $1+F(k,P)$ there is harmonic. At first passage to a strip of four consecutive high exponents, every state of that strip is hit with probability at least a fixed $\delta>0$ from any sufficiently distant earlier state. To see this, first stop one fixed large distance earlier. From any of the finitely many offsets and rotations, reach the desired predecessor by unary reachability and take a final exponent-four step. All earlier points are strictly before the target strip. Harmonicity from one fixed starting state bounds every high value by its starting value divided by $\delta$. For successive strips spaced by this same fixed distance the oscillation contracts under backward averaging by a factor at most $1-\delta$, by their common atom. Thus the high values are constant. Back up the averages for every path, including both choices of first slot. $\square$

## Inserting arbitrary scalar multiples

**Lemma 3.** Given a source $x$ at ratio $t$, one can produce every prescribed finite collection of labels $\theta^k sP x$, $s\in\mathcal O\setminus\{0\}$, $P\in\Gamma$, at ratio $t$ for all sufficiently large common $k$, by allowed experiments. In particular, any two disjoint sources on coordinate axes have the same ratio.

Induct on the absolute field norm of $s$, treating each requested occurrence with its own initial source. Unit multipliers are signed powers of $\theta$ by the [arithmetic calculation](mixed-erasures.md#the-two-arithmetic-gates). For a nonunit $s$ that calculation supplies a scalar $v$ such that
$$
                 s+bv,\qquad s-av,\qquad s-(a-b)v,\qquad cv
$$
all have strictly smaller absolute norm, with both of the first two nonzero. This is the insertion gate there, undoing any normalization of $s$ by a unit. Put $u=\theta^k P x$. Supply the two inputs with rotated values $(s+bv)u,(s-av)u$ and spare copies of each nonzero one of the last two coefficients times $u$. All four preparations have ratio $t$. Their gate is allowed and gives
$$
                    su,\qquad (s-(a-b)v)u,\qquad cvu .
$$
The latter two outputs agree with the spares, or are zero. Conservation of the operated deviation, and of the corresponding Born mass, forces the first output to have ratio $t$. The spares and all other preparations stay protected. This proves the induction.

Two axis labels with nonzero coordinates $\lambda,\mu$ can both supply the same $\theta^k\lambda\mu e_1$ for $k$ sufficiently large. Use disjoint preparations and equality. $\square$

## The least deviation ratio next to an unused axis

Consider any nonempty current sublist and all allowed experiments on it. Use the original denominator in $q$. Let $\alpha$ be the infimum of $r$ over all its nonzero wires, now and at these continuations. We have $\alpha\ge-1$.

**Lemma 4.** If $\alpha<0$, then for every $\epsilon>0$ a source on a coordinate axis can be reached on the sublist at a negative ratio less than $\alpha+\epsilon$.

Take $\epsilon$ small enough that $\alpha+\epsilon<0$. By Lemma 1 we can reach a source $x$ with ratio $s<\alpha+\eta$ for arbitrarily small $\eta>0$. Choose a coordinate $i$ with $|\tau x_i|^2\ge |x|^2/d$. Let $J_i$ negate just coordinate $i$. Supply two rotated inputs $\theta^k x,\theta^k J_i x$ from this source at ratio $s$. Their mixed gate is allowed and its third output is $2c\theta^k x_i e_i$. Its share of the operated Born mass is at least
$$
                        \rho_d=2\theta^{-4}/d.
$$
The output ratios have weighted mean $s$ and all are at least $\alpha$. Thus the axis output has ratio at most $\alpha+\eta/\rho_d$. Take $\eta<\epsilon\rho_d/2$ and apply Lemma 1 once more. All unary descendants of this output are on coordinate axes. $\square$

Now suppose there is a defect. Normalization supplies a deficit. Apply Lemma 4 on the whole list and split the resulting negative axis source once. Call two of its children $A$ and $B$. These are disjoint axis sources at a common negative ratio $t$. **Keep $A$ unused.** For all allowed continuations on its complement,
$$
                         r(z)\ge t                                 \tag{1}
$$
on every nonzero wire of that complement. Indeed if the infimum on the complement were smaller, Lemma 4 there would give an axis source strictly below $t$. By disjoint preparations $A$ remains a source at $t$ and Lemma 3 gives a contradiction.

For any allowed gate on the complement having all nonzero inputs at $t$, every nonzero output is therefore at $t$ by the operated average. This also makes each such output a source by iteration on unary paths.

## Bringing the excess into the same lattice

Write the nonzero coordinate of $B$ as $\lambda$. On the complement of $A$ we can now produce each fixed finite collection
$$
                       \theta^k z,\qquad z\in\lambda\mathcal O^d
                                                                    \tag{2}
$$
at ratio $t$ for nonzero $z$, for every sufficiently large common $k$. Use Lemma 3 and rotations for the coordinates. To add two terms $u,v$ at an indicated scale, prepare rotated inputs $c^{-1}u,-c^{-1}v$ and take the third output. The factors $c^{-1}$ are units. The two inputs have ratio $t$, so (1) gives $t$ on the sum. Zeros are free and a canceled partial sum may be omitted. A finite addition tree and disjoint preparations suffice. We keep a spare axis source whenever needed by branching $B$ first. Any such spare has the same coordinate ideal since the unary coefficients are units.

Consequently **every** source $z$ on the complement disjoint from a remaining spare of $B$ has ratio $t$. Indeed Lemma 3 on $z$ supplies $\theta^k\lambda z$ at its own ratio. Equation (2) supplies the same label from the spare. These disjoint preparations agree at that label. More generally, if a new source $z$ is obtained, (2) extends to the module
$$
             \lambda\mathcal O^d+\sum_{P\in\Gamma}\mathcal O Pz .     \tag{3}
$$
Use the same addition rule, now also supplying the rotated multiples by Lemma 3 from $z$.

At the first split into $A,B$ there is an excess $y$ outside their wires by normalization. Apply Lemma 2 to it. A positive source is impossible by (2). We thus get a nonpositive child $u$ and a distinct positive sibling $v$, keeping $A,B$ intact. The two labels differ by a unit and a signed rotation.

* If $r(u)<0$, Lemma 1 yields a negative source $z$ in the unary orbit of $u$.
* If $r(u)=0$, take a nonzero wire $w$ from $B$ at $t$, keeping a spare. Operate on $u,w$ in that order. This is the third comparison in the theorem. Some output has a deficit by its negative operated sum. Apply Lemma 1 on it to get a source $z$. The chosen output is of the form $hSu+h'Rw$ with $h,h'$ units. Since $w\in\lambda\mathcal O^d$, the module (3) contains $u$.

In both cases $z$ has ratio $t$, and (3) contains $v$ as well. All the preparations have protected the excess on $v$. Follow an excess child at each unary split from $v$, which is possible by the operated test. Its labels have the form $\theta^k P v$ with $k$ tending to infinity. For all sufficiently large $k$, these labels can be prepared at $t<0$ from the disjoint sources in (3), uniformly over the finite choices of $P$. Disjoint preparations give a single history with equal labels and opposite signs of deviation. This contradicts simultaneous equality and proves the theorem. $\square$

The argument uses no bound on the number or order of the changes at untested gates. The open step for one total alone is to obtain the comparisons on the selected gates, or to replace the use of disjoint preparations. Already without the unary comparison, two paths chosen from separate deficits may change each other's readings before they reach a common label.
