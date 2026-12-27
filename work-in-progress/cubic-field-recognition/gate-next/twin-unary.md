# The scalar Born law from unary gates with a second copy

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Making groups](unused-copies.md#creating-arbitrarily-many-equal-copies) · [Arithmetic gates](mixed-erasures.md#the-two-arithmetic-gates) · [Checks](check_twin_unary.py)

## A comparison at a single kind of gate

Take $\theta>1$, $\theta^3=\theta^2+1$, $\mathcal O=\mathbf Z[\theta]$, and a nonreal embedding $\tau$. Use the scalar gate
$$
                G(x,y)=(ax-by,bx-ay,c(x+y)),
           \qquad a=\theta^3,\quad b=-\theta^2,\quad c=\theta^4.
$$
Require probabilities, zero padding, equality at simultaneous identical labels, interchange of disjoint steps and preservation of the single operated total. Start from any nonzero list, with arbitrary memory of the circuit. Let $q$ be squared marked norm divided by the starting total and call $p/q$ the ratio at a nonzero wire.

**Theorem.** It suffices to protect individual spectators at a unary split in either slot when a second copy of that input is present. Then $p=q$ at every history. There is no spectator test on any mixed gate or on any split of an unreplicated label.

The main point is that one can recover the effect of splitting a single wire before any copies of its label are available. An independent experiment creating the first copy need not preserve the original reading. Its operated sum is enough to show that a reference reading does not move. Another experiment measures each spectator of interest by the new value of the reference reading.

## A reference with many copies

Use the [group construction](unused-copies.md#two-independent-preparations), with $m$ as in that argument. With $m$ copies of $x$ present, their common ratio $A$ also holds on every present $\pm\theta^e x$ at all sufficiently large $e$. This requires only unary operations. Indeed the two independent sets of four copies give all sufficiently high powers with either sign by protected unary operations alone. Comparison in the two orders gives the harmonic function on those powers. Use the [strip argument and finite expansion](unused-copies.md#passing-to-all-labels-in-the-module) for the generating label $x$ alone. An additional occurrence compared against either preparation needs no neighbor here, since protection applies to every spectator.

Put $M=m+4$. We will keep $M$ copies as reference while performing operations on other wires. We can also set up additional sources as follows. Starting with $M$ copies, use four of them in the protected amplification, leaving $m$ old copies. This supplies as many groups of $M$ copies of $x'=\theta^L x$ as desired for a fixed sufficiently large $L$, optionally with further independent sets of four copies for more unary preparations. The $m$ retained copies of $x$ and each group of $x'$ always have the same ratio while they remain untouched, even after arbitrary other steps. This follows by the preceding unary comparison applied afresh. The initial setup preserves every outside reading. Its common scale $L$ need only depend on the number of fixed sources, since four copies can in turn supply arbitrarily many unary targets at later scales.

**Lemma.** Given $M$ copies of $x$ and $s\in\mathcal O\setminus\{0\}$, every additional occurrence of
$$
                            \pm\theta^k s x
$$
at all sufficiently large $k$ has ratio $A$. The threshold depends on $s$ alone. Moreover any fixed finite supply of these labels at prescribed sufficiently high powers can be prepared from an extra set of four copies of $x$, keeping the reference group untouched and preserving $A$. Such a supply operation preserves $A$ also when run after arbitrary steps disjoint from its own wires and the reference group.

We induct on $|N(s)|$, where $N$ is the field norm. The unit case is the unary result just proved, with supply by amplification. To set the scale convention for the supply assertion, several targets can have any fixed exponent offsets from a common large power. The thresholds may depend on the finite list. Every supply uses a finite script of unary and mixed operations with fixed input positions. All statements apply to every surrounding history with the required initial groups.

Normalize $s$ by a signed unit power. For a nonunit use the [two arithmetic gates](mixed-erasures.md#the-two-arithmetic-gates), negating the second input there to use our scalar convention. Call a coefficient smaller if it has smaller absolute norm. Zero labels are ignored.

* Gate $g$ takes two smaller coefficients to $s$ and two smaller coefficients. The output fraction at $s$ in Born weight is $p_0$.
* Gate $h$ takes $s$ and a signed unit power to three smaller coefficients. The input fraction at $s$ is $r_0$ with $0<p_0<r_0<1$.

Scale a gate by $\pm\theta^k x$ to use it at label $y=\pm\theta^k sx$. Use $k$ sufficiently large for all its smaller labels to have the preceding comparison. We allow a bounded initial increase of the threshold for the fixed setup of extra sources above. In what follows the ratios of the untouched old copies and of the new reference group always agree, so we denote both by $A$ at the respective history.

### Inserting a copy to protect the reference

Let $u$ split the given $y$ in either slot. We claim
$$
                              A_u=A.                              \tag{1}
$$
On disjoint wires first set up the extra sources. From one of them prepare the two inputs of $g$ by the smaller-coefficient supply assertion. Each has the current reference ratio at the end by induction, and that ratio is unchanged during the preparation as a whole. Use the same scripted preparation also in the order with $u$ first. At that history it preserves the new reference ratio instead.

Apply $g$ to its prepared inputs. In the order with $u$ last, there is now a second copy of $y$ among the outputs of $g$. Thus $u$ preserves every one of those output readings. The operated totals of $g$ with and without the split are equal by interchange. Those two totals on its inputs are its fixed positive Born mass times $A_u$ and $A$, proving (1). In particular we did not assume that preparing the inputs or applying $g$ preserved the reading of $y$.

### Removing a spectator to measure its change

Take a second high label $z=\pm\theta^l sx$, on a different wire. We claim that the split $u$ of $y$ preserves the individual reading of $z$. Use only protected unary preparations to supply the unit partner for $h$ at $z$. These preparations preserve $z$ also in the order with $u$ first. If $B$ is the ratio on $z$ then
$$
                     A_h=(1-r_0)A+r_0 B.                         \tag{2}
$$
Indeed all the outputs of $h$ have the new reference ratio by induction. Do the same comparison with $u$ before $h$. Equation (1) applies both before and after $h$, and interchange identifies the final reference values. Thus (2) gives $B_u=B$.

The order of the thresholds is finite. First fix (1) using just the smaller-coefficient bounds at one new reference scale. Next take the exponents in (2) large enough for (1) at the reference scale retained through $h$ and for the smaller outputs at that scale. Later, when a further fixed set of sources is needed, increase the threshold by that one additional scale offset. None of these bounds involves the number of binomial trials below.

### Identifying the high orbit

Work now only on the unary descendants of $y$. The exponents relative to $s x$ stay above the fixed threshold. Equations (1) and (2) show that $A$ is unchanged and every individual spectator in this family is protected. Thus the [unary comparison](mixed-erasures.md#ratios-under-unary-splits) applies to the family itself. Its total is preserved, and if positive one can normalize by that total. Every descendant has the original ratio $B$ of $y$. One can therefore make an arbitrarily large group of identical high powers of $y$ with this same ratio, keeping the reference ratio $A$.

It remains to compare two groups, one from $x$ and the other from $y$. We give the details because the preparations of smaller coefficients can change the reading of the second group. Keep fixed untouched representatives in both groups and enough fixed copies for the unary comparison, using the extra sources described above. At every corner of the following tests the two high unit orbits have the current respective ratios of the representatives. Here we use only the unit case with the two groups as starting labels.

For each $N$ supply disjoint $N+1$ tests of type $h$ at sufficiently high signed powers of $s x$, using only protected unary operations on the two families. Supply also $N$ disjoint tests of type $g$, using the smaller-coefficient preparations on separate sources from $x$. All the scales can grow with $N$. The $h$ preparation preserves both ratios. The $g$ preparation preserves the reference ratio and can also be run after one of the $h$ tests, preserving its resulting reference ratio. The two families of preparations use disjoint wires.

After preparation let $A_{ij},B_{ij}$ be the two ratios after the first $i$ tests of type $g$ and the first $j$ of type $h$. Taking $h$ first, before the smaller-coefficient preparation, gives
$$
             A_{00}=A,\qquad A_{01}=(1-r_0)A+r_0 B .
$$
At the other corners all outputs of the smaller classes have the current reference ratio by induction. Thus
$$
 A_{ij}=(1-p_0)A_{i+1,j}+p_0B_{i+1,j},\qquad
 A_{i,j+1}=(1-r_0)A_{ij}+r_0B_{ij}
$$
whenever the indicated steps are available. Eliminate $B$ to get
$$
        A_{ij}=(1-t)A_{i+1,j}+tA_{i+1,j+1},\qquad t=p_0/r_0.
$$
The two starting values are therefore averages on the last row against the binomial law with parameters $N,t$ and its translate by one. Their total variation distance tends to zero, since by unimodality it is the largest atom and $0<t<1$. The row is bounded by the reciprocal of the fixed reference weight. Hence $r_0(B-A)=0$, proving the required equality.

Finally to supply any desired copies of $\pm\theta^k sx$, prepare the inputs of $g$ from the extra source by the lower-norm scripts, and perform $g$. All its inputs have the reference ratio before the gate. All its outputs have the new reference ratio by the equality just proved and the induction hypothesis. Thus the reference ratio is preserved. This works after arbitrary disjoint steps by the same argument at that history. To supply finitely many targets from one extra set of four copies, first amplify it to sufficiently many separate sources at a fixed common power and adjust the thresholds of the target powers accordingly. This completes the norm induction. $\square$

### Several groups

Any two groups of $M$ copies of nonzero scalar labels $x,y$ have the same ratio. By unary amplification leave $m$ copies of each and supply disjoint reference groups and extra sources at high powers of each label. Prepare a sufficiently high common power times $xy$ from the first group using the lemma, and then the same label independently from the second. After the first preparation its new label is a high integral multiple relative to both reference groups. Hence the two groups agree at that history, with ratio equal to the initial one on the first side. After the second preparation the new label gives the same conclusion, retaining this value. Reversing the order by interchange identifies it with the initial ratio on the second side.

## Combining two principal ideals

Let the two groups have common ratio $A$. For each fixed nonzero
$$
                           w\in x\mathcal O+y\mathcal O
$$
and every sufficiently high $z=\pm\theta^k w$, the following assertions hold at every history containing the groups and the additional occurrence.

1. A unary split at $z$ preserves the reference ratio $A$.
2. The reading at $z$ is at least $A q(z)$.

For the first assertion write $c^{-1}w=u x+v y$ with $u,v$ integral. The gate on $\pm\theta^k u x,\pm\theta^k v y$ with the same sign creates a copy of $z$ in its third output. Its two inputs can be supplied preserving the common reference ratio by the lemma, using separate sources and retaining reference groups as before. The preparation from either class preserves the ratio on the other since the two reference groups always agree. Repeat the proof of (1) verbatim. No restriction on the other outputs of this new gate is needed.

For the second assertion, first suppose two copies of $z$ are present. Split one in the second slot, preserving the other reading by the duplicate test. Split the second in that slot. The two triples now agree label by label. Split all three children of the first copy in the second slot, leaving those of the second copy untouched. These are protected steps. The first family has three equal exponent-six grandchildren. Amplify them by the [three-copy construction](unused-copies.md#creating-arbitrarily-many-equal-copies) to a group of $M$ at a higher signed power of $z$, still preserving the three children of the second copy.

Every step has preserved $A$ by the first assertion or the duplicate test, and the new group has ratio $A$. Each of the three untouched children also has ratio $A$. Indeed expand any one by a finite unary tree, each leaf read after just the path to that leaf, until all leaves are high powers relative to the new group. The original references remain in place, and every split on a path preserves $A$ by the first assertion for $w$. Hence every leaf has ratio $A$ by comparison with the new group. Back up by the operated sums. This recovers all three children and then the reading of the second copy before it split. Thus a pair of copies gives equality.

From a single $z$ follow the second-slot path with Born probabilities until exponents $2,2$ are selected in a trial of two steps. As in [Lemma 1](unused-copies.md#creating-arbitrarily-many-equal-copies), success gives a second copy in dimension one. The reference ratio has remained $A$ by the first assertion. The stopped ratio on success is exactly $A$ by the two-copy case. Nonnegativity on failure gives
$$
                      p(z)/q(z)\ge A\big(1-(1-\theta^{-4})^n\big)
$$
after $n$ trials. This proves the second assertion.

**Consequence.** From such groups with $A<1$ one can create a group at a generator of the two-entry ideal, still with common ratio below one. Moreover all other groups being used as references can stay in place.

Indeed $\mathcal O$ is [norm Euclidean](disjoint-pair-trials.md#the-division-used-on-the-two-entries). Write $d$ for a generator of the two-entry ideal and use the gate just constructed with $w=d$. Its three outputs are in that ideal. Supply $M$ disjoint copies of the inputs at one sufficiently high scale, so that each fixed nonzero output coefficient meets the second assertion. As before one can first replace the two groups by sufficiently high unit multiples by protected unary amplification, retaining $m$ old copies for comparison. Keep new groups of $M$ and separate sources for the supplies. The ideals are unchanged. The common ratio survives the entire supply operation. At each subsequent gate the two inputs have the current common ratio by the lemma. Each output has at least the new common ratio by the second assertion applied at that history. Conservation therefore makes the common ratio nonincreasing. The repeated third output gives the desired group, since the extra common scale is a unit. $\square$

## From a defect to one generator

A defect gives a deficit by normalization. [Lemma 1](unused-copies.md#creating-arbitrarily-many-equal-copies) makes a group of $M$ equal copies using only the unary comparisons of the present theorem. It leaves a deficit at a signed unit power of the group's label, possibly at a much lower exponent. From that deficit split repeatedly, selecting a child with a deficit at each step. Once its exponent is sufficiently high, comparison with the untouched group shows that the group's ratio is below one.

Among all histories with a nonempty finite family of groups of $M$ copies having common ratio below one, maximize by inclusion the ideal $I$ generated by their labels. Such a maximal ideal in this collection exists by the ascending chain condition. Whenever groups generating $I$ are present, no wire outside $I$ can have a deficit. Otherwise the preceding construction on that wire alone would give another group at a signed unit multiple of the outside label, with ratio below one. The old groups remain present and must share this ratio, contradicting maximality.

At a history attaining the maximum, repeatedly combine two groups by the consequence above. Take the resulting group in place of both and keep the other groups until their turn. The generated ideal stays $I$ and the common ratio stays below one. We reach a group at a generator of $I$. By unary amplification one may keep $M$ copies and an additional spare at a new generator, still with a deficit.

Now use the [outside-wire comparison and backward induction](unused-copies.md#a-maximal-module-and-the-cost-of-every-outside-label). Its hypotheses hold here. At every continuation keeping the group and spare, all outside wires have nonnegative deviation. Mixing any one of them with the spare produces only outside outputs, so each such deviation is at least $(1-A)q(\text{spare})$ for the current ratio $A$. Every other wire in $I$ is an integral multiple of the one generator. The lemma therefore puts all leaves of a sufficiently deep unary tree for that wire at the current ratio $A$ whenever they are present. Induct on the unfinished tree nodes. Every unfinished wire reads Born by splitting it next. When the outside count exceeds $1/q(\text{spare})$, normalization forces $A=1$ and all outside deviations to vanish. Descend on the outside count by splitting any one of those wires to increase the count by two. This gives the same conclusion at every tree stage, contradicting the deficit on the group. The theorem follows. $\square$

The original one-total problem still leaves a split of a duplicated input free to change other readings. The proof uses precisely such comparisons when it inserts a second copy and reverses the order of two operations.
