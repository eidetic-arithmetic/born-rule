# Two slot multipliers on unary cubes

Jason Gray and Nick Etz · 27 December 2026 · Research note with OpenAI Codex assistance

[Experiment and gate](mixed-erasures.md) · [Arbitrary multiplicities](unary-bridges.md) · [The one-factor calculation](unary-density.md#one-multiplier-on-an-orbit) · [Opposite-slot checks](check_unary_slots.py)

## Separate slot tests

In the standard vector experiment keep the probability, zero, simultaneous equality and interchange conventions and conservation of each single operated total. Let $\sigma(g)=S,R$ indicate the occupied slot of a unary split. Suppose that on every disjoint unary family at every history each survivor satisfies
$$
                       \prod_{j=1}^k(T_{g_j}-z_j(\sigma(g_j))) f=0,
                        \qquad f=p-q,                              \tag{1}
$$
with arbitrary fixed pairs $z_j=(z_j(S),z_j(R))$ of complex numbers.

**Theorem.** Then $p=q$ at every history, in every dimension and with arbitrary multiplicities. This also holds for a product on $p$, by appending $(1,1)$. Mixed spectators are untested.

In particular the two unary splits may update one state space by any fixed pair of commuting finite-dimensional matrices. On each disjoint cube the initial state and output functional may vary. Indeed simultaneously triangularize the two updates, and for each diagonal position take the pair of entries in that position. In the product of the corresponding matrix differences each factor lowers its designated step of the common flag. The factors commute so they can be applied in descending order. This gives (1) without any restriction on the updates or readings under mixed gates.

There is also an elementary case without a dimension bound on the memory. Suppose at a given history and for a given slot the change $d_j$ of each spectator $j$ is the same whichever other nonzero input is split in that slot. If there are at least two nonzero inputs, conservation and normalization give $\sum_{j\ne i}d_j=0$ for every possible split input $i$. Subtraction makes the $d_j$ equal, and the common value is zero. With fewer inputs there is no nonzero spectator to test. Consequently **arbitrary functions of the two unary counts alone**, even different for each cube, observer and history, already imply unary protection and [Born uniqueness](mixed-erasures.md#protecting-spectators-only-under-unary-splits). The interest of (1) is that the reading can also distinguish which individual operations occurred.

### The tilted path with two slots

As in the [path proof](unary-density.md#a-variation-bound-along-one-path-at-a-time), signed readings formed as fixed linear combinations with auxiliary gates have uniformly bounded total variation both on lists and on paths, the latter with each leaf read after just its own path. Omit a factor $z$ in (1) and apply the others. On the complement of those gates the resulting law has unary spectator multipliers $z(S),z(R)$. If exactly one is zero, the [one erasing type argument](vector-extreme.md#exactly-one-unary-type-erases) gives zero. Any entry of modulus above one gives zero by splitting a spare repeatedly.

Suppose both entries are nonzero. Set
$$
          s=(|z(S)|+|z(R)|)/2,\qquad s(r^2+r^3+r^4)=1,\qquad
          \pi_j=s r^j \quad (j=2,3,4).
$$
On a unary orbit divide out the product of the slot multipliers on all performed gates, so spectators are protected. Write $F$ for the resulting label function on sufficiently high levels, obtained by the [independent-source comparison](unary-density.md#one-multiplier-on-an-orbit). Then $H(e,P)=r^{-e}F(\theta^e P x)$ satisfies separately for each slot $T$
$$
                   H(e,P)=\frac{z(T)}s\sum_j\pi_j H(e+j,P_{T,j}P).
$$
Here $P_{T,j}$ are the child rotations. Average the two equations equally. This is now a path with slot probabilities $|z(T)|/(2s)$, child probabilities $\pi_j$, and a phase $z(T)/|z(T)|$ at each step. On stopping at a remote strip the path probability cancels the absolute rescaling, leaving the original variation bound with **fair** slots. All transitions are positive. Thus the [strip and phase proof](unary-density.md#one-multiplier-on-an-orbit) gives zero or the same formula
$$
               F(\theta^e P x)=c\,r^e\chi(P)^{-1},\qquad
               \chi(T)=z(T)/|z(T)|,\qquad \chi(-I)=1                \tag{2}
$$
with $\chi$ a character of $\Gamma=\langle S,R\rangle$ trivial on the stabilizer. Substitution in each separate equation forces $|z(T)|=s$ when $c\ne0$. This argument is also valid on the unary descendants of a single wire with no assumptions on the rest of its list beyond the signed path bounds.

For $s\ne1$ the [arbitrary-order path argument](unary-bridges.md#the-highest-difference-sees-only-the-labels-and-slots) applies with two changes. Divide by the product of the individual slot multipliers in place of $z^n$, and use that same product for each fixed preparation in the suffix induction. By (2) the normalized child averaging probabilities are exactly $\pi_j$ for both slots. When moving a pending gate to another copy use its original slot, as in that argument. The Markov chain and its bridge bound do not change. For two distinct multiplier pairs choose a slot where they differ in the subtraction using a spare. It follows that every product with nonzero pairs of common modulus $s<1$ within each pair, allowing different $s$ between pairs, gives
$$
                        \mathbb E_b\sqrt{|u_n/q_n|}\longrightarrow0
$$
for a reading $u$ satisfying that product, along a single path with Born child probabilities and fair slots. Consequently a product of such factors together with erasures implies the conclusion of the theorem by [nonnegativity and normalization](unary-bridges.md#returning-to-born-probabilities).

### Separation at total zero

For an arbitrary product on $f$ the zero total at every corner and the operated identities give, separately for each distinct multiplier pair $z$,
$$
       \sum_{\ell:z_\ell=z} (1-z(\sigma(g_\ell)))
                \prod_{i\ne\ell}(T_{g_i}-z_i(\sigma(g_i)))f(\ell)=0 .       \tag{3}
$$
Here $\ell$ in $f(\ell)$ is the corresponding input. Indeed before separation the identity is the sum over all pairs. Each omitted-factor reading acquires its own omitted multiplier at any additional disjoint split. Split a spare repeatedly in the two slots in arbitrary numbers and interpolate in the two coordinates. Polynomials in two variables separate any finite set of distinct pairs. In all uses of these identities we can first supply spare wires by splitting the observed wire and recover its reading by the operated totals, leaving pending gates untouched. In particular a pair other than $(1,1)$ occurring only once can be removed by taking its omitted slot with multiplier different from one.

The common negative phase $(-1,-1)$ can be removed in every dimension. Above the plane this is the [signed exclusion](unary-orders.md#eliminating-the-common-negative-phase-above-dimension-two) or the character test, and in the plane use (3) and the [area incidence proof](unary-density.md#removing-the-other-extra-multipliers). For unequal phases with $\chi(R)=-1$ the [involution test](unary-orders.md#what-a-unary-phase-requires) applies with $P=R$. For $(-1,1)$ in dimension twice an odd integer use $P=S^{d/2}$. In odd dimension $\chi(S)=-1$ is impossible.

### Two mixed gates in opposite orders of the inputs

Suppose $z$ has unit phases $\lambda_S,\lambda_R$ with $\lambda_S\ne\lambda_R$. We remove this factor with any multiplicity. The [alternating-pair reduction](unary-skew.md#from-normalization-to-an-alternating-pair) applies to (3) with the following slot convention. Reserve all other pairs. Choose a slot $t$ with $\mu_t=1-\lambda_t\ne0$. On each input $i$ write
$$
              T_i^s-\lambda_s=\mu_s L_i+M_i^s,\qquad
              L_i=(T_i^t-\lambda_t)/\mu_t,\qquad \mu_s=1-\lambda_s .
$$
For any chosen set of positions destined for the $M$ terms, take the slot evaluation at $s$ minus $\mu_s/\mu_t$ times the evaluation at $t$. At every other position use evaluation at $t$ divided by $\mu_t$. Terms observing one of the chosen positions drop out since its slot coefficient was $\mu_s$. Reserve the chosen positions too. What remains is the zero sum over the observed position, with $L_i$ on the other positions. The array is symmetric in those other positions.

For clarity, extend an array by zero if any marked position is zero, and induct on the number of remaining positions, starting with the immediate one-position identity. Such arrays have equality and transfer in the last variable, and a unary split outside all positions multiplies their entries by its slot phase. To obtain equality or transfer in any first position take its equal-wire difference or its output sum minus its input sum on the two sides of a gate. This gives the lower-order array identity on the complement. The term with that position observed cancels by the given last-variable rules. Induction proves the first-position rules. All the signed bounds needed for (2) are preserved by these finite sums. A fully symmetric array vanishes by its zero sum. Otherwise fix all but the last two positions and antisymmetrize those two. We get a nonzero skew matrix $B$ with equality and operated transfer in each variable. In particular for inputs $A$, outputs $C$ and any disjoint marker $j$,
$$
                       B_{\rm before}(A,j)=B_{\rm after}(C,j),
$$
using formal sums as arguments. For the orbit rule (2) first use the signed path bound **only in the observed last position** of the original array. Transfer the rule to any first position by the same induction. Take the difference of the entries for two coexisting labels in one orbit with the prescribed relative factor. In the zero sum the term observing this position cancels by (2). The other terms form a lower-order array on the complement, including all its continuations. The variation bound in its last position is inherited by a fixed linear combination. The same argument with one entry applies when a stabilizer forces zero. Thus (2) holds in both arguments of $B$ against an outside marker, with weights $\chi(P)^{-1}$ and $\theta^{-e}$.

First assume $\lambda_S^2\ne\lambda_R^2$. From a nonzero pairing prepare two disjoint copies of a mixed gate, the first with rotated inputs $x,y$, the second with rotated inputs $y,x$, all at a common sufficiently high scale. The sources of $x,y$ are the two paired wires. Their descendants still pair nontrivially. Indeed in a split the three readings against a fixed marker have relative weights given by the three Born fractions and their sum is the old reading. Any other unary split contributes a nonzero spectator phase. Keep extra copies for the orbit comparisons. Measured on the two source directions at the common scale, the actual input sums are
$$
                     \lambda_S x+\lambda_R y,\qquad
                     \lambda_S y+\lambda_R x .
$$
These are formal sums in the pairing. By skew symmetry their pairing is $(\lambda_S^2-\lambda_R^2)B(x,y)\ne0$. Transfer the first sum through its gate and then the second through the disjoint gate. The two resulting lists agree up to interchanging the first two outputs and negating the last. Their pairing vanishes by skew symmetry and $\chi(-I)=1$. For the pairing of two equal or opposite occurrences themselves, first split one to give at least three wires in that orbit. The relative weights in both arguments and skew symmetry force zero among any three, and transfer backs up the split. This contradiction proves the array assertion and removes one factor by expanding the slot decomposition. Iterate.

### Opposite slot signs

It remains to exclude the same skew matrix when $\lambda_S=-1,\lambda_R=1$. The preceding interchange of the inputs no longer gives a nonzero determinant. Instead we will make a finite list of comparisons while ensuring that at least one of the pairings they test stays nonzero.

Divide $B$ by the product of the phases of all further unary gates. Now unary spectators are protected and mixed transfer is unchanged. Call a vector $X$ represented if a wire $\pm\theta^m P X$ is available, with $P\in\Gamma$ and $m\in\mathbb Z$. Write $[X,Y]$ for the current pairing in the indicated scales and orientations, using (2) to remove the factors $\theta^{-m}\chi(P)^{-1}$. The pairing of two representatives of one orbit is zero by the three-wire argument above. Pairings of represented vectors do not change under a unary preparation. Indeed the three child pairings against an outside wire are proportional to the three Born fractions, and the unscaled operated sum is the old pairing. Dividing by the new phase gives exactly the child rotation in (2). We may retain spares of every old representative throughout, and supply any fixed finite collection of desired rotations and unit powers up to an arbitrarily high common scale. Different mixed gates may use different such scales. Pairings between untouched representatives can change at mixed gates.

For rotated inputs $X,Y$ write $C$ for the formal sum of the three outputs of
$$
                       L(X,Y)=(aX+bY,bX+aY,c(X-Y)).
$$
Whenever all labels in this comparison are represented,
$$
                              [Y-X,C]=0.                           \tag{4}
$$
In this equation $Y-X$ is a **formal difference of arguments**. The actual inputs $S^{-1}X,R^{-1}Y$ have factors $-1,1$ in the pairing. Take the mixed gate with a copy of each nonzero output prepared beforehand. Transfer its input sum against those copies. On the new list each output matches a copy, so the resulting double sum vanishes by skew symmetry and equality. A zero output contributes nothing. The same argument with any outside marker $W$ gives
$$
                    [Y,W]-[X,W]=[C,W]_{\rm after},                 \tag{5}
$$
where the left side uses the pairings before the gate. Here the outputs need only be represented after the step. All formulas allow the common scaling by unary preparation, since the same factor cancels on both sides.

#### Forty-four formal labels

Put $D=a-b$. If $X$ and $DX$ are both represented then $[X,DX]=0$. Indeed
$$
        L(\theta^2X,\theta^3X)=(0,DX,-\theta^4X)
$$
in (4) gives $(\theta^{-3}-\theta^{-2})[X,DX]=0$.

Suppose $U,V$ are paired, meaning $[U,V]\ne0$. Use the following list of formal labels, including both signs for each index $-3\le i\le3$,
$$
         U,\quad V,\quad
         \theta^i U\pm D V,\quad
         \theta^i U\pm V,\quad
         D\theta^i U\pm V.                                        \tag{6}
$$
None of these labels can be zero. Otherwise the original pairing vanishes by the one-orbit or $[X,DX]$ observation. When all of (6) are represented, the following 29 pairings vanish, even if labels in the list specialize to coincident vectors,
$$
               [U,V],\qquad [\theta^i U\pm V,W]
                       \quad(-3\le i\le3,\ W=U,V).                 \tag{7}
$$

Here is the finite linear calculation proving this assertion. Use (6) as a formal basis, in the displayed order with indices increasing and the plus sign first at each index. For each $i\le j$ in the basis take rotated inputs $X_i,\pm\theta^h X_j$, $-8\le h\le8$. Compute their outputs as pairs of coefficients on $U,V$. Keep the row if each nonzero output equals $\pm\theta^l X_t$ formally for some $-15\le l\le15$. Form $A=-X_i+\theta^{-h}X_j$ and $C$ the sum of $\theta^{-l}X_t$ for the nonzero outputs, with $A,C$ now in the formal basis. Equation (4) has coefficients $A_u C_v-A_v C_u$ for $u<v$. Every coefficient is in $\mathbb Z[\theta]$.

[The exact elimination](check_unary_slots.py) gives 194 distinct nonzero rows using 183 columns, of rank 179 over $\mathbb Q(\theta)$. All 29 unit rows for (7) reduce to zero. For reproducibility, eliminate the lexicographically largest nonzero column against its previous pivot by cross multiplication. To store a new pivot, multiply its row by the cross product of the last two rows of the integer matrix of multiplication by its leading coefficient. This makes the new leading coefficient a nonzero rational integer by the determinant formula. Divide out the common integer content after each operation. Run `python3 -B check_unary_slots.py` from this directory. The calculation uses only (4), so any coincidences after specializing $U,V$ preserve all its conclusions.

#### Retaining a pairing during preparation

The issue is to represent all of (6) at a single history while retaining a pairing from (7). Throughout the construction call the pairing of $U,V$ the first pairing. An alternative is a nonzero pairing of $\theta^j U\pm V$ with $W=U$ or $V$, for any integer $j$ initially. Retain all previously supplied labels.

First suppose the first pairing is nonzero. We can supply $DX$ for either $X=U$ or $V$ while recovering a nonzero first pairing. Use the preceding gate on $\theta^2X,\theta^3X$ against the other marker. By (5) at least one of $X,DX$ is paired with that marker after the gate. If only $DX$ is, retain a copy of $DX$ and use
$$
                  L(DX,\theta^3 X)=(\theta^6 X,-\theta X,\theta^6 X).
$$
Equation (5) restores the first pairing. Both identities follow from $\theta^3=\theta^2+1$.

We can now supply any one requested label of (6). For the middle family take rotated inputs $\theta^i U,\mp V$. For the outer families replace the relevant $U$ or $V$ by $DU$ or $DV$, supplying it first as above. In each case the third output supplies the requested label up to a unit. Use as marker the base wire on the side with the $D$ factor, or $V$ for the middle family. Its own side pairs to zero by $[X,DX]=0$, and the other side pairs nontrivially. Thus some output remains paired with the marker. Up to a signed unit it has the form $u+s v$, with $v$ the base vector on the marker side, $u$ a signed unit times the other base vector, and $s\in\mathbb Z[\theta]$.

We give two elementary operations to complete the construction. In each, if the first pairing reappears we may immediately return to the first case. Otherwise both base vectors pair to zero with the marker $W\in\{U,V\}$.

* Suppose $u+s v$ is paired with $W$, where $u$ is a signed unit times one base vector and $v$ is the other. We can supply any target $u+t v$ with $t\in\mathbb Z[\theta]$ while retaining some pairing of this form, or the first pairing. Indeed use rotated inputs $u+s v,w v$ for a signed unit power $w$. By (5) a nonzero pairing survives on some output. Up to signed units the outputs are
$$
                  u+(s-\theta^l w)v,\qquad l=-1,0,1 .
$$
For $|N(s-t)|>1$ choose $w$ by the [reverse arithmetic gate](mixed-erasures.md#the-two-arithmetic-gates) so all three differences from $t$ have smaller absolute field norm. Continue from a paired output. At absolute norm one take $w=s-t$, a signed power by the same arithmetic lemma, so the middle coefficient supplies the target. A zero difference already gives the target. If the first pairing reappears before the desired label of (6) is supplied, use the first case to supply that label directly.
* From a paired $u+s v$ obtain the alternative pairing by the same descent on $|N(s)|$, stopping at absolute norm one. At zero a pairing of the two base vectors is necessary. With a unit coefficient the label is $\theta^j U\pm V$ up to a signed unit. To bring $j$ into $[-3,3]$, if $j>3$ use rotated inputs $\theta^j U\pm V,\theta^j U$. Up to signed units the first two outputs have exponents $j-3,j-2$, and the last is on $V$. If $j<-3$ use the signed $V$ component as the second input. The first two exponents become $j+3,j+2$, and the last output is on $U$. Equation (5) forces a paired output. Thus in finitely many steps a pairing from (7) is nonzero.

Starting with an alternative pairing instead of the first, each requested label in (6) is of the form $u+t v$ in the first operation after a signed unit rescaling. Indeed one coefficient in the target is a signed unit, and that coefficient in $\theta^j U\pm V$ is also a signed unit. Match these two and vary the other. The second operation restores a pairing in (7) after each request. This supplies the finite list while retaining a pairing contradicted by (7).

The skew matrix therefore vanishes also for opposite slot signs. The same array induction and slot decomposition remove the factor. No classification of signed laws with these opposite multipliers is needed.

### Ordinary differences with slot-dependent companions

It remains to extend the [ordinary-difference removal](unary-density.md#ordinary-differences-in-a-mixed-product). Only $(1,1)$, erasures and pairs with both absolute values strictly below one remain. Use the notation there, so $w$ has total zero, $A$ contains the nonordinary factors, and $Aw=cq$ on its complement. Write $a_i=z_i(\sigma(g_i))$ for the multiplier in that copy of $A$ and $b_i=z_i(S)$ for the multiplier in a replacement using the first slot. Both differ from one. The replacement coefficient is
$$
                             c_i'=c(1-b_i)/(1-a_i)
$$
by applying both versions on a second spare. Consequently after one more first-slot split on a spare the omitted reading $x_i=A_{-i}w(i)$ changes to $b_i x_i+c_i' q(i)$. The coefficient $c$ is unchanged by that split. Iterating on the spare, the normalization calculation becomes
$$
                   0=cQ+\sum_i b_i^n\big((1-a_i)x_i-cq(i)\big),
$$
where $Q>0$ is the Born mass on the domain of $w$. Let $n$ tend to infinity to obtain $c=0$. This removes one ordinary difference, and iteration leaves exactly the products handled by the tilted path. $\square$
