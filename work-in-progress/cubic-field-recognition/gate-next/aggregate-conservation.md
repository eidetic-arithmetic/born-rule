# When conservation of a combined probability protects every other outcome

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

27 December 2026 · [The list axioms](2026-12-26-all-paired.md#the-gate-and-the-criterion) · [Three outputs](2026-12-26-three-vector.md#one-gate) · [Exact checks](check_aggregate.py) · [Handoff](HANDOFF-2026-12-26.md)

A gate changes a block of a probability list. Measure only the total probability on its outputs. In the second experiment run the gate alongside a split of one more entry, and measure only the total on **all** the outputs together. There is no need to compare any individual untouched outcome, even in the second experiment.

The two tests recover every such comparison for arbitrary repeatable substitutions. The proof gives a sharp logarithmic modulus for imperfect tests. With only the first test, even access to every two-slot unitary can miss a change of an untouched probability.

## What to measure

Give each finite list of labels a probability distribution on its occurrences. It is enough to work on the descendants of any one list. Use actual lists, equivariance under permutation, and free padding and deletion of null zeros. A substitution replaces specified occurrences by a finite output list. It is available in every surrounding list, so two substitutions on disjoint occurrences commute, including the identification of their outputs. Use lists with at least one nonzero label and require that operations keep the experiment valid.

Choose **one** available split of a single occurrence $x$ for each label $x$. It may depend on $x$ and use fresh zeros. Every output can in turn be split. Delete zero outputs in counting occurrences. For a block $A$, let $P_L(A)$ be its total probability in $L$. Write $A'$ for the block after the operation $g$ on $A$.

**Theorem 1.** The following two requirements together are equivalent to conservation of the operated total and of every individual outside probability.

1. For each operation $g$, including the chosen splits, $P_{gL}(A')=P_L(A)$.
2. For $g$ and the chosen split at any one outside occurrence $j$, in parallel,
   $$
                   P_{jgL}(A'\cup j')\le P_L(A\cup\{j\}).       \tag{1}
   $$

In (1), $j'$ is the entire split output. One may reverse every inequality. For equality tests, if splitting zero gives only zeros then the single test follows just by taking $j$ to be a fresh zero.

No assumption is made about separately tracking the two operated probabilities in the parallel experiment. There is no bound on the substitution arities and no algebraic requirement on the labels.

### Three disjoint splits

Write $iL$ for the list after the chosen split of occurrence $i$ and put
$$
             K_L(i,j)=P_{iL}(j)-P_L(j),\qquad i\ne j.
$$
By normalization and the first test,
$$
                         \sum_{j\ne i} K_L(i,j)=0.             \tag{2}
$$
On splitting $i,j$, the probability of $i'$ in the final list is $P_{jL}(i)$ by doing $i$ last. Similarly $j'$ has probability $P_{iL}(j)$. Thus (1) gives
$$
                         K_L(i,j)+K_L(j,i)\le0 .
$$
The sum over unordered pairs is zero by (2). Every inequality is equality.

For three distinct occurrences define
$$
              D(k,i,j)=K_{kL}(i,j)-K_L(i,j).
$$
The first two arguments are symmetric by commutation of disjoint splits. The last two are antisymmetric by the pair identity just proved. Hence
$$
 \begin{aligned}
 D(k,i,j)&=D(i,k,j)=-D(i,j,k)=-D(j,i,k)\\
         &=D(j,k,i)=D(k,j,i)=-D(k,i,j).
 \end{aligned}
$$
Thus the change at $j$ produced by splitting $i$ is unaffected by any other disjoint splits.

### Repeat the same change

Fix $i,j$. In (2) for row $j$ compare $L$ and $iL$. Every term indexed by an old occurrence outside $\{i,j\}$ stays the same. By antisymmetry,
$$
                     \sum_{a\in i'}K_{iL}(a,j)=K_L(i,j).       \tag{3}
$$
Split every descendant of $i$ once per generation, retaining all outputs and leaving $j$ alone. At the beginning of each generation the sum of $K(a,j)$ over its leaves $a$ is the original $K_L(i,j)$ by (3) and the three-split identity. While the leaves are being split, the terms of those still awaiting a split do not change. So each generation adds precisely $K_L(i,j)$ to the probability of $j$. A probability stays in $[0,1]$. Arbitrarily many generations imply $K_L(i,j)=0$.

Finally take any operation $g$ on $A$ and an outside occurrence $j$. By doing $g$ last, the final mass on $A'$ in (1) is $P_{jL}(A)=P_L(A)$, since the chosen split at $j$ now protects every outside entry. By doing $j$ last the final mass on $j'$ is $P_{gL}(j)$. Therefore $P_{gL}(j)\le P_L(j)$. The sum over all such occurrences is unchanged by normalization and the first test. Every one is unchanged. The converse follows by doing the operations in sequence. $\square$

## A single total for the three-output Born experiment

For the [integer gate in every complex dimension](2026-12-26-three-vector.md#one-gate), choose the split $x\mapsto G(x,0)$. Start from any nonzero vector list. Keep the probability, permutation and zero conventions. For all ordered choices of three distinct positions, allowing padded zeros, require only
$$
   P_{\mathrm{after}}\big(G(x,y)\ \text{and}\ G(z,0)\big)
                   =P_{\mathrm{before}}(x,y,z).                 \tag{4}
$$
The left side is **one sum** over the six outputs, counted with multiplicity. Setting $z=0$ gives the individual gate test. Theorem 1 recovers all the list axioms. Hence throughout this one experiment the probability of each occurrence is
$$
                     \frac{\|\tau x\|^2}{\sum_y\|\tau y\|^2}.
$$
For matrix labels the same test gives [one Hermitian form for every history](2026-12-26-three-vector.md#recovering-one-hermitian-form-on-the-generated-space), with precisely the span and normalization there. On the designated coordinate start this is one density matrix. The same substitution of tests applies to the [finite menu classification](2026-12-26-all-menus.md#a-decision-procedure) whenever a split is available. All the arithmetic obstructions there still produce counterexamples, since they already satisfy the stronger comparisons.

The theorem uses the identification of a list obtained in opposite orders of disjoint operations. It gives no comparison between two separately postulated laws on unrelated starting experiments.

## Imperfect aggregate tests

Suppose the absolute errors in the single and parallel **equalities** are at most $\epsilon$. Keep normalization and the other list conventions exact. Suppose each chosen split has at most $r$ nonzero outputs, $r\ge2$. The bound below concerns spectator probabilities. Converting these errors to a distance from the Born law is a separate stability question.

**Theorem 2.** At a list of $n\ge2$ nonzero occurrences, for every integer $m\ge1$ a single chosen split changes an outside probability by at most
$$
 B(n,r,m,\epsilon)=\frac1m\left[
     1+\epsilon\left(9n\frac{r^m-1}{r-1}
                 +\frac92\frac{r^{2m}-1}{r^2-1}\right)\right].  \tag{5}
$$
An operation on $a$ nonzero inputs changes each outside probability by at most $3\epsilon+a B(n,r,m,\epsilon)$. Only the $m$ generations in the proof and the local tests at the intervening lists and their indicated one- and two-split extensions are needed. With bounded $n,r,a$ the resulting upper order is $1/\log(1/\epsilon)$ as $\epsilon$ decreases to zero. This is attained already for binary splits and three starting labels.

*Proof.* Row sums (2) have absolute value at most $\epsilon$. The skew identity has error at most $3\epsilon$ by the parallel test and the two single tests using opposite last steps. The symmetry of the first two slots of $D$ is exact. Each of the three uses of antisymmetry in the displayed chain costs at most $6\epsilon$, so
$$
                             |D(k,i,j)|\le9\epsilon.             \tag{6}
$$

At the start of generation $s$, let $F$ be the current descendants of $i$, with $N=|F|\le r^s$. At most $(r^s-1)/(r-1)$ splits have occurred. Compare $\sum_{a\in F}K(a,j)$ there with $K_L(i,j)$ initially. Reversal of the arguments costs at most $3(N+1)\epsilon$. Using row $j$ at the two endpoints costs another $2\epsilon$. The $n-2$ other old terms of this row have changed by at most $9\epsilon$ per split each, by (6). Thus the total discrepancy is bounded by
$$
 \left[3(N+1)+2+9(n-2)\frac{r^s-1}{r-1}\right]\epsilon
                         \le 9n r^s\epsilon .
$$
During that generation the difference between the actual gain at $j$ and the sum at its start costs at most $9\binom N2\epsilon$, again by (6). Sum for $0\le s<m$ and use the bound one on the total change at $j$. This proves (5). The opposite last steps in (1) cost $3\epsilon$ for a general operation, and splitting $j$ can change the old total on $A$ by at most $aB$. Taking $m=\lfloor\frac12\log_r(1/\epsilon)\rfloor$ for small $\epsilon$ gives the asserted upper order. $\square$

### A binary example attaining the order

Use labels $A_s,B_s,C_s$ for $s\ge0$, starting at $A_0,B_0,C_0$. Each split replaces a label by two copies of the same letter at index $s+1$. For any descendant list set
$$
      U_A=\sum_{A_s\ \mathrm{present}}2^{-s}\min(s,m),
         \qquad\delta=\frac1{3m}
$$
and similarly for the other two letters, counting occurrences. Give an occurrence $A_s$ probability
$$
             2^{-s}\left(\frac13+\delta(U_B-U_C)\right)
$$
and cycle the letters for the other probabilities. The sum of $2^{-s}$ within each letter is one and $0\le U_A,U_B,U_C\le m$. These are normalized nonnegative readings of the actual lists. Single splits preserve their own totals exactly. Two splits of the same letter also preserve the combined total. For $A_s,B_t$ the combined gain is
$$
           \delta\,2^{-s-t}
                    \big(\mathbf1_{t<m}-\mathbf1_{s<m}\big).
$$
The absolute error is bounded by $\epsilon_m=\delta 2^{-m}$ everywhere. Yet splitting $A_0$ changes the probability of $B_0$ by $\delta$. Since $\log(1/\epsilon_m)=m\log2+\log(3m)$, this attains the order in Theorem 2. For intermediate tolerances take the first $m$ with $\epsilon_m\le\epsilon$. If all tests stop at depth $m$ in each tree, both equalities are exact on the permitted steps and the initial change is still $1/(3m)$.

## Why the individual gate test can fail

Consider lists of complex three-component rows, starting at $e_1,e_2,e_3$. Allow all unitary changes of any two slots, zero padding and permutations. Also require that a simultaneous cyclic permutation of the three coordinates or simultaneous coordinate sign changes leave the readings unchanged. The reachable lists are exactly the finite frames $L$ with
$$
                              \sum_{u\in L} u^*u=I_3 .
$$
Indeed the three columns are orthonormal. Complete them to a unitary and use two-slot elimination, padding zeros as needed.

With the usual spectator axiom there is **exactly one law**, $P_L(u)=\|u\|^2/3$. To see this, the total of a block depends only on $E=\sum_{\mathrm{block}}u^*u$. After padding, any two blocks with equal Gram matrix are related by a unitary on their rows, by extending the isometry between their column spans. The same holds for the complements since their Gram matrix is $I_3-E$. Decompose the two unitaries separately into two-slot operations. The block total is fixed at every step. Thus there is an additive reading $f(E)$ for $0\le E\le I_3$, additive whenever the sum stays in that interval, by factoring the summands and the remainder into rows. On each positive ray bounded additivity gives real homogeneity on the interval by monotonicity and rational approximation. Scaling extends $f$ additively to the positive cone and taking differences gives a real linear functional on Hermitian matrices. Sign symmetry kills the off-diagonal terms, cyclic symmetry equalizes the diagonal terms, and $f(I_3)=1$ fixes the scale.

With only the single operated total there is also the following law. Put
$$
 \begin{aligned}
 T(u,v)&=\sum_{(a,b)=(1,2),(2,3),(3,1)}
           |u_a v_b-u_b v_a|^2 (|v_b|^2-|v_a|^2),\\
 q_L(u)&=\sum_{v\in L} T(u,v),\qquad
 P_L(u)=\frac{\|u\|^2}{3}+\frac{q_L(u)}{18}.
 \end{aligned}
$$
For fixed $v$, summing the squared determinant over $u$ gives $|v_a|^2+|v_b|^2$ by the frame identity. The resulting fourth powers cancel cyclically. Thus $\sum_u q_L(u)=0$. The sum of the three squared determinants is at most $\|u\|^2\|v\|^2$ by the Gram determinant formula. Since $\|v\|\le1$ and $\sum_v\|v\|^2=3$, we have $|q_L(u)|\le3\|u\|^2$. The law is nonnegative and respects all the stated symmetries.

Under a two-slot unitary on $x,y$, consider $q_L(x)+q_L(y)$. The contributions from every fixed outside $v$ are unchanged by preservation of the two squared moduli in sum. For the two internal contributions, the term at $(a,b)$ is
$$
 |x_a y_b-x_b y_a|^2
         (|x_b|^2+|y_b|^2-|x_a|^2-|y_a|^2).
$$
The determinant changes by a unit-modulus factor, and both column norms are preserved. Thus **every** single operated total is preserved.

At the initial frame $q_L(e_2)=0$. Split $e_1$ against zero into $3e_1/5,4e_1/5$. Now
$$
                    q(e_2)=1-(3/5)^4-(4/5)^4=288/625 .
$$
An untouched probability has changed. This shows that access to all two-slot unitaries and even the indicated coordinate symmetries cannot in general replace the parallel test. It leaves open whether the single test alone suffices for the specific three-output arithmetic gate in (4).
